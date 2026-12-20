"""
Stage GAIVI_TRUST_RELAX: part 2 of GAIVI_TRUST on its own, the Mpipi-GG relaxation of every STARLING sample made in
part 1 (results/starling_cache/trust/samples on the NAS, or still on GAIVI under /data/$USER/trust/samples).

Takes regions.tsv and settings.json from the GAIVI_TRUST stage unchanged (same rows, same shards, held-out chains first
in every shard) and the current trust_relax.py and src/sresp from the repo. Writes the stage on the NAS and an
unzipped copy plus zip in ~/Downloads.

    python scripts/trust_stage_relax.py --config configs/kdd27/gaivi_trust_relax.yaml
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
import zipfile

import pandas as pd
import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'scripts'))
from trust_stage import CHECK_LMP, SRC_FILES  # noqa: E402

SETUP_RELAX = """#!/bin/bash
# One-time setup: conda env {env} with conda-forge LAMMPS {ver} (includes wf/cut) and NumPy, then a style check.
# A separate env on purpose, so an older LAMMPS elsewhere on PATH is never used. Reused if it already exists.
set -eo pipefail
HERE=\"$(dirname \"$(realpath \"${{BASH_SOURCE[0]}}\")\")\"
C=/apps/anaconda3/etc/profile.d/conda.sh; [ -f \"$C\" ] && source \"$C\"
conda env list | grep -q \"^{env} \" || conda create -y -n {env} -c conda-forge lammps={ver} numpy
conda activate {env}
bash \"$HERE/check_lmp.sh\" \"$CONDA_PREFIX/bin/lmp\"
\"$CONDA_PREFIX/bin/lmp\" -h | grep -m1 \"Massively Parallel\" || true
python -c \"import numpy; print('numpy', numpy.__version__)\"
"""

SUBMIT = """#!/bin/bash
# GAIVI_TRUST_RELAX: Mpipi-GG relaxation of the GAIVI_TRUST samples (CPU, Quick partition, one core per task).
#   bash submit_relax.sh test        shard 0, first region only
#   bash submit_relax.sh             all {n} shards (0-{last})
#   bash submit_relax.sh 3,5         only these shards (finished regions are skipped)
# Samples: $SAMPLES if set, else /data/$USER/trust/samples, else ~/trust/samples.
# Output:  $OUT_ROOT if set, else {out_root} (or the same name under ~ if that is not writable).
# LAMMPS:  always the env's own lmp (pinned), never one found on PATH.
set -eo pipefail
HERE="$(dirname "$(realpath "${{BASH_SOURCE[0]}}")")"
if [ -z "$SAMPLES" ]; then
    SAMPLES=/data/$USER/trust/samples; [ -d "$SAMPLES" ] || SAMPLES=$HOME/trust/samples
fi
[ -d "$SAMPLES" ] || {{ echo "no samples folder ($SAMPLES): see README step 2"; exit 1; }}
N=$(ls "$SAMPLES" | grep -c '\\.npz$' || true)
echo "samples: $SAMPLES ($N of {n_regions} files)"
[ "$N" -ge {n_regions} ] || echo "WARNING: not all samples are there; missing regions are logged and done on resubmission"
OUT="${{OUT_ROOT:-{out_root}}}"
if ! {{ mkdir -p "$OUT/relaxed" "$OUT/logs" 2>/dev/null && [ -w "$OUT/relaxed" ]; }}; then
    OUT="$HOME/$(basename {out_root})"; mkdir -p "$OUT/relaxed" "$OUT/logs"
fi
echo "output: $OUT"
ENV="${{RELAX_ENV:-{env}}}"
ARG="${{1:-0-{last}}}"; EXTRA=""; ARRAY="$ARG"
if [ "$ARG" = test ]; then ARRAY=0; EXTRA="--limit 1"; fi
sbatch --job-name=trust_relax --array="$ARRAY" -p Quick --ntasks=1 --cpus-per-task=1 --mem=6G --time={time} \\
    --output="$OUT/logs/relax_%a.out" --error="$OUT/logs/relax_%a.err" \\
    --wrap="source /apps/anaconda3/etc/profile.d/conda.sh && conda activate $ENV && export LMP=\\$CONDA_PREFIX/bin/lmp && \\
           python $HERE/trust_relax.py --regions $HERE/regions.tsv --settings $HERE/settings.json \\
           --samples $SAMPLES --out $OUT --shard \\$SLURM_ARRAY_TASK_ID --n-shards {n} $EXTRA"
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--config', required=True)
    a = ap.parse_args()
    cfg = yaml.safe_load(open(os.path.join(ROOT, a.config)))
    src_stage, stage = cfg['from_stage'], cfg['stage']
    if os.path.exists(stage):
        shutil.rmtree(stage)
    os.makedirs(os.path.join(stage, 'src', 'sresp', 'forcefield', 'data'))
    shutil.copy(os.path.join(src_stage, 'regions.tsv'), os.path.join(stage, 'regions.tsv'))
    settings = json.load(open(os.path.join(src_stage, 'settings.json')))
    settings['relax'].update(cfg.get('relax_overrides', {}))
    json.dump(settings, open(os.path.join(stage, 'settings.json'), 'w'), indent=2)
    for f in SRC_FILES:
        shutil.copy(os.path.join(ROOT, 'src', 'sresp', f), os.path.join(stage, 'src', 'sresp', f))
    shutil.copy(os.path.join(ROOT, 'scripts', 'gaivi_trust_relax.py'), os.path.join(stage, 'trust_relax.py'))
    reg = pd.read_csv(os.path.join(stage, 'regions.tsv'), sep='\t', keep_default_na=False)
    n, g = len(reg), cfg['gaivi']
    open(os.path.join(stage, 'submit_relax.sh'), 'w').write(
        SUBMIT.format(n=g['shards'], last=g['shards'] - 1, time=g['time'], n_regions=n, env=cfg['env'],
                      out_root=cfg['out_root']))
    open(os.path.join(stage, 'setup_relax_env.sh'), 'w').write(SETUP_RELAX.format(env=cfg['env'], ver=cfg['lammps_version']))
    open(os.path.join(stage, 'check_lmp.sh'), 'w').write(CHECK_LMP)
    res = int(reg.n_residues.sum())
    by_shard = reg.groupby(reg.index % g['shards']).n_residues.sum()
    readme = open(os.path.join(ROOT, 'configs', 'kdd27', 'GAIVI_TRUST_RELAX_README.md')).read().format(
        n_regions=n, n_heldout=int((reg.set == 'heldout').sum()), n_proteome=int((reg.set == 'proteome').sum()),
        residues=f'{res:,}', shards=g['shards'], last=g['shards'] - 1, time=g['time'],
        cpu_h=f'{res * 400 * cfg["ms_per_residue_frame"] * 1e-3 / 3600:.0f}',
        shard_h=f'{by_shard.max() * 400 * cfg["ms_per_residue_frame"] * 1e-3 / 3600:.1f}', env=cfg['env'],
        out_root=cfg['out_root'], maxiter=settings['relax']['maxiter'], lammps_version=cfg['lammps_version'],
        gb=f'{res * 400 * 12 * 1.1 / 1e9:.0f}', nas_samples=cfg['nas_samples'], copy_back=cfg['copy_back'])
    open(os.path.join(stage, 'README.md'), 'w').write(readme)
    for sh in ('submit_relax.sh', 'setup_relax_env.sh', 'check_lmp.sh'):
        os.chmod(os.path.join(stage, sh), 0o755)
    dl = os.path.expanduser(os.path.join('~', 'Downloads', os.path.basename(stage)))
    if os.path.exists(dl):
        shutil.rmtree(dl)
    shutil.copytree(stage, dl, ignore=shutil.ignore_patterns('._*', '__pycache__'))
    with zipfile.ZipFile(dl + '.zip', 'w', zipfile.ZIP_DEFLATED) as z:
        for d, _, fs in os.walk(dl):
            for f in fs:
                p = os.path.join(d, f)
                z.write(p, os.path.relpath(p, os.path.dirname(dl)))
    print(f'staged relaxation of {n} regions ({res:,} residues) in {stage}; copy in {dl}')


if __name__ == '__main__':
    main()
