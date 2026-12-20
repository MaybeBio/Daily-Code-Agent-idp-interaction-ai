"""
Stage GAIVI_TRUST: STARLING sampling (GPU) and Mpipi-GG relaxation (CPU) for the KDD 2027 trust score.

regions.tsv lists the held-out set first (the 1,007 E1 confirmatory chains, under their M3 seeds, so the cap score can
be checked against milestone 1) and then the unique human disordered regions from scripts/trust_regions.py
(duplicate sequences sampled once). Every job script reads its rows as k % n_shards == shard in file order, so each shard
starts with its share of the held-out set.

    python scripts/trust_stage.py --config configs/kdd27/gaivi_trust.yaml [--heldout-only]
Writes the stage folder on the NAS and an unzipped copy plus GAIVI_TRUST.zip in ~/Downloads.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import sys
import zipfile

import pandas as pd
import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC_FILES = ['__init__.py', 'io.py', 'starling_runner.py', 'mpipi_system.py', 'trust.py', 'forcefield/__init__.py',
             'forcefield/mpipi_gg.py', 'forcefield/data/mpipi_gg_v23.in']

SUBMIT_SAMPLE = """#!/bin/bash
# GAIVI_TRUST sampling (GPU). Activate the env first (conda activate starling; jobs inherit it), then:
#   bash submit_sample.sh test       shard 0, first {test_n} regions only (held-out chains), to check the setup
#   bash submit_sample.sh            all {n} shards (0-{last})
#   bash submit_sample.sh 3,5        only these shards (finished regions are skipped)
# Output: $OUT/samples/<name>.npz, logs in $OUT/logs (OUT = /data/$USER/trust, or ~/trust if /data is not writable).
set -eo pipefail
HERE="$(dirname "$(realpath "${{BASH_SOURCE[0]}}")")"
OUT="${{OUT_ROOT:-/data/$USER/trust}}"
if ! {{ mkdir -p "$OUT/samples" "$OUT/logs" 2>/dev/null && [ -w "$OUT/samples" ]; }}; then
    OUT="$HOME/trust"; mkdir -p "$OUT/samples" "$OUT/logs"
fi
echo "output: $OUT"
python -c "import starling, torch; print('starling', starling.__version__, 'torch', torch.__version__)"
ARG="${{1:-0-{last}}}"; EXTRA=""; ARRAY="$ARG"
if [ "$ARG" = test ]; then ARRAY=0; EXTRA="--limit {test_n}"; fi
sbatch --job-name=trust_sample --array="$ARRAY" --cpus-per-task=4 --gres=gpu:1 --mem=24G --time={time} \\
    --exclude={exclude} --output="$OUT/logs/sample_%a.out" --error="$OUT/logs/sample_%a.err" \\
    --wrap="nvidia-smi -L; python $HERE/trust_sample.py --regions $HERE/regions.tsv --settings $HERE/settings.json \\
           --out $OUT --shard \\$SLURM_ARRAY_TASK_ID --n-shards {n} $EXTRA"
"""

SUBMIT_RELAX = """#!/bin/bash
# GAIVI_TRUST relaxation (CPU, Quick partition). Needs the samples of the regions it relaxes (run after sampling;
# regions without samples are logged as missing and done when the shard is resubmitted).
#   bash submit_relax.sh test        shard 0, first region only
#   bash submit_relax.sh             all {n} shards (0-{last})
#   bash submit_relax.sh 3,5         only these shards (finished regions are skipped)
# Output: $OUT/relaxed/<name>.npz. LAMMPS: the trust_relax env (setup_relax_env.sh), or LMP=/path/to/lmp.
set -eo pipefail
HERE="$(dirname "$(realpath "${{BASH_SOURCE[0]}}")")"
OUT="${{OUT_ROOT:-/data/$USER/trust}}"
[ -d "$OUT/samples" ] || OUT="$HOME/trust"
mkdir -p "$OUT/relaxed" "$OUT/logs"
echo "output: $OUT"
ENV="${{RELAX_ENV:-trust_relax}}"
ARG="${{1:-0-{last}}}"; EXTRA=""; ARRAY="$ARG"
if [ "$ARG" = test ]; then ARRAY=0; EXTRA="--limit 1"; fi
sbatch --job-name=trust_relax --array="$ARRAY" -p Quick --ntasks=1 --cpus-per-task=1 --mem=6G --time={time} \\
    --output="$OUT/logs/relax_%a.out" --error="$OUT/logs/relax_%a.err" \\
    --wrap="source /apps/anaconda3/etc/profile.d/conda.sh && conda activate $ENV && \\
           python $HERE/trust_relax.py --regions $HERE/regions.tsv --settings $HERE/settings.json \\
           --out $OUT --shard \\$SLURM_ARRAY_TASK_ID --n-shards {n} $EXTRA"
"""

SETUP_RELAX = """#!/bin/bash
# One-time setup for the relaxation jobs: conda env trust_relax with LAMMPS (conda-forge, includes wf/cut) and NumPy,
# then a check of every style relax.in uses. Reused if it already exists.
set -eo pipefail
HERE="$(dirname "$(realpath "${BASH_SOURCE[0]}")")"
ENV="${RELAX_ENV:-trust_relax}"
C=/apps/anaconda3/etc/profile.d/conda.sh; [ -f "$C" ] && source "$C"
conda env list | grep -q "^$ENV " || conda create -y -n "$ENV" -c conda-forge lammps numpy
conda activate "$ENV"
bash "$HERE/check_lmp.sh" "$(command -v lmp || command -v lmp_serial || true)"
python -c "import numpy; print('numpy', numpy.__version__)"
"""

CHECK_LMP = """#!/bin/bash
# Check that a LAMMPS binary has every style relax.in uses: bash check_lmp.sh /path/to/lmp
LMP="$1"
[ -n "$LMP" ] && [ -x "$LMP" ] || { echo "LAMMPS binary not found ($LMP): run setup_relax_env.sh or set LMP=/path/to/lmp"; exit 1; }
H="$("$LMP" -h 2>/dev/null)"
ok=1
for s in wf/cut coul/debye hybrid/overlay harmonic langevin cg; do
    if grep -qw -- "$s" <<< "$H"; then echo "  ok   $s"; else echo "  MISSING $s"; ok=0; fi
done
[ $ok = 1 ] && echo "LAMMPS ok: $LMP" || { echo "This LAMMPS lacks styles relax.in needs (EXTRA-PAIR and MOLECULE packages)."; exit 1; }
"""


def build_regions(cfg, paths, heldout_only):
    idx = pd.read_csv(os.path.join(paths['results_root'], cfg['heldout_index'], 'per_chain.csv'))
    lab = pd.read_csv(os.path.join(paths['results_root'], cfg['heldout_labels'], 'per_chain.csv')).set_index('UniProt_ID')
    rows = []
    for r in idx.itertuples():
        seq = lab.loc[r.UniProt_ID, 'sequence']
        seed = int(r.starling_file.split('_seed')[1].split('.')[0])
        rows.append({'name': r.UniProt_ID, 'set': 'heldout', 'n_residues': len(seq), 'seed': seed, 'sequence': seq})
    if not heldout_only:
        reg = pd.read_csv(os.path.join(paths['results_root'], cfg['regions_from'], 'regions.tsv'), sep='\t',
                          keep_default_na=False)
        reg = reg[reg.duplicate_of == ''].reset_index(drop=True)
        for k, r in reg.iterrows():
            rows.append({'name': r['name'], 'set': 'proteome', 'n_residues': int(r.n_residues),
                         'seed': int(cfg['proteome_seed']) + k, 'sequence': r.sequence})
    df = pd.DataFrame(rows)
    if df.name.duplicated().any():
        raise ValueError('duplicate region names')
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--config', required=True)
    ap.add_argument('--heldout-only', action='store_true', help='stage the held-out set alone (before the proteome)')
    a = ap.parse_args()
    cfg = yaml.safe_load(open(os.path.join(ROOT, a.config)))
    paths = yaml.safe_load(open(os.path.join(ROOT, cfg['paths'])))
    stage = cfg['stage']
    if os.path.exists(stage):
        shutil.rmtree(stage)
    os.makedirs(os.path.join(stage, 'src', 'sresp', 'forcefield', 'data'))
    df = build_regions(cfg, paths, a.heldout_only)
    df.to_csv(os.path.join(stage, 'regions.tsv'), sep='\t', index=False, quoting=csv.QUOTE_NONE)
    settings = {**cfg['starling'], 'caps': cfg['caps'], 'hot_kT': cfg['hot_kT'], 'mds': cfg['mds'], 'relax': cfg['relax']}
    json.dump(settings, open(os.path.join(stage, 'settings.json'), 'w'), indent=2)
    for f in SRC_FILES:
        shutil.copy(os.path.join(ROOT, 'src', 'sresp', f), os.path.join(stage, 'src', 'sresp', f))
    shutil.copy(os.path.join(ROOT, 'scripts', 'gaivi_trust_sample.py'), os.path.join(stage, 'trust_sample.py'))
    shutil.copy(os.path.join(ROOT, 'scripts', 'gaivi_trust_relax.py'), os.path.join(stage, 'trust_relax.py'))
    shutil.copy(os.path.join(paths['project_root'], 'gaivi', 'GAIVI_M3_STARLING', 'setup_env.sh'),
                os.path.join(stage, 'setup_env.sh'))
    g = cfg['gaivi']
    files = {'submit_sample.sh': SUBMIT_SAMPLE.format(n=g['sample_shards'], last=g['sample_shards'] - 1,
                                                      time=g['sample_time'], exclude=g['exclude'], test_n=g['test_n']),
             'submit_relax.sh': SUBMIT_RELAX.format(n=g['relax_shards'], last=g['relax_shards'] - 1,
                                                    time=g['relax_time']),
             'setup_relax_env.sh': SETUP_RELAX, 'check_lmp.sh': CHECK_LMP}
    for name, txt in files.items():
        open(os.path.join(stage, name), 'w').write(txt)
    readme = open(os.path.join(ROOT, 'configs', 'kdd27', 'GAIVI_TRUST_README.md')).read()
    n_h, n_p = int((df.set == 'heldout').sum()), int((df.set == 'proteome').sum())
    res = int(df.n_residues.sum())
    readme = readme.format(n_regions=len(df), n_heldout=n_h, n_proteome=n_p, residues=f'{res:,}',
                           sample_shards=g['sample_shards'], sample_last=g['sample_shards'] - 1,
                           relax_shards=g['relax_shards'], relax_last=g['relax_shards'] - 1,
                           sample_time=g['sample_time'], relax_time=g['relax_time'], exclude=g['exclude'],
                           test_n=g['test_n'], gb_samples=f'{res * 400 * 24 * 1.05 / 1e9:.1f}',
                           gpu_h=f'{len(df) * 30 / 3600:.0f}', cpu_h=f'{res * 400 * 0.6e-3 / 3600:.0f}',
                           copy_back=cfg['copy_back'],
                           scope_note=(' This version holds the held-out set only. The proteome rows will be appended '
                                       'after it, which leaves every held-out row in the same shard, so regions already '
                                       'finished are kept and skipped.' if a.heldout_only else ''))
    open(os.path.join(stage, 'README.md'), 'w').write(readme)
    for sh in ('submit_sample.sh', 'submit_relax.sh', 'setup_relax_env.sh', 'check_lmp.sh', 'setup_env.sh'):
        os.chmod(os.path.join(stage, sh), 0o755)
    # unzipped copy and zip in ~/Downloads (without the NAS '._' twins)
    dl = os.path.expanduser(os.path.join('~', 'Downloads', os.path.basename(stage)))
    if os.path.exists(dl):
        shutil.rmtree(dl)
    shutil.copytree(stage, dl, ignore=shutil.ignore_patterns('._*', '__pycache__'))
    with zipfile.ZipFile(dl + '.zip', 'w', zipfile.ZIP_DEFLATED) as z:
        for d, _, fs in os.walk(dl):
            for f in fs:
                p = os.path.join(d, f)
                z.write(p, os.path.relpath(p, os.path.dirname(dl)))
    print(f'staged {len(df)} regions ({n_h} held-out, {n_p} proteome, {res:,} residues) in {stage}; copy in {dl}')


if __name__ == '__main__':
    main()
