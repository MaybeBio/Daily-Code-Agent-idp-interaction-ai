"""
make_gaivi_ml.py — GAIVI package for ML stage 2 (ResponseNet): every experiment of the literature-guided plan, 5 seeds,
one SLURM array task per run (or per fold for cross-validation).
    python make_gaivi_ml.py [--out <BENDER-MT>/gaivi_staging/GAIVI_ML2]
Writes: code/ (model.py, train.py), data/ (labels, descriptors, aux targets, residue table, strengths), runs.tsv (one
task per line: tag, fold, arguments), submit_ml2.sh, README.md
"""
import argparse
import os
import shutil
import sys

import pandas as pd

sys.dont_write_bytecode = True
ROOT = os.environ['BENDER_MT_ROOT']
HERE = os.path.dirname(os.path.realpath(__file__))
DATA = f'{ROOT}/analysis/ml_stage2'
FILES = {f'{DATA}/labels.csv': 'labels.csv', f'{DATA}/labels_v2.csv': 'labels_v2.csv',
         f'{DATA}/descriptors.csv': 'descriptors.csv', f'{DATA}/aux_targets.csv': 'aux_targets.csv',
         os.environ.get('ML2_RESIDUES', 'residues_CALVADOS2.csv'): 'residues_CALVADOS2.csv',
         f'{ROOT}/analysis/heldout_temperature/capped_forcing/capped_model_params.csv': 'capped_model_params.csv',
         f'{ROOT}/analysis/Traj Level Analysis/Analysis_FDT/capped_300K/strengths.csv': 'strengths.csv'}
SEEDS = range(5)

# viral holdout settings: tag -> arguments (40 epochs unless given)
VIRAL = {
    # A core
    'core_tie': '', 'core_free': '--free-chi',
    # B data efficiency (does the tie help with scarce labels?)
    **{f'budget{f}_{a}': f'--frac {f}' + (' --free-chi' if a == 'free' else '') for f in ('0.03', '0.1', '0.3')
       for a in ('tie', 'free')},
    # C temperature: interpolation, extrapolation, zero-shot chi, sizes from slopes
    'ht_interp_tie': '--train-temps 278,300,320', 'ht_interp_free': '--train-temps 278,300,320 --free-chi',
    'ht_extrap_tie': '--train-temps 288,300,310', 'ht_extrap_free': '--train-temps 288,300,310 --free-chi',
    'zeroshot_chi': '--w-der 0',
    'sizes_from_slopes': '--value-temps 300', 'sizes_flat_control': '--value-temps 300 --w-der 0',
    # D transfer in a heterotopic design (Recharged scarce, with and without the other force fields)
    'transfer_R0.1_joint': '--ff-frac R=0.1', 'transfer_R0.2_joint': '--ff-frac R=0.2',
    'transfer_R0.1_solo': '--ffs R --frac 0.1', 'transfer_R0.2_solo': '--ffs R --frac 0.2',
    # E weight of the chi term
    **{f'wder{w}': f'--w-der {w}' for w in ('0.25', '0.5', '2', '4')},
    # F improvements from the IDP literature
    'imp_desc': '--descriptors', 'imp_aux': '--aux', 'imp_attn2': '--attn 2', 'imp_rev': '--reverse-aug',
    'imp_combo': '--descriptors --aux --attn 2 --reverse-aug',
    # G Mpipi-GG with its forcing components
    'gg_v2_core': '--labels labels_v2.csv', 'gg_out_strict': '--labels labels_v2.csv --split ffout --test-ff G --strict',
}
CV = {'cv_core_tie': '', 'cv_core_free': '--free-chi', 'cv_imp_combo': '--descriptors --aux --attn 2 --reverse-aug'}

SUBMIT = r'''#!/bin/bash
# submit_ml2.sh — ML stage 2 on GAIVI: one GPU array task per line of runs.tsv (tag, fold, arguments), skipping tasks
# whose metrics file already exists, so it can simply be rerun to pick up failures.
#   bash submit_ml2.sh [--only PATTERN] [--max-parallel 40] [--exclude GPU4,GPU6,GPU8]
# Needs the conda env 'mlresp' (see README.md). Outputs: data/runs/<tag>/, logs in logs/.
set -euo pipefail
DIR="$(cd "$(dirname "$0")" && pwd)"
ONLY=""; PAR=40; EXCLUDE="GPU4,GPU6,GPU8"
while [[ $# -gt 0 ]]; do
    case "$1" in
        --only) ONLY="$2"; shift 2 ;;
        --max-parallel) PAR="$2"; shift 2 ;;
        --exclude) EXCLUDE="$2"; shift 2 ;;
        *) echo "unknown option $1"; exit 1 ;;
    esac
done
mkdir -p "$DIR/logs"
LIST="$DIR/logs/pending_$(date +%Y%m%d_%H%M%S).tsv"
: > "$LIST"
tail -n +2 "$DIR/runs.tsv" | while IFS=$'\t' read -r TAG FOLD ARGS; do
    [[ -z "$ONLY" || "$TAG" == *$ONLY* ]] || continue
    if [[ "$FOLD" == "-" ]]; then DONE="$DIR/data/runs/$TAG/metrics.csv"; else DONE="$DIR/data/runs/$TAG/metrics_fold$FOLD.csv"; fi
    [[ -f "$DONE" ]] || printf '%s\t%s\t%s\n' "$TAG" "$FOLD" "$ARGS" >> "$LIST"
done
N=$(wc -l < "$LIST" | tr -d ' ')
echo "$N tasks pending"
(( N == 0 )) && { rm -f "$LIST"; exit 0; }
sbatch --job-name=ML2 --array="1-${N}%${PAR}" ${EXCLUDE:+--exclude="$EXCLUDE"} \
    --output="$DIR/logs/ml2_%a.out" --error="$DIR/logs/ml2_%a.err" <<EOF
#!/bin/bash
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:1
#SBATCH --mem=16G
source "\$(conda info --base)/etc/profile.d/conda.sh"
conda activate mlresp
LINE=\$(sed -n "\${SLURM_ARRAY_TASK_ID}p" "$LIST")
TAG=\$(echo "\$LINE" | cut -f1); FOLD=\$(echo "\$LINE" | cut -f2); ARGS=\$(echo "\$LINE" | cut -f3)
export ML2_DATA="$DIR/data" ML2_RESIDUES="$DIR/data/residues_CALVADOS2.csv"
export ML2_PARAMS="$DIR/data/capped_model_params.csv" ML2_STRENGTHS="$DIR/data/strengths.csv"
FOLDARG=""; [[ "\$FOLD" != "-" ]] && FOLDARG="--fold \$FOLD"
echo "\$TAG fold \$FOLD: \$ARGS on \$(hostname)"
python "$DIR/code/train.py" --tag "\$TAG" --device cuda \$FOLDARG \$ARGS
EOF
'''


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default=f'{ROOT}/gaivi_staging/GAIVI_ML2')
    a = ap.parse_args()
    os.makedirs(f'{a.out}/code', exist_ok=True)
    os.makedirs(f'{a.out}/data', exist_ok=True)
    for f in ('model.py', 'train.py'):
        shutil.copy2(f'{HERE}/{f}', f'{a.out}/code/{f}')
    for src, dst in FILES.items():
        shutil.copy2(src, f'{a.out}/data/{dst}')
    rows = []
    for s in SEEDS:
        for tag, args in VIRAL.items():
            split = '' if '--split' in args else '--split viral '
            rows.append({'tag': f'{tag}_s{s}', 'fold': '-', 'args': f'{split}--epochs 40 --seed {s} {args}'.strip()})
        for tag, args in CV.items():
            for k in range(5):
                rows.append({'tag': f'{tag}_s{s}', 'fold': k, 'args': f'--split cluster --epochs 40 --seed {s} {args}'.strip()})
    pd.DataFrame(rows).to_csv(f'{a.out}/runs.tsv', sep='\t', index=False)
    open(f'{a.out}/submit_ml2.sh', 'w').write(SUBMIT)
    os.chmod(f'{a.out}/submit_ml2.sh', 0o755)
    print(f'{len(rows)} tasks ({len(VIRAL)} viral settings and {len(CV)} CV settings x {len(SEEDS)} seeds) -> {a.out}')


if __name__ == '__main__':
    main()
