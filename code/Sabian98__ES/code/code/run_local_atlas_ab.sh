#!/bin/bash
# Arms A (scratch ESM2-8M, fine-tuned) and B (fine-tuned from IDP-ESM2-8M) on ATLAS, for the
# matched-size folded-protein control: frozen-PLM − A and B − A on folded proteins vs on BENDER at 890
# labels (ft_results_bender_small*). Each arm picks its learning rate on seed 42.
# Waits for run_local_ab_curve.sh (one job at a time on the 16 GB Mac). Outputs join the
# other ATLAS arms in ft_results_atlas.
set -euo pipefail
HERE="$(dirname "$(realpath "$0")")"
PY="${PYTHON:-python}"
NAS="/path/to/ES_results"
export PYTORCH_ENABLE_MPS_FALLBACK=1 PYTHONUNBUFFERED=1 KESTREL_WORKERS=0

while pgrep -f "run_local_ab_curve.sh" >/dev/null || pgrep -f "python.*finetune_arms.py" >/dev/null; do
    sleep 60
done

OUT="$NAS/ft_results_atlas"
echo "=== ATLAS A/B  $(date) ==="
caffeinate -i "$PY" "$HERE/finetune_arms.py" \
    --bender "$NAS/ATLAS/ATLAS_bender_format.csv" --target_set atlas \
    --out "$OUT" --arms A_scratch B_evo_ft --seeds 42 67 93 > "$OUT/run_ab.log" 2>&1
echo "=== ATLAS A/B done $(date) ==="
