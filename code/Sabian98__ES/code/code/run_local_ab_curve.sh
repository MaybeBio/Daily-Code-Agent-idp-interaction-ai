#!/bin/bash
# Overnight: arms A (ESM2-8M architecture from scratch, fine-tuned) and B (fine-tuned from
# IDP-ESM2-8M) at 2,000 and 4,000 training labels, completing the A-vs-B label-budget curve
# (890 in ft_results_bender_small_lrsel, full data in the paper runs). Each arm picks its
# learning rate on seed 42 at each size (no --backbone_lr). Batch 32 fits the 16 GB Mac.
# Outputs share the folders of the frozen-arm curve.
set -euo pipefail
HERE="$(dirname "$(realpath "$0")")"
PY="${PYTHON:-python}"
NAS="/path/to/ES_results"
export PYTORCH_ENABLE_MPS_FALLBACK=1 PYTHONUNBUFFERED=1 KESTREL_WORKERS=0

while pgrep -f "python.*finetune_arms.py" >/dev/null; do sleep 60; done

for N in 2000 4000; do
    OUT="$NAS/ft_results_bender_n$N"
    mkdir -p "$OUT"
    echo "=== A/B n=$N  $(date) ==="
    caffeinate -i "$PY" "$HERE/finetune_arms.py" \
        --bender "/path/to/BENDER_BIO/BENDER_BIO.csv" \
        --out "$OUT" --arms A_scratch B_evo_ft --seeds 42 67 93 \
        --subsample_train "$N" > "$OUT/run_ab.log" 2>&1
    echo "=== A/B n=$N done $(date) ==="
done
