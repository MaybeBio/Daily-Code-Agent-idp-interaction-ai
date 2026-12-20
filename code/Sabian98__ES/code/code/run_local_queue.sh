#!/bin/bash
# Local queue after the 890 label-budget run (one job at a time, 16 GB machine):
#   1. KESTREL at 890 labels with batch 32 instead of 256 (diagnostic: at 890 sequences,
#      batch 256 gives ~3.5 optimizer steps per epoch; batch 32 matches arm A's ~28).
#      Learning rate re-selected on seed 42 as usual.
#   2. the 2k / 4k learning curve at the paper's batch 256 (run_local_learning_curve.sh).
set -euo pipefail
HERE="$(dirname "$(realpath "$0")")"
PY="${PYTHON:-python}"
OUT="/path/to/ES_results/ft_results_bender_small_k32"
export PYTORCH_ENABLE_MPS_FALLBACK=1 PYTHONUNBUFFERED=1 KESTREL_WORKERS=0

while pgrep -f "finetune_arms.py" >/dev/null; do sleep 60; done

mkdir -p "$OUT"
echo "=== KESTREL batch 32 at 890  $(date) ==="
KESTREL_BATCH=32 caffeinate -i "$PY" "$HERE/finetune_arms.py" \
    --bender "/path/to/BENDER_BIO/BENDER_BIO.csv" \
    --out "$OUT" --arms K_kestrel --seeds 42 67 93 \
    --subsample_train 890 > "$OUT/run.log" 2>&1
echo "=== KESTREL batch 32 done $(date) ==="

bash "$HERE/run_local_learning_curve.sh"
