#!/bin/bash
# Pooling-vs-capacity 2×2 control, frozen IDP-ESM2-8M on full BENDER
# (CALVADOS-2 labels, current 10,282-sequence release):
#   E mean pool + small head   R attention pool + small head
#   S mean pool + big head     C attention pool + big head (the paper's deep probe)
# All four in one process so they share data, split, embeddings and machine.
set -euo pipefail
HERE="$(dirname "$(realpath "$0")")"
PY="${PYTHON:-python}"
OUT="/path/to/ES_results/ft_results_pooling_2x2"
export PYTORCH_ENABLE_MPS_FALLBACK=1 PYTHONUNBUFFERED=1 KESTREL_WORKERS=0
mkdir -p "$OUT"
echo "=== pooling 2x2  $(date) ==="
caffeinate -i -s "$PY" "$HERE/finetune_arms.py" \
    --bender "/path/to/BENDER_BIO/BENDER_BIO.csv" \
    --out "$OUT" --arms E_frozen_shallow R_attn_shallow S_mean_deep C_frozen_deep \
    --seeds 42 67 93 > "$OUT/run.log" 2>&1
echo "=== done $(date) ==="
