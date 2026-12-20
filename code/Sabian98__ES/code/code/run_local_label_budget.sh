#!/bin/bash
# Label-budget test (paper Limitations: "one label budget ... initialization may matter more
# for fewer labels"). BENDER (CALVADOS-2) with training cut to 890 sequences, the size of
# the ATLAS training split. Arms A (ESM2-8M architecture from scratch, fine-tuned),
# B (fine-tuned from IDP-ESM2-8M) and KESTREL, each choosing its learning rate on seed 42
# from its usual candidates (no --backbone_lr), as in the paper's main runs.
# Local Apple M4 (MPS); outputs on the NAS.
set -euo pipefail
HERE="$(dirname "$(realpath "$0")")"
PY="${PYTHON:-python}"
OUT="/path/to/ES_results/ft_results_bender_small_lrsel"
export PYTORCH_ENABLE_MPS_FALLBACK=1 PYTHONUNBUFFERED=1 KESTREL_WORKERS=0
mkdir -p "$OUT"
echo "=== label budget 890  $(date) ==="
caffeinate -i "$PY" "$HERE/finetune_arms.py" \
    --bender "/path/to/BENDER_BIO/BENDER_BIO.csv" \
    --out "$OUT" --arms A_scratch B_evo_ft K_kestrel --seeds 42 67 93 \
    --subsample_train 890 > "$OUT/run.log" 2>&1
echo "=== done $(date) ==="
