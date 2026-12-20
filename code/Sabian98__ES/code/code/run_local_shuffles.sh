#!/bin/bash
# Patterning test, frozen arms (local Apple M4). Full BENDER (CALVADOS-2, 10,282 release), three seeds,
# each run also predicting the 1,749 Hub Shuffle sequences (shuffle_eval.csv) through --extra_eval.
# KESTREL, arms A and B, and ProtT5 run on GAIVI with the same evaluation set.
set -euo pipefail
HERE="$(dirname "$(realpath "$0")")"
PY="${PYTHON:-python}"
NAS="/path/to/ES_results"
OUT="$NAS/shuffle_test/ft_results_shuffle_local"
export PYTORCH_ENABLE_MPS_FALLBACK=1 PYTHONUNBUFFERED=1 KESTREL_WORKERS=0
mkdir -p "$OUT"
echo "=== shuffle test, frozen arms  $(date) ==="
caffeinate -i -s "$PY" "$HERE/finetune_arms.py" \
    --bender "/path/to/BENDER_BIO/BENDER_BIO.csv" \
    --out "$OUT" --seeds 42 67 93 \
    --arms C_frozen_deep E_frozen_shallow N_idp150_deep P_esm2_deep G_seqdance_deep L_geograph_deep \
    --seqdance "$NAS/SeqDance/seqdance.safetensors" \
    --extra_eval "$NAS/shuffle_test/shuffle_eval.csv" > "$OUT/run.log" 2>&1
echo "=== done $(date) ==="
