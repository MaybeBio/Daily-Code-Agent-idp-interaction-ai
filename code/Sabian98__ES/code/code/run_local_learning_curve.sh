#!/bin/bash
# Learning curve for the ES denominator: does KESTREL plateau by the full ~7.4k labels?
# BENDER (CALVADOS-2) with training cut to 2,000 and 4,000 sequences (val/test/viral OOD
# unchanged). Together with 890 (ft_results_bender_small*) and the full runs this gives a
# 4-point curve. KESTREL picks its learning rate on seed 42 at each size (no --backbone_lr);
# frozen arms have no learning rate to pick. Waits for any running finetune_arms job first
# (16 GB machine: one job at a time). Local Apple M4 (MPS); outputs on the NAS.
set -euo pipefail
HERE="$(dirname "$(realpath "$0")")"
PY="${PYTHON:-python}"
NAS="/path/to/ES_results"
# KESTREL at batch 256 thrashes memory on the 16 GB Mac at 2k+ labels; its 2k/4k points run on GAIVI
ARMS="C_frozen_deep E_frozen_shallow N_idp150_deep P_esm2_deep"
export PYTORCH_ENABLE_MPS_FALLBACK=1 PYTHONUNBUFFERED=1 KESTREL_WORKERS=0

while pgrep -f "finetune_arms.py" >/dev/null; do sleep 60; done

for N in 2000 4000; do
    OUT="$NAS/ft_results_bender_n$N"
    mkdir -p "$OUT"
    echo "=== n=$N  $(date) ==="
    caffeinate -i "$PY" "$HERE/finetune_arms.py" \
        --bender "/path/to/BENDER_BIO/BENDER_BIO.csv" \
        --out "$OUT" --arms $ARMS --seeds 42 67 93 \
        --subsample_train "$N" > "$OUT/run.log" 2>&1
    echo "=== n=$N done $(date) ==="
done
