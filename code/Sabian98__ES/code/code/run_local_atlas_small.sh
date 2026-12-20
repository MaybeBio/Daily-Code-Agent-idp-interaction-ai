#!/bin/bash
# Local (Apple M4, MPS) control runs: ATLAS folded proteins, then the
# BENDER data-size control. One job at a time (16 GB machine). ProtT5 is left to GAIVI.
# Outputs and logs go to the NAS project folder.
set -euo pipefail
HERE="$(dirname "$(realpath "$0")")"
PY="${PYTHON:-python}"
NAS="/path/to/ES_results"
ARMS="K_kestrel C_frozen_deep E_frozen_shallow P_esm2_deep Q_esm2_shallow N_idp150_deep"
# KESTREL_WORKERS=0: macOS spawns data-loader workers afresh every epoch (~40 s each)
export PYTORCH_ENABLE_MPS_FALLBACK=1 PYTHONUNBUFFERED=1 KESTREL_WORKERS=0

run() {   # name, extra args...
    local name="$1"; shift
    local out="$NAS/ft_results_$name"
    mkdir -p "$out"
    echo "=== $name  $(date)  ==="
    caffeinate -i "$PY" "$HERE/finetune_arms.py" --out "$out" --arms $ARMS \
        --seeds 42 67 93 --backbone_lr 5e-4 "$@" > "$out/run.log" 2>&1
    echo "=== $name done $(date) ==="
}

run atlas --bender "$NAS/ATLAS/ATLAS_bender_format.csv" --target_set atlas
run bender_small --bender "/path/to/BENDER_BIO/BENDER_BIO.csv" \
    --subsample_train 890
