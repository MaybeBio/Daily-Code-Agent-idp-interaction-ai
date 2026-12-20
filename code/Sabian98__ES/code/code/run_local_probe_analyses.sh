#!/bin/bash
# Probe analyses (log p baseline, charge decoding, descriptor baseline) on the 10,282-sequence BENDER
# release with the current split, for the journal version. Outputs go to the NAS.
set -euo pipefail
HERE="$(dirname "$(realpath "$0")")"
PY="${PYTHON:-python}"
NAS="/path/to/ES_results"
OUT="$NAS/probe_analyses_10282"
DATA="/path/to/BENDER_BIO/BENDER_BIO.csv"
export PYTORCH_ENABLE_MPS_FALLBACK=1 PYTHONUNBUFFERED=1
mkdir -p "$OUT"
cd "$HERE"
echo "=== local_probes $(date)"
caffeinate -i -s "$PY" local_probes.py --bender "$DATA" --out "$OUT" --seeds 42 67 93 > "$OUT/run_local_probes.log" 2>&1
echo "=== descriptor_baseline $(date)"
caffeinate -i -s "$PY" descriptor_baseline.py --bender "$DATA" --out "$OUT" --seeds 42 67 93 > "$OUT/run_descriptor_baseline.log" 2>&1
echo "=== done $(date)"
