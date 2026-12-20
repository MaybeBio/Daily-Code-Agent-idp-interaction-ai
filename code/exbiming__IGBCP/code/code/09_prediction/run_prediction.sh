#!/usr/bin/env bash
# Call the separately installed predictor with the study reference and settings.
set -euo pipefail
if [[ $# -lt 2 || $# -gt 3 ]]; then
    echo "Usage: bash $0 INPUT.fasta NEW_OUTPUT_DIRECTORY [THREADS]" >&2
    exit 2
fi
input=$1
output=$2
threads=${3:-50}
[[ -s "$input" ]] || { echo "Missing or empty FASTA: $input" >&2; exit 1; }
[[ ! -e "$output" ]] || { echo "Choose a new output directory." >&2; exit 1; }
[[ "$threads" =~ ^[1-9][0-9]*$ ]] || { echo "THREADS must be a positive integer." >&2; exit 2; }

pifcmap -i "$input" -m idr -o "$output" -r plant17_v2026.04.23 \
    -t "$threads" -n 100000 -p 0.85
