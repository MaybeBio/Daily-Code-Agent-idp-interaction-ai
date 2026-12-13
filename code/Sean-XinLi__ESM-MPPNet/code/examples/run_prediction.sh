#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd -- "${SCRIPT_DIR}/.." && pwd)"
OUTPUT_DIR="${1:-${PROJECT_ROOT}/outputs/example}"

esm-mppnet predict \
  --fasta "${SCRIPT_DIR}/proteins.fasta" \
  --checkpoint "${PROJECT_ROOT}/checkpoints/external/ESM-MPPNet" \
  --output "${OUTPUT_DIR}" \
  --device auto \
  --overwrite

python3 "${SCRIPT_DIR}/validate_output.py" "${OUTPUT_DIR}"

echo "Example prediction succeeded: ${OUTPUT_DIR}"
