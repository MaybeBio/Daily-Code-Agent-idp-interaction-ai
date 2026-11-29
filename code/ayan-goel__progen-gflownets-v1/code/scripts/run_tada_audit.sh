#!/usr/bin/env bash
# Measured-data scorer audit; no GPU, ProGen or GFlowNet execution.
set -euo pipefail
project_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$project_root"
if [[ ! -x .venv-tada/bin/python ]]; then
  echo "Run scripts/setup_tada_audit.sh once to prepare the isolated CPU environment." >&2
  exit 1
fi
export CUDA_VISIBLE_DEVICES=''
export TF_CPP_MIN_LOG_LEVEL=2
export TF_ENABLE_ONEDNN_OPTS=0
export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=2
export MKL_NUM_THREADS=2
export MPLCONFIGDIR="$project_root/data/tada-audit-v1/matplotlib"
export PYTHONPATH="$project_root/src${PYTHONPATH:+:$PYTHONPATH}"
exec "$project_root/.venv-tada/bin/python" -m stability_gfn.activation.tada_cli "$@"
