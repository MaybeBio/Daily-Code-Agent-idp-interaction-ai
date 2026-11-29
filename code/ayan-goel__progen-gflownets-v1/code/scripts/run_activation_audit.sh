#!/usr/bin/env bash
# This scorer audit is intentionally CPU-only; it does not load or train ProGen.
set -euo pipefail
project_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
if [[ ! -x "$project_root/.venv-activation/bin/python" ]]; then
  echo "Run scripts/setup_activation_audit.sh once to prepare the isolated CPU environment." >&2
  exit 1
fi
export CUDA_VISIBLE_DEVICES=''
export TF_CPP_MIN_LOG_LEVEL=2
export TF_ENABLE_ONEDNN_OPTS=0
export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=2
export MKL_NUM_THREADS=2
export PYTHONPATH="$project_root/src${PYTHONPATH:+:$PYTHONPATH}"
exec "$project_root/.venv-activation/bin/python" -m stability_gfn.activation "$@"
