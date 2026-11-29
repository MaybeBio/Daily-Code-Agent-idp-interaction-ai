#!/usr/bin/env bash
# Install the small CPU scorer separately; the ProGen environment stays intact.
set -euo pipefail
project_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$project_root"
export CUDA_VISIBLE_DEVICES=''
export PYTHONPATH="$project_root/src${PYTHONPATH:+:$PYTHONPATH}"
if [[ ! -x .venv-activation/bin/python ]]; then
  .venv/bin/python -m venv .venv-activation
fi
.venv-activation/bin/python -m pip install --no-cache-dir -r requirements/activation-audit.txt
exec .venv-activation/bin/python -m stability_gfn.activation --prepare
