#!/usr/bin/env bash
# Install public scorer packages; do not import them or execute pretrained models.
set -euo pipefail
project_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$project_root"
export CUDA_VISIBLE_DEVICES=''
export PYTHONPATH="$project_root/src${PYTHONPATH:+:$PYTHONPATH}"
if [[ ! -x .venv-tada/bin/python ]]; then
  .venv/bin/python -m venv .venv-tada
fi
.venv-tada/bin/python -m stability_gfn.activation.tada_assets --prepare
.venv-tada/bin/python -m pip install --no-cache-dir -r requirements/tada-audit.txt
.venv-tada/bin/python -m pip install --no-cache-dir --no-deps --no-build-isolation \
  data/tada-audit-v1/downloads/localcider-0.1.21.tar.gz \
  data/tada-audit-v1/downloads/protfasta-0.1.26.tar.gz \
  data/tada-audit-v1/downloads/alphapredict-1.3.0.tar.gz \
  data/tada-audit-v1/downloads/tada_t2-0.14.0.tar.gz
.venv-tada/bin/python -m stability_gfn.activation.tada_assets --check-installed
exec .venv-tada/bin/python -m stability_gfn.activation.tada_cli --prepare
