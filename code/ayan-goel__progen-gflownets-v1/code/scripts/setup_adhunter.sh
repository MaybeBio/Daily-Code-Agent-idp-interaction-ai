#!/usr/bin/env bash
# Install/check files only. Never import a model or run pretrained inference here.
set -euo pipefail
project_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$project_root"
export CUDA_VISIBLE_DEVICES=''
export PYTHONPATH="$project_root/src${PYTHONPATH:+:$PYTHONPATH}"
if [[ ! -x .venv/bin/python ]]; then
  echo 'Activate/create the project .venv before setting up ADhunter.' >&2
  exit 1
fi
.venv/bin/python -m pip install --no-deps -r requirements/adhunter.txt
exec .venv/bin/python -m stability_gfn.activation.adhunter_assets --prepare
