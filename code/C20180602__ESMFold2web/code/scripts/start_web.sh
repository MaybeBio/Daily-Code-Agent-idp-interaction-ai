#!/usr/bin/env bash
set -euo pipefail

project_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
python_bin="${ESMF_PYTHON:-~/miniconda3/envs/esmf/bin/python}"
if [[ ! -x "$python_bin" ]]; then
    printf '找不到 esmf Python：%s\n请设置 ESMF_PYTHON 为环境中 Python 的完整路径。\n' "$python_bin" >&2
    exit 1
fi
cd -- "$project_dir"
exec "$python_bin" -u -m webapp.server "$@"
