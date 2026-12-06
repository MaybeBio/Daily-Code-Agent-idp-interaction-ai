#!/usr/bin/env bash
# Schedule complete retention repeats on the selected GPUs via the project launcher.
set -euo pipefail
if [[ $# -eq 0 || "$1" == "--help" || "$1" == "-h" ]]; then
  echo "Usage: scripts/run_activation_retention.sh GPU1,GPU2[,GPU3] [options]"
  echo "Example: scripts/run_activation_retention.sh 0,1"
  echo "Options: --output PATH, --config PATH, --check-only"
  echo "Each worker receives one CUDA_VISIBLE_DEVICES value; final evaluation uses GPU1."
  echo "With two GPUs, repeat 3 waits for repeat 1 on GPU1; all three repeats still run."
  if [[ $# -eq 0 ]]; then exit 2; else exit 0; fi
fi
retention_gpus="$1"
shift
project_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
exec "$project_root/scripts/run.sh" activation-retention \
  --output runs/activation-retention-v1 --gpus "$retention_gpus" "$@"
