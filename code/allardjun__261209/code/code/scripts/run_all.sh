#!/usr/bin/env bash
# Run every long simulation used in the report, several at a time.
# Usage (from code/): bash scripts/run_all.sh [max parallel jobs, default 7]
# Each job is single-threaded and takes about 20-25 minutes on an Apple M1 core.
set -euo pipefail
cd "$(dirname "$0")/.."
JOBS="${1:-7}"
ROOT="$(uv run python -c 'from anchored_idp.io import output_root; print(output_root())')"
mkdir -p "$ROOT/logs"

# One line per run: tag, then the simulate.py arguments.
cat > "$ROOT/logs/joblist.txt" <<'EOF'
free_calvados --pipeline calvados --free --seed 11
free_abinitio --pipeline abinitio --free --seed 12
anchored_calvados_s-0.20 --pipeline calvados --sigma -0.2 --seed 21
anchored_abinitio_s-0.20 --pipeline abinitio --sigma -0.2 --seed 22
sweep_s+0.00 --pipeline abinitio --sigma 0.0 --seed 30
sweep_s-0.10 --pipeline abinitio --sigma -0.1 --seed 31
sweep_s-0.30 --pipeline abinitio --sigma -0.3 --seed 33
sweep_s-0.50 --pipeline abinitio --sigma -0.5 --seed 35
sweep_s-0.75 --pipeline abinitio --sigma -0.75 --seed 37
EOF

# shellcheck disable=SC2016
xargs -P "$JOBS" -L 1 bash -c 'tag="$0"; uv run python scripts/simulate.py --tag "$tag" "$@" > "'"$ROOT"'/logs/$tag.log" 2>&1 && echo "done $tag" || echo "FAILED $tag"' < "$ROOT/logs/joblist.txt"
