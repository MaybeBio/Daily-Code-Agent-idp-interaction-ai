#!/bin/bash
#SBATCH --job-name=esm_analysis
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/analysis_%j.out
set -euo pipefail

: "${RUNS_DIR:?Set RUNS_DIR}"
: "${ANALYSIS_DIR:?Set ANALYSIS_DIR}"
mkdir -p logs "$ANALYSIS_DIR"

esm-mppnet analyze-oof --runs-dir "$RUNS_DIR" --output-dir "$ANALYSIS_DIR" \
  --tasks ss rsa disorder domain
esm-mppnet analyze-global --runs-dir "$RUNS_DIR" --output-dir "$ANALYSIS_DIR" \
  --tasks ss rsa disorder domain --n-repeats "${REPEATS:-20}" \
  --sample-fraction "${SAMPLE_FRACTION:-0.5}" --seed "${SEED:-42}" \
  --normality-alpha 0.05
esm-mppnet analyze-global-disjoint --runs-dir "$RUNS_DIR" \
  --output-dir "$ANALYSIS_DIR/disjoint" --tasks ss rsa disorder domain \
  --scheme disjoint --n-subsets "${N_SUBSETS:-10}" --seed "${SEED:-42}" \
  --normality-alpha 0.05
