#!/bin/bash
#SBATCH --job-name=esm_folds
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/make_folds_%j.out
set -euo pipefail

: "${DATA_DIR:?Set DATA_DIR to the ESM feature directory}"
: "${FASTA_DIR:?Set FASTA_DIR to annotated protein files}"
: "${SPLIT_DIR:?Set SPLIT_DIR}"
mkdir -p logs "$SPLIT_DIR"

esm-mppnet make-folds --data-dir "$DATA_DIR" --fasta-dir "$FASTA_DIR" \
  --output-dir "$SPLIT_DIR" --folds "${FOLDS:-5}" --seed "${SEED:-34}"

