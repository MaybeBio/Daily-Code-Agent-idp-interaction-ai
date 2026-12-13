#!/bin/bash
#SBATCH --job-name=esm_features
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=5
#SBATCH --mem=30G
#SBATCH --time=48:00:00
#SBATCH --gres=gpu:1
#SBATCH --output=logs/extract_features_%j.out
set -euo pipefail

: "${INPUT_FASTA:?Set INPUT_FASTA}"
: "${FEATURE_DIR:?Set FEATURE_DIR}"
mkdir -p logs "$FEATURE_DIR"

esm-mppnet extract-features esm2_t36_3B_UR50D "$INPUT_FASTA" "$FEATURE_DIR" \
  --toks_per_batch "${TOKENS_PER_BATCH:-500}" \
  --include per_tok --truncation_seq_length "${MAX_LENGTH:-10000}"

