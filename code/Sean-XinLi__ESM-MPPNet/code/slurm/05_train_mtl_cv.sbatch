#!/bin/bash
#SBATCH --job-name=esm_mtl_cv
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=100G
#SBATCH --time=48:00:00
#SBATCH --gres=gpu:1
#SBATCH --output=logs/mtl_cv_%A_%a.out
set -euo pipefail

: "${SLURM_ARRAY_TASK_ID:?Submit with --array=1-5}"
: "${DATA_DIR:?Set DATA_DIR}"
: "${FASTA_DIR:?Set FASTA_DIR}"
: "${MANIFEST:?Set MANIFEST}"
: "${OUTPUT_DIR:?Set OUTPUT_DIR}"
mkdir -p logs "$OUTPUT_DIR"

esm-mppnet train-cv --models-type multi --tasks ss rsa disorder domain \
  --selection-task total \
  --loss-weights '{"ss":1,"rsa":1,"disorder":0.5,"domain":10}' \
  --data-dir "$DATA_DIR" --fasta-dir "$FASTA_DIR" --manifest "$MANIFEST" \
  --fold "$SLURM_ARRAY_TASK_ID" --output-dir "$OUTPUT_DIR" \
  --hidden-layers 1280 160 40 --epochs "${EPOCHS:-50}" \
  --patience "${PATIENCE:-7}" --batch-size "${BATCH_SIZE:-200000}" \
  --num-workers "${WORKERS:-8}" --dropout 0.3 --seed "${SEED:-34}"

