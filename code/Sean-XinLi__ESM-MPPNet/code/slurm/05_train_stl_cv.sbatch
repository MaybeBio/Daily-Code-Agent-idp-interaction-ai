#!/bin/bash
# Submit as: sbatch --array=1-20 slurm/05_train_stl_cv.sbatch
# Tasks 1-5=ss, 6-10=rsa, 11-15=disorder, 16-20=domain.
#SBATCH --job-name=esm_stl_cv
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=100G
#SBATCH --time=48:00:00
#SBATCH --gres=gpu:1
#SBATCH --output=logs/stl_cv_%A_%a.out
set -euo pipefail

: "${SLURM_ARRAY_TASK_ID:?Submit with --array=1-20}"
: "${DATA_DIR:?Set DATA_DIR}"
: "${FASTA_DIR:?Set FASTA_DIR}"
: "${MANIFEST:?Set MANIFEST}"
: "${OUTPUT_DIR:?Set OUTPUT_DIR}"
tasks=(ss rsa disorder domain)
index=$((SLURM_ARRAY_TASK_ID - 1))
task="${tasks[$((index / 5))]}"
fold=$((index % 5 + 1))
mkdir -p logs "$OUTPUT_DIR"

esm-mppnet train-cv --models-type single --tasks "$task" \
  --selection-task "$task" --data-dir "$DATA_DIR" --fasta-dir "$FASTA_DIR" \
  --manifest "$MANIFEST" --fold "$fold" --output-dir "$OUTPUT_DIR" \
  --hidden-layers 1280 160 40 --epochs "${EPOCHS:-50}" \
  --patience "${PATIENCE:-7}" --batch-size "${BATCH_SIZE:-200000}" \
  --num-workers "${WORKERS:-8}" --dropout 0.3 --seed "${SEED:-34}"

