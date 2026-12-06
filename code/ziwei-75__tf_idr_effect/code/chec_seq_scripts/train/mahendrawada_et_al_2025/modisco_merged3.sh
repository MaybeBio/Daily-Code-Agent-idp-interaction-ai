#!/bin/bash
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --mem=128GB
#SBATCH --partition=akundaje,owners,normal

MODEL_DIR=../../../chec_seq_models/v1/mahendrawada_et_al_2025/msn2-37C/

# ── counts ────────────────────────────────────────────────────────────────
shap_score=$MODEL_DIR/merged_count_shap_scores.h5
modisco_output=$MODEL_DIR/modisco_merged/count_modisco.h5
mkdir -p $MODEL_DIR/modisco_merged/count_modisco_report/
modisco motifs -i $shap_score -t 20 -g 5 -w 500 -n 50000 -o $modisco_output
modisco report -i $modisco_output \
               -o $MODEL_DIR/modisco_merged/count_modisco_report/ \
               -m ../../../resources/motif_archetypes/motifs.meme.txt

# ── profile ───────────────────────────────────────────────────────────────
shap_score=$MODEL_DIR/merged_profile_shap_scores.h5
modisco_output=$MODEL_DIR/modisco_merged/profile_modisco.h5
mkdir -p $MODEL_DIR/modisco_merged/profile_modisco_report/
modisco motifs -i $shap_score -t 20 -g 5 -w 500 -n 50000 -o $modisco_output
modisco report -i $modisco_output \
               -o $MODEL_DIR/modisco_merged/profile_modisco_report/ \
               -m ../../../resources/motif_archetypes/motifs.meme.txt
