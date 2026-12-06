#!/bin/bash
#SBATCH --time=1-00:00:00
#SBATCH --ntasks=1
#SBATCH --mem=60GB
#SBATCH --partition=akundaje,owners,normal

split=$1
MODEL_DIR=../../../chec_seq_models/v1/mahendrawada_et_al_2025/msn2-30C/
shap_score=$MODEL_DIR/shap_$split/counts_scores.h5
modisco_output=$MODEL_DIR/modisco_$split/count_modisco.h5
mkdir -p $MODEL_DIR/modisco_$split/count_modisco_report/
modisco motifs -i $shap_score -t 20 -g 5 -w 500 -n 50000 -o $modisco_output
modisco report -i $modisco_output \
               -o $MODEL_DIR/modisco_$split/count_modisco_report/ \
               -m ../../../resources/motif_archetypes/motifs.meme.txt

shap_score=$MODEL_DIR/shap_$split/profile_scores.h5
modisco_output=$MODEL_DIR/modisco_$split/profile_modisco.h5
mkdir -p $MODEL_DIR/modisco_$split/profile_modisco_report/
modisco motifs -i $shap_score -t 20 -g 5 -w 500 -n 50000 -o $modisco_output
modisco report -i $modisco_output \
               -o $MODEL_DIR/modisco_$split/profile_modisco_report/ \
               -m ../../../resources/motif_archetypes/motifs.meme.txt
