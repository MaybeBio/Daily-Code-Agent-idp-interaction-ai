#!/bin/bash
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --mem=256GB
#SBATCH --partition=akundaje,owners,normal
#SBATCH --cpus-per-task 32
ml system cairo


tf_name=$1
shap_dir=../interpretation/2025_8_2/interpretation/
shap_score=$shap_dir/cnn_promoter_library_${tf_name}_nondbd_merged_shap_scores.h5
output_url=${BET_SEQ_URL}/interpretation/2025_8_2/interpretation/

name=promoter_library_${tf_name}_nondbd
echo $name

modisco_output=$shap_dir/modisco_results/${name}_modisco_results.h5
modisco motifs -i $shap_score -w 128 -n 50000 -o $modisco_output

mkdir -p $shap_dir/modisco_results/report_${name}_5k
modisco report -i $modisco_output -o $shap_dir/modisco_results/report_${name}_5k/ -s $output_url/modisco_results/report_${name}_5k/ -m ../resources/motif_archetypes/motifs.meme.txt
