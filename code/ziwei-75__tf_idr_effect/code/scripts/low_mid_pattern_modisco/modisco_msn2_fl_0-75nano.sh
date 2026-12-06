#!/bin/bash
#SBATCH --time=96:00:00
#SBATCH --ntasks=1
#SBATCH --mem=256GB
#SBATCH --partition=akundaje
#SBATCH --cpus-per-task 32
ml system cairo
name=msn2_fl_0-75nano
echo $name
shap_score=../../interpretation/2025_8_2/low_mid_interpretation//cnn_low_mid_pattern_density_promoter_library_msn2_fl__ddG_Msn2-FL_0-75nano_1_ran231109_merged_shap_scores.h5
modisco_output=../../interpretation/2025_8_2/low_mid_interpretation//modisco_results/msn2_fl_0-75nano_modisco_results.h5
mkdir -p ../../interpretation/2025_8_2/low_mid_interpretation/modisco_results
modisco motifs -i $shap_score -t 20 -g 5 -w 128 -n 50000 -o $modisco_output
mkdir -p ../../interpretation/2025_8_2/low_mid_interpretation//modisco_results/report_msn2_fl_0-75nano_5k/
modisco report -i $modisco_output -o ../../interpretation/2025_8_2/low_mid_interpretation//modisco_results/report_msn2_fl_0-75nano_5k/ -m ../../resources/motif_archetypes/motifs.meme.txt
