#!/bin/bash
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --mem=256GB
#SBATCH --partition=akundaje,owners,normal
#SBATCH --cpus-per-task 32
ml system cairo


library=$1
tf_name=$2
tf_type1=$3
tf_type2=$4
shap_dir=../interpretation/2025_8_2/differential_interpretation/
shap_score=$shap_dir/cnn_multitask_${library}_library_${tf_name}_${tf_type1}_${tf_type2}_merged_shap_scores.h5
output_url=${BET_SEQ_URL}interpretation/2025_8_2/differential_interpretation/

name=${library}_library_${tf_name}_${tf_type1}_${tf_type2}
echo $name

if [ $library == promoter ];
then 
modisco_output=$shap_dir/modisco_results/${name}_modisco_results.h5
modisco motifs -i $shap_score -w 128 -n 50000 -o $modisco_output
else
modisco_output=$shap_dir/modisco_results/${name}_modisco_results_$seqlets.h5
modisco motifs -i $shap_score -w 80 -n 50000 -o $modisco_output
fi
#
mkdir -p $shap_dir/modisco_results/report_${name}_5k
modisco report -i $modisco_output -o $shap_dir/modisco_results/report_${name}_5k/ -s $output_url/modisco_results/report_${name}_5k/ -m ../resources/motif_archetypes/motifs.meme.txt
