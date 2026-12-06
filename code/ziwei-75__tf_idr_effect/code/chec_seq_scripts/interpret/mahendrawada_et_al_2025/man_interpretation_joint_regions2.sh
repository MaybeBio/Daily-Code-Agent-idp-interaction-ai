#!/bin/bash
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=60GB
#SBATCH --partition=akundaje,owners,gpu
module load cuda/11.2.0
module load cudnn/8.1.1.33
module load system pango
module load system cairo

DATA_DIR=../../../data/chec_seq_data/processed/peaks/mahendrawada_et_al_2025/
MODEL_DIR=../../../chec_seq_models/v1/mahendrawada_et_al_2025/msn2-30C/
REFERENCE_DIR=../../../data/ref_data/saccer3/
CHROM_SIZES=$REFERENCE_DIR/sacCer3.chrom.sizes
REFERENCE_GENOME=$REFERENCE_DIR/sacCer3.fa
CV_SPLITS=../../train/mahendrawada_et_al_2025/splits.json
INPUT_DATA=../../train/mahendrawada_et_al_2025/data2.json
MODEL_PARAMS=../../train/mahendrawada_et_al_2025/bpnet_params2.json
SHAP_BASE_DIR=../../../interpretation/2025_8_2/chec_seq_bet_seq_joint_interpretation/chec_seq_model_interpretation/mahendrawada_et_al_2025/msn2-30C/
mkdir -p $SHAP_BASE_DIR

for split in 000 001 002 003 004; do
    SHAP_DIR=$SHAP_BASE_DIR/shap_split${split}
    mkdir -p $SHAP_DIR
    echo $SHAP_DIR

    bpnet-shap \
        --reference-genome $REFERENCE_GENOME \
        --model $MODEL_DIR/model_split${split} \
        --bed-file ../../../interpretation/2025_8_2/chec_seq_bet_seq_joint_interpretation/chec_seq_model_interpretation_joint_tiling_regions.bed \
        --chroms $(paste -s -d ' ' $REFERENCE_DIR/chroms.txt) \
        --output-dir $SHAP_DIR \
        --input-seq-len 596 \
        --control-len 250 \
        --task-id 0 \
        --input-data $INPUT_DATA \
        --generate-shap-bigWigs
done
