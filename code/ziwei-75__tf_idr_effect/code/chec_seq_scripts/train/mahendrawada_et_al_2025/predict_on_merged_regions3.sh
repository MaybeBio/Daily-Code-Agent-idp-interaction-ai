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

MODEL_DIR=../../../chec_seq_models/v1/mahendrawada_et_al_2025/msn2-37C/
REFERENCE_DIR=../../../data/ref_data/saccer3
CHROM_SIZES=../../../data/ref_data/saccer3/sacCer3.chrom.sizes
REFERENCE_GENOME=../../../data/ref_data/saccer3/sacCer3.fa
CV_SPLITS=./splits.json
INPUT_DATA=./data3_joint.json
MODEL_PARAMS=./bpnet_params3.json

for split in 000 001 002 003 004; do
    echo "Predicting for split $split"
    mkdir -p $MODEL_DIR/predictions_and_metrics_joint_regions_split${split}

    bpnet-predict \
        --model                $MODEL_DIR/model_split${split} \
        --chrom-sizes          $CHROM_SIZES \
        --chroms               $(paste -s -d ' ' ../../../data/ref_data/saccer3/chroms.txt) \
        --reference-genome     $REFERENCE_GENOME \
        --output-dir           $MODEL_DIR/predictions_and_metrics_joint_regions_split${split} \
        --input-data           $INPUT_DATA \
        --sequence-generator-name BPNet \
        --input-seq-len        596 \
        --output-len           250 \
        --output-window-size   250 \
        --batch-size           64 \
        --reverse-complement-average \
        --generate-predicted-profile-bigWigs \
        --threads              1

done
