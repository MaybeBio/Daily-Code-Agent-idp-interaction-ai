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
PEAK=$DATA_DIR/msn2-30C.inliers.narrowPeak
REFERENCE_DIR=../../../data/ref_data/saccer3/
CHROM_SIZES=$REFERENCE_DIR/sacCer3.chrom.sizes
REFERENCE_GENOME=$REFERENCE_DIR/sacCer3.fa
CV_SPLITS=./splits.json
INPUT_DATA=./data2.json
MODEL_PARAMS=./bpnet_params2.json

mkdir -p $MODEL_DIR
bpnet-train \
        --input-data $INPUT_DATA \
        --output-dir $MODEL_DIR \
        --reference-genome $REFERENCE_GENOME \
        --chroms $(paste -s -d ' ' $REFERENCE_DIR/chroms.txt) \
        --chrom-sizes $CHROM_SIZES \
        --splits $CV_SPLITS \
        --model-arch-name BPNet \
        --model-arch-params-json $MODEL_PARAMS \
        --sequence-generator-name BPNet \
        --model-output-filename model \
        --input-seq-len 596 \
        --output-len 250 \
        --shuffle \
        --threads 10 \
        --epochs 1000 \
        --batch-size 256 \
        --reverse-complement-augmentation \
        --early-stopping-patience 30 \
        --reduce-lr-on-plateau-patience 15 \
        --learning-rate 0.001 \
        --max-jitter 150

for split in 000 001 002 003 004;
    do echo "Predicting for split $split";
        mkdir -p $MODEL_DIR/predictions_and_metrics_split${split}_all
        bpnet-predict \
                --model $MODEL_DIR/model_split${split} \
                --chrom-sizes $CHROM_SIZES \
                --chroms $(paste -s -d ' ' ./chroms_without_chrM.txt) \
                --reference-genome $REFERENCE_GENOME \
                --output-dir $MODEL_DIR/predictions_and_metrics_split${split}_all \
                --input-data $INPUT_DATA \
                --sequence-generator-name BPNet \
                --input-seq-len 596 \
                --output-len 250 \
                --output-window-size 250 \
                --batch-size 64 \
                --reverse-complement-average \
                --threads 1 \
                --generate-predicted-profile-bigWigs
done

for split in 000 001 002 003 004; do
        SHAP_DIR=$MODEL_DIR/shap_split${split}
        mkdir -p $SHAP_DIR
        bpnet-shap \
                --reference-genome $REFERENCE_GENOME \
                --model $MODEL_DIR/model_split${split} \
                --bed-file $DATA_DIR/msn2-30C.inliers.narrowPeak \
                --chroms $(paste -s -d ' ' ./chroms_without_chrM.txt) \
                --output-dir $SHAP_DIR \
                --input-seq-len 596 \
                --control-len 250 \
                --task-id 0 \
                --input-data $INPUT_DATA \
                --generate-shap-bigWigs
done
