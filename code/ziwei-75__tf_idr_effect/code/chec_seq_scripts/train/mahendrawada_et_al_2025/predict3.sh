#!/bin/bash
#SBATCH --time=1:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=60GB
#SBATCH --partition=akundaje,owners,gpu
#SBATCH -C GPU_MEM:40GB|GPU_MEM:32GB|GPU_MEM:24GB|GPU_MEM:16GB
module load cuda/11.2.0
module load cudnn/8.1.1.33
module load system pango
module load system cairo

REFERENCE_DIR=../../../data/ref_data/saccer3/
MODEL_DIR=../../../chec_seq_models/v1/mahendrawada_et_al_2025/msn2-37C/
CHROM_SIZES=$REFERENCE_DIR/sacCer3.chrom.sizes
REFERENCE_GENOME=$REFERENCE_DIR/sacCer3.fa

mkdir -p $MODEL_DIR/predictions_and_metrics_split000
mkdir -p $MODEL_DIR/predictions_and_metrics_split001
mkdir -p $MODEL_DIR/predictions_and_metrics_split002
mkdir -p $MODEL_DIR/predictions_and_metrics_split003
mkdir -p $MODEL_DIR/predictions_and_metrics_split004
mkdir -p $MODEL_DIR/predictions_and_metrics_with_nonpeak_split000
mkdir -p $MODEL_DIR/predictions_and_metrics_with_nonpeak_split001
mkdir -p $MODEL_DIR/predictions_and_metrics_with_nonpeak_split002
mkdir -p $MODEL_DIR/predictions_and_metrics_with_nonpeak_split003
mkdir -p $MODEL_DIR/predictions_and_metrics_with_nonpeak_split004

# ── split 000 ──────────────────────────────────
bpnet-predict \
--model $MODEL_DIR/model_split000 \
--chrom-sizes $CHROM_SIZES \
--chroms chrXV chrII chrX chrXI \
--reference-genome $REFERENCE_GENOME \
--output-dir $MODEL_DIR/predictions_and_metrics_split000 \
--input-data ./data3.json \
--sequence-generator-name BPNet \
--input-seq-len 596 \
--output-len 250 \
--output-window-size 250 \
--batch-size 64 \
--reverse-complement-average \
--threads 1 \
--generate-predicted-profile-bigWigs
bpnet-predict \
--model $MODEL_DIR/model_split000 \
--chrom-sizes $CHROM_SIZES \
--chroms chrXV chrII chrX chrXI \
--reference-genome $REFERENCE_GENOME \
--output-dir $MODEL_DIR/predictions_and_metrics_with_nonpeak_split000 \
--input-data ./data3_all.json \
--sequence-generator-name BPNet \
--test-indices-file None \
--input-seq-len 596 \
--output-len 250 \
--output-window-size 250 \
--batch-size 64 \
--reverse-complement-average \
--threads 1 \
--generate-predicted-profile-bigWigs

# ── split 001 ──────────────────────────────────
bpnet-predict \
--model $MODEL_DIR/model_split001 \
--chrom-sizes $CHROM_SIZES \
--chroms chrVII chrXVI chrIII chrVI \
--reference-genome $REFERENCE_GENOME \
--output-dir $MODEL_DIR/predictions_and_metrics_split001 \
--input-data ./data3.json \
--sequence-generator-name BPNet \
--input-seq-len 596 \
--output-len 250 \
--output-window-size 250 \
--batch-size 64 \
--reverse-complement-average \
--threads 1 \
--generate-predicted-profile-bigWigs
bpnet-predict \
--model $MODEL_DIR/model_split001 \
--chrom-sizes $CHROM_SIZES \
--chroms chrVII chrXVI chrIII chrVI \
--reference-genome $REFERENCE_GENOME \
--output-dir $MODEL_DIR/predictions_and_metrics_with_nonpeak_split001 \
--input-data ./data3_all.json \
--sequence-generator-name BPNet \
--test-indices-file None \
--input-seq-len 596 \
--output-len 250 \
--output-window-size 250 \
--batch-size 64 \
--reverse-complement-average \
--threads 1 \
--generate-predicted-profile-bigWigs

# ── split 002 ──────────────────────────────────
bpnet-predict \
--model $MODEL_DIR/model_split002 \
--chrom-sizes $CHROM_SIZES \
--chroms chrXIV chrV \
--reference-genome $REFERENCE_GENOME \
--output-dir $MODEL_DIR/predictions_and_metrics_split002 \
--input-data ./data3.json \
--sequence-generator-name BPNet \
--input-seq-len 596 \
--output-len 250 \
--output-window-size 250 \
--batch-size 64 \
--reverse-complement-average \
--threads 1 \
--generate-predicted-profile-bigWigs
bpnet-predict \
--model $MODEL_DIR/model_split002 \
--chrom-sizes $CHROM_SIZES \
--chroms chrXIV chrV \
--reference-genome $REFERENCE_GENOME \
--output-dir $MODEL_DIR/predictions_and_metrics_with_nonpeak_split002 \
--input-data ./data3_all.json \
--sequence-generator-name BPNet \
--test-indices-file None \
--input-seq-len 596 \
--output-len 250 \
--output-window-size 250 \
--batch-size 64 \
--reverse-complement-average \
--threads 1 \
--generate-predicted-profile-bigWigs

# ── split 003 ──────────────────────────────────
bpnet-predict \
--model $MODEL_DIR/model_split003 \
--chrom-sizes $CHROM_SIZES \
--chroms chrIV chrXII chrVIII \
--reference-genome $REFERENCE_GENOME \
--output-dir $MODEL_DIR/predictions_and_metrics_split003 \
--input-data ./data3.json \
--sequence-generator-name BPNet \
--input-seq-len 596 \
--output-len 250 \
--output-window-size 250 \
--batch-size 64 \
--reverse-complement-average \
--threads 1 \
--generate-predicted-profile-bigWigs
bpnet-predict \
--model $MODEL_DIR/model_split003 \
--chrom-sizes $CHROM_SIZES \
--chroms chrIV chrXII chrVIII \
--reference-genome $REFERENCE_GENOME \
--output-dir $MODEL_DIR/predictions_and_metrics_with_nonpeak_split003 \
--input-data ./data3_all.json \
--sequence-generator-name BPNet \
--test-indices-file None \
--input-seq-len 596 \
--output-len 250 \
--output-window-size 250 \
--batch-size 64 \
--reverse-complement-average \
--threads 1 \
--generate-predicted-profile-bigWigs

# ── split 004 ──────────────────────────────────
bpnet-predict \
--model $MODEL_DIR/model_split004 \
--chrom-sizes $CHROM_SIZES \
--chroms chrXIII chrIX chrI \
--reference-genome $REFERENCE_GENOME \
--output-dir $MODEL_DIR/predictions_and_metrics_split004 \
--input-data ./data3.json \
--sequence-generator-name BPNet \
--input-seq-len 596 \
--output-len 250 \
--output-window-size 250 \
--batch-size 64 \
--reverse-complement-average \
--threads 1 \
--generate-predicted-profile-bigWigs
bpnet-predict \
--model $MODEL_DIR/model_split004 \
--chrom-sizes $CHROM_SIZES \
--chroms chrXIII chrIX chrI \
--reference-genome $REFERENCE_GENOME \
--output-dir $MODEL_DIR/predictions_and_metrics_with_nonpeak_split004 \
--input-data ./data3_all.json \
--sequence-generator-name BPNet \
--test-indices-file None \
--input-seq-len 596 \
--output-len 250 \
--output-window-size 250 \
--batch-size 64 \
--reverse-complement-average \
--threads 1 \
--generate-predicted-profile-bigWigs
