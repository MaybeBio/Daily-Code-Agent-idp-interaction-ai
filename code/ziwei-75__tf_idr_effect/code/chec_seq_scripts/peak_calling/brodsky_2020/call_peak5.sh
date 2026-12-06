#!/bin/bash
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --mem=64GB
#SBATCH --partition=akundaje,normal

bam_dir=../../../data/chec_seq_data/raw/brodsky_2020/
out_dir=../../../data/chec_seq_data/processed/peaks/brodsky_2020/
./call_peak.sh \
  -t "$bam_dir/msn2_FL_1_B2020.bam $bam_dir/msn2_FL_2_B2020.bam $bam_dir/msn2_FL_3_B2020.bam $bam_dir/msn2_FL_4_B2020.bam $bam_dir/msn2_FL_5_B2020.bam" \
  -o $out_dir \
  -n "msn2_FL" 