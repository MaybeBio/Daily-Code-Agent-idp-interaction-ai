#!/bin/bash
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --mem=64GB
#SBATCH --partition=akundaje,normal

bam_dir=../../../data/chec_seq_data/raw/mahendrawada_et_al_2025/
out_dir=../../../data/chec_seq_data/processed/peaks/mahendrawada_et_al_2025/
./call_peak.sh \
  -t "$bam_dir/msn2-30C_1_M2025_pe.bam $bam_dir/msn2-30C_2_M2025_pe.bam $bam_dir/msn2-30C_3_M2025_pe.bam" \
  -c "$bam_dir/freeMNase_1_M2025_pe.bam $bam_dir/freeMNase_2_M2025_pe.bam" \
  -o $out_dir \
  -n "msn2-30C" 