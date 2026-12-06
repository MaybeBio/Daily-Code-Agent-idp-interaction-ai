bam_dir=../../../data/chec_seq_data/raw/mahendrawada_et_al_2025/
chrom_sizes=../../../data/ref_data/saccer3/sacCer3.chrom.sizes

for i in 1 2 3; do
  echo "Processing replicate $i..."
  ./process.sh $chrom_sizes $bam_dir/msn2-37C_${i} $bam_dir/msn2-37C_${i}_M2025_pe.bam
done