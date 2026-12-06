bam_dir=../../../data/chec_seq_data/raw/brodsky_2020/
chrom_sizes=../../../data/ref_data/saccer3/sacCer3.chrom.sizes

for i in 1 2 3 4 5; do
  echo "Processing replicate $i..."
  ./process.sh $chrom_sizes $bam_dir/msn2_FL_${i} $bam_dir/msn2_FL_${i}_B2020.bam
done