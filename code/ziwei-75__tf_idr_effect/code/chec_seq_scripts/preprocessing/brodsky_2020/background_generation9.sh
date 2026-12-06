# bpnet-gc-reference - get gc content after binning the entire genome into bins - You might be choose to run just once for a genome for a specific input sequence length and reuse the genomewide_gc_stride_flank_size.gc.bed output for other datasets

bpnet-gc-reference \
        --ref_fasta ../../../data/ref_data/saccer3/sacCer3.fa \
        --chrom_sizes ../../../data/ref_data/saccer3/sacCer3.chrom.sizes \
	--output_prefix ../../../data/ref_data/saccer3/genomewide_gc_stride_250_flank_size_298.gc \
        --inputlen 596 \
	--stride 250

peak=../../../data/chec_seq_data/processed/peaks/brodsky_2020/msn2_IDR_90s.inliers.narrowPeak
filtered_peak=../../../data/chec_seq_data/processed/peaks/brodsky_2020/msn2_IDR_90s.inliers.no_chrM.narrowPeak
mkdir -p ../../../data/chec_seq_data/processed/negatives/brodsky_2020/msn2_IDR_90s/
awk '$1 != "chrM"' $peak > $filtered_peak
bpnet-gc-background \
        --ref_fasta ../../../data/ref_data/saccer3/sacCer3.fa \
        --peaks_bed  $filtered_peak \
        --out_dir ../../../data/chec_seq_data/processed/negatives/brodsky_2020/msn2_IDR_90s/ \
        --ref_gc_bed ../../../data/ref_data/saccer3/genomewide_gc_stride_250_flank_size_298.gc.bed \
        --output_prefix gc_negatives \
	--flank_size 298 \
        --neg_to_pos_ratio_train 1
        
