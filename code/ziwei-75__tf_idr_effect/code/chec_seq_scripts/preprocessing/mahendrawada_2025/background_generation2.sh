# bpnet-gc-reference - get gc content after binning the entire genome into bins - You might be choose to run just once for a genome for a specific input sequence length and reuse the genomewide_gc_stride_flank_size.gc.bed output for other datasets

bpnet-gc-reference \
        --ref_fasta ../../../data/ref_data/saccer3/sacCer3.fa \
        --chrom_sizes ../../../data/ref_data/saccer3/sacCer3.chrom.sizes \
	--output_prefix ../../../data/ref_data/saccer3/genomewide_gc_stride_250_flank_size_298.gc \
        --inputlen 596 \
	--stride 250
        
mkdir -p ../../../data/chec_seq_data/processed/negatives/mahendrawada_et_al_2025/msn2-30C/
bpnet-gc-background \
        --ref_fasta ../../../data/ref_data/saccer3/sacCer3.fa \
        --peaks_bed  ../../../data/chec_seq_data/processed/peaks/mahendrawada_et_al_2025/msn2-30C.inliers.narrowPeak \
        --out_dir ../../../data/chec_seq_data/processed/negatives/mahendrawada_et_al_2025/msn2-30C/ \
        --ref_gc_bed ../../../data/ref_data/saccer3/genomewide_gc_stride_250_flank_size_298.gc.bed \
        --output_prefix gc_negatives \
	--flank_size 298 \
        --neg_to_pos_ratio_train 1
        
