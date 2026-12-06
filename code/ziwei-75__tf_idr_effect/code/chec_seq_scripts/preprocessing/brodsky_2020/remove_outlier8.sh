bpnet-outliers \
    --input-data input_outlier8.json  \
    --quantile 0.99 \
    --quantile-value-scale-factor 1.2 \
    --task 0 \
    --chrom-sizes ../../../data/ref_data/saccer3/sacCer3.chrom.sizes \
    --chroms $(paste -s -d ' ' ../../../data/ref_data/saccer3/chroms.txt) \
    --sequence-len 596 \
    --global-sample-weight 1.0 \
    --output-bed ../../../data/chec_seq_data/processed/peaks/brodsky_2020/msn2_IDR_60s.inliers.narrowPeak
