#!/bin/bash

# Exit immediately if a command exits with a non-zero status
set -euo pipefail

if [ "$#" -lt 3 ]; then
    echo "Usage: $0 <chrom_sizes_file> <output_prefix> <input_bam_1> [input_bam_2 ...]"
    echo "Example (1 replicate):  $0 hg38.chrom.sizes msn2_30C msn2_30C_1.bam"
    echo "Example (2 replicates): $0 hg38.chrom.sizes msn2_merged msn2_1.bam msn2_2.bam"
    exit 1
fi

# Extract the first two arguments
CHROM_SIZES="$1"
shift
OUTPUT_PREFIX="$1"
shift

INPUT_BAMS=("$@")
NUM_BAMS=${#INPUT_BAMS[@]}

# --- Quality Parameter ---
MAPQ_THRESH=30

echo "--- Processing $NUM_BAMS file(s) for prefix: $OUTPUT_PREFIX ---"

SORTED_BAM="${OUTPUT_PREFIX}.sorted.bam"

# 1. Handle single vs. multiple BAMs
if [ "$NUM_BAMS" -eq 1 ]; then
    echo "Single replicate detected. Sorting directly..."
    samtools sort "${INPUT_BAMS[0]}" > "$SORTED_BAM"
else
    echo "Multiple replicates detected. Merging and sorting..."
    TEMP_BAM="${OUTPUT_PREFIX}.unsorted_merged.bam"
    samtools merge -f "$TEMP_BAM" "${INPUT_BAMS[@]}"
    samtools sort "$TEMP_BAM" > "$SORTED_BAM"
    rm "$TEMP_BAM" 
fi

# 2. Index the sorted BAM
echo "Indexing sorted BAM..."
samtools index "$SORTED_BAM"

# 3. Auto-Detect Sequencing Layout (KEEPING DUPLICATES)
echo "Detecting sequencing layout..."
# Checks if the first read in the BAM has the "read paired" flag (1)
set +o pipefail
IS_PE=$(samtools view -f 1 "$SORTED_BAM" | head -n 1 | wc -l)
set -o pipefail

if [ "$IS_PE" -gt 0 ]; then
    echo "-> Detected Paired-End data. Applying proper-pair filter (-f 2) and basic filter (-F 260)."
    FILTER_FLAGS="-f 2 -F 260"
else
    echo "-> Detected Single-End data. Applying basic filter (-F 260) without pair filters."
    FILTER_FLAGS="-F 260"
fi

# 4. Generate bedGraphs with dynamic filtering applied
echo "Filtering BAM and generating strand-specific bedGraphs..."
VALID_CHROMS=$(cut -f 1 "$CHROM_SIZES")

# Plus strand: Extract 5' ends, applying MAPQ and dynamic bitwise flags
samtools view -b -q "$MAPQ_THRESH" $FILTER_FLAGS "$SORTED_BAM" $VALID_CHROMS | \
       bedtools genomecov -5 -bg -strand + -ibam stdin | \
       sort -k1,1 -k2,2n > "${OUTPUT_PREFIX}.plus.bedGraph"

# Minus strand: Extract 5' ends, applying MAPQ and dynamic bitwise flags
samtools view -b -q "$MAPQ_THRESH" $FILTER_FLAGS "$SORTED_BAM" $VALID_CHROMS | \
       bedtools genomecov -5 -bg -strand - -ibam stdin | \
       sort -k1,1 -k2,2n > "${OUTPUT_PREFIX}.minus.bedGraph"

# 5. Convert bedGraphs to bigWigs
echo "Converting to bigWigs..."
bedGraphToBigWig "${OUTPUT_PREFIX}.plus.bedGraph" "$CHROM_SIZES" "${OUTPUT_PREFIX}.plus.bw"
bedGraphToBigWig "${OUTPUT_PREFIX}.minus.bedGraph" "$CHROM_SIZES" "${OUTPUT_PREFIX}.minus.bw"

echo "--- Finished processing $OUTPUT_PREFIX ---"