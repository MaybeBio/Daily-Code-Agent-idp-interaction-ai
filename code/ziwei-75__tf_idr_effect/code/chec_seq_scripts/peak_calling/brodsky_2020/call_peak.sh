TREATMENT=""
CONTROL=""
OUTDIR="./peaks_output"
NAME="macs3_out"
GSIZE="12400000" 

# Parse command-line arguments
while [[ "$#" -gt 0 ]]; do
    case $1 in
        -t|--treatment) TREATMENT="$2"; shift ;;
        -c|--control) CONTROL="$2"; shift ;;
        -o|--outdir) OUTDIR="$2"; shift ;;
        -n|--name) NAME="$2"; shift ;;
        -g|--gsize) GSIZE="$2"; shift ;;
        -h|--help) 
            echo "Usage: sbatch $0 -t \"<treatment_bams>\" [-c \"<control_bams>\"] -o <outdir> -n <name> -g <gsize>"
            exit 0 ;;
        *) echo "Unknown parameter passed: $1"; exit 1 ;;
    esac
    shift
done

# Check if treatment BAMs were provided
if [ -z "$TREATMENT" ]; then
    echo "Error: Treatment BAM(s) are required. Use -t or --treatment."
    exit 1
fi

# Create the output directory if it doesn't exist
mkdir -p "$OUTDIR"

MACS3_CMD="macs3 callpeak -t $TREATMENT \
    --nomodel \
    --shift 0 \
    --extsize 20 \
    --call-summits \
    --keep-dup all \
    --outdir $OUTDIR \
    --gsize $GSIZE \
    -n $NAME"

# Append the control argument if control BAMs were provided
if [ -n "$CONTROL" ]; then
    MACS3_CMD="$MACS3_CMD -c $CONTROL"
fi

echo "Running MACS3 with the following command:"
echo "$MACS3_CMD"
echo "----------------------------------------"
eval $MACS3_CMD
