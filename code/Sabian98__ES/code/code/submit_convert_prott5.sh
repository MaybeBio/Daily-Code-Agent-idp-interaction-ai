#!/bin/bash
# =============================================================================
# submit_convert_prott5.sh
#
# One-off CPU job: convert the cached ProtT5-XL checkpoint (pytorch_model.bin)
# into a local safetensors encoder at ./prott5_xl_encoder, which
# finetune_arms.py then uses automatically. Needs no internet and no torch
# upgrade. The log starts with diagnostics so a failure shows where it happened.
#
# Usage (from the folder containing finetune_arms.py):
#   cd code && sbatch submit_convert_prott5.sh
#
# Overrides (optional, as environment variables at submission):
#   PY=/path/to/python   SNAP=/path/to/snapshot/dir   OUT=prott5_xl_encoder
# =============================================================================
#SBATCH --job-name=convert_prott5
#SBATCH --output=logs/convert_prott5_%j.out
#SBATCH --error=logs/convert_prott5_%j.out
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=01:00:00
##SBATCH --partition=<name>      # ← uncomment if your cluster needs one

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
mkdir -p logs

PY="${PY:-$(command -v python)}"
OUT="${OUT:-prott5_xl_encoder}"
HUB="${HF_HOME:-$HOME/.cache/huggingface}/hub"
REPO_DIR="$HUB/models--Rostlab--prot_t5_xl_uniref50"
export HF_HUB_OFFLINE=1

# the snapshot that actually holds the weights (the cache can also contain an
# empty snapshot left behind by an interrupted safetensors conversion)
if [[ -z "${SNAP:-}" ]]; then
    BIN=$(ls "$REPO_DIR"/snapshots/*/pytorch_model.bin 2>/dev/null | head -n 1 || true)
    [[ -n "$BIN" ]] || { echo "ERROR: no pytorch_model.bin under $REPO_DIR/snapshots"; exit 1; }
    SNAP=$(dirname "$BIN")
fi

echo "=============== diagnostics ==============="
echo "host        : $(hostname)"
echo "job         : ${SLURM_JOB_ID:-local}  mem=${SLURM_MEM_PER_NODE:-?}MB"
echo "workdir     : $(pwd)"
echo "python      : $PY"
"$PY" -c "import torch, transformers, safetensors, sentencepiece; print(f'versions    : torch {torch.__version__}, transformers {transformers.__version__}')"
echo "snapshot    : $SNAP"
ls -laL "$SNAP"
echo "output      : $OUT"
free -g 2>/dev/null | head -n 2 || true
echo "==========================================="

"$PY" convert_prott5_safetensors.py --repo "$SNAP" --out "$OUT"

echo "=============== verification =============="
"$PY" - "$OUT" <<'PY'
import sys
from transformers import T5EncoderModel, T5Tokenizer
out = sys.argv[1]
tok = T5Tokenizer.from_pretrained(out, do_lower_case=False)
model = T5EncoderModel.from_pretrained(out)
ids = tok("M K T A Y", return_tensors="pt")
h = model(**ids).last_hidden_state
print(f"reloaded {out}: {sum(p.numel() for p in model.parameters()):,} parameters, "
      f"hidden {tuple(h.shape)} for 5 residues (+</s>)")
PY
du -sh "$OUT"
echo "DONE: finetune_arms.py will now load ProtT5 from $(cd "$OUT" && pwd)"
