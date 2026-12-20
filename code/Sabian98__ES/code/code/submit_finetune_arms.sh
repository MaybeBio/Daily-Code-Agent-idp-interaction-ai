#!/bin/bash
# =============================================================================
# submit_finetune_arms.sh
#
# Pretraining ablation on BENDER (finetune_arms.py), IDP-ESM2-8M architecture:
#   A_scratch     random init, trained end-to-end
#   B_evo_ft      IDP-ESM2-8M weights, trained end-to-end
#   C_frozen_deep IDP-ESM2-8M weights frozen, DeepGeoHead probe (App. J)
#
# One GPU job per training run, so independent runs go in parallel:
#   A, B : one job per candidate backbone LR on the first seed, then one job
#          per remaining seed at the winning LR (waits only on that arm's
#          candidates)
#   C    : one job per seed, no LR selection, starts immediately
# An aggregation job (picks each arm's winning LR, mean ± SE, paired
# bootstrap CIs on OOD) fires once everything finishes.
# With the defaults that is 11 GPU jobs, at most 7 runnable at once; any
# beyond your concurrent-job limit simply wait in the queue.
#
# Usage:
#   bash submit_finetune_arms.sh [--seeds "42 67 93"] [--arms "A_scratch B_evo_ft C_frozen_deep"]
#                                [--split cluster|random] [--data /path/to/BENDER_BIO.csv]
#                                [--mem 32G] [--skip-prefetch] [--env "conda activate ..."]
#                                [--target-set geometric|network] [--fixed-lr LR] [--out DIR]
#
# The login-node prefetch only downloads files into the Hugging Face cache (no model is
# loaded). Use --skip-prefetch if the cache is already populated or the login node has no
# internet; jobs run with HF_HUB_OFFLINE=1 and read from the cache.
#
# GPU-job memory defaults to 16G, or 48G for the ProtT5 arms (fp32 ProtT5-XL plus its
# 1024-d embedding cache); --mem overrides it for every arm.
#
# Requires idp_esm2_virus.py, run_deep_geohead.py and kestrel_ood_virus.py
# next to finetune_arms.py (all are imported).
#
# Other arms: --arms "K_kestrel" runs the KESTREL LR grid the same way.
#
# Contact-network targets (global efficiency, fragmentation, clustering, transitivity,
# degree assortativity) instead of the geometric ones, on the same data, split and seeds:
#   bash submit_finetune_arms.sh --target-set network --fixed-lr 5e-4 \
#        --arms "K_kestrel N_idp150_deep O_idp150_shallow G_seqdance_deep H_seqdance_shallow"
# --fixed-lr skips LR selection and trains every seed of the non-frozen arms at that LR
# (5e-4 is KESTREL's rate selected on the geometric run; KESTREL trains all ten targets
# jointly, so the selection carries over). Network results go to ft_results_network/.
# N_idp150_* need InstaDeepAI/IDP-ESM2-150M in the Hugging Face cache (prefetched below,
# or copy ~/.cache/huggingface/hub/models--InstaDeepAI--IDP-ESM2-150M from another machine).
# =============================================================================

set -euo pipefail

# ── CONFIGURABLE ─────────────────────────────────────────────────────────────
SEEDS="42 67 93"                         # first seed is used for LR selection
ARMS=(A_scratch B_evo_ft C_frozen_deep)
SPLIT="cluster"                          # cluster = idp_esm.py split; random = run_deep_geohead.py split

DATA="$(dirname "$(realpath "$0")")/../data/BENDER_BIO.csv"
ENV_SETUP=""                             # ← e.g. "source ~/miniconda3/etc/profile.d/conda.sh && conda activate <env>"
MEM=""                                   # GPU-job memory; empty = 16G, or 48G for ProtT5 arms
SKIP_PREFETCH=0
TARGET_SET="geometric"                   # geometric | network
FIXED_LR=""                              # if set, non-frozen arms skip LR selection
EXTRA_EVAL=""                            # optional prediction-only CSV(s), space-separated (e.g. saxs_eval_63.csv)
SUBSAMPLE_TRAIN=""                       # optional: keep N training sequences per seed

SCRIPT_DIR="$(dirname "$(realpath "$0")")"
SCRIPT="$SCRIPT_DIR/finetune_arms.py"
OUT_DIR=""                               # default: ft_results/, or ft_results_network/
LOG_DIR="$SCRIPT_DIR/logs"
JOB_DIR="$SCRIPT_DIR/jobs"
# ─────────────────────────────────────────────────────────────────────────────

while [[ $# -gt 0 ]]; do
    case "$1" in
        --seeds) SEEDS="$2"; shift 2 ;;
        --arms)  IFS=' ' read -r -a ARMS <<< "$2"; shift 2 ;;
        --data)  DATA="$2";  shift 2 ;;
        --split) SPLIT="$2"; shift 2 ;;
        --mem)   MEM="$2";   shift 2 ;;
        --skip-prefetch) SKIP_PREFETCH=1; shift ;;
        --target-set) TARGET_SET="$2"; shift 2 ;;
        --fixed-lr)   FIXED_LR="$2";   shift 2 ;;
        --out)        OUT_DIR="$2";    shift 2 ;;
        --env)        ENV_SETUP="$2";  shift 2 ;;
        --extra-eval) EXTRA_EVAL="$2"; shift 2 ;;
        --subsample-train) SUBSAMPLE_TRAIN="$2"; shift 2 ;;
        *) echo "Unknown arg: $1"; exit 1 ;;
    esac
done

[[ -f "$DATA" ]] || { echo "Data file not found: $DATA (set DATA or pass --data)"; exit 1; }
EXTRA_ARG=""
if [[ -n "$EXTRA_EVAL" ]]; then                 # one or more CSVs, separated by spaces (paths without spaces)
    EXTRA_ARG="--extra_eval"
    for f in $EXTRA_EVAL; do
        [[ -f "$f" ]] || { echo "Extra eval file not found: $f"; exit 1; }
        EXTRA_ARG="${EXTRA_ARG} \"${f}\""
    done
fi
[[ -n "$SUBSAMPLE_TRAIN" ]] && EXTRA_ARG="${EXTRA_ARG} --subsample_train ${SUBSAMPLE_TRAIN}"
[[ "$TARGET_SET" == "geometric" || "$TARGET_SET" == "network" || "$TARGET_SET" == "atlas" ]] || { echo "--target-set must be geometric, network or atlas"; exit 1; }
if [[ -z "$OUT_DIR" ]]; then
    if [[ "$TARGET_SET" == "network" ]]; then OUT_DIR="$SCRIPT_DIR/ft_results_network"
    elif [[ "$TARGET_SET" == "atlas" ]]; then OUT_DIR="$SCRIPT_DIR/ft_results_atlas"
    else OUT_DIR="$SCRIPT_DIR/ft_results"; fi
fi
for f in idp_esm2_virus.py run_deep_geohead.py kestrel_ood_virus.py; do
    [[ -f "$SCRIPT_DIR/$f" ]] || { printf '%s must sit next to finetune_arms.py; looked in: %q\n' "$f" "$SCRIPT_DIR"; exit 1; }
done

read -r -a SEED_ARR <<< "$SEEDS"
FIRST_SEED="${SEED_ARR[0]}"
REST_SEEDS=("${SEED_ARR[@]:1}")
mkdir -p "$LOG_DIR" "$OUT_DIR" "$JOB_DIR"

echo "================================================================"
echo "Pretraining ablation — one GPU job per run"
echo "Arms : ${ARMS[*]}"
echo "Seeds: ${SEED_ARR[*]}   (LR selected on ${FIRST_SEED})   Split: $SPLIT"
echo "Targets: $TARGET_SET${FIXED_LR:+   Fixed LR for trained arms: $FIXED_LR}"
echo "Output: $OUT_DIR"
echo "================================================================"

# ── PREFETCH FILES on the login node (compute nodes often lack internet) ─────
# Download only; nothing is loaded into memory, and cached files are skipped.
set +u; [[ -n "$ENV_SETUP" ]] && eval "$ENV_SETUP"; set -u
if (( SKIP_PREFETCH )); then
    echo "Skipping prefetch; jobs will read the existing Hugging Face cache."
else
ARMS_LIST="${ARMS[*]}" python - <<'PY' || { echo "Prefetch failed — rerun with --skip-prefetch if the cache is already populated."; exit 1; }
import os
from huggingface_hub import snapshot_download
arms = os.environ["ARMS_LIST"]
needed = [("facebook/esm2_t6_8M_UR50D", ["*.json", "*.txt"]),        # tokenizer
          ("InstaDeepAI/IDP-ESM2-8M",   ["*.json", "*.safetensors"])]
if "seqdance" in arms:
    needed.append(("facebook/esm2_t12_35M_UR50D", ["config.json"]))
if "esm2_" in arms:      # general ESM2-8M arms (P, Q) need the full weights
    needed.append(("facebook/esm2_t6_8M_UR50D", ["*.json", "*.txt", "*.safetensors", "*.bin"]))
if "idp150" in arms:
    needed.append(("InstaDeepAI/IDP-ESM2-150M", ["*.json", "*.safetensors"]))
if "prott5" in arms:
    needed.append(("Rostlab/prot_t5_xl_uniref50",
                   ["*.json", "spiece.model", "pytorch_model.bin"]))
for repo, patterns in needed:
    snapshot_download(repo, allow_patterns=patterns)
    print(f"cached: {repo}")
PY
fi

# GPU-job memory for an arm: --mem if given, else 48G for ProtT5, else 16G
mem_for() {
    if [[ -n "$MEM" ]]; then echo "$MEM"
    elif [[ "$1" == *prott5* ]]; then echo "48G"
    else echo "16G"; fi
}

# ── submit_array NAME DEPENDENCY MEM "MODE ARM SEED LR" ... → prints job id ─
# Each line becomes one array task; LR is "-" when the job doesn't take one.
# --output/--error go on the command line so paths with spaces work.
submit_array() {
    local name="$1" dep="$2" mem="$3"; shift 3
    local list="$JOB_DIR/${name}.txt"
    printf '%s\n' "$@" > "$list"
    local dep_arg=()
    [[ -n "$dep" ]] && dep_arg=(--dependency="$dep")
    sbatch --parsable ${dep_arg[@]+"${dep_arg[@]}"} \
        --job-name="ft_${name}" \
        --array="1-$#" \
        --mem="${mem}" \
        --output="${LOG_DIR}/${name}_%a_%j.out" \
        --error="${LOG_DIR}/${name}_%a_%j.err" <<EOF
#!/bin/bash
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4

${ENV_SETUP}
export HF_HOME="${HF_HOME:-$HOME/.cache/huggingface}"
export HF_HUB_OFFLINE=1
export PYTHONUNBUFFERED=1

read -r MODE ARM SEED LR <<< "\$(sed -n "\${SLURM_ARRAY_TASK_ID}p" "${list}")"
LR_ARG=()
if [[ "\$LR" != "-" ]]; then LR_ARG=(--backbone_lr "\$LR"); fi
echo "Task \${SLURM_ARRAY_TASK_ID}: mode=\$MODE arm=\$ARM seed=\$SEED lr=\$LR"

python "${SCRIPT}" \\
    --bender "${DATA}" \\
    --out    "${OUT_DIR}" \\
    --mode   "\$MODE" \\
    --arms   "\$ARM" \\
    --seeds  "\$SEED" \\
    --split  ${SPLIT} \\
    --target_set ${TARGET_SET} \\
    --device cuda \\
    --skip_summary \\
    ${EXTRA_ARG} \\
    \${LR_ARG[@]+"\${LR_ARG[@]}"}
EOF
}

# ── TRAINING JOBS ────────────────────────────────────────────────────────────
ALL_IDS=()
for ARM in "${ARMS[@]}"; do
    LRS=$(python "$SCRIPT" --list_lrs "$ARM" | tail -n 1)
    ARM_MEM=$(mem_for "$ARM")

    if [[ -z "$LRS" ]]; then
        # frozen arm: no LR selection, every seed is independent
        lines=()
        for s in "${SEED_ARR[@]}"; do lines+=("seed $ARM $s -"); done
        id=$(submit_array "${ARM}_seeds" "" "$ARM_MEM" "${lines[@]}")
        ALL_IDS+=("$id")
        echo "$ARM: ${#lines[@]} seed jobs ($ARM_MEM)              → ${id}"
    elif [[ -n "$FIXED_LR" ]]; then
        # LR already chosen: every seed at that LR, no candidates
        lines=()
        for s in "${SEED_ARR[@]}"; do lines+=("seed $ARM $s $FIXED_LR"); done
        id=$(submit_array "${ARM}_seeds" "" "$ARM_MEM" "${lines[@]}")
        ALL_IDS+=("$id")
        echo "$ARM: ${#lines[@]} seed jobs at lr $FIXED_LR ($ARM_MEM)  → ${id}"
    else
        lines=()
        for lr in $LRS; do lines+=("candidate $ARM $FIRST_SEED $lr"); done
        cid=$(submit_array "${ARM}_lr" "" "$ARM_MEM" "${lines[@]}")
        ALL_IDS+=("$cid")
        echo "$ARM: ${#lines[@]} LR candidates on seed ${FIRST_SEED}   → ${cid}"

        if (( ${#REST_SEEDS[@]} )); then
            lines=()
            for s in "${REST_SEEDS[@]}"; do lines+=("seed $ARM $s -"); done
            sid=$(submit_array "${ARM}_seeds" "afterok:${cid}" "$ARM_MEM" "${lines[@]}")
            ALL_IDS+=("$sid")
            echo "$ARM: ${#lines[@]} seed jobs after ${cid}       → ${sid}"
        fi
    fi
done

# ── AGGREGATION JOB  (fires after everything) ────────────────────────────────
AGG_JOB_ID=$(sbatch --parsable \
    --job-name=ft_arms_agg \
    --output="${LOG_DIR}/aggregate_%j.out" \
    --error="${LOG_DIR}/aggregate_%j.err" \
    --dependency="afterany:$(IFS=:; echo "${ALL_IDS[*]}")" \
    --ntasks=1 \
    --cpus-per-task=2 \
    --mem=4G \
    --wrap="${ENV_SETUP:+${ENV_SETUP} && }python \"${SCRIPT}\" --out \"${OUT_DIR}\" --target_set ${TARGET_SET} --summarize")

echo "Aggregation job                      → ${AGG_JOB_ID}  (after ${ALL_IDS[*]})"
echo "Summary will be in : ${LOG_DIR}/aggregate_${AGG_JOB_ID}.out"
echo "Done."
