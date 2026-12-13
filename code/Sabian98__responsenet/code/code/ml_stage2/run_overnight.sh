#!/bin/bash
# run_overnight.sh — ML stage 2 main results and ablations on the Mac (Apple GPU), one run after another.
#   main      : 5-fold homology CV (30% identity clusters) and the viral holdout, seeds 0-2
#   ablations : on the viral holdout, seeds 0-2
#       solo_R    Mpipi-Recharged alone (does the Recharged gain come from transfer across force fields?)
#       free_chi  chi from a free head (does the Sobolev tie help?)
#       no_val    no ln Rg values term (do values help the slopes?)
#       big       80 epochs, hidden 192 (headroom?)
# Each run writes analysis/ml_stage2/runs/<tag>/; the log of the whole queue is analysis/ml_stage2/overnight.log.
set -u
cd "$(dirname "$0")"
PY=~/miniforge3/envs/iclr_arms/bin/python
LOG="$BENDER_MT_ROOT/analysis/ml_stage2/overnight.log"
run() {   # tag, args...
    local tag="$1"; shift
    if [[ -f "$BENDER_MT_ROOT/analysis/ml_stage2/runs/$tag/metrics.csv" ]]; then
        echo "$(date '+%F %T') skip $tag (done)" >> "$LOG"; return
    fi
    echo "$(date '+%F %T') start $tag: $*" >> "$LOG"
    "$PY" train.py --tag "$tag" "$@" > "$BENDER_MT_ROOT/analysis/ml_stage2/$tag.log" 2>&1
    echo "$(date '+%F %T') end $tag (exit $?)" >> "$LOG"
}
for s in 0 1 2; do
    run "main_viral_s$s"    --split viral   --epochs 40 --seed $s
done
for s in 0 1 2; do
    run "main_cv_s$s"       --split cluster --epochs 40 --seed $s
done
for s in 0 1 2; do
    run "abl_solo_R_s$s"    --split viral --epochs 40 --seed $s --ffs R
    run "abl_free_chi_s$s"  --split viral --epochs 40 --seed $s --free-chi
    run "abl_no_val_s$s"    --split viral --epochs 40 --seed $s --w-val 0
    run "abl_big_s$s"       --split viral --epochs 80 --seed $s --hidden 192
done
echo "$(date '+%F %T') queue finished" >> "$LOG"
