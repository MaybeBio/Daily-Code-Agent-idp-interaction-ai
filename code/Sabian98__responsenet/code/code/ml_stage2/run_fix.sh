#!/bin/bash
# run_fix.sh — after run_overnight.sh and run_after.sh: rerun every main_cv fold that early-stopped under the old
# patience-8 rule (fewer than 40 epochs in its log), now with the full schedule. Each rerun writes metrics_fold<k>.csv
# and replaces preds_fold_<k>.csv in the same run folder; aggregation takes metrics_fold<k>.csv over metrics.csv rows.
set -u
cd "$(dirname "$0")"
PY=~/miniforge3/envs/iclr_arms/bin/python
A="$BENDER_MT_ROOT/analysis/ml_stage2"
LOG="$A/overnight.log"
while pgrep -f "run_overnight.sh|run_after.sh" > /dev/null; do sleep 300; done
for s in 0 1 2; do
    f="$A/main_cv_s$s.log"
    [[ -f "$f" ]] || continue
    for k in $(awk '/^fold/{if(n!="" && n<40) print fold; fold=$2; sub(":","",fold); n=0} /epoch/{n++} END{if(n<40) print fold}' "$f"); do
        echo "$(date '+%F %T') start refit main_cv_s$s fold $k (early-stopped before)" >> "$LOG"
        "$PY" train.py --tag "main_cv_s$s" --split cluster --epochs 40 --seed $s --fold $k > "$A/main_cv_s${s}_refit_fold$k.log" 2>&1
        echo "$(date '+%F %T') end refit main_cv_s$s fold $k (exit $?)" >> "$LOG"
    done
done
echo "$(date '+%F %T') fix-queue finished" >> "$LOG"
