#!/bin/bash
# run_after.sh — runs queued behind run_overnight.sh (waits for it to finish), on labels_v2.csv (GG components added):
#   ggout_strict   train on CALVADOS-2 and Mpipi-Recharged, test on Mpipi-GG, test chains' clusters removed from training
#   ggout_lenient  the same without removing clusters (physics unseen, sequences possibly seen in another force field)
#   v2_viral       the viral holdout with GG components in the loss (adds a GG calibrated total)
set -u
cd "$(dirname "$0")"
PY=~/miniforge3/envs/iclr_arms/bin/python
A="$BENDER_MT_ROOT/analysis/ml_stage2"
LOG="$A/overnight.log"
while pgrep -f run_overnight.sh > /dev/null; do sleep 300; done
run() {
    local tag="$1"; shift
    if [[ -f "$A/runs/$tag/metrics.csv" ]]; then echo "$(date '+%F %T') skip $tag (done)" >> "$LOG"; return; fi
    echo "$(date '+%F %T') start $tag: $*" >> "$LOG"
    "$PY" train.py --tag "$tag" "$@" > "$A/$tag.log" 2>&1
    echo "$(date '+%F %T') end $tag (exit $?)" >> "$LOG"
}
for s in 0 1 2; do
    run "ggout_strict_s$s"  --labels labels_v2.csv --split ffout --test-ff G --strict --epochs 40 --seed $s
    run "ggout_lenient_s$s" --labels labels_v2.csv --split ffout --test-ff G --epochs 40 --seed $s
    run "v2_viral_s$s"      --labels labels_v2.csv --split viral --epochs 40 --seed $s
done
echo "$(date '+%F %T') after-queue finished" >> "$LOG"
