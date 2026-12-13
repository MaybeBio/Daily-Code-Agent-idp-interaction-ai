#!/bin/bash
# run_sobolev.sh — does the Sobolev tie (chi = d ln Rg / dT) earn its place? Viral holdout, seeds 0-2.
#   budget_<f>_tie / budget_<f>_free : 10 and 30 percent of training clusters, tied chi against a free chi head
#   ht_tie   : trained on 278, 300 and 320 K only; chi scored at the hidden 288 and 310 K
#   ht_free  : the same with a free chi head (hidden temperatures by linear interpolation of its predictions)
#   ht_ref   : all five temperatures, tied (upper bound for chi at 288 and 310 K)
set -u
cd "$(dirname "$0")"
PY=~/miniforge3/envs/iclr_arms/bin/python
A="$BENDER_MT_ROOT/analysis/ml_stage2"
LOG="$A/sobolev.log"
run() {
    local tag="$1"; shift
    if [[ -f "$A/runs/$tag/metrics.csv" ]]; then echo "$(date '+%F %T') skip $tag (done)" >> "$LOG"; return; fi
    echo "$(date '+%F %T') start $tag: $*" >> "$LOG"
    "$PY" train.py --tag "$tag" --split viral --epochs 40 "$@" > "$A/$tag.log" 2>&1
    echo "$(date '+%F %T') end $tag (exit $?)" >> "$LOG"
}
for s in 0 1 2; do
    for f in 0.1 0.3; do
        run "budget_${f}_tie_s$s"  --seed $s --frac $f
        run "budget_${f}_free_s$s" --seed $s --frac $f --free-chi
    done
done
for s in 0 1 2; do
    run "ht_tie_s$s"  --seed $s --train-temps 278,300,320
    run "ht_free_s$s" --seed $s --train-temps 278,300,320 --free-chi
    run "ht_ref_s$s"  --seed $s
done
echo "$(date '+%F %T') sobolev queue finished" >> "$LOG"
