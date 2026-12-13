#!/bin/bash
# =============================================================================
# TRACE workflow - Step 4: production loop
#
# Each iteration
#   1. submits one MD segment (submit.slurm -> flux_run.lmp, 20 ns) and waits for it;
#   2. saves final_config.dat as final_config_<i>.dat;
#   3. runs the Monte Carlo re-insertion step (guests in the dilute phase -> cavity),
#      which writes updated_config.dat, the input of the next segment.
#
# Usage (from the production directory, inside screen/tmux or with nohup):
#   bash simulate.sh [N_ITERATIONS] [START_ITERATION]
#   e.g.  nohup bash simulate.sh 50 > output.log 2>&1 &
# To resume after an interruption at iteration 17:  bash simulate.sh 50 17
# =============================================================================
set -euo pipefail

ITERATIONS=${1:-50}         # 50 x 20 ns = 1 us
START=${2:-1}
POLL_SECONDS=${POLL_SECONDS:-300}
CAVITY_BOUNDS="950.0 1050.0" # z-range of the cavity (Angstrom) - must match your system

# Root of the tutorial (written by 02_setup_production.sh; can be overridden)
TRACE_ROOT=${TRACE_ROOT:-__TRACE_ROOT__}
MC_SCRIPT="$TRACE_ROOT/scripts/mc_chain_insertion.py"
PYTHON=${PYTHON:-python3}

[ -f "$MC_SCRIPT" ] || { echo "ERROR: $MC_SCRIPT not found (set TRACE_ROOT)"; exit 1; }

for ((i=START; i<=ITERATIONS; i++)); do
    echo "=== Iteration $i / $ITERATIONS  ($(date)) ==="
    [ -f updated_config.dat ] || { echo "ERROR: updated_config.dat missing"; exit 1; }
    rm -f final_config.dat

    JOB_ID=$(sbatch --parsable submit.slurm)
    echo "Submitted SLURM job $JOB_ID; waiting for it to finish..."
    while squeue -h -j "$JOB_ID" 2>/dev/null | grep -q .; do
        sleep "$POLL_SECONDS"
    done
    echo "SLURM job $JOB_ID finished."

    # Stop if LAMMPS did not finish (otherwise the MC step would reuse an old configuration)
    if [ ! -f final_config.dat ]; then
        echo "ERROR: final_config.dat was not written by job $JOB_ID - check slurm-${JOB_ID}.out"
        echo "Resume with:  bash simulate.sh $ITERATIONS $i"
        exit 1
    fi
    cp final_config.dat "final_config_${i}.dat"

    echo "Running Monte Carlo re-insertion..."
    $PYTHON "$MC_SCRIPT" \
        --trajectory all.lammpstrj \
        --configuration final_config.dat \
        --logfile MC_insertion_logs.txt \
        --cavity_bounds $CAVITY_BOUNDS

    cp updated_config.dat "updated_config_${i}.dat"
    cp interface_location.pdf "interface_loc_${i}.pdf"
    echo "Iteration $i completed."
done

echo "All iterations completed successfully."
