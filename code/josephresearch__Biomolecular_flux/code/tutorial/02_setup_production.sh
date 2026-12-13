#!/bin/bash
# =============================================================================
# TRACE workflow - Steps 3 & 4: repopulate the cavity and set up the production loop
# Run this after the equilibration has finished.
#
#   bash 02_setup_production.sh
#
# Creates  $RUN_DIR/production/  containing
#   updated_config.dat               starting configuration (repopulate_cavity.py)
#   flux_run.lmp, submit.slurm       one 20 ns production segment
#   simulate.sh                      the production loop (MD segment + MC re-insertion)
#   potential_60_particle_types.dat  force field
# =============================================================================
set -euo pipefail

TRACE_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$TRACE_ROOT"
source params.sh
PYTHON=${PYTHON:-python3}

set_lmp_var () {  # file name value
    sed -i "s|^\(variable[[:space:]]\+$2[[:space:]]\+index[[:space:]]\+\)[^[:space:]]\+|\1$3|" "$1"
}

EQ_DIR="$RUN_DIR/equilibrate"
PROD_DIR="$RUN_DIR/production"

for f in equilibrated_config.dat equilibrate.lammpstrj; do
    [ -f "$EQ_DIR/$f" ] || { echo "ERROR: $EQ_DIR/$f not found - has the equilibration finished?"; exit 1; }
done
if [ -e "$PROD_DIR/updated_config.dat" ]; then
    echo "ERROR: $PROD_DIR already contains updated_config.dat - remove it first to start over."
    exit 1
fi
mkdir -p "$PROD_DIR"

cp scripts/flux_run.lmp scripts/submit.slurm scripts/simulate.sh "$PROD_DIR/"
cp forcefield/potential_60_particle_types.dat "$PROD_DIR/"
set_lmp_var "$PROD_DIR/flux_run.lmp" temperature   "$TEMPERATURE"
set_lmp_var "$PROD_DIR/flux_run.lmp" numHostChains "$NHOST"
set_lmp_var "$PROD_DIR/flux_run.lmp" nsteps        "$SEGMENT_STEPS"
sed -i "s|__TRACE_ROOT__|$TRACE_ROOT|" "$PROD_DIR/simulate.sh"
sed -i "s|^ITERATIONS=\${1:-[0-9]*}|ITERATIONS=\${1:-$N_SEGMENTS}|" "$PROD_DIR/simulate.sh"
sed -i "s|^CAVITY_BOUNDS=\"[^\"]*\"|CAVITY_BOUNDS=\"$CAVITY_BOUNDS\"|" "$PROD_DIR/simulate.sh"

echo "Step 3: moving dilute-phase guests back into the cavity (target >= $TARGET_CAVITY_GUESTS in the cavity)..."
(
  cd "$PROD_DIR"
  $PYTHON "$TRACE_ROOT/scripts/repopulate_cavity.py" \
      --trajectory    ../equilibrate/equilibrate.lammpstrj \
      --configuration ../equilibrate/equilibrated_config.dat \
      --target_num_guest_chains "$TARGET_CAVITY_GUESTS" \
      --logfile repopulate_cavity_logs.txt \
      --cavity_bounds $CAVITY_BOUNDS
  cp equilibrated_config_after_repopulation.dat updated_config.dat
)

echo
echo "Production directory ready: $PROD_DIR"
echo "Start the production loop (keeps running on the login node; use screen/tmux or nohup):"
echo "  cd $PROD_DIR && nohup bash simulate.sh > output.log 2>&1 &"
