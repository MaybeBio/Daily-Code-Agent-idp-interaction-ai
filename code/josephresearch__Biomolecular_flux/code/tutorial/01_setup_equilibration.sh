#!/bin/bash
# =============================================================================
# TRACE workflow - Steps 1 & 2: build the initial configuration and set up equilibration
#
#   bash 01_setup_equilibration.sh            # prepare only
#   bash 01_setup_equilibration.sh --submit   # prepare and sbatch the equilibration
#
# Creates  $RUN_DIR/equilibrate/  containing
#   initial_config.dat               host condensate + cavity + guests (insert_guests.py)
#   equilibrate.lmp                  LAMMPS input with this system's parameters
#   run_equilibration.slurm          Slurm script
#   potential_60_particle_types.dat  force field
# =============================================================================
set -euo pipefail

TRACE_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$TRACE_ROOT"
source params.sh
PYTHON=${PYTHON:-python3}

# Replace the default value of an "index" variable in a LAMMPS input file
set_lmp_var () {  # file name value
    sed -i "s|^\(variable[[:space:]]\+$2[[:space:]]\+index[[:space:]]\+\)[^[:space:]]\+|\1$3|" "$1"
}

EQ_DIR="$RUN_DIR/equilibrate"
if [ -e "$EQ_DIR/initial_config.dat" ]; then
    echo "ERROR: $EQ_DIR already contains initial_config.dat - remove it first to start over."
    exit 1
fi
mkdir -p "$EQ_DIR"

cp scripts/equilibrate.lmp scripts/run_equilibration.slurm "$EQ_DIR/"
cp forcefield/potential_60_particle_types.dat "$EQ_DIR/"
set_lmp_var "$EQ_DIR/equilibrate.lmp" temperature   "$TEMPERATURE"
set_lmp_var "$EQ_DIR/equilibrate.lmp" numHostChains "$NHOST"
set_lmp_var "$EQ_DIR/equilibrate.lmp" nsteps        "$EQUIL_STEPS"

echo "Step 1: inserting $NGUESTS x $GUEST_SEQ into the cavity of the $HOST condensate..."
$PYTHON scripts/insert_guests.py \
    --host_config "$HOST_CONFIG" \
    --host_traj   "$HOST_TRAJ" \
    --guest_seq   "$GUEST_SEQ" \
    --nguests     "$NGUESTS" \
    --box $BOX \
    --cavity_width "$CAVITY_WIDTH" \
    --out "$EQ_DIR/initial_config.dat"

echo "Equilibration directory ready: $EQ_DIR"
if [ "${1:-}" == "--submit" ]; then
    (cd "$EQ_DIR" && sbatch run_equilibration.slurm)
else
    echo "Submit with:  cd $EQ_DIR && sbatch run_equilibration.slurm"
fi
