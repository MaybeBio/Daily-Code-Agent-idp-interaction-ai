#!/bin/bash
set -euo pipefail

# ============================================================
# CHARMM-GUI → GROMACS
# OmpK36 trimer + Proticin + asymmetric bacterial membrane
# 250 ns production MD
#
# System is ALREADY built by CHARMM-GUI.
# DO NOT use pdb2gmx/editconf/solvate/genion here.
# ============================================================


# ============================================================
# 0. USER SETTINGS
# ============================================================

# Let the system find GROMACS automatically.
# If your server uses a specific GROMACS installation, replace
# this with the full path, e.g.:
#
# GMX="/path/to/gromacs/bin/gmx"
#
GMX="${GMX:-$(command -v gmx || true)}"

if [ -z "$GMX" ]; then
    echo "ERROR: GROMACS (gmx) was not found."
    echo "Load your GROMACS module/environment first."
    exit 1
fi

# Number of OpenMP CPU threads.
# CHANGE THIS to match the CPU allocation on your server.
NTOMP="${NTOMP:-16}"

# GPU settings.
# These are intentionally conservative.
# GROMACS will decide the remaining workload automatically.
GPU_FLAGS="-nb gpu -pme gpu"

# Requested production length
PRODUCTION_NS=250


# ============================================================
# 1. CHECK THAT THIS IS THE CHARMM-GUI DIRECTORY
# ============================================================

echo "============================================================"
echo "CHARMM-GUI / GROMACS 250 ns MD"
echo "============================================================"
echo "GROMACS: $GMX"
echo "CPU threads: $NTOMP"
echo "GPU flags: $GPU_FLAGS"
echo "Production length: ${PRODUCTION_NS} ns"
echo "Working directory: $(pwd)"
echo "============================================================"


required_files=(
    "step5_input.gro"
    "topol.top"
    "index.ndx"
    "step6.0_minimization.mdp"
    "step6.1_equilibration.mdp"
    "step6.2_equilibration.mdp"
    "step6.3_equilibration.mdp"
    "step6.4_equilibration.mdp"
    "step6.5_equilibration.mdp"
    "step6.6_equilibration.mdp"
    "step7_production.mdp"
)

for file in "${required_files[@]}"; do
    if [ ! -f "$file" ]; then
        echo "ERROR: Missing required file:"
        echo "       $file"
        exit 1
    fi
done

if [ ! -d "toppar" ]; then
    echo "ERROR: toppar/ directory is missing."
    echo "Keep the CHARMM-GUI toppar directory in this folder."
    exit 1
fi

echo ""
echo "All required CHARMM-GUI files found."


# ============================================================
# 2. GPU CHECK
# ============================================================

echo ""
echo "===== GPU CHECK ====="

if command -v nvidia-smi >/dev/null 2>&1; then
    nvidia-smi --query-gpu=name,memory.total,memory.free \
        --format=csv,noheader
else
    echo "WARNING: nvidia-smi was not found."
    echo "The run may not have access to an NVIDIA GPU."
fi


# ============================================================
# 3. FUNCTION: RUN GROMPP + MDRUN
# ============================================================

run_stage() {

    local name="$1"
    local mdp="$2"
    local input="$3"

    local current_gpu_flags="$GPU_FLAGS"
    if [[ "$name" == *"minimization"* ]]; then
        # GPU PME is not supported for energy minimization
        current_gpu_flags=""
    fi

    echo ""
    echo "============================================================"
    echo "STARTING: $name"
    echo "============================================================"
    echo "MDP:   $mdp"
    echo "INPUT: $input"
    echo "TIME:  $(date)"
    echo "============================================================"


    # --------------------------------------------------------
    # If final GRO exists, assume this stage completed.
    # --------------------------------------------------------

    if [ -f "${name}.gro" ]; then
        echo ""
        echo "$name appears to be COMPLETE."
        echo "Found ${name}.gro"
        echo "Skipping this stage."
        return 0
    fi


    # --------------------------------------------------------
    # Generate TPR if it doesn't already exist
    # --------------------------------------------------------

    if [ ! -f "${name}.tpr" ]; then

        echo ""
        echo "Generating ${name}.tpr..."

        "$GMX" grompp \
            -f "$mdp" \
            -o "${name}.tpr" \
            -c "$input" \
            -r step5_input.gro \
            -p topol.top \
            -n index.ndx

    else
        echo ""
        echo "Found ${name}.tpr"
        echo "Skipping grompp."
    fi


    # --------------------------------------------------------
    # Restart if checkpoint exists
    # --------------------------------------------------------

    if [ -f "${name}.cpt" ]; then

        echo ""
        echo "Checkpoint found: ${name}.cpt"
        echo "Attempting to CONTINUE the interrupted run."

        "$GMX" mdrun \
            -deffnm "$name" \
            -ntmpi 1 \
            -ntomp "$NTOMP" \
            $current_gpu_flags \
            -cpi "${name}.cpt" \
            -append

    else

        echo ""
        echo "Starting ${name} from the beginning."

        "$GMX" mdrun \
            -v \
            -deffnm "$name" \
            -ntmpi 1 \
            -ntomp "$NTOMP" \
            $current_gpu_flags

    fi

    # --------------------------------------------------------
    # Check for infinite forces in minimization
    # --------------------------------------------------------
    if [[ "$name" == *"minimization"* ]]; then
        if grep -q "force on at least one atom is not finite" "${name}.log"; then
            echo ""
            echo "ERROR: Minimization failed due to infinite forces!"
            echo "Check ${name}.log. The system is NOT minimized properly."
            exit 1
        fi
    fi

    echo ""
    echo "$name COMPLETED."
    echo "TIME: $(date)"
}


# ============================================================
# 4. ENERGY MINIMIZATION
# ============================================================

run_stage \
    "step6.0_minimization" \
    "step6.0_minimization.mdp" \
    "step5_input.gro"


# ============================================================
# 5. EQUILIBRATION
# ============================================================

run_stage \
    "step6.1_equilibration" \
    "step6.1_equilibration.mdp" \
    "step6.0_minimization.gro"


run_stage \
    "step6.2_equilibration" \
    "step6.2_equilibration.mdp" \
    "step6.1_equilibration.gro"


run_stage \
    "step6.3_equilibration" \
    "step6.3_equilibration.mdp" \
    "step6.2_equilibration.gro"


run_stage \
    "step6.4_equilibration" \
    "step6.4_equilibration.mdp" \
    "step6.3_equilibration.gro"


run_stage \
    "step6.5_equilibration" \
    "step6.5_equilibration.mdp" \
    "step6.4_equilibration.gro"


run_stage \
    "step6.6_equilibration" \
    "step6.6_equilibration.mdp" \
    "step6.5_equilibration.gro"


# ============================================================
# 6. PREPARE 250 ns PRODUCTION MDP
# ============================================================

echo ""
echo "============================================================"
echo "PREPARING 250 ns PRODUCTION"
echo "============================================================"

cp step7_production.mdp step7_production_250ns.mdp


# ------------------------------------------------------------
# Read timestep from CHARMM-GUI production MDP.
# GROMACS dt is in ps.
# ------------------------------------------------------------

DT=$(awk '
    /^[[:space:]]*dt[[:space:]]*=/ {
        print $3
        exit
    }
' step7_production.mdp)


if [ -z "$DT" ]; then
    echo "ERROR: Could not determine dt from step7_production.mdp"
    exit 1
fi


echo "Production timestep: ${DT} ps"


# ------------------------------------------------------------
# Calculate number of steps required for 250 ns.
#
# 250 ns = 250,000 ps
#
# nsteps = total time / dt
# ------------------------------------------------------------

NSTEPS=$(awk -v ns="$PRODUCTION_NS" -v dt="$DT" \
    'BEGIN {
        printf "%.0f", (ns * 1000.0) / dt
    }')


echo "Production length: ${PRODUCTION_NS} ns"
echo "Production nsteps: ${NSTEPS}"


# ------------------------------------------------------------
# Replace ONLY the nsteps line.
# Everything else remains CHARMM-GUI generated.
# ------------------------------------------------------------

awk -v n="$NSTEPS" '
    /^[[:space:]]*nsteps[[:space:]]*=/ {
        print "nsteps                  = " n
        found=1
        next
    }
    { print }

    END {
        if (!found) {
            print "nsteps                  = " n
        }
    }
' step7_production.mdp > step7_production_250ns.mdp


echo ""
echo "Created:"
echo "    step7_production_250ns.mdp"

echo ""
echo "Checking production nsteps:"
grep -E "^[[:space:]]*(dt|nsteps)[[:space:]]*=" \
    step7_production_250ns.mdp


# ============================================================
# 7. PRODUCTION MD
# ============================================================

PROD_NAME="step7_production_250ns"
PROD_MDP="step7_production_250ns.mdp"
PROD_INPUT="step6.6_equilibration.gro"


echo ""
echo "============================================================"
echo "STARTING 250 ns PRODUCTION MD"
echo "============================================================"
echo "Starting structure: $PROD_INPUT"
echo "MDP:                $PROD_MDP"
echo "Target:             ${PRODUCTION_NS} ns"
echo "============================================================"


# ------------------------------------------------------------
# Generate production TPR
# ------------------------------------------------------------

if [ ! -f "${PROD_NAME}.tpr" ]; then

    "$GMX" grompp \
        -f "$PROD_MDP" \
        -o "${PROD_NAME}.tpr" \
        -c "$PROD_INPUT" \
        -p topol.top \
        -n index.ndx

else
    echo "Production TPR already exists."
    echo "Skipping grompp."
fi


# ------------------------------------------------------------
# Run / restart production
# ------------------------------------------------------------

if [ -f "${PROD_NAME}.cpt" ]; then

    echo ""
    echo "Production checkpoint found."
    echo "CONTINUING previous production run."

    "$GMX" mdrun \
        -v \
        -deffnm "$PROD_NAME" \
        -ntmpi 1 \
        -ntomp "$NTOMP" \
        $GPU_FLAGS \
        -cpi "${PROD_NAME}.cpt" \
        -append

else

    echo ""
    echo "Starting 250 ns production from the beginning."

    "$GMX" mdrun \
        -v \
        -deffnm "$PROD_NAME" \
        -ntmpi 1 \
        -ntomp "$NTOMP" \
        $GPU_FLAGS

fi


echo ""
echo "============================================================"
echo "250 ns PRODUCTION MD FINISHED"
echo "============================================================"
echo "Finished at: $(date)"
echo ""
echo "Main production files:"
echo "  ${PROD_NAME}.gro"
echo "  ${PROD_NAME}.xtc"
echo "  ${PROD_NAME}.tpr"
echo "  ${PROD_NAME}.edr"
echo "  ${PROD_NAME}.log"
echo "  ${PROD_NAME}.cpt"
echo "============================================================"
