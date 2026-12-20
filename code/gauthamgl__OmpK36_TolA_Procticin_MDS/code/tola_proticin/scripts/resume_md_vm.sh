#!/bin/bash
# ==============================================================================
# resume_md_vm.sh - Resume Production MD Simulation on NMRbox VM (nitrogen)
# System: TolA + Bacteriocin Complex (250 ns Target)
# ==============================================================================

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

echo "=========================================================="
echo " Starting MD Continuation on NMRbox VM"
echo " Host: $(hostname)"
echo " Directory: $(pwd)"
echo " Date: $(date)"
echo "=========================================================="

# 1. Environment & GROMACS Setup
# Check if gmx is in PATH, otherwise try module load or NMRbox paths
if ! command -v gmx &> /dev/null; then
    echo "gmx not found in PATH, checking environment modules..."
    if command -v module &> /dev/null; then
        module load gromacs 2>/dev/null || true
    fi
fi

# Fallback path checks if still not found
if ! command -v gmx &> /dev/null; then
    for candidate in \
        /usr/local/gromacs/bin/GMXRC \
        /usr/local/bin/GMXRC \
        /opt/gromacs/bin/GMXRC \
        /software/gromacs/bin/GMXRC; do
        if [ -f "$candidate" ]; then
            echo "Sourcing GROMACS from $candidate..."
            source "$candidate"
            break
        fi
    done
fi

if ! command -v gmx &> /dev/null; then
    echo "[-] ERROR: 'gmx' command could not be found."
    echo "    Please run 'which gmx' or 'module avail gromacs' in terminal to locate GROMACS."
    exit 1
fi

echo "[+] GROMACS detected: $(which gmx)"
gmx --version | head -n 10

# 2. Hardware Resource Detection
NUM_CORES=$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 16)
echo "[+] Detected CPU cores: $NUM_CORES"

GPU_OPT=""
if command -v nvidia-smi &> /dev/null; then
    NUM_GPUS=$(nvidia-smi -L 2>/dev/null | wc -l || echo 0)
    if [ "$NUM_GPUS" -gt 0 ]; then
        echo "[+] Detected $NUM_GPUS NVIDIA GPU(s):"
        nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
        GPU_OPT="-nb gpu -pme gpu -bonded gpu -update gpu"
    else
        echo "[i] No NVIDIA GPU detected. Running in CPU mode."
    fi
else
    echo "[i] nvidia-smi not found. Running in CPU/auto mode."
fi

# 3. Check Input Files
TPR_FILE="MD.tpr"
CPT_FILE="MD.cpt"

if [ ! -f "$TPR_FILE" ]; then
    echo "[-] ERROR: $TPR_FILE not found in $(pwd)!"
    exit 1
fi

if [ ! -f "$CPT_FILE" ]; then
    echo "[-] ERROR: $CPT_FILE checkpoint file not found in $(pwd)!"
    echo "    Please ensure MD.cpt is transferred to this directory."
    exit 1
fi

echo "[+] Target TPR file: $TPR_FILE"
echo "[+] Checkpoint file: $CPT_FILE"

# 4. Continuation Strategy:
# We use -noappend so that GROMACS writes MD.part0002.xtc, MD.part0002.edr, MD.part0002.log.
# This prevents requiring the 14.7 GB MD.xtc on the VM and avoids checksum mismatches.
# After the run finishes, MD.xtc and MD.part0002.xtc can be merged with 'gmx trjcat'.
#
# If you DID transfer the original 14.7 GB MD.xtc, MD.edr, and MD.log, you can remove -noappend.

echo "=========================================================="
echo " Launching gmx mdrun continuation to complete 250 ns..."
echo " Output files will be generated as MD.part0002.*"
echo "=========================================================="

# Run mdrun continuation
# Using -ntomp to match detected cores or let GROMACS auto-tune
gmx mdrun -v \
    -s "$TPR_FILE" \
    -cpi "$CPT_FILE" \
    -deffnm MD \
    -noappend \
    -ntomp "$NUM_CORES" \
    $GPU_OPT

echo "=========================================================="
echo " [OK] Simulation completed successfully!"
echo " Date: $(date)"
echo " Output trajectory: MD.part0002.xtc"
echo ""
echo " To concatenate trajectories on your local machine or VM:"
echo " gmx trjcat -f MD.xtc MD.part0002.xtc -o MD_full_250ns.xtc"
echo " gmx eneconv -f MD.edr MD.part0002.edr -o MD_full_250ns.edr"
echo "=========================================================="
