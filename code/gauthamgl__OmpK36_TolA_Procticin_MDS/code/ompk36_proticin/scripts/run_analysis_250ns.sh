#!/bin/bash

# ============================================================
# GROMACS MD Trajectory Analysis Script
# System: OmpK36 + Procteicin (250 ns Production MD)
# ============================================================

WORKDIR="${1:-.}"
cd "$WORKDIR"
GMX="${GMX:-gmx}"
mkdir -p analysis

echo "============================================================"
echo "Starting MD Trajectory Analysis (250 ns)"
echo "Time: $(date)"
echo "============================================================"

# -----------------------------------------------------------
# 1. RMSD — Backbone RMSD over time (structural stability)
# -----------------------------------------------------------
echo ""
echo "===== 1. Computing RMSD ====="
echo "Backbone" | ${GMX} rms -s step7_production_250ns.tpr -f step7_production_250ns.xtc -o analysis/rmsd_backbone.xvg -tu ns
if [ $? -ne 0 ]; then echo "WARNING: RMSD failed"; fi

# -----------------------------------------------------------
# 2. RMSF — Per-residue fluctuation (flexibility)
# -----------------------------------------------------------
echo ""
echo "===== 2. Computing RMSF ====="
echo "Backbone" | ${GMX} rmsf -s step7_production_250ns.tpr -f step7_production_250ns.xtc -o analysis/rmsf_residue.xvg -res
if [ $? -ne 0 ]; then echo "WARNING: RMSF failed"; fi

# -----------------------------------------------------------
# 3. Radius of Gyration — Compactness over time
# -----------------------------------------------------------
echo ""
echo "===== 3. Computing Radius of Gyration ====="
echo "Protein" | ${GMX} gyrate -s step7_production_250ns.tpr -f step7_production_250ns.xtc -o analysis/gyrate.xvg
if [ $? -ne 0 ]; then echo "WARNING: Gyration failed"; fi

# -----------------------------------------------------------
# 4. Hydrogen Bonds — Between protein chains
# -----------------------------------------------------------
echo ""
echo "===== 4. Computing Hydrogen Bonds ====="
echo -e "Protein\nProtein" | ${GMX} hbond -s step7_production_250ns.tpr -f step7_production_250ns.xtc -num analysis/hbond.xvg -tu ns 2>/dev/null
if [ $? -ne 0 ]; then echo "WARNING: H-bond analysis failed (may need group selection)"; fi

# -----------------------------------------------------------
# 5. SASA — Solvent Accessible Surface Area
# -----------------------------------------------------------
echo ""
echo "===== 5. Computing SASA ====="
echo "Protein" | ${GMX} sasa -s step7_production_250ns.tpr -f step7_production_250ns.xtc -o analysis/sasa.xvg -tu ns
if [ $? -ne 0 ]; then echo "WARNING: SASA failed"; fi

# -----------------------------------------------------------
# 6. Energy Analysis — Temperature, Pressure, Density, Potential
# -----------------------------------------------------------
echo ""
echo "===== 6. Extracting Energy Components ====="
echo "Temperature" | ${GMX} energy -f step7_production_250ns.edr -o analysis/temperature.xvg
echo "Pressure" | ${GMX} energy -f step7_production_250ns.edr -o analysis/pressure.xvg
echo "Potential" | ${GMX} energy -f step7_production_250ns.edr -o analysis/potential.xvg

# -----------------------------------------------------------
# 7. Extract PDB snapshots at key timepoints
# -----------------------------------------------------------
echo ""
echo "===== 7. Extracting PDB snapshots ====="
for t in 0 50000 100000 150000 200000 250000; do
    echo "Protein" | ${GMX} trjconv -s step7_production_250ns.tpr -f step7_production_250ns.xtc -o analysis/snapshot_${t}ps.pdb -dump ${t} -pbc mol 2>/dev/null
done
echo "Snapshots extracted at 0, 50, 100, 150, 200, 250 ns"

echo ""
echo "============================================================"
echo "===== Analysis Complete at: $(date) ====="
echo "============================================================"
echo "Output files in: ${WORKDIR}/analysis/"
ls -lh analysis/
