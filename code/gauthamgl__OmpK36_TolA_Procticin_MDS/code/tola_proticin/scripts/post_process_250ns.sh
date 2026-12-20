#!/bin/bash
# ==============================================================================
# post_process_250ns.sh - Fast Final 250 ns Analysis Execution
# Uses existing 1.2 GB MD_250ns_noPBC.xtc with matched protein.tpr
# ==============================================================================

set -e

echo "=========================================================="
echo " Starting Fast 250 ns Analysis & Metrics Generation"
echo " Host: $(hostname)"
echo " Date: $(date)"
echo "=========================================================="

# 1. Identify GROMACS Binary
GMX=""
for candidate in \
    /usr/software/bin/gmx \
    /usr/software/GROMACS/gpu/bin/gmx_mpi \
    /usr/software/GROMACS/gpu/bin/gmx \
    /usr/bin/gmx; do
    if [ -x "$candidate" ] || command -v "$candidate" &>/dev/null; then
        if "$candidate" --version &>/dev/null; then
            GMX="$candidate"
            break
        fi
    fi
done

if [ -z "$GMX" ]; then
    echo "[-] ERROR: Functional GROMACS binary not found."
    exit 1
fi
echo "[+] Using GROMACS: $GMX"

TPR="MD_vm.tpr"; [ ! -f "$TPR" ] && TPR="MD.tpr"
EDR="MD_vm.edr"; [ ! -f "$EDR" ] && EDR="MD.edr"
NDX="d3_bact.ndx"
XTC="MD_250ns_noPBC.xtc"

if [ ! -f "$XTC" ]; then
    echo "[-] ERROR: $XTC not found in $(pwd)!"
    exit 1
fi
echo "[+] Detected completed trajectory: $XTC ($(ls -lh $XTC | awk '{print $5}'))"

# 2. Generate matching protein-only TPR (14,094 atoms)
echo ""
echo "[1/6] Generating matching protein.tpr (14,094 atoms)..."
echo "Protein" | $GMX convert-tpr -s "$TPR" -o protein.tpr 2>/dev/null || cp "$TPR" protein.tpr
TPR_P="protein.tpr"

# 3. Extract final snapshot at 250 ns
echo ""
echo "[2/6] Extracting final 250 ns complex snapshot (complex_250ns.pdb)..."
echo "System" | $GMX trjconv -s "$TPR_P" -f "$XTC" -o complex_250ns.pdb -b 250000 -e 250000 2>/dev/null || \
echo "0" | $GMX trjconv -s "$TPR_P" -f "$XTC" -o complex_250ns.pdb -b 250000 -e 250000

# 4. Slice last 50 ns (200 - 250 ns)
echo ""
echo "[3/6] Slicing last 50 ns for equilibrium / MM-PBSA..."
if [ ! -f "MD_last50ns_noPBC.xtc" ]; then
    echo "System" | $GMX trjconv -s "$TPR_P" -f "$XTC" -o MD_last50ns_noPBC.xtc -b 200000 -e 250000 -dt 50 2>/dev/null || \
    echo "0" | $GMX trjconv -s "$TPR_P" -f "$XTC" -o MD_last50ns_noPBC.xtc -b 200000 -e 250000 -dt 50
fi

# 5. PCA & Free Energy Landscape (FEL)
echo ""
echo "[4/6] Running PCA & Free Energy Landscape (FEL)..."
# Whole Complex
echo -e "Backbone\nBackbone" | $GMX covar -s "$TPR_P" -f "$XTC" -o eigenval_complex.xvg -v eigenvec_complex.trr -av avg_complex.pdb -l covar_complex.log 2>/dev/null || \
echo -e "4\n4" | $GMX covar -s "$TPR_P" -f "$XTC" -o eigenval_complex.xvg -v eigenvec_complex.trr -av avg_complex.pdb -l covar_complex.log

echo -e "Backbone\nBackbone" | $GMX anaeig -s "$TPR_P" -f "$XTC" -v eigenvec_complex.trr -first 1 -last 2 -2d 2dproject_complex.xvg -tu ns 2>/dev/null || \
echo -e "4\n4" | $GMX anaeig -s "$TPR_P" -f "$XTC" -v eigenvec_complex.trr -first 1 -last 2 -2d 2dproject_complex.xvg -tu ns

$GMX sham -f 2dproject_complex.xvg -ls fel_complex.xpm -tsham 300 -nlevels 100 2>/dev/null || true

# TolA Domain 3 Core
if [ -f "$NDX" ]; then
    echo -e "TolA_D3_core_BB\nTolA_D3_core_BB" | $GMX covar -s "$TPR_P" -f "$XTC" -n "$NDX" -o eigenval_tolA_d3.xvg -v eigenvec_tolA_d3.trr -av avg_tolA_d3.pdb -l covar_tolA_d3.log 2>/dev/null || true
    echo -e "TolA_D3_core_BB\nTolA_D3_core_BB" | $GMX anaeig -s "$TPR_P" -f "$XTC" -n "$NDX" -v eigenvec_tolA_d3.trr -first 1 -last 2 -2d 2dproject_tolA_d3.xvg -tu ns 2>/dev/null || true
    $GMX sham -f 2dproject_tolA_d3.xvg -ls fel_tolA_d3.xpm -tsham 300 -nlevels 100 2>/dev/null || true
fi

# 6. Hydrogen Bond Analysis (All Types)
echo ""
echo "[5/6] Running Hydrogen Bond Analyses (All Types)..."
if [ -f "$NDX" ]; then
    echo -e "TolA_Full\nBacteriocin" | $GMX hbond -s "$TPR_P" -f "$XTC" -n "$NDX" \
        -num hbond_tolA_bact_num.xvg -dist hbond_tolA_bact_dist.xvg -ang hbond_tolA_bact_ang.xvg \
        -hbn hbond_tolA_bact.ndx -hbm hbond_tolA_bact.xpm -tu ns 2>/dev/null || true

    echo -e "TolA_Full\nBacteriocin" | $GMX hbond -s "$TPR_P" -f "$XTC" -n "$NDX" -ac hbond_tolA_bact_ac.xvg -tu ns 2>/dev/null || true

    echo -e "TolA_D3_core\nBacteriocin" | $GMX hbond -s "$TPR_P" -f "$XTC" -n "$NDX" \
        -num hbond_d3_bact_num.xvg -dist hbond_d3_bact_dist.xvg -ang hbond_d3_bact_ang.xvg \
        -hbn hbond_d3_bact.ndx -hbm hbond_d3_bact.xpm -tu ns 2>/dev/null || true

    echo -e "TolA_D3_core\nTolA_D3_core" | $GMX hbond -s "$TPR_P" -f "$XTC" -n "$NDX" -num hbond_tolA_d3_intra_num.xvg -tu ns 2>/dev/null || true
    echo -e "Bacteriocin\nBacteriocin" | $GMX hbond -s "$TPR_P" -f "$XTC" -n "$NDX" -num hbond_bact_intra_num.xvg -tu ns 2>/dev/null || true
fi
echo -e "System\nSystem" | $GMX hbond -s "$TPR_P" -f "$XTC" -num hbond_protein_total_num.xvg -tu ns 2>/dev/null || true

# 7. Standard Trajectory Metrics
echo ""
echo "[6/6] Running Trajectory Metrics (RMSD, RMSF, Rg, SASA)..."
echo -e "Backbone\nBackbone" | $GMX rms -s "$TPR_P" -f "$XTC" -o rmsd_backbone_250ns.xvg -tu ns 2>/dev/null || \
echo -e "4\n4" | $GMX rms -s "$TPR_P" -f "$XTC" -o rmsd_backbone_250ns.xvg -tu ns

if [ -f "$NDX" ]; then
    echo -e "TolA_D3_core_BB\nTolA_D3_core_BB" | $GMX rms -s "$TPR_P" -f "$XTC" -n "$NDX" -o rmsd_tolA_d3_core_250ns.xvg -tu ns 2>/dev/null || true
    echo -e "Bacteriocin_BB\nBacteriocin_BB" | $GMX rms -s "$TPR_P" -f "$XTC" -n "$NDX" -o rmsd_bacteriocin_250ns.xvg -tu ns 2>/dev/null || true
    echo -e "Complex_D3_Bact_BB\nComplex_D3_Bact_BB" | $GMX rms -s "$TPR_P" -f "$XTC" -n "$NDX" -o rmsd_d3_bact_complex_250ns.xvg -tu ns 2>/dev/null || true
    echo -e "TolA_D3_core" | $GMX gyrate -s "$TPR_P" -f "$XTC" -n "$NDX" -o gyrate_tolA_d3_250ns.xvg -tu ns 2>/dev/null || true
fi

echo -e "C-alpha" | $GMX rmsf -s "$TPR_P" -f "$XTC" -o rmsf_residue_250ns.xvg -res 2>/dev/null || \
echo -e "3" | $GMX rmsf -s "$TPR_P" -f "$XTC" -o rmsf_residue_250ns.xvg -res

echo -e "System" | $GMX gyrate -s "$TPR_P" -f "$XTC" -o gyrate_250ns.xvg -tu ns 2>/dev/null || \
echo -e "0" | $GMX gyrate -s "$TPR_P" -f "$XTC" -o gyrate_250ns.xvg -tu ns

echo -e "System" | $GMX sasa -s "$TPR_P" -f "$XTC" -o sasa_250ns.xvg -tu ns 2>/dev/null || \
echo -e "0" | $GMX sasa -s "$TPR_P" -f "$XTC" -o sasa_250ns.xvg -tu ns

if [ -f "$EDR" ]; then
    echo -e "Temperature\n0" | $GMX energy -f "$EDR" -o temperature_250ns.xvg 2>/dev/null || true
    echo -e "Pressure\n0" | $GMX energy -f "$EDR" -o pressure_250ns.xvg 2>/dev/null || true
    echo -e "Potential\n0" | $GMX energy -f "$EDR" -o potential_250ns.xvg 2>/dev/null || true
fi

# 8. Package Results
echo ""
echo "=========================================================="
echo " Packaging analysis archive..."
echo "=========================================================="
tar -czvf md_250ns_analysis.tar.gz \
    *_250ns.xvg *complex*.xvg *tolA_d3*.xvg *bact*.xvg *.xpm complex_250ns.pdb 2>/dev/null

echo "=========================================================="
echo " [✓] DONE! md_250ns_analysis.tar.gz is ready for download!"
echo " File size: $(ls -lh md_250ns_analysis.tar.gz | awk '{print $5}')"
echo "=========================================================="
