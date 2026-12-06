#!/usr/bin/env bash
# run_all.sh - repeat the whole p53 Martini 3 workflow (steps 4-8).
#
# Before running:
#   conda activate martini
#   put p53_af.pdb and the Martini 3 .itp files in the folder you run this from
#
# Usage (from your working folder):
#   bash /path/to/p53-martini/scripts/run_all.sh
#
# Set NT to the number of CPU cores to use (default 4).

set -e                                   # stop at the first error
NT=${NT:-4}
REPO="$(cd "$(dirname "$0")/.." && pwd)"
MDP="$REPO/mdp"

echo "== Step 4: coarse-graining p53 with martinize2 =="
martinize2 -f p53_af.pdb -x p53_cg.pdb -o topol.top -name p53 \
  -ff martini3001 -dssp -p backbone \
  -elastic -ef 700 -el 0.5 -eu 0.9 -eunit 94:292,325:356 \
  -id-regions 1:93 293:324 357:393 \
  -water-bias -water-bias-eps idr:0.5

echo "== Step 5: solvating with insane =="
insane -f p53_cg.pdb -o system.gro -p insane.top -pbc cubic -d 3 -sol W -salt 0.15
sed -i 's/NA+/NA /g; s/CL-/CL /g' system.gro

cat > system.top << 'EOF'
#include "martini_v3.0.0.itp"
#include "virtual_sites_atomtypes.itp"
#include "virtual_sites_nonbond_params.itp"
#include "martini_v3.0.0_ions_v1.itp"
#include "martini_v3.0.0_solvents_v1.itp"
#include "p53_0.itp"

[ system ]
p53 in water

[ molecules ]
p53_0      1
EOF
grep -E "^(W|NA\+|CL-) " insane.top | sed 's/NA+/NA /; s/CL-/CL /' >> system.top

echo "== Step 6: energy minimisation =="
gmx grompp -f "$MDP/em.mdp" -c system.gro -p system.top -o em.tpr
gmx mdrun -deffnm em -v -nt "$NT"

echo "== Step 7: equilibration (1 ns) =="
gmx grompp -f "$MDP/eq.mdp" -c em.gro -r em.gro -p system.top -o eq.tpr
gmx mdrun -deffnm eq -v -nt "$NT"

echo "== Step 8: production (100 ns) =="
gmx grompp -f "$MDP/md.mdp" -c eq.gro -t eq.cpt -p system.top -o md.tpr
gmx mdrun -deffnm md -v -nt "$NT"

echo "== Done. Output: md.gro, md.xtc =="
