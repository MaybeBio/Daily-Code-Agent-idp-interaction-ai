#!/usr/bin/env bash
# run_reps.sh - repeat runs of WT and K120R with new random starting velocities.
# Reuses each system's minimised structure (em.gro) and topology, then runs
# equilibration (gen_vel = yes, random seed) and a 100 ns production run.
# Usage: nohup bash run_reps.sh > run_reps.log 2>&1 &
set -e
for SYS in p53 p53_K120R; do
  NEW=~/${SYS}_rep2
  mkdir -p $NEW && cd $NEW
  cp ~/$SYS/{em.gro,system.top,p53_0.itp,virtual_sites_atomtypes.itp,virtual_sites_nonbond_params.itp,martini_v3.0.0.itp,martini_v3.0.0_ions_v1.itp,martini_v3.0.0_solvents_v1.itp,eq.mdp,md.mdp} .
  gmx grompp -f eq.mdp -c em.gro -r em.gro -p system.top -o eq.tpr
  gmx mdrun -deffnm eq
  gmx grompp -f md.mdp -c eq.gro -t eq.cpt -p system.top -o md.tpr
  gmx mdrun -deffnm md
done
