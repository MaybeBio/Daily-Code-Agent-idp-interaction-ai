#!/bin/bash
# run_md_clean.sh
# ---------------------------------------------------------
# Clean MD setup for FULL-LENGTH TolA + Bacteriocin
# This script ensures a large enough box to prevent PBC artifacts.
# ---------------------------------------------------------

set -e

echo "=========================================================="
echo " Starting Clean MD Setup for Full-Length Complex"
echo "=========================================================="

# 1. Source GROMACS
GMX="${GMX:-$(command -v gmx || true)}"
if [ -z "$GMX" ]; then echo "ERROR: gmx not found in PATH"; exit 1; fi

# 2. Convert PDB to GROMACS format
# We use -ignh to ignore existing hydrogens and let pdb2gmx rebuild them properly
echo "1" | "$GMX" pdb2gmx -f complex.pdb -o conf.gro -water tip3p -ff charmm27 -ignh

# 3. Define the Simulation Box
# CRITICAL: -d 1.5 ensures a minimum of 1.5 nm distance between protein and box edge
# We use a dodecahedron (dod) to minimize the water volume for this very long protein.
"$GMX" editconf -f conf.gro -o box.gro -c -d 1.5 -bt dodecahedron

# 4. Solvate the Box
"$GMX" solvate -cp box.gro -cs spc216.gro -o box_sol.gro -p topol.top

# 5. Add Ions (Neutralize and add 0.15 M NaCl)
# Create a quick ions.mdp if it doesn't exist
cat <<EOF > ions.mdp
integrator  = steep
emtol       = 1000.0
emstep      = 0.01
nsteps      = 50000
nstlist     = 1
cutoff-scheme = Verlet
ns_type     = grid
coulombtype = PME
rcoulomb    = 1.0
rvdw        = 1.0
pbc         = xyz
EOF

"$GMX" grompp -f ions.mdp -c box_sol.gro -p topol.top -o ION.tpr -maxwarn 1
echo "13" | "$GMX" genion -s ION.tpr -o box_sol_ion.gro -p topol.top -pname NA -nname CL -neutral -conc 0.15

# 6. Energy Minimization (EM)
cat <<EOF > EM.mdp
integrator  = steep
emtol       = 1000.0
emstep      = 0.01
nsteps      = 50000
nstlist     = 1
cutoff-scheme = Verlet
ns_type     = grid
coulombtype = PME
rcoulomb    = 1.0
rvdw        = 1.0
pbc         = xyz
EOF

"$GMX" grompp -f EM.mdp -c box_sol_ion.gro -p topol.top -o EM.tpr -maxwarn 1
"$GMX" mdrun -v -deffnm EM -ntmpi 1 -ntomp 16

# 7. NVT Equilibration
cat <<EOF > NVT.mdp
title                   = NVT equilibration
define                  = -DPOSRES
integrator              = md
nsteps                  = 50000     ; 2 * 50000 = 100 ps
dt                      = 0.002
nstxout                 = 500
nstvout                 = 500
nstenergy               = 500
nstlog                  = 500
continuation            = no
constraint_algorithm    = lincs
constraints             = h-bonds
lincs_iter              = 1
lincs_order             = 4
cutoff-scheme           = Verlet
ns_type                 = grid
nstlist                 = 10
rcoulomb                = 1.0
rvdw                    = 1.0
coulombtype             = PME
pme_order               = 4
fourierspacing          = 0.16
tcoupl                  = V-rescale
tc-grps                 = Protein Non-Protein
tau_t                   = 0.1     0.1
ref_t                   = 300     300
pcoupl                  = no
pbc                     = xyz
gen_vel                 = yes
gen_temp                = 300
gen_seed                = -1
EOF

"$GMX" grompp -f NVT.mdp -c EM.gro -r EM.gro -p topol.top -o NVT.tpr -maxwarn 1
"$GMX" mdrun -v -deffnm NVT -ntmpi 1 -ntomp 16

# 8. NPT Equilibration
cat <<EOF > NPT.mdp
title                   = NPT equilibration
define                  = -DPOSRES
integrator              = md
nsteps                  = 50000     ; 2 * 50000 = 100 ps
dt                      = 0.002
nstxout                 = 500
nstvout                 = 500
nstenergy               = 500
nstlog                  = 500
continuation            = yes
constraint_algorithm    = lincs
constraints             = h-bonds
lincs_iter              = 1
lincs_order             = 4
cutoff-scheme           = Verlet
ns_type                 = grid
nstlist                 = 10
rcoulomb                = 1.0
rvdw                    = 1.0
coulombtype             = PME
pme_order               = 4
fourierspacing          = 0.16
tcoupl                  = V-rescale
tc-grps                 = Protein Non-Protein
tau_t                   = 0.1     0.1
ref_t                   = 300     300
pcoupl                  = Parrinello-Rahman
pcoupltype              = isotropic
tau_p                   = 2.0
ref_p                   = 1.0
compressibility         = 4.5e-5
pbc                     = xyz
gen_vel                 = no
EOF

"$GMX" grompp -f NPT.mdp -c NVT.gro -r NVT.gro -t NVT.cpt -p topol.top -o NPT.tpr -maxwarn 1
"$GMX" mdrun -v -deffnm NPT -ntmpi 1 -ntomp 16

# 9. Production MD (Setup, but don't run automatically to save time, user can run via nohup)
cat <<EOF > MD.mdp
title                   = Production MD
integrator              = md
nsteps                  = 125000000  ; 250 ns
dt                      = 0.002
nstxout                 = 0          ; suppress heavy .trr writing
nstvout                 = 0
nstfout                 = 0
nstxout-compressed      = 5000       ; write .xtc every 10 ps
nstenergy               = 5000
nstlog                  = 5000
continuation            = yes
constraint_algorithm    = lincs
constraints             = h-bonds
lincs_iter              = 1
lincs_order             = 4
cutoff-scheme           = Verlet
ns_type                 = grid
nstlist                 = 10
rcoulomb                = 1.0
rvdw                    = 1.0
coulombtype             = PME
pme_order               = 4
fourierspacing          = 0.16
tcoupl                  = V-rescale
tc-grps                 = Protein Non-Protein
tau_t                   = 0.1     0.1
ref_t                   = 300     300
pcoupl                  = Parrinello-Rahman
pcoupltype              = isotropic
tau_p                   = 2.0
ref_p                   = 1.0
compressibility         = 4.5e-5
pbc                     = xyz
gen_vel                 = no
EOF

"$GMX" grompp -f MD.mdp -c NPT.gro -t NPT.cpt -p topol.top -o MD.tpr -maxwarn 1

echo "=========================================================="
echo " Setup complete! Ready for production MD."
echo " To run production MD in background, run:"
echo " nohup "$GMX" mdrun -v -deffnm MD -ntmpi 1 -ntomp 16 > md_run_clean.log 2>&1 &"
echo "=========================================================="
