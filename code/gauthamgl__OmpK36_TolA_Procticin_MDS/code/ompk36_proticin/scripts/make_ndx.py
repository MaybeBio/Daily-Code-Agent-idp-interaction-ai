import MDAnalysis as mda
import os

u = mda.Universe('md_results_250ns/analysis/complex_membrane_0ps.pdb')
receptor = u.select_atoms("segid A or segid B or segid C")
ligand = u.select_atoms("segid D")
complex_prot = receptor + ligand

with open('mmpbsa_run/index.ndx', 'w') as f:
    f.write('[ Receptor ]\n')
    for i, idx in enumerate(receptor.indices + 1):
        f.write(f"{idx} ")
        if (i+1) % 15 == 0: f.write('\n')
    f.write('\n\n')

    f.write('[ Ligand ]\n')
    for i, idx in enumerate(ligand.indices + 1):
        f.write(f"{idx} ")
        if (i+1) % 15 == 0: f.write('\n')
    f.write('\n\n')

    f.write('[ Complex ]\n')
    for i, idx in enumerate(complex_prot.indices + 1):
        f.write(f"{idx} ")
        if (i+1) % 15 == 0: f.write('\n')
    f.write('\n\n')

print("Index file created.")
