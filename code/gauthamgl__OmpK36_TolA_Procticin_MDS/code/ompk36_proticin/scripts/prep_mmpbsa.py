import MDAnalysis as mda
import os

print("Loading trajectory...")
u = mda.Universe('md_results_250ns/protein_traj_250ns.pdb')

print(f"Total frames: {u.trajectory.n_frames}")
# Last 100 ns -> from 150 to 250 ns. Frame index 150 to 250 (since 0 to 250 ns = 251 frames)
start_frame = 150
end_frame = 251

# Selections
complex_sel = u.select_atoms("all")
receptor_sel = u.select_atoms("segid A or segid B or segid C")
ligand_sel = u.select_atoms("segid D")

out_dir = 'mmpbsa_run'
os.makedirs(out_dir, exist_ok=True)

# 1. Save structure files (from the first frame of the sliced trajectory)
print("Saving structure files...")
u.trajectory[start_frame]
complex_sel.write(os.path.join(out_dir, 'complex.pdb'))
receptor_sel.write(os.path.join(out_dir, 'receptor.pdb'))
ligand_sel.write(os.path.join(out_dir, 'ligand.pdb'))

# 2. Save trajectories
print("Saving xtc trajectories...")
with mda.Writer(os.path.join(out_dir, 'complex.xtc'), complex_sel.n_atoms) as W:
    for ts in u.trajectory[start_frame:end_frame]:
        W.write(complex_sel)

with mda.Writer(os.path.join(out_dir, 'receptor.xtc'), receptor_sel.n_atoms) as W:
    for ts in u.trajectory[start_frame:end_frame]:
        W.write(receptor_sel)

with mda.Writer(os.path.join(out_dir, 'ligand.xtc'), ligand_sel.n_atoms) as W:
    for ts in u.trajectory[start_frame:end_frame]:
        W.write(ligand_sel)

print("Done slicing trajectory for MMPBSA!")
