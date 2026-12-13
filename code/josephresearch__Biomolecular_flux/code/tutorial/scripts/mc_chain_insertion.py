"""
Step 4 of the TRACE workflow: the re-insertion move run between production segments.

After each MD segment this script
  1. reads the last frame of the trajectory (unwrapped coordinates) and the bond list;
  2. locates the two interfaces of the host condensate by fitting a super-Gaussian to the
     host density profile along z (cavity bins excluded);
  3. finds every guest chain whose centre of mass is more than 10 Angstrom outside an
     interface (i.e. in the dilute phase = the sink);
  4. re-grows that chain as a self-avoiding walk inside the cavity (= the source), keeping
     its atom ids, molecule id and bonded order;
  5. writes updated_config.dat (input of the next segment), interface_location.pdf
     (sanity check of the interface fit) and appends "timestep<TAB>[mol ids]" to --logfile.

Guests are relocated, never created or deleted, so the number of particles is constant.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # tutorial root
from trace_sim import utils  # noqa: E402

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--trajectory", type=str, required=True, help="Dump with unwrapped coords (id mol type q xu yu zu)")
parser.add_argument("--configuration", type=str, required=True, help="LAMMPS data file (bond list is read from it)")
parser.add_argument("--logfile", type=str, required=True)
parser.add_argument("--cavity_bounds", type=float, nargs=2, required=True, metavar=("ZLO", "ZHI"))
parser.add_argument("--out", type=str, default="updated_config.dat")
args = parser.parse_args()

# Parameters of the insertion step
BIN_WIDTH = 10.0         # Angstrom, host density profile
DILUTE_BUFFER = 10.0     # Angstrom beyond the interface that counts as dilute phase
LATTICE_SPACING = 3.81   # Angstrom (Mpipi equilibrium bond length)
OVERLAP_CUTOFF = 7.31    # Angstrom (WF r_min = 1.19*sigma; average sigma = 6.14 Angstrom)
MAX_ATTEMPTS = 50000     # Monte Carlo attempts per chain

# .................................................................................
print(f"Reading the trajectory file: {args.trajectory}")
simulation_box, coords, timestep = utils.read_trajectory_last_frame(args.trajectory)
# coords = (atom_id, mol_id, atom_type, charge, xu, yu, zu)

print(f"Reading the configuration file: {args.configuration}\n")
num_atoms, num_bonds, bond_data = utils.read_config(args.configuration)[:3]
bonds = np.array(bond_data)  # (bond_id, bond_type, atom1, atom2)

#   Host: types 1-20 | Cavity: types 21-40 | Guest: types 41-60
mask_host = (coords[:, 2] >= 1) & (coords[:, 2] <= 20)
mask_cavity = (coords[:, 2] >= 21) & (coords[:, 2] <= 40)
mask_guest = (coords[:, 2] >= 41) & (coords[:, 2] <= 60)

# .................................................................................
# Interfaces of the host condensate on either side of the cavity
print("Determining the interface location on either side of the cavity.")
atom_positions_host_wrapped = utils.wrap_positions(coords[:, 4:][mask_host], simulation_box)
density_profile_host, bin_centers = utils.compute_number_density_profile(
    atom_positions_host_wrapped.reshape((1, -1, 3)), simulation_box, BIN_WIDTH)

mask = (bin_centers >= args.cavity_bounds[0]) & (bin_centers <= args.cavity_bounds[1])
bin_centers_new = bin_centers[~mask]
density_profile_host_new = density_profile_host[~mask]
left_interface_coord, right_interface_coord, fine_coords, fitted_profile = utils.find_interfaces(
    bin_centers_new, density_profile_host_new)
print(f"Left interface coordinate: z = {left_interface_coord}")
print(f"Right interface coordinate: z = {right_interface_coord}\n")

# Sanity-check plot of the fit
fig, ax = plt.subplots()
ax.plot(bin_centers, density_profile_host, marker="o", linestyle="", label="host (all bins)")
ax.plot(bin_centers_new, density_profile_host_new, marker="s", linestyle="", markerfacecolor="none",
        label="bins used in fit")
ax.plot(fine_coords, fitted_profile, linestyle="-", label="super-Gaussian fit")
ax.axvline(left_interface_coord, color="black", linestyle="--")
ax.axvline(right_interface_coord, color="black", linestyle="--")
ax.set_xlabel("z (Angstrom)")
ax.set_ylabel(r"Number density (1/Angstrom$^3$)")
ax.legend(frameon=False, fontsize="small")
fig.savefig("interface_location.pdf", dpi=300)
plt.close(fig)

# .................................................................................
# Move guests from the dilute phase (sink) into the cavity (source)
print("Checking if guest chains are in the dilute phase and inserting them in the cavity if they are.")
inserted_mol_ids = []
nguest_chains_dilute = 0

atom_positions_cavity_wrapped = utils.wrap_positions(coords[:, 4:][mask_cavity], simulation_box)
insertion_bounds = np.array([[simulation_box[0, 0], simulation_box[0, 1]],
                             [simulation_box[1, 0], simulation_box[1, 1]],
                             [args.cavity_bounds[0], args.cavity_bounds[1]]])

for umolid in np.unique(coords[:, 1]):
    mask = (coords[:, 1] == umolid)
    current_mol_atom_types = coords[mask, 2]

    if not np.all((current_mol_atom_types >= 41) & (current_mol_atom_types <= 60)):
        continue  # not a guest chain

    current_mol_positions = coords[mask, 4:]  # unwrapped; atom order may be jumbled
    masses = np.array(utils.extract_particle_masses(current_mol_atom_types))
    com = utils.compute_COM_position(current_mol_positions, masses).reshape((1, 3))
    com_wrapped = utils.wrap_positions(com, simulation_box)[0]

    if com_wrapped[2] < (left_interface_coord - DILUTE_BUFFER) or com_wrapped[2] > (right_interface_coord + DILUTE_BUFFER):
        print(f"Chain with mol_id:{int(umolid)} is in the dilute phase.")
        nguest_chains_dilute += 1

        # Overlaps are checked against guest and cavity beads (cavity walls keep host beads out)
        atom_positions_guest_wrapped = utils.wrap_positions(coords[:, 4:][mask_guest], simulation_box)
        existing_positions = np.vstack((atom_positions_guest_wrapped, atom_positions_cavity_wrapped))

        new_chain_position = utils.monte_carlo_insert_single_chain(insertion_bounds, existing_positions,
                                                                   current_mol_positions.shape[0],
                                                                   LATTICE_SPACING, OVERLAP_CUTOFF,
                                                                   simulation_box, MAX_ATTEMPTS)
        if len(new_chain_position) > 0:
            # Write the new positions following the bond order of the chain
            current_mol_atom_ids = coords[mask, 0]
            mask_bonds = np.isin(bonds[:, 2], current_mol_atom_ids) | np.isin(bonds[:, 3], current_mol_atom_ids)
            ordered_atom_ids = utils.determine_correct_atom_id_sequence(current_mol_atom_ids, bonds[mask_bonds][:, 2:])
            for i, atom_id in enumerate(ordered_atom_ids):
                index = np.where(coords[:, 0] == atom_id)[0][0]
                coords[index, 4:] = new_chain_position[i]
            inserted_mol_ids.append(int(umolid))

print("Monte Carlo chain insertion completed.")
print(f"Number of guest chains in the dilute phase: {nguest_chains_dilute}")
print(f"Number of chains inserted: {len(inserted_mol_ids)}")
print(f"Number of unsuccessful chain insertion attempts: {nguest_chains_dilute - len(inserted_mol_ids)}\n")

# .................................................................................
print(f"Writing the updated configuration file: {args.out}")
utils.write_config(args.out, simulation_box, coords, num_atoms, num_bonds, bond_data)

with open(args.logfile, "a+") as f:
    f.write(f"{timestep}\t{inserted_mol_ids}\n")
print(f"Saved the insertion information in {args.logfile}")
