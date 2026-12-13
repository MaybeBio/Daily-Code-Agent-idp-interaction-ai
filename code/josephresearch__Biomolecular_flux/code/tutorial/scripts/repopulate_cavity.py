"""
Step 3 of the TRACE workflow (run once, after equilibration).

Reads the last frame of the equilibration trajectory and
  (1) moves every guest chain found in the dilute phase back into the cavity;
  (2) if fewer than --target_num_guest_chains guest chains are then inside the
      cavity, inserts additional copies of the guest chain into the cavity.

Output: equilibrated_config_after_repopulation.dat (copy it to updated_config.dat
to start the production loop) and one line appended to --logfile.

Algorithm for locating the dilute phase: the host density profile along z (cavity
bins excluded) is fitted with a super-Gaussian; a guest whose centre of mass lies
more than 10 Angstrom outside either interface is in the dilute phase.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # tutorial root
from trace_sim import utils  # noqa: E402

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--trajectory", type=str, required=True, help="Dump with unwrapped coords (id mol type q xu yu zu)")
parser.add_argument("--configuration", type=str, required=True, help="LAMMPS data file (bond list is read from it)")
parser.add_argument("--target_num_guest_chains", type=int, required=True)
parser.add_argument("--logfile", type=str, required=True)
parser.add_argument("--cavity_bounds", type=float, nargs=2, required=True, metavar=("ZLO", "ZHI"))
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
left_interface_coord, right_interface_coord, _, _ = utils.find_interfaces(bin_centers[~mask],
                                                                           density_profile_host[~mask])
print(f"Left interface coordinate: z = {left_interface_coord}")
print(f"Right interface coordinate: z = {right_interface_coord}\n")

# .................................................................................
# Move guests from the dilute phase into the cavity
print("Checking if guest chains are in the dilute phase and inserting them in the cavity if they are.")
inserted_mol_ids = []
nguest_chains_dilute = 0
final_nguest_cavity = 0
chain_length = None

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
    chain_length = current_mol_positions.shape[0]
    masses = np.array(utils.extract_particle_masses(current_mol_atom_types))
    com = utils.compute_COM_position(current_mol_positions, masses).reshape((1, 3))
    com_wrapped = utils.wrap_positions(com, simulation_box)[0]

    if com_wrapped[2] < (left_interface_coord - DILUTE_BUFFER) or com_wrapped[2] > (right_interface_coord + DILUTE_BUFFER):
        nguest_chains_dilute += 1

        # Overlaps are checked against guest and cavity beads (cavity walls keep host beads out)
        atom_positions_guest_wrapped = utils.wrap_positions(coords[:, 4:][mask_guest], simulation_box)
        existing_positions = np.vstack((atom_positions_guest_wrapped, atom_positions_cavity_wrapped))

        new_chain_position = utils.monte_carlo_insert_single_chain(insertion_bounds, existing_positions,
                                                                   chain_length, LATTICE_SPACING,
                                                                   OVERLAP_CUTOFF, simulation_box, MAX_ATTEMPTS)
        if len(new_chain_position) > 0:
            # Write the new positions following the bond order of the chain
            current_mol_atom_ids = coords[mask, 0]
            mask_bonds = np.isin(bonds[:, 2], current_mol_atom_ids) | np.isin(bonds[:, 3], current_mol_atom_ids)
            ordered_atom_ids = utils.determine_correct_atom_id_sequence(current_mol_atom_ids, bonds[mask_bonds][:, 2:])
            for i, atom_id in enumerate(ordered_atom_ids):
                index = np.where(coords[:, 0] == atom_id)[0][0]
                coords[index, 4:] = new_chain_position[i]
            inserted_mol_ids.append(int(umolid))
            final_nguest_cavity += 1

    elif args.cavity_bounds[0] <= com_wrapped[2] <= args.cavity_bounds[1]:
        final_nguest_cavity += 1

print("Monte Carlo chain insertion completed.")
print(f"Number of guest chains in the dilute phase: {nguest_chains_dilute}")
print(f"Number of chains inserted: {len(inserted_mol_ids)}")
print(f"Number of unsuccessful chain insertion attempts: {nguest_chains_dilute - len(inserted_mol_ids)}")
print(f"Number of guest chains now inside the cavity: {final_nguest_cavity}\n")

# .................................................................................
# Top up the cavity to the target number of guest chains
if final_nguest_cavity < args.target_num_guest_chains:
    num_additional_chains = args.target_num_guest_chains - final_nguest_cavity
    print(f"Adding {num_additional_chains} additional guest chains to the cavity.\n")

    # New chains copy the atom types of the last molecule, which must be a guest chain
    last_mol_id = np.max(coords[:, 1])
    last_mol_atom_types = coords[coords[:, 1] == last_mol_id, 2]
    if not np.all((last_mol_atom_types >= 41) & (last_mol_atom_types <= 60)):
        raise ValueError("Last molecule is not a guest chain (expected). Please check the input files.")

    for _ in range(num_additional_chains):
        mask_guest = (coords[:, 2] >= 41) & (coords[:, 2] <= 60)
        atom_positions_guest_wrapped = utils.wrap_positions(coords[:, 4:][mask_guest], simulation_box)
        existing_positions = np.vstack((atom_positions_guest_wrapped, atom_positions_cavity_wrapped))

        new_chain_position = utils.monte_carlo_insert_single_chain(insertion_bounds, existing_positions,
                                                                   chain_length, LATTICE_SPACING,
                                                                   OVERLAP_CUTOFF, simulation_box, MAX_ATTEMPTS)
        if len(new_chain_position) > 0:
            new_mol_id = np.max(coords[:, 1]) + 1
            new_atom_ids = np.arange(np.max(coords[:, 0]) + 1, np.max(coords[:, 0]) + 1 + chain_length)

            new_bond_data = np.zeros((chain_length - 1, 4), dtype=int)
            new_bond_data[:, 0] = np.arange(np.max(bonds[:, 0]) + 1, np.max(bonds[:, 0]) + chain_length)
            new_bond_data[:, 1] = 1
            new_bond_data[:, 2] = new_atom_ids[:-1]
            new_bond_data[:, 3] = new_atom_ids[1:]

            new_coords = np.zeros((chain_length, 7))
            new_coords[:, 0] = new_atom_ids
            new_coords[:, 1] = new_mol_id
            new_coords[:, 2] = last_mol_atom_types
            new_coords[:, 3] = 0.0  # charges are reset by the force-field file
            new_coords[:, 4:] = new_chain_position

            coords = np.vstack((coords, new_coords))
            bonds = np.vstack((bonds, new_bond_data))

# .................................................................................
outfile = "equilibrated_config_after_repopulation.dat"
print(f"Writing the updated configuration file: {outfile}")
utils.write_config(outfile, simulation_box, coords, coords.shape[0], bonds.shape[0], bonds)

with open(args.logfile, "a+") as f:
    f.write(f"{timestep}\t{inserted_mol_ids}\n")
print(f"Saved the insertion information in {args.logfile}")
