"""
Helper functions used by the TRACE flux-simulation workflow.

These are the subset of functions from the original project utilities that are
needed to (1) insert guest chains into the cavity of a pre-equilibrated host
condensate, (2) locate the condensate interfaces and (3) re-insert guest chains
that reached the dilute phase back into the cavity.

Particle-type convention used throughout (60 LAMMPS atom types):

    Host chains   : types  1-20
    Cavity beads  : types 21-40
    Guest chains  : types 41-60

Within each block the amino-acid ids follow ``amino_acid_dict.json``.
"""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit

_AA_DICT_FILE = Path(__file__).resolve().parent / "amino_acid_dict.json"


def load_amino_acid_dict():
    """Return {one-letter code: {"id", "charge", "mass"}}."""
    with open(_AA_DICT_FILE, "r") as f:
        return json.load(f)


# ---------------------------------------------------------------------------
# Reading / writing LAMMPS files
# ---------------------------------------------------------------------------
def read_trajectory(file_name):
    '''
    Reads in the unwrapped coordinates from the last frame of a LAMMPS trajectory file.
    Expected dump columns: id mol type q xu yu zu

    Returns:
    1. Box bounds: [[x_min, x_max], [y_min, y_max], [z_min, z_max]]
    2. List of tuples (atom id, molecule id, type, charge, x, y, z)
    3. The highest molecule ID
    4. The timestep of the last frame
    '''
    coords = []
    box_bounds = []
    last_timestep_index = None
    last_timestep = None
    with open(file_name, 'r') as f:
        lines = f.readlines()

    # Find the last occurrence of "ITEM: TIMESTEP" which indicates the start of the last frame
    for i in range(len(lines)):
        if "ITEM: TIMESTEP" in lines[i]:
            last_timestep_index = i
            last_timestep = int(lines[i+1])

    if last_timestep_index is None:
        raise ValueError("No timestep found in the file.")

    # Read the box bounds from the last frame
    box_start_index = last_timestep_index + 5  # Skipping TIMESTEP, NUMBER OF ATOMS, and BOX BOUNDS headers
    for i in range(box_start_index, box_start_index + 3):
        bounds = [float(val) for val in lines[i].strip().split()]
        box_bounds.append(bounds)

    # Read atom data from the last frame
    atom_data_start = box_start_index + 3  # Start of the atom data
    reading_atoms = False
    highest_mol_id = 0

    for line in lines[atom_data_start:]:
        if "ITEM: ATOMS" in line:
            reading_atoms = True
            continue
        elif "ITEM:" in line:
            break  # Stop reading when another section starts
        elif reading_atoms:
            atom_data = line.strip().split()
            atom_number = int(atom_data[0])
            mol_id = int(atom_data[1])
            atom_type = int(atom_data[2])
            charge = float(atom_data[3])
            x = float(atom_data[4])
            y = float(atom_data[5])
            z = float(atom_data[6])

            coords.append((atom_number, mol_id, atom_type, charge, x, y, z))

            if mol_id > highest_mol_id:
                highest_mol_id = mol_id

    return box_bounds, coords, highest_mol_id, last_timestep


def read_trajectory_last_frame(file_name):
    """
    Efficiently reads the last frame of a LAMMPS trajectory file (dump columns: id mol type q xu yu zu).

    Returns:
    - box_sizes (3x2 array)
    - coords (N x 7 array): (atom_id, mol_id, atom_type, charge, xu, yu, zu)
    - last_timestep (int)
    """
    # First pass to determine the last frame and number of atoms
    last_timestep_position = None
    num_atoms = 0

    expect_num_atoms = False
    with open(file_name, 'r') as file:
        for idx, line in enumerate(file):
            if expect_num_atoms:
                num_atoms = int(line.strip())
                expect_num_atoms = False
            elif 'ITEM: TIMESTEP' in line:
                last_timestep_position = idx  # Line index of the last "ITEM: TIMESTEP"
            elif 'ITEM: NUMBER OF ATOMS' in line and num_atoms == 0:
                expect_num_atoms = True

    if last_timestep_position is None:
        raise ValueError("No timestep found in the file.")

    # Pre-allocate arrays for the last frame
    box_sizes = np.zeros((3, 2), dtype=float)
    coords = np.zeros((num_atoms, 7), dtype=float)
    last_timestep = None

    # Second pass to read the last frame
    with open(file_name, 'r') as file:
        for idx, line in enumerate(file):
            if idx < last_timestep_position:
                continue

            if 'ITEM: TIMESTEP' in line:
                last_timestep = int(next(file).strip())

            elif 'ITEM: BOX BOUNDS' in line:
                for i in range(3):
                    box_sizes[i] = list(map(float, next(file).strip().split()))

            elif 'ITEM: ATOMS' in line:
                for i in range(num_atoms):
                    atom_data = next(file).strip().split()
                    coords[i, 0] = int(atom_data[0])
                    coords[i, 1] = int(atom_data[1])
                    coords[i, 2] = int(atom_data[2])
                    coords[i, 3] = float(atom_data[3])
                    coords[i, 4] = float(atom_data[4])
                    coords[i, 5] = float(atom_data[5])
                    coords[i, 6] = float(atom_data[6])
                break  # Exit after reading the last frame's atom data

    return box_sizes, coords, last_timestep


def read_config(file_name):
    '''
    Reads a LAMMPS data file and extracts the number of atoms, number of bonds
    and the bond list (and angles, if present).

    Returns:
    - num_atoms, num_bonds, bonds                       (no angles in the file)
    - num_atoms, num_bonds, bonds, num_angles, angles   (angles present)
    Each bond is (bond ID, bond type, first atom ID, second atom ID).
    '''
    num_atoms = 0
    num_bonds = 0
    bonds = []
    in_bond_section = False
    num_angles = 0
    angles = []
    in_angle_section = False

    with open(file_name, 'r') as file:
        for line in file:
            line = line.strip()

            if 'atoms' in line and num_atoms == 0:
                num_atoms = int(line.split()[0])

            elif 'bonds' in line and num_bonds == 0:
                num_bonds = int(line.split()[0])

            elif 'angles' in line and num_angles == 0:
                num_angles = int(line.split()[0])

            elif 'Bonds' in line:
                in_bond_section = True
                continue  # Skip the "Bonds" header

            elif 'Angles' in line:
                in_angle_section = True
                in_bond_section = False
                continue

            if in_bond_section:
                if len(line.split()) != 4:
                    continue  # Blank line / end of bond section
                bond_id, bond_type, first_atom_id, second_atom_id = [int(x) for x in line.split()]
                bonds.append((bond_id, bond_type, first_atom_id, second_atom_id))

            if in_angle_section:
                if len(line.split()) != 5:
                    continue
                angles.append(tuple(int(x) for x in line.split()))

    if num_angles > 0:
        return num_atoms, num_bonds, bonds, num_angles, angles
    else:
        return num_atoms, num_bonds, bonds


def write_config(file_name, required_box_bounds, protein_coords, num_atoms, num_bonds, bond_data, angle_data=None):
    """
    Write a LAMMPS data file (atom_style full, 60 atom types).

    - required_box_bounds: [[xlo, xhi], [ylo, yhi], [zlo, zhi]]
    - protein_coords: iterable of (atom_id, mol_id, atom_type, atom_charge, x, y, z)
    - bond_data: iterable of (bond_id, bond_type, atom_1, atom_2)
    """
    aa_dict = load_amino_acid_dict()

    num_atom_types = 60  # Our setup requires 3*20 atom types

    if angle_data is not None:
        num_angles = len(angle_data)

    configFile = open(f'{file_name}', 'w')
    configFile.write('LAMMPS data file for TRACE flux simulation\n\n')

    # Overall data
    configFile.write(f'{num_atoms} atoms\n')
    configFile.write(f'{num_atom_types} atom types\n')
    configFile.write(f'{num_bonds} bonds\n')
    configFile.write('1 bond types\n')
    if angle_data is not None:
        configFile.write(f'{num_angles} angles\n')
        configFile.write('1 angle types\n\n')

    # Simulation box
    configFile.write('%5f   %5f  xlo xhi\n' % (required_box_bounds[0][0], required_box_bounds[0][1]))
    configFile.write('%5f   %5f  ylo yhi\n' % (required_box_bounds[1][0], required_box_bounds[1][1]))
    configFile.write('%5f   %5f  zlo zhi\n\n' % (required_box_bounds[2][0], required_box_bounds[2][1]))

    # Particle masses (host 1-20, cavity 21-40, guest 41-60)
    configFile.write('Masses\n\n')
    for offset in (0, 20, 40):
        for key, value in aa_dict.items():
            configFile.write(f"{value.get('id') + offset} {value.get('mass')}\n")

    # Particle positions
    configFile.write('\nAtoms\n\n')
    for atom_id, mol_id, atom_type, atom_charge, xcoord, ycoord, zcoord in protein_coords:
        configFile.write('%d %d %d %f %f %f %f\n' % (atom_id, mol_id, atom_type, atom_charge, xcoord, ycoord, zcoord))

    # Bond data
    configFile.write('\nBonds\n\n')
    for bond_id, bond_type, first_atom_id, second_atom_id in bond_data:
        configFile.write('%d %d %d %d\n' % (bond_id, bond_type, first_atom_id, second_atom_id))

    # Angle data
    if angle_data is not None:
        configFile.write('\nAngles\n\n')
        for angle_id, angle_type, atom1, atom2, atom3 in angle_data:
            configFile.write('%d %d %d %d %d\n' % (angle_id, angle_type, atom1, atom2, atom3))

    configFile.close()


# ---------------------------------------------------------------------------
# Building the initial configuration (guest chains inside the cavity)
# ---------------------------------------------------------------------------
def place_chains_in_confinement(seq, box_bounds, nchains):
    """
    Place nchains straight copies of `seq` on a lattice inside a box.

    Arguments:
    - seq (str): Sequence (one-letter amino-acid codes)
    - box_bounds (list): [[xlo, xhi], [ylo, yhi], [zlo, zhi]] of the confining box
    - nchains (int): Number of chains to place

    Returns:
    - position_data (list of tuples): (atom_id, mol_id, atom_type, atom_charge, x, y, z)
      with atom types in the range 1-20 (the caller shifts them)
    - bond_data (list of tuples): (bond_id, bond_type, atom_id_1, atom_id_2)
    """
    r0 = 3.81  # equilibrium bond length (Angstroms)
    seq_length = len(seq)*r0 + 1.0  # Approximate excluded length of chain with buffer
    Lx = box_bounds[0][1] - box_bounds[0][0]
    nx = int(Lx//seq_length)
    Ly = box_bounds[1][1] - box_bounds[1][0]
    ny = int(Ly//seq_length)
    Lz = box_bounds[2][1] - box_bounds[2][0]
    nz = int(Lz//seq_length)
    buffer = 5.0  # buffer distance between chains
    box_origin = [box_bounds[0][0], box_bounds[1][0], box_bounds[2][0]]
    lattice_points = []
    # Extend chains along x direction if the x dimension is largest
    if nx >= ny and nx >= nz:
        direction = "x"
        ny = int(Ly//buffer)
        nz = int(Lz//buffer)
        for j in range(ny):
            for k in range(nz):
                for i in range(nx):
                    x_pos = i*seq_length
                    y_pos = j*buffer
                    z_pos = k*buffer
                    if (0. <= x_pos <= Lx-seq_length) and (0. <= y_pos <= Ly-buffer) and (0. <= z_pos <= Lz-buffer):
                        lattice_points.append([box_origin[0]+x_pos, box_origin[1]+y_pos, box_origin[2]+z_pos])
    # Extend chains along y direction if the y dimension is largest
    elif ny >= nx and ny >= nz:
        direction = "y"
        nx = int(Lx//buffer)
        nz = int(Lz//buffer)
        for i in range(nx):
            for k in range(nz):
                for j in range(ny):
                    x_pos = i*buffer
                    y_pos = j*seq_length
                    z_pos = k*buffer
                    if (0. <= x_pos <= Lx-buffer) and (0. <= y_pos <= Ly-seq_length) and (0. <= z_pos <= Lz-buffer):
                        lattice_points.append([box_origin[0]+x_pos, box_origin[1]+y_pos, box_origin[2]+z_pos])
    # Extend chains along z direction if the z dimension is largest
    else:
        direction = "z"
        nx = int(Lx//buffer)
        ny = int(Ly//buffer)
        for i in range(nx):
            for j in range(ny):
                for k in range(nz):
                    x_pos = i*buffer
                    y_pos = j*buffer
                    z_pos = k*seq_length
                    if (0. <= x_pos <= Lx-buffer) and (0. <= y_pos <= Ly-buffer) and (0. <= z_pos <= Lz-seq_length):
                        lattice_points.append([box_origin[0]+x_pos, box_origin[1]+y_pos, box_origin[2]+z_pos])

    lattice_points = np.array(lattice_points)
    if nchains > len(lattice_points):
        raise ValueError(f"Cannot place {nchains} chains: only {len(lattice_points)} lattice sites fit in the cavity.")

    # Randomly choose nchains lattice points to place the chains
    random_indices = np.random.choice(np.arange(0, len(lattice_points)), nchains, replace=False)
    chosen_lattice_points = lattice_points[random_indices]

    aa_dict = load_amino_acid_dict()

    position_data = []
    atom_id_counter = 0
    for idx, pos in enumerate(chosen_lattice_points):
        mol_id = idx + 1
        xcoord, ycoord, zcoord = pos
        for aa in seq:
            atom_id_counter += 1
            atom_type = aa_dict[f"{aa}"]["id"]
            atom_charge = aa_dict[f"{aa}"]["charge"]
            position_data.append((atom_id_counter, mol_id, atom_type, atom_charge, xcoord, ycoord, zcoord))
            if direction == "x":
                xcoord += r0
            elif direction == "y":
                ycoord += r0
            else:
                zcoord += r0

    bond_data = []
    bond_id_counter = 0
    bond_type = 1
    for i in range(nchains):
        start_atom_id = i*len(seq)
        for j in range(1, len(seq)):
            bond_id_counter += 1
            first_atom_id = start_atom_id + j
            second_atom_id = first_atom_id + 1
            bond_data.append((bond_id_counter, bond_type, first_atom_id, second_atom_id))

    return position_data, bond_data


def add_unequilibrated_chains_to_cuboidal_cavity(simBox, system_coords, system_bond_data,
                                                 cavity_centre_wrapped, cavity_dimensions, seq, nchains,
                                                 outfile='config_with_peptides_inside_cavity.dat',
                                                 num_atom_types=60):
    """
    Add guest chains inside the cavity of a (host + cavity) system and write a LAMMPS data file.

    Arguments:
    - simBox (list): [[xlo, xhi], [ylo, yhi], [zlo, zhi]] of the new simulation box
    - system_coords (list of tuples): cavity + host atoms
                                      (atom_id, mol_id, atom_type, atom_charge, x, y, z)
    - system_bond_data (list of tuples): host bonds (bond_id, bond_type, atom_1, atom_2)
    - cavity_centre_wrapped (float): z coordinate of the cavity centre in the input system
    - cavity_dimensions (list): [[x0, x1], [y0, y1], [z0, z1]] of the cavity; z relative to its centre
    - seq (str): guest sequence
    - nchains (int): number of guest chains
    - outfile (str): name of the LAMMPS data file to write
    """
    aa_dict = load_amino_acid_dict()

    # Guests are placed 1 Angstrom away from the cavity boundaries
    cavity_box = [[cavity_dimensions[0][0] + 1., cavity_dimensions[0][1] - 1.],
                  [cavity_dimensions[1][0] + 1., cavity_dimensions[1][1] - 1.],
                  [cavity_dimensions[2][0] + 1., cavity_dimensions[2][1] - 1.]]
    cavity_peptides_coords, cavity_peptides_bond_data = place_chains_in_confinement(seq, cavity_box, nchains)

    configFile = open(outfile, 'w')
    configFile.write('LAMMPS data file with cuboidal cavity and chains inside cavity\n\n')

    num_atoms = len(system_coords) + len(cavity_peptides_coords)
    configFile.write(f'{num_atoms} atoms\n')
    configFile.write(f'{num_atom_types} atom types\n')

    num_bonds = len(system_bond_data) + len(cavity_peptides_bond_data)
    configFile.write(f'{num_bonds} bonds\n')
    configFile.write('1 bond types\n\n')

    configFile.write('%5f   %5f  xlo xhi\n' % (simBox[0][0], simBox[0][1]))
    configFile.write('%5f   %5f  ylo yhi\n' % (simBox[1][0], simBox[1][1]))
    configFile.write('%5f   %5f  zlo zhi\n\n' % (simBox[2][0], simBox[2][1]))

    # Masses: host 1-20, cavity 21-40, guests 41-60
    configFile.write('Masses\n\n')
    for offset in (0, 20, 40):
        for key, value in aa_dict.items():
            configFile.write(f"{value.get('id') + offset} {value.get('mass')}\n")

    configFile.write('\nAtoms\n\n')

    # Re-centre the cavity + host so that the cavity sits at the centre of the box along z
    Lz = simBox[2][1] - simBox[2][0]
    simBox_centre = simBox[2][0] + Lz/2.
    delta_z = simBox_centre - cavity_centre_wrapped
    for atom_id, mol_id, atom_type, atom_charge, xcoord, ycoord, zcoord in system_coords:
        configFile.write('%d %d %d  %f %f  %f  %f\n' % (atom_id, mol_id, atom_type, atom_charge, xcoord, ycoord, zcoord + delta_z))

    # Guest chains: shift atom ids, molecule ids and atom types (+40) to come after the host
    num_system_atoms = len(system_coords)
    highest_mol_id = max([t[1] for t in system_coords])
    for atom_id, mol_id, atom_type, atom_charge, xcoord, ycoord, zcoord in cavity_peptides_coords:
        configFile.write('%d %d %d  %f %f  %f  %f\n' % (atom_id + num_system_atoms,
                                                         mol_id + highest_mol_id,
                                                         atom_type + 40,
                                                         atom_charge, xcoord, ycoord, zcoord + simBox_centre))

    configFile.write('\nBonds\n\n')
    for bond_id, bond_type, first_atom_id, second_atom_id in system_bond_data:
        configFile.write('%d %d %d %d\n' % (bond_id, bond_type, first_atom_id, second_atom_id))

    highest_system_bond_id = max([t[0] for t in system_bond_data])
    for bond_id, bond_type, first_atom_id, second_atom_id in cavity_peptides_bond_data:
        configFile.write('%d %d %d %d\n' % (bond_id + highest_system_bond_id,
                                            bond_type,
                                            first_atom_id + num_system_atoms,
                                            second_atom_id + num_system_atoms))

    configFile.close()


# ---------------------------------------------------------------------------
# Geometry / analysis helpers used by the re-insertion step
# ---------------------------------------------------------------------------
def wrap_positions(positions, box_bounds):
    """Wrap (n, 3) positions into the periodic box [[xlo, xhi], [ylo, yhi], [zlo, zhi]]."""
    wrapped_positions = np.copy(positions)
    for dim in range(3):
        box_min, box_max = box_bounds[dim]
        box_length = box_max - box_min
        wrapped_positions[:, dim] = box_min + (wrapped_positions[:, dim] - box_min) % box_length
    return wrapped_positions


def is_integral_multiple(a, b, tolerance=1e-9):
    """Check if a is an integral multiple of b."""
    if b == 0:
        raise ValueError("The base number b cannot be zero.")
    remainder = a % b
    return abs(remainder) < tolerance or abs(remainder - b) < tolerance


def compute_number_density_profile(positions, simBox, bin_width):
    """
    Number-density profile along z, averaged over frames.

    NOTE: WRAPPED COORDINATES are expected.

    - positions (array): [#frames, #atoms, 3]
    - simBox (array): [[xmin, xmax], [ymin, ymax], [zmin, zmax]]
    - bin_width (float): must divide the box length along z
    """
    nframes = positions.shape[0]

    if not is_integral_multiple(simBox[2][1] - simBox[2][0], bin_width):
        raise ValueError("Box length along z-axis is not an integral multiple of bin_width.")

    nbins = int(round((simBox[2][1] - simBox[2][0]) / bin_width))
    density_profile = np.zeros((nframes, nbins))
    bin_width_recalculated = (simBox[2][1] - simBox[2][0])/nbins
    bin_volume = (simBox[0][1] - simBox[0][0]) * (simBox[1][1] - simBox[1][0]) * bin_width_recalculated
    for idx, frame_pos in enumerate(positions):
        hist_, bin_edges = np.histogram(frame_pos[:, 2], bins=nbins, range=(simBox[2][0], simBox[2][1]))
        density_profile[idx] = hist_/bin_volume
    density_profile = np.mean(density_profile, axis=0)
    bin_centers = (bin_edges[:-1] + bin_edges[1:])/2.

    return density_profile, bin_centers


def find_interfaces(coords, avg_profile):
    """
    Fit a super-Gaussian to a slab density profile and return the interface positions
    (extrema of the first derivative of the fit). The dense phase is assumed to be at
    the centre of the box. Data points are Gaussian-weighted towards the centre so the
    large dilute region does not dominate the fit.

    Returns: left_interface_coord, right_interface_coord, fine_coords, fitted_profile
    """
    x0 = np.mean(coords)
    sigma_weight = (np.max(coords) - np.min(coords)) / 4
    weights = np.exp(-(coords - x0)**2 / (2 * sigma_weight**2))
    sigma_ = 1 / weights
    sigma_ = np.clip(sigma_, 1e-8, None)

    super_gaussian = lambda x, A, x0, sigma, p: A*np.exp(-((x-x0)**2/(2.*sigma**2))**p)

    # Initial guess for [A, x0, sigma, p]
    A_guess = np.percentile(avg_profile, 95)
    x0_guess = np.mean(coords)
    half_max = A_guess / 2.
    indices = np.where(avg_profile >= half_max)[0]
    left_idx = indices[0]
    right_idx = indices[-1]
    std_guess = (coords[right_idx] - coords[left_idx]) / 2.

    initial_guess = [A_guess, x0_guess, std_guess, 5]

    popt, pcov = curve_fit(super_gaussian, coords, avg_profile, p0=initial_guess,
                           sigma=sigma_, absolute_sigma=True, maxfev=10000)

    fine_coords = np.linspace(min(coords), max(coords), num=1000)
    fitted_profile = super_gaussian(fine_coords, *popt)

    first_derivative = np.gradient(fitted_profile, fine_coords)
    left_interface_coord = fine_coords[np.argmax(first_derivative)]
    right_interface_coord = fine_coords[np.argmin(first_derivative)]

    return left_interface_coord, right_interface_coord, fine_coords, fitted_profile


def get_mass_by_id(amino_dict, id_to_find):
    for amino_acid, data in amino_dict.items():
        if data['id'] == id_to_find:
            return data['mass']
    return None


def extract_particle_masses(types):
    """Masses of particles given their LAMMPS types (1-60)."""
    amino_acid_dict = load_amino_acid_dict()
    masses = []
    for t in types:
        t = int(t) % 20  # 1-60 particle types map onto 20 amino acids
        if t == 0:
            t = 20
        masses.append(get_mass_by_id(amino_acid_dict, t))
    return masses


def compute_COM_position(positions, mass):
    """Centre of mass of one chain: positions (n, 3), mass (n,) -> (3,)."""
    total_mass = np.sum(mass)
    return np.sum(positions * mass[:, np.newaxis], axis=0) / total_mass


def minimum_image_distance(point, points_array, box_lengths):
    """Minimum-image distances between `point` (3,) and every row of `points_array` (n, 3)."""
    displacements = points_array - point
    displacements -= np.round(displacements / box_lengths) * box_lengths
    return np.linalg.norm(displacements, axis=1)


def monte_carlo_insert_single_chain(box_bounds, existing_positions, monomers_per_chain,
                                    lattice_spacing, overlap_cutoff, simulation_box,
                                    max_chain_tries):
    """
    Grow one chain as a self-avoiding walk (steps of `lattice_spacing` along +-x, +-y, +-z)
    inside `box_bounds`, rejecting any monomer closer than `overlap_cutoff` to an existing
    particle (minimum image). Retries up to `max_chain_tries` times.

    Returns the list of monomer positions, or [] if insertion failed.
    """
    directions = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]]) * lattice_spacing

    x_min, x_max = box_bounds[0]
    y_min, y_max = box_bounds[1]
    z_min, z_max = box_bounds[2]
    box_lengths = np.array([simulation_box[0][1]-simulation_box[0][0],
                            simulation_box[1][1]-simulation_box[1][0],
                            simulation_box[2][1]-simulation_box[2][0]])

    for _ in range(max_chain_tries):
        # Random starting position inside the insertion region
        start_position = np.array([
            np.random.uniform(x_min, x_max),
            np.random.uniform(y_min, y_max),
            np.random.uniform(z_min, z_max)
        ])

        if len(existing_positions) > 0:
            if np.any(minimum_image_distance(start_position, existing_positions, box_lengths) < overlap_cutoff):
                continue

        chain = [start_position]  # unwrapped coordinates

        for __ in range(monomers_per_chain - 1):
            monomer_added = False
            np.random.shuffle(directions)

            for displacement in directions:
                new_monomer = chain[-1] + displacement

                # Periodic in x and y only (the cavity walls bound z)
                new_monomer_wrapped = np.array([
                    (new_monomer[0] - x_min) % (x_max - x_min) + x_min,
                    (new_monomer[1] - y_min) % (y_max - y_min) + y_min,
                    new_monomer[2]
                ])

                chain_wrapped = wrap_positions(np.array(chain), simulation_box)
                if len(chain) > 1:
                    all_positions = np.vstack([existing_positions, chain_wrapped[:-1]])
                else:
                    all_positions = existing_positions
                if np.all(minimum_image_distance(new_monomer_wrapped, all_positions, box_lengths) >= overlap_cutoff):
                    chain.append(new_monomer)
                    monomer_added = True
                    break

            if not monomer_added:
                break  # Failed to add monomer, restart the chain insertion

        if len(chain) == monomers_per_chain:
            return chain

    print("Failed to insert a polymer chain after max attempts.")
    return []


def determine_correct_atom_id_sequence(atom_ids, bond_data):
    """
    Order the atom ids of a linear chain from one end to the other using its bonds.

    - atom_ids: atom IDs belonging to the chain
    - bond_data: [atom1, atom2] pairs
    """
    connections = {}
    for atom1, atom2 in bond_data:
        connections.setdefault(atom1, []).append(atom2)
        connections.setdefault(atom2, []).append(atom1)

    terminal_atoms = [atom for atom in atom_ids if len(connections.get(atom, [])) == 1]
    if len(terminal_atoms) != 2:
        raise ValueError("Expected a linear chain with 2 terminal atoms, found " + str(len(terminal_atoms)))

    current = terminal_atoms[0]
    ordered_atoms = [int(current)]
    visited = {current}

    while len(ordered_atoms) < len(atom_ids):
        for neighbor in connections[current]:
            if neighbor not in visited:
                current = neighbor
                ordered_atoms.append(int(current))
                visited.add(current)
                break

    return np.array(ordered_atoms)
