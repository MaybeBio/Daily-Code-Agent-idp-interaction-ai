"""
Step 1 of the TRACE workflow: place guest chains inside the empty cavity of a
pre-equilibrated host condensate and write a LAMMPS data file.

Inputs
    --host_config : LAMMPS data file of the (cavity + host) system   -> bond list
    --host_traj   : LAMMPS dump of the same system (id mol type q xu yu zu);
                    the LAST frame is used for the coordinates
Output
    --out (default: initial_config.dat)

The guest chains are laid out as straight rods on a lattice inside the cavity,
1 Angstrom away from the cavity walls. They relax during equilibration.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # tutorial root
from trace_sim import utils  # noqa: E402

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--host_config", required=True, help="LAMMPS data file: cavity + host condensate")
parser.add_argument("--host_traj", required=True, help="LAMMPS dump of cavity + host (last frame is used)")
parser.add_argument("--guest_seq", required=True, help="Guest sequence, one-letter codes, e.g. GGGGGGGGGG")
parser.add_argument("--nguests", type=int, required=True, help="Number of guest chains to insert")
parser.add_argument("--box", nargs=6, type=float, default=[0., 200., 0., 200., 0., 2000.],
                    metavar=("XLO", "XHI", "YLO", "YHI", "ZLO", "ZHI"),
                    help="Simulation box (default: 0 200 0 200 0 2000)")
parser.add_argument("--cavity_width", type=float, default=100.0,
                    help="Width of the cavity along z in Angstrom (distance between the two walls; default 100)")
parser.add_argument("--seed", type=int, default=None, help="Random seed for chain placement (optional)")
parser.add_argument("--out", default="initial_config.dat", help="Output LAMMPS data file")
args = parser.parse_args()

if args.seed is not None:
    np.random.seed(args.seed)

simBox = [[args.box[0], args.box[1]], [args.box[2], args.box[3]], [args.box[4], args.box[5]]]

# Coordinates (last frame) and bonds of the cavity + host system
_, system_coords, _, _ = utils.read_trajectory(args.host_traj)
_, _, system_bonds = utils.read_config(args.host_config)[:3]

# The cavity of the input system sits at the centre of the box along z
cavity_centre = simBox[2][0] + (simBox[2][1] - simBox[2][0]) / 2.
# Cavity spans the whole box in x and y; along z it is given relative to its centre
cavity_dimensions = [[0., simBox[0][1] - simBox[0][0]],
                     [0., simBox[1][1] - simBox[1][0]],
                     [-args.cavity_width / 2., args.cavity_width / 2.]]

utils.add_unequilibrated_chains_to_cuboidal_cavity(simBox, system_coords, system_bonds,
                                                   cavity_centre, cavity_dimensions,
                                                   args.guest_seq, args.nguests,
                                                   outfile=args.out)

n_atoms = len(system_coords) + args.nguests * len(args.guest_seq)
n_bonds = len(system_bonds) + args.nguests * (len(args.guest_seq) - 1)
print(f"Wrote {args.out}: {n_atoms} atoms, {n_bonds} bonds "
      f"({args.nguests} x {args.guest_seq} guests added to the cavity)")
