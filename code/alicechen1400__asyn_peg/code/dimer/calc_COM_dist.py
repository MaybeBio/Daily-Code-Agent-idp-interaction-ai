#!/usr/bin/env python3
"""
com_distance.py

Calculate the distance between the centers of mass (COM) of two proteins
in a two-protein system over a trajectory, using MDAnalysis.

Usage:
    python com_distance.py -s topology.pdb -f trajectory.xtc -o output.dat \
        --sel1 "protein and segid A" --sel2 "protein and segid B" \
        --start 0 --stop 1000 --stride 1

Output:
    A plain-text file with two whitespace-separated columns:
        frame_number    COM distance
    One line per analyzed frame.

Notes on selections:
    By default, the script assumes the two proteins can be distinguished
    by MDAnalysis' automatic per-chain "protein" segmentation, and it will
    try to auto-split a single "protein" selection into two groups by
    segid/chainID if --sel1/--sel2 are not provided. For most systems,
    it is safer and more robust to explicitly provide selections with
    --sel1 and --sel2 (e.g. "protein and chainID A" and
    "protein and chainID B", or "protein and segid PROA").
"""

import argparse
import sys
import MDAnalysis as mda
import numpy as np

def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Calculate the distance between the centers of mass (COM) of "
            "two proteins in a two-protein system across a trajectory."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "-c", "--top", required=True,
        help="Topology file (e.g. .pdb, .gro, .psf, .prmtop, .tpr, etc.)",
    )
    parser.add_argument(
        "-p", "--traj", required=True,
        help="Trajectory file (e.g. .xtc, .dcd, .trr, .nc, etc.)",
    )
    parser.add_argument(
        "-o", "--output", default="com_distance.dat",
        help="Output file path for the frame/distance array.",
    )
    parser.add_argument(
        "--sel1", default=None,
        help=(
            "MDAnalysis selection string for protein 1. If omitted, the "
            "script will try to auto-detect two proteins from the "
            "topology (by segid/chainID) within the 'protein' selection."
        ),
    )
    parser.add_argument(
        "--sel2", default=None,
        help=(
            "MDAnalysis selection string for protein 2. If omitted, the "
            "script will try to auto-detect two proteins from the "
            "topology (by segid/chainID) within the 'protein' selection."
        ),
    )
    parser.add_argument(
        "--start", type=int, default=None,
        help="First frame index to analyze (0-based, inclusive). Default: first frame.",
    )
    parser.add_argument(
        "--stop", type=int, default=None,
        help="Last frame index to analyze (0-based, exclusive). Default: last frame.",
    )
    parser.add_argument(
        "--stride", type=int, default=1,
        help="Step between frames (every Nth frame).",
    )
    parser.add_argument(
        "--unwrap", action="store_true",
        help=(
            "Unwrap atom coordinates before computing COM (useful for "
            "systems with periodic boundary conditions where a protein "
            "may be split across the box)."
        ),
    )

    return parser.parse_args()


def auto_split_proteins(universe):
    """
    Attempt to automatically identify two protein groups when --sel1/--sel2
    are not provided. Tries splitting by segid first, then by chainID.
    Raises a RuntimeError with guidance if this cannot be done unambiguously.
    """
    protein = universe.select_atoms("protein")
    if protein.n_atoms == 0:
        raise RuntimeError(
            "No atoms matched the 'protein' selection. Please provide "
            "explicit --sel1 and --sel2 selections."
        )

    # Try segid first
    for attr in ("segids", "chainIDs"):
        if hasattr(protein, attr):
            values = sorted(set(getattr(protein, attr)))
            if len(values) == 2:
                key = "segid" if attr == "segids" else "chainID"
                sel1 = protein.select_atoms(f"{key} {values[0]}")
                sel2 = protein.select_atoms(f"{key} {values[1]}")
                print(
                    f"Auto-detected two proteins using '{key}': "
                    f"{values[0]} ({sel1.n_atoms} atoms), "
                    f"{values[1]} ({sel2.n_atoms} atoms)"
                )
                return sel1, sel2

    raise RuntimeError(
        "Could not automatically split the system into exactly two "
        "proteins by segid or chainID. Please provide explicit "
        "--sel1 and --sel2 selections (e.g. "
        "--sel1 \"protein and chainID A\" --sel2 \"protein and chainID B\")."
    )


def main():
    args = parse_args()

    print(f"Loading topology: {args.top}")
    print(f"Loading trajectory: {args.traj}")
    u = mda.Universe(args.top, args.traj)

    if args.sel1 and args.sel2:
        protein1 = u.select_atoms(args.sel1)
        protein2 = u.select_atoms(args.sel2)
        if protein1.n_atoms == 0:
            sys.exit(f"ERROR: --sel1 selection matched 0 atoms: '{args.sel1}'")
        if protein2.n_atoms == 0:
            sys.exit(f"ERROR: --sel2 selection matched 0 atoms: '{args.sel2}'")
    elif args.sel1 or args.sel2:
        sys.exit("ERROR: Please provide both --sel1 and --sel2, or neither.")
    else:
        protein1, protein2 = auto_split_proteins(u)

    print(f"Protein 1: {protein1.n_atoms} atoms")
    print(f"Protein 2: {protein2.n_atoms} atoms")

    n_frames_total = len(u.trajectory)
    frame_range = range(*slice(args.start, args.stop, args.stride).indices(n_frames_total))

    results = []
    for ts in u.trajectory[args.start:args.stop:args.stride]:
        if args.unwrap:
            protein1.unwrap()
            protein2.unwrap()
        com1 = protein1.center_of_mass()
        com2 = protein2.center_of_mass()
        dist = np.linalg.norm(com1 - com2)
        results.append((ts.frame, dist))

    if not results:
        sys.exit("ERROR: No frames were processed. Check --start/--stop/--stride values.")

    results = np.array(results)

    header = "frame COM_distance"
    np.savetxt(args.output, results, fmt=["%d", "%.6f"], header=header)

    print(f"Processed {len(results)} frames.")
    print(f"Results written to: {args.output}")


if __name__ == "__main__":
    main()