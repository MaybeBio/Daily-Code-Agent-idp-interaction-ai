#!/usr/bin/env python3
import sys
import argparse
import MDAnalysis as mda
import numpy as np


def calculate_monomer_distance(topo_path, traj_path, output_path):
    # 1. Load the universe
    print(f"Loading {topo_path} and {traj_path}...")
    u = mda.Universe(topo_path, traj_path)

    # 2. Select the CA atoms for each monomer
    try:
        ca_monomer1 = u.select_atoms("segid 1 and name CA")
        ca_monomer2 = u.select_atoms("segid 2 and name CA")

        # Fallback if segids aren't used (e.g., trying chainID instead)
        if len(ca_monomer1) == 0 or len(ca_monomer2) == 0:
            ca_monomer1 = u.select_atoms("chainID A and name CA")
            ca_monomer2 = u.select_atoms("chainID B and name CA")

        if len(ca_monomer1) == 0 or len(ca_monomer2) == 0:
            raise ValueError(
                "Could not find CA atoms for two separate monomers. Check your selection strings."
            )

    except Exception as e:
        print(f"Selection Error: {e}")
        sys.exit(1)

    # 3. Create arrays to store data
    frames = []
    ca_distances = []

    print("Analyzing trajectory...")
    # 4. Iterate over the trajectory
    for ts in u.trajectory:
        frames.append(ts.frame)

        # Calculate the center of mass of the CA atoms for each monomer
        com1 = ca_monomer1.center_of_mass()
        com2 = ca_monomer2.center_of_mass()

        # Compute the Euclidean distance between the two center points
        dist = np.linalg.norm(com1 - com2)
        ca_distances.append(dist)

    # 5. Structure into a 2xN array
    # Row 1: Frame numbers, Row 2: Distances
    data_matrix = np.array([frames, ca_distances])

    # 6. Save to file
    np.savetxt(
        output_path, 
        data_matrix, 
        fmt=["%d", "%.4f"], 
        header="Row 1: Frame | Row 2: CA Center-of-Mass Distance (Å)"
    )
    print(f"Analysis complete. Matrix saved to {output_path}")


def main():
    # Set up the argument parser with descriptions
    parser = argparse.ArgumentParser(
        description="Calculate the distance between two monomers across a MD trajectory using MDAnalysis."
    )
    
    # Define required positional arguments
    parser.add_argument("-c", "--top", required=True, help="Path to the topology file (e.g., .prmtop, .psf, .gro, .pdb)")
    parser.add_argument("-p", "--traj", required=True, help="Path to the trajectory file (e.g., .dcd, .xtc, .trr)")
    parser.add_argument("-o", "--out", required=True, help="Path where the output 2xN text file will be saved")
    # Parse the command line arguments
    args = parser.parse_args()

    # Pass the arguments to our processing function
    calculate_monomer_distance(args.top, args.traj, args.out)


if __name__ == "__main__":
    main()