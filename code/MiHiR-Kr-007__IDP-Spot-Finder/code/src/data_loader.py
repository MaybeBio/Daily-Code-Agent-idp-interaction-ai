import pandas as pd
import numpy as np
import os
import re

ATOMIC_MASSES = {
    'H': 1.008, 'C': 12.011, 'N': 14.007, 'O': 15.999, 'S': 32.06
}

# Loads an entire PDB file into a Pandas DataFrame.
def load_pdb_to_dataframe(file_path):

    atoms = []

    if not os.path.exists(file_path):
        print(f"Error: Could not find file at {file_path}")
        return pd.DataFrame()

    with open(file_path, 'r') as f:
        for line in f:
            if line.startswith("ATOM"):
                atom_name = line[12:16].strip()
                resname = line[17:20].strip()
                try:
                    resid = int(line[22:26])
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                    atoms.append([atom_name, resname, resid, x, y, z])
                except ValueError:
                    continue

    df = pd.DataFrame(atoms, columns=["atom_name", "resname", "resid", "x", "y", "z"])
    return df

# Extracts the chemical element name from an atom record.
def _extract_element(name: str) -> str:

    cleaned = re.sub(r'[^A-Za-z]', '', name)
    if not cleaned: return ""
    element = cleaned[0]
    if len(cleaned) > 1 and cleaned[1].islower():
        element += cleaned[1]
    return element

# Calculates the mass center for each amino acid residue.
def compute_weighted_centroids(atom_df):

    if atom_df.empty: return pd.DataFrame()

    atom_df['element'] = atom_df['atom_name'].apply(_extract_element)
    atom_df['mass'] = atom_df['element'].map(ATOMIC_MASSES).fillna(12.011)

    atom_df['wx'] = atom_df['mass'] * atom_df['x']
    atom_df['wy'] = atom_df['mass'] * atom_df['y']
    atom_df['wz'] = atom_df['mass'] * atom_df['z']

    grouped = atom_df.groupby('resid')
    summed = grouped[['wx', 'wy', 'wz', 'mass']].sum()

    centroids = pd.DataFrame()
    centroids['x'] = summed['wx'] / summed['mass']
    centroids['y'] = summed['wy'] / summed['mass']
    centroids['z'] = summed['wz'] / summed['mass']

    resnames = grouped['resname'].first()
    centroids = centroids.join(resnames).reset_index()

    return centroids

if __name__ == "__main__":
    print("Station 1: data_loader.py is ready with Mass-Weighted Centroids!")
