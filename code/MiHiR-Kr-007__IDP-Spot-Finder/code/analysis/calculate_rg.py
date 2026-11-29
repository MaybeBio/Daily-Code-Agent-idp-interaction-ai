import os
import pandas as pd
import numpy as np
from tqdm import tqdm
import sys

sys.path.append(os.path.dirname(os.path.abspath(__file__)))

from src.data_loader_main import stream_pdb_frames, compute_weighted_centroids

INPUT_FILE = "data/processed/newData.pdb"
OUTPUT_FILE = "outputs/radius_of_gyration.csv"

# Calculates the physical spread (Radius of Gyration) of the given points.
def calculate_rg_from_centroids(centroids):

    coords = centroids[['x', 'y', 'z']].values

    com = coords.mean(axis=0)

    sq_distances = np.sum((coords - com)**2, axis=1)

    rg = np.sqrt(np.mean(sq_distances))
    return rg

# Main execution function to run the script.
def main():
    print("🧬 Starting Fast Radius of Gyration Calculation...")
    print(f"Input: {INPUT_FILE}")
    print(f"Output: {OUTPUT_FILE}")

    if not os.path.exists(INPUT_FILE):
        print(f"Error: {INPUT_FILE} not found!")
        return

    frame_generator = stream_pdb_frames(INPUT_FILE)
    rg_data = []

    for frame_idx, df_atoms in tqdm(frame_generator, desc="Processing Frames"):
        if df_atoms.empty:
            continue

        df_centroids = compute_weighted_centroids(df_atoms)
        if df_centroids.empty:
            continue

        rg = calculate_rg_from_centroids(df_centroids)
        rg_data.append({"Frame": frame_idx, "Rg": rg})

    df_rg = pd.DataFrame(rg_data)
    os.makedirs(os.path.dirname(OUTPUT_FILE), exist_ok=True)
    df_rg.to_csv(OUTPUT_FILE, index=False)

    print(f"\n✅ Done! Radius of Gyration data saved to: {OUTPUT_FILE}")
    print("You can now plot this CSV in a notebook to show the protein's structural breathing over time.")

if __name__ == "__main__":
    main()
