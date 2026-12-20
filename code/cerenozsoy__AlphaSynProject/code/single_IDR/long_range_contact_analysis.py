import numpy as np
import pandas as pd
import mdtraj as md

from pathlib import Path
from Bio import SeqIO

# Analysis settings
CONTACT_CUTOFF = 1.0
SMOOTHING_WIDTH = 0.3
MIN_SEQUENCE_SEPARATION = 5
TOP_N = 20

MODELS = ["alpha_syn_compact", "alpha_syn_linear"]

# Load sequence
record = next(SeqIO.parse("input/idr.fasta", "fasta"))
sequence = str(record.seq)
N = len(sequence)

if N != 140:
    raise ValueError(f"Expected 140 residues, found {N}")

# Define protein regions (zero-based indexing)
regions = {
    "N_terminal_1_60": np.arange(0, 60),
    "NAC_61_95": np.arange(60, 95),
    "C_terminal_96_140": np.arange(95, 140),
}

# Generate nonlocal residue pairs
pairs = np.array([
    (i, j)
    for i in range(N)
    for j in range(i + MIN_SEQUENCE_SEPARATION, N)
], dtype=int)

output_dir = Path("analysis")
output_dir.mkdir(exist_ok=True)

model_results = {}
region_results = []

for model in MODELS:
    print(f"\nAnalyzing: {model}")

    traj = md.load_dcd(
        f"{model}/{model}.dcd",
        top=f"{model}/top.pdb"
    )

    if traj.n_atoms != N:
        raise ValueError("Trajectory atom count does not match sequence.")

    if traj.unitcell_lengths is None:
        raise ValueError("Periodic box information is missing.")

    # Calculate distances using periodic boundary conditions
    distances = md.compute_distances(
        traj,
        pairs,
        periodic=True
    )

    # Calculate smooth contact weights
    contact_weights = 0.5 - 0.5 * np.tanh(
        (distances - CONTACT_CUTOFF) / SMOOTHING_WIDTH
    )

    mean_weights = contact_weights.mean(axis=0)
    mean_distances = distances.mean(axis=0)
    occupancy = (distances < CONTACT_CUTOFF).mean(axis=0) * 100

    # Create residue-pair table
    results = pd.DataFrame({
        "residue_1": pairs[:, 0] + 1,
        "amino_acid_1": [sequence[i] for i in pairs[:, 0]],
        "residue_2": pairs[:, 1] + 1,
        "amino_acid_2": [sequence[j] for j in pairs[:, 1]],
        "sequence_separation": pairs[:, 1] - pairs[:, 0],
        "mean_contact_weight": mean_weights,
        "contact_occupancy_percent": occupancy,
        "mean_distance_nm": mean_distances
    })

    results = results.sort_values(
        "mean_contact_weight",
        ascending=False
    ).reset_index(drop=True)

    model_results[model] = results

    # Save all long-range residue pairs
    results.to_csv(
        output_dir / f"{model}_long_range_contacts_all.csv",
        index=False
    )

    # Save top 20 long-range contacts
    top_contacts = results.head(TOP_N)

    top_contacts.to_csv(
        output_dir / f"{model}_long_range_top20.csv",
        index=False
    )

    print(f"Frames analyzed: {traj.n_frames}")
    print(f"Long-range pairs analyzed: {len(pairs)}")
    print(f"Top {TOP_N} contacts:")
    print(top_contacts.to_string(index=False))

    # Calculate mean contact weights between protein regions
    for region1, indices1 in regions.items():
        for region2, indices2 in regions.items():

            if list(regions).index(region2) < list(regions).index(region1):
                continue

            mask = (
                np.isin(pairs[:, 0], indices1) &
                np.isin(pairs[:, 1], indices2)
            )

            selected_weights = mean_weights[mask]

            region_results.append({
                "model": model,
                "region_1": region1,
                "region_2": region2,
                "mean_contact_weight": (
                    float(selected_weights.mean())
                    if selected_weights.size else np.nan
                ),
                "number_of_residue_pairs": int(mask.sum())
            })

# Save region-level comparison
region_df = pd.DataFrame(region_results)

region_df.to_csv(
    output_dir / "long_range_region_summary.csv",
    index=False
)

# Compare all residue pairs between the two models
comparison = model_results[MODELS[0]].merge(
    model_results[MODELS[1]],
    on=[
        "residue_1",
        "amino_acid_1",
        "residue_2",
        "amino_acid_2",
        "sequence_separation"
    ],
    suffixes=("_compact", "_linear")
)

comparison["weight_difference_compact_minus_linear"] = (
    comparison["mean_contact_weight_compact"]
    - comparison["mean_contact_weight_linear"]
)

comparison = comparison.sort_values(
    "weight_difference_compact_minus_linear",
    ascending=False
)

comparison.to_csv(
    output_dir / "long_range_model_comparison.csv",
    index=False
)

print("\nREGION SUMMARY:")
print(region_df.to_string(index=False))

print("\nTOP 10 PAIRS STRONGER IN COMPACT:")
print(comparison.head(10).to_string(index=False))

print("\nTOP 10 PAIRS STRONGER IN LINEAR:")
print(
    comparison.tail(10)
    .sort_values("weight_difference_compact_minus_linear")
    .to_string(index=False)
)

print("\nLONG-RANGE CONTACT ANALYSIS COMPLETED")
print("All results saved in:", output_dir)
