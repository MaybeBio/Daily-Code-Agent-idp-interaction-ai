import numpy as np
import pandas as pd
import mdtraj as md

from pathlib import Path
from Bio import SeqIO

CONTACT_CUTOFF = 1.0
SMOOTHING_WIDTH = 0.3
MIN_SEQUENCE_SEPARATION = 2
TOP_N = 20

MODELS = ["alpha_syn_compact", "alpha_syn_linear"]

record = next(SeqIO.parse("input/idr.fasta", "fasta"))
sequence = str(record.seq)
N = len(sequence)

if N != 140:
    raise ValueError(f"Expected 140 residues, found {N}")

pairs = np.array([
    (i, j)
    for i in range(N)
    for j in range(i + MIN_SEQUENCE_SEPARATION, N)
], dtype=int)

output_dir = Path("analysis")
output_dir.mkdir(exist_ok=True)

model_results = {}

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

    distances = md.compute_distances(
        traj,
        pairs,
        periodic=True
    )

    contact_weights = 0.5 - 0.5 * np.tanh(
        (distances - CONTACT_CUTOFF) / SMOOTHING_WIDTH
    )

    mean_weights = contact_weights.mean(axis=0)
    mean_distances = distances.mean(axis=0)

    occupancy = (distances < CONTACT_CUTOFF).mean(axis=0) * 100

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

    top_contacts = results.head(TOP_N)

    output_path = output_dir / f"{model}_top_contacts.csv"
    top_contacts.to_csv(output_path, index=False)

    print(f"Frames analyzed: {traj.n_frames}")
    print(f"Top {TOP_N} contacts saved: {output_path}")
    print(top_contacts.to_string(index=False))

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
    output_dir / "residue_contact_model_comparison.csv",
    index=False
)

print("\nCOMPARISON SAVED:")
print("analysis/residue_contact_model_comparison.csv")

print("\nTop 10 pairs with higher contact weight in compact model:")
print(comparison.head(10).to_string(index=False))

print("\nTop 10 pairs with higher contact weight in linear model:")
print(
    comparison.tail(10)
    .sort_values("weight_difference_compact_minus_linear")
    .to_string(index=False)
)

print("\nTOP RESIDUE CONTACT ANALYSIS COMPLETED")
