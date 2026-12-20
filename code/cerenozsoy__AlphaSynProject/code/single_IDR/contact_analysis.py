import numpy as np
import pandas as pd
import mdtraj as md
import matplotlib.pyplot as plt

from pathlib import Path
from Bio import SeqIO

# Analysis settings based on CALVADOS analysis.py
CONTACT_CUTOFF = 1.0       # nm
SMOOTHING_WIDTH = 0.3      # nm
MIN_SEQUENCE_SEPARATION = 2

MODELS = ["alpha_syn_compact", "alpha_syn_linear"]

# Load protein sequence
record = next(SeqIO.parse("input/idr.fasta", "fasta"))
sequence = str(record.seq)
N = len(sequence)

if N != 140:
    raise ValueError(f"Expected 140 residues, found {N}")

# Region definitions (Python uses zero-based indexing)
regions = {
    "N_terminal_1_60": np.arange(0, 60),
    "NAC_61_95": np.arange(60, 95),
    "C_terminal_96_140": np.arange(95, 140),
}

# Prepare output directory
output_dir = Path("analysis")
output_dir.mkdir(exist_ok=True)

# All nonlocal residue pairs
pairs = np.array([
    (i, j)
    for i in range(N)
    for j in range(i + MIN_SEQUENCE_SEPARATION, N)
], dtype=int)

all_maps = {}
region_results = []

for model in MODELS:

    print("\nAnalyzing:", model)

    traj = md.load_dcd(
        f"{model}/{model}.dcd",
        top=f"{model}/top.pdb"
    )

    if traj.n_atoms != N:
        raise ValueError("Trajectory atom count does not match sequence.")

    if traj.unitcell_lengths is None:
        raise ValueError("Periodic box information is missing.")

    # Calculate minimum-image distances using periodic boundaries
    distances = md.compute_distances(
        traj,
        pairs,
        periodic=True
    )

    # CALVADOS smooth contact-map function
    contact_weights = 0.5 - 0.5 * np.tanh(
        (distances - CONTACT_CUTOFF) / SMOOTHING_WIDTH
    )

    # Average weights over all saved frames
    mean_weights = contact_weights.mean(axis=0)

    # Build symmetric contact matrix
    contact_map = np.zeros((N, N))

    contact_map[pairs[:, 0], pairs[:, 1]] = mean_weights
    contact_map[pairs[:, 1], pairs[:, 0]] = mean_weights

    all_maps[model] = contact_map

    labels = [
        f"{i+1}-{aa}" for i, aa in enumerate(sequence)
    ]

    # Save contact matrix
    matrix_df = pd.DataFrame(
        contact_map,
        index=labels,
        columns=labels
    )

    matrix_path = output_dir / f"{model}_contact_map.csv"
    matrix_df.to_csv(matrix_path)

    # Plot contact map
    fig, ax = plt.subplots(figsize=(8, 7))

    image = ax.imshow(
        contact_map,
        origin="lower",
        cmap="viridis",
        vmin=0,
        vmax=1,
        interpolation="nearest"
    )

    for boundary in [60, 95]:
        ax.axvline(boundary - 0.5, color="white", linewidth=0.8)
        ax.axhline(boundary - 0.5, color="white", linewidth=0.8)

    ax.set_xlabel("Residue index")
    ax.set_ylabel("Residue index")
    ax.set_title(f"{model}: Time-averaged contact map")

    ax.set_xticks([0, 29, 59, 94, 139])
    ax.set_xticklabels([1, 30, 60, 95, 140])

    ax.set_yticks([0, 29, 59, 94, 139])
    ax.set_yticklabels([1, 30, 60, 95, 140])

    fig.colorbar(
        image,
        ax=ax,
        label="Mean smooth contact weight"
    )

    fig.tight_layout()

    figure_path = output_dir / f"{model}_contact_map.png"
    fig.savefig(figure_path, dpi=300)
    plt.close(fig)

    # Calculate mean contact weights within and between regions
    for region1, indices1 in regions.items():

        for region2, indices2 in regions.items():

            if list(regions).index(region2) < list(regions).index(region1):
                continue

            mask = (
                np.isin(pairs[:, 0], indices1) &
                np.isin(pairs[:, 1], indices2)
            )

            selected_weights = mean_weights[mask]

            average = (
                float(selected_weights.mean())
                if selected_weights.size else np.nan
            )

            region_results.append({
                "model": model,
                "region_1": region1,
                "region_2": region2,
                "mean_contact_weight": average,
                "number_of_residue_pairs": int(mask.sum())
            })

    print("Frames:", traj.n_frames)
    print("Nonlocal pairs analyzed:", len(pairs))
    print("Contact map saved:", matrix_path)
    print("Figure saved:", figure_path)

# Save region-level results
region_df = pd.DataFrame(region_results)

region_df.to_csv(
    output_dir / "contact_region_summary.csv",
    index=False
)

# Combined comparison figure
fig, axes = plt.subplots(1, 2, figsize=(13, 6))

for ax, model in zip(axes, MODELS):

    image = ax.imshow(
        all_maps[model],
        origin="lower",
        cmap="viridis",
        vmin=0,
        vmax=1,
        interpolation="nearest"
    )

    for boundary in [60, 95]:
        ax.axvline(boundary - 0.5, color="white", linewidth=0.8)
        ax.axhline(boundary - 0.5, color="white", linewidth=0.8)

    ax.set_title(model)
    ax.set_xlabel("Residue index")
    ax.set_ylabel("Residue index")

fig.colorbar(
    image,
    ax=axes,
    label="Mean smooth contact weight",
    shrink=0.8
)

fig.suptitle("Alpha-synuclein contact-map comparison")
fig.tight_layout()

fig.savefig(
    output_dir / "contact_map_comparison.png",
    dpi=300
)

plt.close(fig)

print("\nCONTACT ANALYSIS COMPLETED")
print("Region summary:")
print(region_df.to_string(index=False))

print("\nAll outputs saved in:", output_dir)
