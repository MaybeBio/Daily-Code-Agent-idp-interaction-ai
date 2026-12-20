
from pathlib import Path

import mdtraj as md
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# --------------------------------------------------
# 1. ANALİZ AYARLARI
# --------------------------------------------------

CONTACT_CUTOFF = 1.0
SMOOTHING_WIDTH = 0.3
MIN_SEQUENCE_SEPARATION = 5

FRAME_INTERVAL_PS = 70.0

MODELS = [
    "alpha_syn_compact",
    "alpha_syn_linear",
]

REGIONS = {
    "N": (1, 60),
    "NAC": (61, 95),
    "C": (96, 140),
}


# --------------------------------------------------
# 2. DOSYA YOLLARINI BUL
# --------------------------------------------------

def find_file(filename):
    matches = list(Path(".").rglob(filename))

    if len(matches) == 0:
        raise FileNotFoundError(
            f"{filename} dosyası bulunamadı."
        )

    if len(matches) > 1:
        raise RuntimeError(
            f"{filename} için birden fazla dosya bulundu:\n"
            + "\n".join(str(p) for p in matches)
            + "\nDosya yollarını kontrol et."
        )

    return matches[0]


# --------------------------------------------------
# 3. AMİNO ASİT ÇİFTLERİNİ OLUŞTUR
# --------------------------------------------------

def make_pairs(n_residues):

    pairs = []

    for i in range(n_residues):
        for j in range(i + 1, n_residues):

            if j - i >= MIN_SEQUENCE_SEPARATION:
                pairs.append((i, j))

    return np.array(pairs, dtype=int)


# --------------------------------------------------
# 4. TEMAS AĞIRLIĞI
# --------------------------------------------------

def contact_weights(distances):

    return 0.5 - 0.5 * np.tanh(
        (distances - CONTACT_CUTOFF)
        / SMOOTHING_WIDTH
    )


# --------------------------------------------------
# 5. BÖLGE İNDEKSLERİ
# --------------------------------------------------

def get_region_indices():

    indices = {}

    for name, (start, end) in REGIONS.items():

        # Python indeksleri 0'dan başlar.
        indices[name] = np.arange(start - 1, end)

    return indices


# --------------------------------------------------
# 6. MODELLERİ ANALİZ ET
# --------------------------------------------------

all_results = []

region_indices = get_region_indices()

region_pairs = [
    ("N", "NAC"),
    ("N", "C"),
    ("NAC", "C"),
]

for model in MODELS:

    print(f"\nAnalyzing: {model}")

    trajectory_file = find_file(f"{model}.dcd")

    # Topoloji dosyasını aynı klasörde ara.
    topology_file = (
        trajectory_file.parent / "minimized_tight.pdb"
    )

    if not topology_file.exists():
        topology_file = find_file("minimized_tight.pdb")

    print("Trajectory:", trajectory_file)
    print("Topology:", topology_file)

    traj = md.load(
        str(trajectory_file),
        top=str(topology_file)
    )

    n_residues = traj.n_atoms

    if n_residues != 140:
        raise ValueError(
            f"Beklenen 140 bead, bulunan: {n_residues}"
        )

    pairs = make_pairs(n_residues)

    print("Frames:", traj.n_frames)
    print("Residue pairs:", len(pairs))

    distances = md.compute_distances(
        traj,
        pairs,
        periodic=True
    )

    weights = contact_weights(distances)

    # Her kare için zaman değerleri.
    times = (
        np.arange(1, traj.n_frames + 1)
        * FRAME_INTERVAL_PS
    )

    # Bölge çiftlerini analiz et.
    for region1, region2 in region_pairs:

        idx1 = region_indices[region1]
        idx2 = region_indices[region2]

        mask = (
            np.isin(pairs[:, 0], idx1)
            & np.isin(pairs[:, 1], idx2)
        )

        selected_distances = distances[:, mask]
        selected_weights = weights[:, mask]

        for frame in range(traj.n_frames):

            mean_weight = np.mean(
                selected_weights[frame]
            )

            contact_occupancy = (
                np.mean(
                    selected_distances[frame]
                    < CONTACT_CUTOFF
                ) * 100
            )

            all_results.append({
                "model": model,
                "time_ps": times[frame],
                "region_pair": f"{region1}-{region2}",
                "mean_contact_weight": mean_weight,
                "contact_percentage": contact_occupancy,
                "number_of_pairs": int(mask.sum()),
            })


# --------------------------------------------------
# 7. SONUÇLARI CSV OLARAK KAYDET
# --------------------------------------------------

output_dir = Path("analysis")
output_dir.mkdir(exist_ok=True)

df = pd.DataFrame(all_results)

csv_file = output_dir / "time_dependent_region_contacts.csv"

df.to_csv(csv_file, index=False)

print("\nResults saved:", csv_file)


# --------------------------------------------------
# 8. GRAFİKLERİ OLUŞTUR
# --------------------------------------------------

for region_pair in ["N-NAC", "N-C", "NAC-C"]:

    subset = df[
        df["region_pair"] == region_pair
    ]

    fig, axes = plt.subplots(
        2, 1,
        figsize=(9, 8),
        sharex=True
    )

    for model in MODELS:

        model_data = subset[
            subset["model"] == model
        ]

        axes[0].plot(
            model_data["time_ps"],
            model_data["mean_contact_weight"],
            marker="o",
            label=model
        )

        axes[1].plot(
            model_data["time_ps"],
            model_data["contact_percentage"],
            marker="o",
            label=model
        )

    axes[0].set_ylabel("Mean contact weight")
    axes[0].set_title(
        f"{region_pair}: Mean contact weight"
    )
    axes[0].legend()
    axes[0].grid(alpha=0.3)

    axes[1].set_xlabel("Simulation time (ps)")
    axes[1].set_ylabel("Contacts below 1.0 nm (%)")
    axes[1].set_title(
        f"{region_pair}: Contact percentage"
    )
    axes[1].legend()
    axes[1].grid(alpha=0.3)

    plt.tight_layout()

    figure_file = (
        output_dir
        / f"time_dependent_{region_pair.replace('-', '_')}.png"
    )

    plt.savefig(figure_file, dpi=300)
    plt.close()

    print("Figure saved:", figure_file)


print("\nTime-dependent region contact analysis completed.")

