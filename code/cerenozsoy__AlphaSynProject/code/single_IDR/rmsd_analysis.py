import mdtraj as md
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from pathlib import Path

models = ["alpha_syn_compact", "alpha_syn_linear"]
results = []

for model in models:

    traj = md.load_dcd(
        f"{model}/{model}.dcd",
        top=f"{model}/top.pdb"
    )

    # Compare every frame with the first saved frame.
    # MDTraj performs structural alignment before calculating RMSD.
    rmsd = md.rmsd(traj, traj, frame=0)

    times = np.arange(1, traj.n_frames + 1) * 70.0

    for time, value in zip(times, rmsd):
        results.append({
            "time_ps": time,
            "model": model,
            "RMSD_nm": value
        })

    print("\nModel:", model)
    print("Average RMSD:", round(float(rmsd.mean()), 3), "nm")
    print("Maximum RMSD:", round(float(rmsd.max()), 3), "nm")
    print("Final RMSD:", round(float(rmsd[-1]), 3), "nm")

df = pd.DataFrame(results)

Path("analysis").mkdir(exist_ok=True)

df.to_csv("analysis/rmsd_comparison.csv", index=False)

plt.figure(figsize=(9, 5))

for model, label in [
    ("alpha_syn_compact", "Compact"),
    ("alpha_syn_linear", "Linear")
]:
    subset = df[df["model"] == model]
    plt.plot(
        subset["time_ps"],
        subset["RMSD_nm"],
        marker="o",
        label=label
    )

plt.xlabel("Simulation time (ps)")
plt.ylabel("RMSD (nm)")
plt.title("Alpha-synuclein: RMSD Comparison")
plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()

plt.savefig("analysis/rmsd_vs_time.png", dpi=300)
plt.close()

print("\nRMSD analysis completed.")
print("Saved: analysis/rmsd_comparison.csv")
print("Saved: analysis/rmsd_vs_time.png")

print("\nReference: First saved DCD frame (70 ps).")
