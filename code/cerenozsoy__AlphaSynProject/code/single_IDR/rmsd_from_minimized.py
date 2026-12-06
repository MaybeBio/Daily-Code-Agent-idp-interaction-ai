import mdtraj as md
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from openmm import app, unit
from pathlib import Path

results = []

for model in ["alpha_syn_compact", "alpha_syn_linear"]:

    # Load the simulation trajectory
    traj = md.load_dcd(
        f"{model}/{model}.dcd",
        top=f"{model}/top.pdb"
    )

    # Load the minimized starting structure using OpenMM
    pdb = app.PDBFile(f"{model}/minimized_tight.pdb")

    topology = md.Topology.from_openmm(pdb.topology)

    coordinates = np.asarray(
        pdb.positions.value_in_unit(unit.nanometer)
    )

    reference = md.Trajectory(
        xyz=coordinates[None, :, :],
        topology=topology
    )

    # RMSD relative to the minimized starting structure
    rmsd = md.rmsd(traj, reference)

    times = np.arange(1, traj.n_frames + 1) * 70.0

    for t, value in zip(times, rmsd):
        results.append({
            "time_ps": t,
            "model": model,
            "RMSD_nm": value
        })

    print("\nModel:", model)
    print("Average RMSD:", round(float(rmsd.mean()), 3), "nm")
    print("Maximum RMSD:", round(float(rmsd.max()), 3), "nm")
    print("Final RMSD:", round(float(rmsd[-1]), 3), "nm")

df = pd.DataFrame(results)

Path("analysis").mkdir(exist_ok=True)

df.to_csv(
    "analysis/rmsd_from_minimized.csv",
    index=False
)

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
plt.title("Alpha-synuclein RMSD from Minimized Structure")
plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()
plt.savefig("analysis/rmsd_from_minimized.png", dpi=300)
plt.close()

print("\nMinimized-reference RMSD analysis completed.")
