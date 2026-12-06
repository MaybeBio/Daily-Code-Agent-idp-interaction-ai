import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

data = pd.read_csv("initial_trajectory_comparison.csv")

models = {
    "alpha_syn_compact": "Compact",
    "alpha_syn_linear": "Linear"
}

# Radius of gyration
plt.figure(figsize=(9, 5))

for model, label in models.items():
    subset = data[data["model"] == model].sort_values("time_ps")
    plt.plot(subset["time_ps"], subset["Rg_nm"],
             marker="o", label=label)

plt.xlabel("Simulation time (ps)")
plt.ylabel("Radius of gyration (nm)")
plt.title("Alpha-synuclein: Radius of Gyration")
plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()
plt.savefig("analysis/rg_vs_time.png", dpi=300)
plt.close()

# End-to-end distance
plt.figure(figsize=(9, 5))

for model, label in models.items():
    subset = data[data["model"] == model].sort_values("time_ps")
    plt.plot(subset["time_ps"], subset["end_to_end_nm"],
             marker="o", label=label)

plt.xlabel("Simulation time (ps)")
plt.ylabel("End-to-end distance (nm)")
plt.title("Alpha-synuclein: End-to-end Distance")
plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()
plt.savefig("analysis/end_to_end_vs_time.png", dpi=300)
plt.close()

print("Both comparison graphs were saved successfully.")
print("Files:")
print("analysis/rg_vs_time.png")
print("analysis/end_to_end_vs_time.png")
