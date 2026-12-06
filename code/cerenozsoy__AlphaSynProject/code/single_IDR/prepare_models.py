import os
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from calvados.cfg import Config, Components

# Current project directory
cwd = Path.cwd()
input_dir = cwd / "input"

# Input files
fasta_file = input_dir / "idr.fasta"
residues_file = input_dir / "residues_CALVADOS2.csv"

# Check input files
if not fasta_file.exists() or not residues_file.exists():
    raise FileNotFoundError("Required input files were not found.")

records = list(SeqIO.parse(str(fasta_file), "fasta"))

if len(records) != 1:
    raise ValueError("Expected exactly one protein sequence.")

protein = records[0]

if protein.id != "alpha_synuclein_WT" or len(protein.seq) != 140:
    raise ValueError("Protein ID or sequence length is incorrect.")

residues = pd.read_csv(residues_file)
missing = set(str(protein.seq)) - set(residues["one"].astype(str))

if missing:
    raise ValueError(f"Missing residue parameters: {sorted(missing)}")

# Reference box size for 140 residues
N = len(protein.seq)
L = 0.76 * (N - 1) + 4

# Initial technical test settings
N_save = 7000
N_frames = 10

simulation_settings = {
    "box": [L, L, L],
    "temp": 310.0,
    "ionic": 0.049,
    "pH": 7.4,
    "topol": "center",
    "wfreq": N_save,
    "steps": N_frames * N_save,
    "platform": "CPU",
    "friction_coeff": 0.01,
    "restart": "checkpoint",
    "frestart": "restart.chk",
    "verbose": True,
}

# Custom runner for the linear protein model
linear_runner = '''from argparse import ArgumentParser
from calvados import components, sim

class LinearProtein(components.Protein):
    comp_setup = "linear"

components.COMPONENT_REGISTRY["protein"] = LinearProtein

if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--path", nargs="?", default=".", type=str)
    parser.add_argument("--config", nargs="?", default="config.yaml", type=str)
    parser.add_argument("--components", nargs="?", default="components.yaml", type=str)

    args = parser.parse_args()

    sim.run(
        path=args.path,
        fconfig=args.config,
        fcomponents=args.components
    )
'''

models = [
    ("alpha_syn_compact", "compact"),
    ("alpha_syn_linear", "linear"),
]

for sysname, setup in models:
    model_path = cwd / sysname
    model_path.mkdir(exist_ok=True)

    config = Config(
        sysname=sysname,
        **simulation_settings,
    )
    config.write(str(model_path), name="config.yaml")

    components = Components(
        molecule_type="protein",
        nmol=1,
        restraint=False,
        charge_termini="both",
        fresidues=str(residues_file),
        ffasta=str(fasta_file),
    )
    components.add(name=protein.id)
    components.write(str(model_path), name="components.yaml")

    if setup == "linear":
        (model_path / "run.py").write_text(linear_runner)

    print(f"Prepared: {sysname}")
    print(f"Starting geometry: {setup}")

print("\nBoth simulation setups have been prepared.")
print(f"Box size: {L:.2f} nm")
print(f"Test duration: {N_frames * N_save * 0.01 / 1000:.2f} ns")
