from pathlib import Path

import numpy as np
import yaml

from calvados import components as comp_module
from calvados import sim as sim_module


class LinearProtein(comp_module.Protein):
    comp_setup = "linear"


def inspect_model(model_name, mode):
    model_path = Path(model_name)

    if mode == "linear":
        comp_module.COMPONENT_REGISTRY["protein"] = LinearProtein
    else:
        comp_module.COMPONENT_REGISTRY["protein"] = comp_module.Protein

    with open(model_path / "config.yaml") as f:
        config = yaml.safe_load(f)

    with open(model_path / "components.yaml") as f:
        components = yaml.safe_load(f)

    mysim = sim_module.Sim(
        str(model_path),
        config,
        components
    )

    # Only build the system. Do not start molecular dynamics.
    mysim.build_system()

    protein = mysim.components[0]
    coordinates = np.asarray(mysim.pos, dtype=float)
    span = coordinates.max(axis=0) - coordinates.min(axis=0)

    print("\nMODEL:", model_name)
    print("Protein class:", protein.__class__.__name__)
    print("Starting geometry:", protein.comp_setup)
    print("Bead count:", len(coordinates))
    print("Coordinate shape:", coordinates.shape)
    print("Coordinate span (nm):", np.round(span, 3))
    print("All coordinates finite:", np.isfinite(coordinates).all())
    print("PDB created:", (model_path / "top.pdb").exists())
    print("CIF created:", (model_path / "top.cif").exists())
    print("System XML created:",
          (model_path / f"{model_name}.xml").exists())


for name, mode in [
    ("alpha_syn_compact", "compact"),
    ("alpha_syn_linear", "linear"),
]:
    inspect_model(name, mode)

print("\nBoth system-building checks completed.")
print("No molecular dynamics simulation was started.")
