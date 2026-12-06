from pathlib import Path

import numpy as np
import yaml
import openmm
from openmm import app, unit

from calvados import components, sim


class LinearProtein(components.Protein):
    comp_setup = "linear"


def radius_of_gyration(coords):
    center = coords.mean(axis=0)
    return np.sqrt(np.mean(np.sum((coords - center) ** 2, axis=1)))


def minimize_model(model_name, mode):

    if mode == "linear":
        components.COMPONENT_REGISTRY["protein"] = LinearProtein
    else:
        components.COMPONENT_REGISTRY["protein"] = components.Protein

    model_path = Path(model_name)

    with open(model_path / "config.yaml") as f:
        config = yaml.safe_load(f)

    with open(model_path / "components.yaml") as f:
        component_data = yaml.safe_load(f)

    mysim = sim.Sim(str(model_path), config, component_data)
    mysim.build_system()

    pdb = app.PDBxFile(str(mysim.cif_cg))

    integrator = openmm.LangevinMiddleIntegrator(
        mysim.config.temp * unit.kelvin,
        mysim.config.friction_coeff / unit.picosecond,
        0.01 * unit.picosecond
    )

    platform = openmm.Platform.getPlatformByName("CPU")

    simulation = app.Simulation(
        pdb.topology,
        mysim.system,
        integrator,
        platform,
        {"Threads": str(mysim.config.threads)}
    )

    simulation.context.setPositions(pdb.positions)

    initial_state = simulation.context.getState(
        getEnergy=True,
        getPositions=True
    )

    initial_energy = initial_state.getPotentialEnergy().value_in_unit(
        unit.kilojoules_per_mole
    )

    initial_coords = initial_state.getPositions(
        asNumpy=True
    ).value_in_unit(unit.nanometer)

    print("\nMODEL:", model_name)
    print("Initial energy:", initial_energy, "kJ/mol")
    print("Starting energy minimization...")

    # Energy minimization only; no molecular dynamics steps.
    simulation.minimizeEnergy()

    final_state = simulation.context.getState(
        getEnergy=True,
        getPositions=True
    )

    final_energy = final_state.getPotentialEnergy().value_in_unit(
        unit.kilojoules_per_mole
    )

    final_coords = final_state.getPositions(
        asNumpy=True
    ).value_in_unit(unit.nanometer)

    final_positions = final_state.getPositions()

    pdb_output = model_path / "minimized_initial.pdb"
    cif_output = model_path / "minimized_initial.cif"

    with open(pdb_output, "w") as f:
        app.PDBFile.writeFile(
            simulation.topology,
            final_positions,
            f
        )

    with open(cif_output, "w") as f:
        app.PDBxFile.writeFile(
            simulation.topology,
            final_positions,
            f
        )

    displacement = np.linalg.norm(
        final_coords - initial_coords,
        axis=1
    )

    print("Final energy:", final_energy, "kJ/mol")
    print("Energy change:", final_energy - initial_energy, "kJ/mol")
    print("Final Rg:", radius_of_gyration(final_coords), "nm")
    print("Final end-to-end distance:",
          np.linalg.norm(final_coords[-1] - final_coords[0]), "nm")
    print("Maximum bead displacement:", displacement.max(), "nm")
    print("Coordinates finite:", np.isfinite(final_coords).all())
    print("Minimized PDB:", pdb_output)
    print("Minimized CIF:", cif_output)

    del simulation
    del integrator


for model, mode in [
    ("alpha_syn_compact", "compact"),
    ("alpha_syn_linear", "linear")
]:
    minimize_model(model, mode)

print("\nBoth energy minimizations completed.")
print("No molecular dynamics steps were performed.")
