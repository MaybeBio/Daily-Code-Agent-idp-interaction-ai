from pathlib import Path

import numpy as np
import yaml
import openmm
from openmm import app, unit

from calvados import components, sim


class LinearProtein(components.Protein):
    comp_setup = "linear"


def inspect_model(model_name, mode):

    if mode == "linear":
        components.COMPONENT_REGISTRY["protein"] = LinearProtein
    else:
        components.COMPONENT_REGISTRY["protein"] = components.Protein

    path = Path(model_name)

    with open(path / "config.yaml") as f:
        config = yaml.safe_load(f)

    with open(path / "components.yaml") as f:
        component_data = yaml.safe_load(f)

    mysim = sim.Sim(str(path), config, component_data)
    mysim.build_system()

    integrator = openmm.LangevinMiddleIntegrator(
        mysim.config.temp * unit.kelvin,
        mysim.config.friction_coeff / unit.picosecond,
        0.01 * unit.picosecond
    )

    simulation = app.Simulation(
        app.PDBxFile(str(path / "top.cif")).topology,
        mysim.system,
        integrator,
        openmm.Platform.getPlatformByName("CPU"),
        {"Threads": str(mysim.config.threads)}
    )

    for label, filename in [
        ("Before minimization", "top.cif"),
        ("After minimization", "minimized_initial.cif")
    ]:
        structure = app.PDBxFile(str(path / filename))
        simulation.context.setPositions(structure.positions)

        state = simulation.context.getState(
            getEnergy=True,
            getForces=True
        )

        energy = state.getPotentialEnergy().value_in_unit(
            unit.kilojoules_per_mole
        )

        forces = state.getForces(asNumpy=True).value_in_unit(
            unit.kilojoules_per_mole / unit.nanometer
        )

        rms_force = np.sqrt(np.mean(forces ** 2))
        max_force = np.linalg.norm(forces, axis=1).max()

        print("\nModel:", model_name)
        print(label)
        print("Energy:", energy, "kJ/mol")
        print("RMS force:", rms_force, "kJ/(mol nm)")
        print("Maximum bead force:", max_force, "kJ/(mol nm)")

    del simulation
    del integrator


inspect_model("alpha_syn_compact", "compact")
inspect_model("alpha_syn_linear", "linear")

print("\nForce convergence checks completed.")
print("No molecular dynamics steps were performed.")
