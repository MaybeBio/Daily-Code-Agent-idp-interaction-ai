import numpy as np
import yaml
import openmm
from openmm import app, unit
from calvados import components, sim


class LinearProtein(components.Protein):
    comp_setup = "linear"


def inspect_model(name, mode):

    if mode == "linear":
        components.COMPONENT_REGISTRY["protein"] = LinearProtein
    else:
        components.COMPONENT_REGISTRY["protein"] = components.Protein

    with open(f"{name}/config.yaml") as f:
        config = yaml.safe_load(f)

    with open(f"{name}/components.yaml") as f:
        component_data = yaml.safe_load(f)

    mysim = sim.Sim(name, config, component_data)
    mysim.build_system()

    pdb = app.PDBxFile(mysim.cif_cg)

    integrator = openmm.LangevinMiddleIntegrator(
        mysim.config.temp * unit.kelvin,
        mysim.config.friction_coeff / unit.picosecond,
        0.01 * unit.picosecond
    )

    simulation = app.Simulation(
        pdb.topology,
        mysim.system,
        integrator,
        openmm.Platform.getPlatformByName("CPU"),
        {"Threads": str(mysim.config.threads)}
    )

    simulation.context.setPositions(pdb.positions)

    print("\nMODEL:", name)

    simulation.minimizeEnergy(
        tolerance=0.1 * unit.kilojoules_per_mole / unit.nanometer
    )

    state = simulation.context.getState(
        getEnergy=True,
        getPositions=True,
        getForces=True
    )

    energy = state.getPotentialEnergy().value_in_unit(
        unit.kilojoules_per_mole
    )

    forces = state.getForces(asNumpy=True).value_in_unit(
        unit.kilojoules_per_mole / unit.nanometer
    )

    coords = state.getPositions(asNumpy=True).value_in_unit(
        unit.nanometer
    )

    print("Final energy:", energy, "kJ/mol")
    print("RMS force:", np.sqrt(np.mean(forces**2)))
    print("Maximum bead force:", np.linalg.norm(forces, axis=1).max())
    print("Final Rg:", np.sqrt(np.mean(np.sum(
        (coords - coords.mean(axis=0))**2, axis=1
    ))), "nm")
    print("Coordinates finite:", np.isfinite(coords).all())

    output = f"{name}/minimized_tight.pdb"

    with open(output, "w") as f:
        app.PDBFile.writeFile(pdb.topology, state.getPositions(), f)

    print("Saved:", output)

    del simulation
    del integrator


inspect_model("alpha_syn_compact", "compact")
inspect_model("alpha_syn_linear", "linear")

print("\nTight minimization checks completed.")
print("No molecular dynamics steps were performed.")
