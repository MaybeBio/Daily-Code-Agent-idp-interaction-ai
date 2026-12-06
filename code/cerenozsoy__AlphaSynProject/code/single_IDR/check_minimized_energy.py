import yaml
import openmm
from openmm import app, unit

from calvados import components, sim


class LinearProtein(components.Protein):
    comp_setup = "linear"


def check_model(name, mode):
    path = f"./{name}"

    if mode == "linear":
        components.COMPONENT_REGISTRY["protein"] = LinearProtein
    else:
        components.COMPONENT_REGISTRY["protein"] = components.Protein

    with open(f"{path}/config.yaml") as f:
        config = yaml.safe_load(f)

    with open(f"{path}/components.yaml") as f:
        component_data = yaml.safe_load(f)

    mysim = sim.Sim(path, config, component_data)
    mysim.build_system()

    pdb = app.PDBFile(f"{path}/minimized_tight.pdb")

    if pdb.topology.getNumAtoms() != 140:
        raise ValueError("Unexpected particle count.")

    for index, force in enumerate(mysim.system.getForces()):
        force.setForceGroup(index)

    integrator = openmm.LangevinMiddleIntegrator(
        mysim.config.temp * unit.kelvin,
        mysim.config.friction_coeff / unit.picosecond,
        0.01 * unit.picosecond
    )

    context = openmm.Context(
        mysim.system,
        integrator,
        openmm.Platform.getPlatformByName("CPU")
    )

    context.setPositions(pdb.positions)

    print("\nMODEL:", name)

    energy_sum = 0.0

    for index, force in enumerate(mysim.system.getForces()):
        state = context.getState(
            getEnergy=True,
            groups=1 << index
        )

        energy = state.getPotentialEnergy().value_in_unit(
            unit.kilojoules_per_mole
        )

        energy_sum += energy
        print(force.getName(), ":", round(energy, 6), "kJ/mol")

    total = context.getState(
        getEnergy=True
    ).getPotentialEnergy().value_in_unit(
        unit.kilojoules_per_mole
    )

    print("Total energy:", round(total, 6), "kJ/mol")
    print("Energy sum:", round(energy_sum, 6), "kJ/mol")

    del context
    del integrator


check_model("alpha_syn_compact", "compact")
check_model("alpha_syn_linear", "linear")

print("\nMinimized energy analysis completed.")
print("No molecular dynamics steps were performed.")
