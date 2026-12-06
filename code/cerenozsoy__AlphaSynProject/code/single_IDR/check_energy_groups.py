import numpy as np
import openmm
from openmm import unit
import yaml

from calvados import components, sim


class LinearProtein(components.Protein):
    comp_setup = "linear"


def check_model(model_name, mode):

    if mode == "linear":
        components.COMPONENT_REGISTRY["protein"] = LinearProtein
    else:
        components.COMPONENT_REGISTRY["protein"] = components.Protein

    with open(f"{model_name}/config.yaml") as f:
        config = yaml.safe_load(f)

    with open(f"{model_name}/components.yaml") as f:
        component_data = yaml.safe_load(f)

    mysim = sim.Sim(model_name, config, component_data)
    mysim.build_system()

    nforces = mysim.system.getNumForces()

    if nforces > 32:
        raise ValueError("OpenMM force group limit exceeded.")

    force_names = []

    for i in range(nforces):
        force = mysim.system.getForce(i)
        force.setForceGroup(i)
        force_names.append(force.getName())

    integrator = openmm.LangevinMiddleIntegrator(
        mysim.config.temp * unit.kelvin,
        mysim.config.friction_coeff / unit.picosecond,
        0.01 * unit.picosecond
    )

    platform = openmm.Platform.getPlatformByName("CPU")
    context = openmm.Context(mysim.system, integrator, platform)

    context.setPositions(
        np.asarray(mysim.pos) * unit.nanometer
    )

    print("\nMODEL:", model_name)

    energy_sum = 0.0

    for i, name in enumerate(force_names):
        state = context.getState(
            getEnergy=True,
            groups=1 << i
        )

        energy = state.getPotentialEnergy().value_in_unit(
            unit.kilojoule_per_mole
        )

        energy_sum += energy
        print(f"{name}: {energy:.6f} kJ/mol")

    total = context.getState(
        getEnergy=True
    ).getPotentialEnergy().value_in_unit(
        unit.kilojoule_per_mole
    )

    print(f"Total energy: {total:.6f} kJ/mol")
    print(f"Sum of force energies: {energy_sum:.6f} kJ/mol")
    print("Energy finite:", np.isfinite(total))

    del context
    del integrator


check_model("alpha_syn_compact", "compact")
check_model("alpha_syn_linear", "linear")

print("\nEnergy decomposition completed.")
print("No molecular dynamics steps were performed.")
