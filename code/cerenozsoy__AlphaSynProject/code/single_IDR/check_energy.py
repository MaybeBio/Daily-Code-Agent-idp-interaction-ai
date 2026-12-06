import numpy as np
import openmm
from openmm import unit

from calvados import components, sim


class LinearProtein(components.Protein):
    comp_setup = "linear"


def check_energy(model_name, mode):
    if mode == "linear":
        components.COMPONENT_REGISTRY["protein"] = LinearProtein
    else:
        components.COMPONENT_REGISTRY["protein"] = components.Protein

    import yaml

    with open(f"{model_name}/config.yaml") as f:
        config = yaml.safe_load(f)

    with open(f"{model_name}/components.yaml") as f:
        component_data = yaml.safe_load(f)

    mysim = sim.Sim(model_name, config, component_data)
    mysim.build_system()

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

    state = context.getState(getEnergy=True)
    energy = state.getPotentialEnergy().value_in_unit(
        unit.kilojoule_per_mole
    )

    print("\nModel:", model_name)
    print("Potential energy:", energy, "kJ/mol")
    print("Energy finite:", np.isfinite(energy))

    del context
    del integrator


check_energy("alpha_syn_compact", "compact")
check_energy("alpha_syn_linear", "linear")

print("\nInitial energy checks completed.")
print("No molecular dynamics steps were performed.")
