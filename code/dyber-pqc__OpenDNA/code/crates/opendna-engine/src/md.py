# The molecular dynamics OpenDNA runs, in full.
#
# OpenMM is a library, not a program. Every other engine OpenDNA drives is
# invoked with flags and makes its own choices; this one is handed a method,
# and the method is this file. It is embedded in the OpenDNA binary, written
# out beside every result, and recorded in the manifest by digest, so that a
# number produced here can be traced to the exact program that produced it.
#
# It takes one argument: the path to a JSON file of settings, written by
# OpenDNA. It writes report.json, minimised.pdb and (when steps > 0)
# final.pdb and trajectory.pdb into the directory that settings names.
#
# It chooses nothing a user has not asked for. There is no default force
# field, no implicit solvation, no automatic protonation and no structure
# repair: a system that the named force field cannot parameterise is an error
# here rather than a guess.

import json
import sys

import openmm
from openmm import app, unit


# What the script exits with when it has refused the request rather than
# broken. OpenDNA reads this and reports a bad input instead of asking for a
# bug report: a force field name that does not exist is the user's typo, not a
# defect. Anything else the script raises leaves Python's own exit of 1.
REFUSED = 4


def fail(reason):
    print(f"ERROR: {reason}", file=sys.stderr)
    raise SystemExit(REFUSED)


def degrees_of_freedom(system):
    """Count as OpenMM's own StateDataReporter counts.

    Massless particles are virtual sites and do not move; each constraint
    removes one degree of freedom; a centre-of-mass motion remover removes
    three. Getting this wrong makes the reported temperature wrong by a few
    per cent and makes a broken thermostat look fine.
    """
    dof = 0
    for i in range(system.getNumParticles()):
        if system.getParticleMass(i) > 0 * unit.dalton:
            dof += 3
    dof -= system.getNumConstraints()
    for i in range(system.getNumForces()):
        if isinstance(system.getForce(i), openmm.CMMotionRemover):
            dof -= 3
            break
    return dof


def temperature_of(state, dof):
    if dof <= 0:
        return None
    kinetic = state.getKineticEnergy()
    gas_constant = unit.MOLAR_GAS_CONSTANT_R
    return (2 * kinetic / (dof * gas_constant)).value_in_unit(unit.kelvin)


def energies(state, dof):
    return {
        "potential_kj_per_mol": state.getPotentialEnergy().value_in_unit(
            unit.kilojoule_per_mole
        ),
        "kinetic_kj_per_mol": state.getKineticEnergy().value_in_unit(
            unit.kilojoule_per_mole
        ),
        "temperature_k": temperature_of(state, dof),
    }


def main():
    if len(sys.argv) != 2:
        fail("usage: md.py <settings.json>")
    with open(sys.argv[1], encoding="utf-8") as handle:
        settings = json.load(handle)

    out = settings["out_dir"]
    pdb = app.PDBFile(settings["input"])

    # Periodic or not is read from the file, never assumed. A structure with
    # box vectors is treated as a solvated system and gets particle-mesh
    # Ewald; one without gets no cutoff at all, which is right for a molecule
    # in vacuum and wrong for anything large. Both are reported.
    box = pdb.topology.getPeriodicBoxVectors()
    if box is None:
        nonbonded = app.NoCutoff
        nonbonded_name = "NoCutoff"
        kwargs = {}
    else:
        nonbonded = app.PME
        nonbonded_name = "PME"
        kwargs = {
            "nonbondedCutoff": settings["nonbonded_cutoff_nm"] * unit.nanometer
        }

    constraints = {
        "none": None,
        "hbonds": app.HBonds,
        "allbonds": app.AllBonds,
    }[settings["constraints"]]

    try:
        forcefield = app.ForceField(*settings["forcefields"])
    except Exception as error:  # noqa: BLE001 - reported, not handled
        fail(f"force field {settings['forcefields']} would not load: {error}")

    try:
        system = forcefield.createSystem(
            pdb.topology,
            nonbondedMethod=nonbonded,
            constraints=constraints,
            rigidWater=settings["rigid_water"],
            **kwargs,
        )
    except Exception as error:  # noqa: BLE001 - reported, not handled
        fail(
            "the force field could not parameterise this structure, which "
            "usually means missing hydrogens, a non-standard residue or a "
            "missing water model: " + str(error)
        )

    dof = degrees_of_freedom(system)
    integrator = openmm.LangevinMiddleIntegrator(
        settings["temperature_k"] * unit.kelvin,
        settings["friction_per_ps"] / unit.picosecond,
        settings["timestep_fs"] * unit.femtoseconds,
    )
    integrator.setRandomNumberSeed(settings["seed"])

    if settings["platform"]:
        platform = openmm.Platform.getPlatformByName(settings["platform"])
        simulation = app.Simulation(pdb.topology, system, integrator, platform)
    else:
        simulation = app.Simulation(pdb.topology, system, integrator)
    simulation.context.setPositions(pdb.positions)

    as_given = energies(
        simulation.context.getState(getEnergy=True), dof
    )["potential_kj_per_mol"]

    # Minimisation does not start from the structure as it was given. OpenMM
    # moves the atoms onto the constraints first, and that move can raise the
    # energy -- most visibly when the input is already at a minimum, where a
    # bond a hair off its constrained length is pulled to it and nothing is
    # left to recover. Comparing the minimised energy against `as_given` would
    # then read a working minimiser as a broken one, which is what a real run
    # of this script showed. So the comparison starts where the minimiser
    # does: after the constraints are applied.
    simulation.context.applyConstraints(integrator.getConstraintTolerance())
    before = energies(
        simulation.context.getState(getEnergy=True), dof
    )["potential_kj_per_mol"]

    simulation.minimizeEnergy(maxIterations=settings["minimise_iterations"])
    minimised = simulation.context.getState(getPositions=True, getEnergy=True)
    with open(f"{out}/minimised.pdb", "w", encoding="utf-8") as handle:
        app.PDBFile.writeFile(
            pdb.topology, minimised.getPositions(), handle, keepIds=True
        )
    after = minimised.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)

    frames = []
    steps = settings["steps"]
    if steps > 0:
        simulation.context.setVelocitiesToTemperature(
            settings["temperature_k"] * unit.kelvin, settings["seed"]
        )
        every = settings["report_every"]
        trajectory = app.PDBReporter(f"{out}/trajectory.pdb", every, enforcePeriodicBox=False)
        simulation.reporters.append(trajectory)
        # Sampled in an explicit loop rather than through a reporter: the
        # reporter protocol has changed between OpenMM releases, and this says
        # plainly when each sample was taken.
        done = 0
        while done < steps:
            chunk = min(every, steps - done)
            simulation.step(chunk)
            done += chunk
            state = simulation.context.getState(getEnergy=True)
            frame = energies(state, dof)
            frame["step"] = done
            frames.append(frame)
        final = simulation.context.getState(getPositions=True)
        with open(f"{out}/final.pdb", "w", encoding="utf-8") as handle:
            app.PDBFile.writeFile(
                pdb.topology, final.getPositions(), handle, keepIds=True
            )

    report = {
        "openmm_version": openmm.__version__,
        "platform": simulation.context.getPlatform().getName(),
        "atoms": system.getNumParticles(),
        "degrees_of_freedom": dof,
        "constraints": system.getNumConstraints(),
        "nonbonded_method": nonbonded_name,
        "periodic": box is not None,
        "potential_as_given_kj_per_mol": as_given,
        "potential_before_kj_per_mol": before,
        "potential_after_minimisation_kj_per_mol": after,
        "steps": steps,
        "timestep_fs": settings["timestep_fs"],
        "frames": frames,
    }
    with open(f"{out}/report.json", "w", encoding="utf-8") as handle:
        json.dump(report, handle, indent=1, sort_keys=True)
        handle.write("\n")


if __name__ == "__main__":
    main()
