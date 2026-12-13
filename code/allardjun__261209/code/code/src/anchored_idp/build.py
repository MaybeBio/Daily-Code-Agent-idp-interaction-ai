"""Two independent ways to build the OpenMM System for the anchored chain.

build_api: the chain forces come from the CALVADOS package (calvados.sim.Sim).
build_abinitio: the chain forces are written out here from the published functional forms.
Both then receive the same anchor and cylinder forces from forces.py.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import openmm
from openmm import unit

from . import forces, physics
from .config import SimParams


@dataclass
class BuiltSystem:
    system: openmm.System
    positions: np.ndarray  # Initial positions, nm, shape (N, 3).
    charges: np.ndarray
    sigmas: np.ndarray
    masses: np.ndarray
    sim: object | None = None  # calvados.sim.Sim when built through the API.


# ---------------------------------------------------------------- ab initio


def initial_positions(params: SimParams, n: int) -> np.ndarray:
    """A straight chain that starts at the anchor and points radially away from the cylinder."""
    x = params.anchor_point + np.outer(np.arange(n), [0.38, 0.0, 0.0])
    return x


def build_abinitio(params: SimParams) -> BuiltSystem:
    """Build the CALVADOS 2 chain directly in OpenMM, without the calvados package."""
    props = physics.chain_properties(params.chain, params.solution)
    eps_yu, kappa = physics.debye_huckel(params.solution)
    m = params.model

    system = openmm.System()
    for mass in props.masses:
        system.addParticle(mass)

    bonds = openmm.HarmonicBondForce()
    for i, b0 in enumerate(props.bond_lengths):
        bonds.addBond(i, i + 1, b0, params.chain.kb)
    bonds.setForceGroup(forces.GROUP_BONDS)
    bonds.setName("bonds")

    ah = openmm.CustomNonbondedForce(
        "select(step(r - 2^(1/6)*s), lam*(lj - shift), lj - lam*shift + eps_ah*(1-lam));"
        "lj = 4*eps_ah*((s/r)^12 - (s/r)^6);"
        "shift = 4*eps_ah*((s/rc_ah)^12 - (s/rc_ah)^6);"
        "s = 0.5*(s1+s2);"
        "lam = 0.5*(l1+l2)"
    )
    ah.addGlobalParameter("eps_ah", m.eps_lj)
    ah.addGlobalParameter("rc_ah", m.cutoff_lj)
    ah.addPerParticleParameter("s")
    ah.addPerParticleParameter("l")
    for s, lam in zip(props.sigmas, props.lambdas):
        ah.addParticle([s, lam])
    ah.setNonbondedMethod(openmm.CustomNonbondedForce.CutoffNonPeriodic)
    ah.setCutoffDistance(m.cutoff_lj)
    ah.setForceGroup(forces.GROUP_AH)
    ah.setName("AH")

    yu = openmm.CustomNonbondedForce(
        "eps_yu*q1*q2*(exp(-kappa*r)/r - exp(-kappa*rc_yu)/rc_yu)"
    )
    yu.addGlobalParameter("eps_yu", eps_yu)
    yu.addGlobalParameter("kappa", kappa)
    yu.addGlobalParameter("rc_yu", m.cutoff_yu)
    yu.addPerParticleParameter("q")
    for q in props.charges:
        yu.addParticle([q])
    yu.setNonbondedMethod(openmm.CustomNonbondedForce.CutoffNonPeriodic)
    yu.setCutoffDistance(m.cutoff_yu)
    yu.setForceGroup(forces.GROUP_YU)
    yu.setName("YU")

    # Bonded neighbours interact only through the bond, as in CALVADOS.
    for i in range(props.n - 1):
        ah.addExclusion(i, i + 1)
        yu.addExclusion(i, i + 1)

    for f in (bonds, ah, yu):
        system.addForce(f)
    forces.add_external_forces(system, params, props.charges, props.sigmas)
    return BuiltSystem(system, initial_positions(params, props.n), props.charges, props.sigmas, props.masses)


# ---------------------------------------------------------------- CALVADOS API


def calvados_inputs(params: SimParams, workdir: Path) -> tuple[dict, dict]:
    """Config and components dictionaries in the form calvados.sim.Sim expects."""
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    ffasta = workdir / "chain.fasta"
    ffasta.write_text(f">{params.chain.name}\n{params.chain.sequence}\n")
    r = params.run
    config = dict(
        sysname=params.chain.name,
        box=[params.box] * 3,
        temp=params.solution.temp,
        ionic=params.solution.ionic,
        pH=params.solution.pH,
        topol="shift_ref_bead",  # Puts the reference bead at the box centre, i.e. on the anchor point.
        ref_bead=params.anchor.bead,
        eps_lj=params.model.eps_lj_kcal,
        cutoff_lj=params.model.cutoff_lj,
        cutoff_yu=params.model.cutoff_yu,
        steps=r.n_equil + r.n_steps,
        wfreq=r.save_every,
        logfreq=max(r.save_every, (r.n_equil + r.n_steps) // 20),
        platform=r.platform,
        threads=r.threads,
        restart=None,
        random_number_seed=r.seed,
        friction_coeff=r.friction,
        verbose=False,
    )
    components = {
        "defaults": {},
        "system": {
            params.chain.name: dict(
                molecule_type="protein",
                nmol=1,
                restraint=False,
                charge_termini=params.chain.charge_termini,
                kb=params.chain.kb,
                fresidues=params.chain.residues_file,
                ffasta=str(ffasta),
            )
        },
    }
    return config, components


def build_api(params: SimParams, workdir: str | Path) -> BuiltSystem:
    """Build the chain with calvados.sim.Sim, then add the anchor and cylinder forces.

    CALVADOS writes its topology files into workdir.
    """
    from calvados.sim import Sim

    if params.run.dt != 0.01:
        raise ValueError("CALVADOS fixes the time step at 10 fs.")
    config, components = calvados_inputs(params, Path(workdir))
    sim = Sim(str(workdir), config, components)
    sim.build_system()
    for f in sim.system.getForces():
        if isinstance(f, openmm.HarmonicBondForce):
            f.setForceGroup(forces.GROUP_BONDS)
        elif f.getName() == "AH":
            f.setForceGroup(forces.GROUP_AH)
        elif f.getName() == "YU":
            f.setForceGroup(forces.GROUP_YU)
    comp = sim.components[0]
    forces.add_external_forces(sim.system, params, comp.qs, comp.sigmas)
    positions = np.array(sim.pos, dtype=float)
    masses = np.array(
        [sim.system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(sim.system.getNumParticles())]
    )
    return BuiltSystem(sim.system, positions, np.asarray(comp.qs), np.asarray(comp.sigmas), masses, sim=sim)
