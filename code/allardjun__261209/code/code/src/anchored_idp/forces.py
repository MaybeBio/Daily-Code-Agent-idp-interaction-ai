"""OpenMM forces for the anchor and the cylinder.

These are added on top of either chain system (CALVADOS API or ab initio).
Force groups are fixed so per-term energies can be compared between builds.
"""

from __future__ import annotations

import numpy as np
import openmm
from openmm import unit

from . import physics
from .config import SimParams

# Force groups shared by both builders.
GROUP_BONDS = 1
GROUP_AH = 2
GROUP_YU = 3
GROUP_ANCHOR = 4
GROUP_CYL_ELEC = 5
GROUP_CYL_WALL = 6
GROUP_NAMES = {
    GROUP_BONDS: "bonds",
    GROUP_AH: "ashbaugh_hatch",
    GROUP_YU: "debye_huckel",
    GROUP_ANCHOR: "anchor",
    GROUP_CYL_ELEC: "cylinder_elec",
    GROUP_CYL_WALL: "cylinder_wall",
}


def anchor_force(params: SimParams) -> openmm.CustomExternalForce:
    """Harmonic tether of one bead to a fixed point: U = k/2 |r - r0|^2."""
    a = params.anchor
    f = openmm.CustomExternalForce("0.5*k_anchor*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    f.addGlobalParameter("k_anchor", a.k)
    for name, value in zip(("x0", "y0", "z0"), params.anchor_point):
        f.addGlobalParameter(name, float(value))
    f.addParticle(a.bead, [])
    f.setForceGroup(GROUP_ANCHOR)
    f.setName("anchor")
    return f


def cylinder_elec_force(params: SimParams, charges, table_points: int = 20_000) -> openmm.CustomCompoundBondForce:
    """Screened electrostatic field of a uniformly charged cylinder, U_i = q_i * phi(rho_i).

    OpenMM expressions have no Bessel functions, so phi(rho) is tabulated with a cubic spline.
    CustomExternalForce cannot hold tables, so each charged bead is a one-particle CustomCompoundBondForce term.
    The table spans [R/2, R + 30/kappa]; beyond it phi is below 1e-13 of its surface value and set to zero.
    Inside the cylinder (rho < R) the table holds the surface value, so the field exerts no force there.
    """
    c = params.cylinder
    eps_yu, kappa = physics.debye_huckel(params.solution)
    rmin = 0.5 * c.radius
    rmax = c.radius + 30.0 / kappa
    rho = np.linspace(rmin, rmax, table_points)
    phi = physics.cylinder_potential(np.maximum(rho, c.radius), c.radius, c.sigma, kappa, eps_yu, c.salt_inside)
    f = openmm.CustomCompoundBondForce(1, "q*phi_cyl(sqrt((x1-xc)^2+(y1-yc)^2))")
    f.addTabulatedFunction("phi_cyl", openmm.Continuous1DFunction(phi.tolist(), rmin, rmax))
    xc, yc = params.cylinder_axis_xy
    f.addGlobalParameter("xc", float(xc))
    f.addGlobalParameter("yc", float(yc))
    f.addPerBondParameter("q")
    for i, q in enumerate(charges):
        if q != 0.0:
            f.addBond([i], [float(q)])
    f.setForceGroup(GROUP_CYL_ELEC)
    f.setName("cylinder_elec")
    return f


def cylinder_wall_force(params: SimParams, sigmas) -> openmm.CustomExternalForce:
    """Repulsive WCA wall at the cylinder surface, h = rho - R.

    Below h = 0.8*s (energy about 15 kT) the WCA form is replaced by a linear ramp with matching slope.
    This keeps the force finite and outward even if a bead starts inside the cylinder.
    """
    c = params.cylinder
    eps = c.wall_eps if c.wall_eps is not None else params.model.eps_lj
    expr = (
        "select(step(hc-h), wca + ramp, 0);"
        "wca = 4*eps_wall*((s/hh)^12-(s/hh)^6) + eps_wall;"
        "ramp = slope*(hlo-h)*step(hlo-h);"
        "slope = 4*eps_wall*(12*s^12/hlo^13 - 6*s^6/hlo^7);"
        "hh = max(h, hlo);"
        "hlo = 0.8*s;"
        "hc = 2^(1/6)*s;"
        "h = sqrt((x-xc)^2+(y-yc)^2) - R_cyl"
    )
    f = openmm.CustomExternalForce(expr)
    xc, yc = params.cylinder_axis_xy
    f.addGlobalParameter("xc", float(xc))
    f.addGlobalParameter("yc", float(yc))
    f.addGlobalParameter("R_cyl", c.radius)
    f.addGlobalParameter("eps_wall", eps)
    f.addPerParticleParameter("s")
    for i, sig in enumerate(sigmas):
        f.addParticle(i, [0.5 * float(sig)])
    f.setForceGroup(GROUP_CYL_WALL)
    f.setName("cylinder_wall")
    return f


def add_external_forces(system: openmm.System, params: SimParams, charges, sigmas) -> None:
    """Add anchor and cylinder forces as configured."""
    if params.anchor.enabled:
        system.addForce(anchor_force(params))
    if params.cylinder.enabled:
        if params.cylinder.sigma != 0.0:
            system.addForce(cylinder_elec_force(params, charges))
        system.addForce(cylinder_wall_force(params, sigmas))


def group_energies(context: openmm.Context) -> dict[str, float]:
    """Potential energy per force group, kJ/mol."""
    out = {}
    groups = {f.getForceGroup() for f in context.getSystem().getForces()}
    for g in sorted(groups):
        e = context.getState(getEnergy=True, groups={g}).getPotentialEnergy()
        out[GROUP_NAMES.get(g, f"group{g}")] = e.value_in_unit(unit.kilojoule_per_mole)
    return out
