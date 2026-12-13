"""Fast checks that the CALVADOS-API build and the ab initio build agree, and that the cylinder field is right.

Run with: uv run pytest
"""

import numpy as np
import openmm
import pytest
from calvados import analysis as cal_analysis
from calvados import interactions as cal_interactions
from openmm import unit

from anchored_idp import SimParams, physics
from anchored_idp.build import build_abinitio, build_api
from anchored_idp.forces import GROUP_CYL_ELEC, group_energies
from anchored_idp.integrate import baoab


@pytest.fixture(scope="module")
def params():
    return SimParams()


@pytest.fixture(scope="module")
def systems(params, tmp_path_factory):
    return build_api(params, tmp_path_factory.mktemp("calvados")), build_abinitio(params)


@pytest.fixture(scope="module")
def frames(systems, params):
    """Realistic chain conformations from a short ab initio run."""
    _, ab = systems
    ctx = openmm.Context(ab.system, baoab(params.solution.temp, 1.0, 0.01, 7), openmm.Platform.getPlatformByName("Reference"))
    ctx.setPositions(ab.positions)
    openmm.LocalEnergyMinimizer.minimize(ctx, 1.0, 1000)
    out = []
    for _ in range(10):
        ctx.getIntegrator().step(200)
        out.append(ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer))
    return out


def _context(system):
    return openmm.Context(system, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName("Reference"))


@pytest.mark.parametrize("temp,ionic", [(293.0, 0.15), (310.0, 0.05), (280.0, 0.5)])
def test_debye_huckel_parameters_match_calvados(temp, ionic):
    eps_c, k_c = cal_interactions.genParamsDH(temp, ionic)
    eps_a, k_a = physics.debye_huckel(physics.SolutionParams(temp=temp, ionic=ionic))
    assert eps_a == pytest.approx(eps_c, rel=1e-5)
    assert k_a == pytest.approx(k_c, rel=1e-5)


def test_bead_properties_match(systems):
    api, ab = systems
    np.testing.assert_allclose(api.charges, ab.charges, atol=1e-12)
    np.testing.assert_allclose(api.masses, ab.masses, atol=1e-9)
    np.testing.assert_allclose(api.sigmas, ab.sigmas, atol=1e-12)


def test_pair_potentials_match_calvados():
    r = np.linspace(0.4, 2.5, 50)
    for sig, lam in [(0.6, 0.0), (0.6, 0.5), (0.65, 1.0)]:
        ours = physics.ashbaugh_hatch_pair(r, sig, lam, 0.8368, 2.0)
        theirs = [cal_analysis.ah_potential(x, sig, 0.8368, lam, 2.0) for x in r]
        np.testing.assert_allclose(ours, theirs, rtol=1e-12, atol=1e-12)
    r = np.linspace(0.4, 3.9, 50)
    ours = physics.yukawa_pair(r, 1.0, -1.0, 1.7, 1.3, rc=4.0)
    # calvados.analysis.yukawa_potential fails to compile under numba (it calls typing.cast), so call the plain Python function.
    theirs = [cal_analysis.yukawa_potential.py_func(x, -1.7, 1.3, 4.0) for x in r]
    np.testing.assert_allclose(ours, theirs, rtol=1e-12)


def test_energies_and_forces_match(systems, frames):
    api, ab = systems
    ca, cb = _context(api.system), _context(ab.system)
    for x in frames:
        ca.setPositions(x)
        cb.setPositions(x)
        ea, eb = group_energies(ca), group_energies(cb)
        assert ea.keys() == eb.keys()
        for k in ea:
            # CALVADOS rounds physical constants, so its Debye length differs from CODATA by about 2e-6.
            # After the cutoff shift that shows up as up to ~1e-4 relative in the Debye-Hueckel energy.
            rel = 1e-4 if k == "debye_huckel" else 1e-6
            assert eb[k] == pytest.approx(ea[k], rel=rel, abs=1e-6), k
        fa = ca.getState(getForces=True).getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
        fb = cb.getState(getForces=True).getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
        np.testing.assert_allclose(fb, fa, rtol=1e-4, atol=1e-3)


def test_cylinder_table_matches_formula(params):
    """OpenMM's tabulated cylinder field equals the Bessel-function formula."""
    p = params.replace(anchor={"enabled": False}, chain={"sequence": "K", "charge_termini": "none"})
    bs = build_abinitio(p)
    ctx = _context(bs.system)
    eps_yu, kappa = physics.debye_huckel(p.solution)
    xc, yc = p.cylinder_axis_xy
    for h in [0.3, 0.5, 1.0, 2.0, 5.0]:
        ctx.setPositions([[xc + p.cylinder.radius + h, yc, 0.0]])
        e = group_energies(ctx)["cylinder_elec"]
        ref = physics.cylinder_potential(p.cylinder.radius + h, p.cylinder.radius, p.cylinder.sigma, kappa, eps_yu)
        assert e == pytest.approx(ref, rel=1e-6, abs=1e-9)


def test_cylinder_formula_matches_point_charge_sum(params):
    """A fine lattice of CALVADOS-style Yukawa point charges reproduces the continuum cylinder field."""
    c = params.cylinder
    eps_yu, kappa = physics.debye_huckel(params.solution)
    sites, q = physics.cylinder_lattice(c.radius, 30.0, 0.1, c.sigma, (0.0, 0.0))
    for h in [0.4, 1.0, 2.0]:
        probe = np.array([c.radius + h, 0.0, 0.0])
        r = np.linalg.norm(sites - probe, axis=1)
        lattice = physics.yukawa_pair(r, 1.0, q, eps_yu, kappa).sum()
        exact = physics.cylinder_potential(c.radius + h, c.radius, c.sigma, kappa, eps_yu)
        assert lattice == pytest.approx(exact, rel=2e-3)


def test_cylinder_limits():
    """Both boundary conditions agree for a thin cylinder; for a thick one salt-inside gives half."""
    eps_yu, kappa = 1.0, 1.0
    thin = [physics.cylinder_potential(1e-3 + 1.0, 1e-3, 1.0, kappa, eps_yu, s) for s in (True, False)]
    assert thin[0] == pytest.approx(thin[1], rel=1e-3)
    thick = [physics.cylinder_potential(500.0, 500.0, 1.0, kappa, eps_yu, s) for s in (True, False)]
    assert thick[0] / thick[1] == pytest.approx(0.5, rel=2e-3)
