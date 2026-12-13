"""Quick validation runs (a few minutes in total).

  equivalence  CALVADOS-API build vs ab initio build: energy and force per term on sampled conformations.
  cylinder     Continuum cylinder field vs OpenMM table vs sums over explicit point charges.
  anchor       One bead on the anchor spring: <|dr|^2> must equal 3 kT / k (equipartition).
  boltzmann    One charged bead near the cylinder: sampled height histogram vs the exact Boltzmann distribution.

Each check runs with both pipelines where that makes sense,
writes a figure to reports/figures and numbers to reports/data/validation.json.

Usage: uv run python scripts/validate.py [check ...]   (default: all)
"""

import json
import sys

import numpy as np
import openmm
from openmm import unit

from anchored_idp import SimParams, physics
from anchored_idp import plotting as pl
from anchored_idp.build import build_abinitio, build_api
from anchored_idp.forces import group_energies
from anchored_idp.integrate import baoab
from anchored_idp.io import REPO_ROOT, REPORT_FIGURES, output_root
from anchored_idp.run import load, run_openmm

DATA = REPO_ROOT / "reports" / "data"
SUMMARY = DATA / "validation.json"
PIPELINES = {"api": ("api", "langevin_middle"), "abinitio": ("abinitio", "baoab")}


def ref_context(system):
    return openmm.Context(system, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName("Reference"))


def check_equivalence():
    p = SimParams()
    vdir = output_root() / "validation" / "equivalence"
    api = build_api(p, vdir / "calvados_build")
    ab = build_abinitio(p)
    # Sample conformations with the ab initio system, at higher friction so they decorrelate quickly.
    ctx = openmm.Context(ab.system, baoab(p.solution.temp, 1.0, 0.01, 3), openmm.Platform.getPlatformByName("CPU"))
    ctx.setPositions(ab.positions)
    openmm.LocalEnergyMinimizer.minimize(ctx, 1.0, 1000)
    ctx.getIntegrator().step(20_000)
    ca, cb = ref_context(api.system), ref_context(ab.system)
    diffs = {}
    fmax = []
    for _ in range(100):
        ctx.getIntegrator().step(1_000)
        x = ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        ca.setPositions(x)
        cb.setPositions(x)
        ea, eb = group_energies(ca), group_energies(cb)
        for k in ea:
            d = diffs.setdefault(k, {"max_abs_diff_kJmol": 0.0, "max_abs_energy_kJmol": 0.0})
            d["max_abs_diff_kJmol"] = max(d["max_abs_diff_kJmol"], abs(ea[k] - eb[k]))
            d["max_abs_energy_kJmol"] = max(d["max_abs_energy_kJmol"], abs(ea[k]))
        u = unit.kilojoule_per_mole / unit.nanometer
        fa = ca.getState(getForces=True).getForces(asNumpy=True).value_in_unit(u)
        fb = cb.getState(getForces=True).getForces(asNumpy=True).value_in_unit(u)
        fmax.append((np.abs(fa - fb).max(), np.abs(fa).max()))
    fmax = np.array(fmax)
    out = {
        "n_conformations": 100,
        "per_term": diffs,
        "max_force_diff_kJmolnm": float(fmax[:, 0].max()),
        "max_force_kJmolnm": float(fmax[:, 1].max()),
    }
    print(json.dumps(out, indent=2))
    return out


def check_cylinder():
    p = SimParams()
    c = p.cylinder
    eps_yu, kappa = physics.debye_huckel(p.solution)
    kT = physics.thermal_energy(p.solution.temp)
    h = np.linspace(0.3, 5.0, 200)
    u_in = physics.cylinder_potential(c.radius + h, c.radius, c.sigma, kappa, eps_yu, True) / kT
    u_out = physics.cylinder_potential(c.radius + h, c.radius, c.sigma, kappa, eps_yu, False) / kT

    # OpenMM tabulated field, probed with a single unit charge.
    probe = p.replace(anchor={"enabled": False}, chain={"sequence": "K", "charge_termini": "none"})
    ctx = ref_context(build_abinitio(probe).system)
    xc, yc = p.cylinder_axis_xy
    h_pts = np.array([0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0])
    u_omm = []
    for hp in h_pts:
        ctx.setPositions([[xc + c.radius + hp, yc, 0.0]])
        u_omm.append(group_energies(ctx)["cylinder_elec"] / kT)
    u_omm = np.array(u_omm)
    u_exact_pts = physics.cylinder_potential(c.radius + h_pts, c.radius, c.sigma, kappa, eps_yu) / kT
    table_err = float(np.max(np.abs(u_omm / u_exact_pts - 1)))

    # Explicit point charges on the surface, interacting through the (untruncated) CALVADOS Yukawa.
    spacings = [0.8, 0.4, 0.2, 0.1, 0.05]
    lattice = {}
    for a in spacings:
        sites, q = physics.cylinder_lattice(c.radius, 30.0, a, c.sigma, (0.0, 0.0))
        vals = []
        for hp in h_pts:
            r = np.linalg.norm(sites - np.array([c.radius + hp, 0.0, 0.0]), axis=1)
            vals.append(physics.yukawa_pair(r, 1.0, q, eps_yu, kappa).sum() / kT)
        lattice[a] = np.array(vals)

    pl.setup()
    fig, ax = pl.plt.subplots(1, 2, figsize=(7.2, 2.9))
    ax[0].plot(h, u_in, color=pl.CAT[0], label="Continuum, salt inside (default)")
    ax[0].plot(h, u_out, color=pl.CAT[1], label="Continuum, salt excluded")
    ax[0].plot(h_pts, u_omm, "o", color=pl.CAT[0], mfc="white", mew=1.4, label="OpenMM table")
    ax[0].plot(h_pts, lattice[0.1], "x", color=pl.REFERENCE, ms=6, label="Point charges, 0.1 nm grid")
    ax[0].set_xlabel("Height above surface, h (nm)")
    ax[0].set_ylabel("Energy of a +1 charge (kT)")
    ax[0].legend(fontsize=7)
    ax[0].set_title("a  Cylinder field", loc="left", fontsize=9)
    for k, hp in enumerate([0.5, 1.0, 2.0]):
        j = int(np.where(h_pts == hp)[0][0])
        err = [abs(lattice[a][j] / u_exact_pts[j] - 1) for a in spacings]
        ax[1].loglog(spacings, err, "o-", color=pl.CAT[k], label=f"h = {hp} nm")
    ax[1].set_xticks(spacings, [str(a) for a in spacings])
    ax[1].xaxis.set_minor_formatter(pl.matplotlib.ticker.NullFormatter())
    ax[1].set_xlabel("Point-charge spacing (nm)")
    ax[1].set_ylabel("Relative error vs continuum")
    ax[1].legend(fontsize=7)
    ax[1].set_title("b  Discrete charges converge", loc="left", fontsize=9)
    fig.tight_layout()
    fig.savefig(REPORT_FIGURES / "val_cylinder_field.png")
    out = {
        "radius_nm": c.radius,
        "sigma_e_per_nm2": c.sigma,
        "kappa_per_nm": kappa,
        "u_contact_kT_salt_inside": float(u_in[0]),
        "u_contact_kT_salt_excluded": float(u_out[0]),
        "table_max_rel_err": table_err,
        "lattice_max_rel_err": {str(a): float(np.max(np.abs(lattice[a] / u_exact_pts - 1))) for a in spacings},
    }
    print(json.dumps(out, indent=2))
    return out


def single_bead_params(**changes) -> SimParams:
    base = SimParams().replace(
        chain={"name": "K1", "sequence": "K", "charge_termini": "none"},
        run={"friction": 1.0, "n_equil": 20_000, "n_steps": 2_000_000, "save_every": 10},
    )
    return base.replace(**changes)


def check_anchor():
    """Equipartition: with only the spring, <|r - r0|^2> = 3 kT / k for any mass and friction."""
    p = single_bead_params(cylinder={"enabled": False})
    kT = physics.thermal_energy(p.solution.temp)
    expected = 3 * kT / p.anchor.k
    out = {"expected_msd_nm2": expected}
    for name, (builder, integ) in PIPELINES.items():
        d = run_openmm(p.replace(run={"seed": 5 if name == "api" else 6}), output_root() / "validation" / f"anchor_{name}", builder, integ)
        _, data = load(d)
        dr2 = ((data["positions"][:, 0] - p.anchor_point) ** 2).sum(-1)
        # Block standard error (samples are correlated).
        from anchored_idp.analysis import block_sem

        m, e = block_sem(dr2)
        ke = data["ekin"].mean() / (1.5 * kT)
        out[name] = {"msd_nm2": m, "sem": e, "ratio": m / expected, "ratio_sem": e / expected, "kinetic_T_ratio": ke}
    print(json.dumps(out, indent=2))
    return out


def boltzmann_height_density(p: SimParams, bins: np.ndarray) -> np.ndarray:
    """Exact p(h) for one bead: integrate exp(-U/kT) over the (x, y) plane on a fine grid; z is free."""
    c, a = p.cylinder, p.anchor
    eps_yu, kappa = physics.debye_huckel(p.solution)
    kT = physics.thermal_energy(p.solution.temp)
    props = physics.chain_properties(p.chain, p.solution)
    q, sig = props.charges[0], props.sigmas[0]
    x0, y0 = p.anchor_point[:2]
    xc, yc = p.cylinder_axis_xy
    span = 6 * np.sqrt(kT / a.k) + 1.0
    g = np.arange(-span, span, 0.004)
    X, Y = np.meshgrid(x0 + g, y0 + g, indexing="ij")
    rho = np.hypot(X - xc, Y - yc)
    hh = rho - c.radius
    u = 0.5 * a.k * ((X - x0) ** 2 + (Y - y0) ** 2)
    u += physics.wall_energy(hh, sig, p.model.eps_lj)
    inside = hh > 0
    u_el = np.zeros_like(hh)
    u_el[inside] = q * physics.cylinder_potential(rho[inside], c.radius, c.sigma, kappa, eps_yu, c.salt_inside)
    w = np.exp(-(u + u_el - u.min()) / kT) * inside
    dens, _ = np.histogram(hh.ravel(), bins=bins, weights=w.ravel(), density=True)
    return dens


def check_boltzmann():
    """A +1 bead on a weak spring next to a strongly charged cylinder samples the exact Boltzmann distribution."""
    p = single_bead_params(
        anchor={"k": 2.0}, cylinder={"sigma": -0.5}, run={"n_steps": 4_000_000, "save_every": 20}
    )
    bins = np.linspace(0.0, 4.0, 81)
    centers = 0.5 * (bins[1:] + bins[:-1])
    exact = boltzmann_height_density(p, bins)
    neutral = boltzmann_height_density(p.replace(cylinder={"sigma": 0.0}), bins)
    out = {"mean_h_exact_nm": float((centers * exact).sum() / exact.sum())}
    pl.setup()
    fig, ax = pl.plt.subplots(figsize=(3.6, 2.8))
    ax.plot(centers, exact, color=pl.REFERENCE, label="Exact Boltzmann")
    ax.plot(centers, neutral, color=pl.TEXT2, ls="--", lw=1.0, label="Exact, uncharged cylinder")
    for k, (name, (builder, integ)) in enumerate(PIPELINES.items()):
        d = run_openmm(p.replace(run={"seed": 7 + k}), output_root() / "validation" / f"boltzmann_{name}", builder, integ)
        _, data = load(d)
        xc, yc = p.cylinder_axis_xy
        h = np.hypot(data["positions"][:, 0, 0] - xc, data["positions"][:, 0, 1] - yc) - p.cylinder.radius
        hist, _ = np.histogram(h, bins=bins, density=True)
        label = "API + LangevinMiddle" if name == "api" else "Ab initio + BAOAB"
        ax.plot(centers, hist, "o", ms=3, color=pl.CAT[k], label=label)
        from anchored_idp.analysis import block_sem

        m, e = block_sem(h)
        out[name] = {"mean_h_nm": m, "sem": e, "max_abs_density_diff": float(np.max(np.abs(hist - exact)))}
    ax.set_xlabel("Height above surface, h (nm)")
    ax.set_ylabel("Probability density (1/nm)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(REPORT_FIGURES / "val_boltzmann_single_bead.png")
    print(json.dumps(out, indent=2))
    return out


CHECKS = {"equivalence": check_equivalence, "cylinder": check_cylinder, "anchor": check_anchor, "boltzmann": check_boltzmann}


def main():
    names = sys.argv[1:] or list(CHECKS)
    REPORT_FIGURES.mkdir(parents=True, exist_ok=True)
    DATA.mkdir(parents=True, exist_ok=True)
    summary = json.loads(SUMMARY.read_text()) if SUMMARY.exists() else {}
    for n in names:
        print(f"=== {n}")
        summary[n] = CHECKS[n]()
        SUMMARY.write_text(json.dumps(summary, indent=2, default=float))


if __name__ == "__main__":
    main()
