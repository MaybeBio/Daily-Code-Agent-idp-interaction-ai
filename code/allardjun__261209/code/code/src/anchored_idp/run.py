"""Run simulations and save trajectories in one common format.

run_openmm: our own loop around an OpenMM Context, with either system builder and either integrator.
run_calvados: CALVADOS's own Sim.simulate() loop, with our anchor and cylinder forces added to its System.
Both write trajectory.npz (positions in nm) plus params.json and provenance.json.
"""

from __future__ import annotations

import time
from pathlib import Path

import numpy as np
import openmm
from openmm import unit

from . import io
from .build import build_abinitio, build_api
from .config import SimParams
from .integrate import make_integrator


def _platform(params: SimParams) -> tuple[openmm.Platform, dict]:
    plat = openmm.Platform.getPlatformByName(params.run.platform)
    props = {"Threads": str(params.run.threads)} if params.run.platform == "CPU" else {}
    return plat, props


def run_openmm(
    params: SimParams,
    outdir: str | Path,
    builder: str = "abinitio",
    integrator: str = "baoab",
    quiet: bool = False,
) -> Path:
    """Minimise, equilibrate and sample; save frames every run.save_every steps."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    if builder == "abinitio":
        bs = build_abinitio(params)
    elif builder == "api":
        bs = build_api(params, outdir / "calvados_build")
    else:
        raise ValueError(builder)
    r = params.run
    integ = make_integrator(integrator, params.solution.temp, r.friction, r.dt, r.seed)
    plat, props = _platform(params)
    context = openmm.Context(bs.system, integ, plat, props)
    context.setPositions(bs.positions)
    openmm.LocalEnergyMinimizer.minimize(context, 1.0, 5000)
    context.setVelocitiesToTemperature(params.solution.temp * unit.kelvin, r.seed)

    t0 = time.perf_counter()
    integ.step(r.n_equil)
    n_frames = r.n_steps // r.save_every
    n = bs.system.getNumParticles()
    pos = np.empty((n_frames, n, 3), dtype=np.float32)
    epot = np.empty(n_frames)
    ekin = np.empty(n_frames)
    for k in range(n_frames):
        integ.step(r.save_every)
        st = context.getState(getPositions=True, getEnergy=True)
        pos[k] = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        epot[k] = st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        ekin[k] = st.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole)
    wall = time.perf_counter() - t0
    if not quiet:
        rate = (r.n_equil + r.n_steps) / wall
        print(f"[{builder}/{integrator}] {r.n_equil + r.n_steps} steps in {wall:.1f} s ({rate:.0f} steps/s)", flush=True)

    np.savez_compressed(
        outdir / "trajectory.npz",
        positions=pos,
        epot=epot,
        ekin=ekin,
        time_ps=(np.arange(n_frames) + 1) * r.save_every * r.dt,
        masses=bs.masses,
        charges=bs.charges,
        sigmas=bs.sigmas,
    )
    params.to_json(outdir / "params.json")
    io.save_json(
        outdir / "provenance.json",
        {**io.provenance(), "builder": builder, "integrator": integrator, "wall_seconds": wall},
    )
    return outdir


def run_calvados(params: SimParams, outdir: str | Path) -> Path:
    """Run with CALVADOS's own simulate() loop (LangevinMiddleIntegrator, DCD output).

    CALVADOS has no separate equilibration for a single chain, so the run covers n_equil + n_steps.
    The first n_equil steps are dropped when converting the DCD to trajectory.npz.
    """
    import mdtraj as md

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    bs = build_api(params, outdir)
    t0 = time.perf_counter()
    bs.sim.simulate()
    wall = time.perf_counter() - t0
    r = params.run
    traj = md.load_dcd(outdir / f"{params.chain.name}.dcd", top=str(outdir / "top.pdb"))
    skip = r.n_equil // r.save_every
    pos = traj.xyz[skip:]
    np.savez_compressed(
        outdir / "trajectory.npz",
        positions=pos,
        time_ps=(np.arange(len(pos)) + skip + 1) * r.save_every * r.dt,
        masses=bs.masses,
        charges=bs.charges,
        sigmas=bs.sigmas,
    )
    params.to_json(outdir / "params.json")
    io.save_json(
        outdir / "provenance.json",
        {**io.provenance(), "builder": "api", "integrator": "calvados_simulate", "wall_seconds": wall},
    )
    print(f"[calvados] {r.n_equil + r.n_steps} steps in {wall:.1f} s", flush=True)
    return outdir


def load(outdir: str | Path) -> tuple[SimParams, dict]:
    import json

    outdir = Path(outdir)
    params = SimParams.from_dict(json.loads((outdir / "params.json").read_text()))
    data = dict(np.load(outdir / "trajectory.npz"))
    return params, data
