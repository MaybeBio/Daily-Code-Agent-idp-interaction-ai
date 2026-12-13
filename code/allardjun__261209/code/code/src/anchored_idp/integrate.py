"""Langevin integrators: OpenMM's built-in one and a from-scratch BAOAB."""

from __future__ import annotations

import numpy as np
import openmm
from openmm import unit

from .physics import thermal_energy


def langevin_middle(temp: float, friction: float, dt: float, seed: int) -> openmm.LangevinMiddleIntegrator:
    """OpenMM's LangevinMiddleIntegrator (Zhang et al. 2019), as CALVADOS uses."""
    integ = openmm.LangevinMiddleIntegrator(temp * unit.kelvin, friction / unit.picosecond, dt * unit.picoseconds)
    integ.setRandomNumberSeed(seed)
    return integ


def baoab(temp: float, friction: float, dt: float, seed: int) -> openmm.CustomIntegrator:
    """BAOAB Langevin splitting (Leimkuhler & Matthews 2013), written as an OpenMM CustomIntegrator.

    B: half kick, A: half drift, O: exact Ornstein-Uhlenbeck velocity update, A: half drift, B: half kick.
    """
    a = np.exp(-friction * dt)
    integ = openmm.CustomIntegrator(dt)
    integ.addGlobalVariable("a", a)
    integ.addGlobalVariable("b", np.sqrt(1 - a * a))
    integ.addGlobalVariable("kT", thermal_energy(temp))
    integ.addUpdateContextState()
    integ.addComputePerDof("v", "v + 0.5*dt*f/m")
    integ.addComputePerDof("x", "x + 0.5*dt*v")
    integ.addComputePerDof("v", "a*v + b*sqrt(kT/m)*gaussian")
    integ.addComputePerDof("x", "x + 0.5*dt*v")
    integ.addComputePerDof("v", "v + 0.5*dt*f/m")
    integ.setRandomNumberSeed(seed)
    return integ


def make_integrator(kind: str, temp: float, friction: float, dt: float, seed: int) -> openmm.Integrator:
    if kind == "langevin_middle":
        return langevin_middle(temp, friction, dt, seed)
    if kind == "baoab":
        return baoab(temp, friction, dt, seed)
    raise ValueError(f"unknown integrator {kind!r}")
