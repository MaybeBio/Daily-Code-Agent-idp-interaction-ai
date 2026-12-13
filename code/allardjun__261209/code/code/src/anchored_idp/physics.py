"""Ab initio physics: residue properties, pair potentials and the cylinder field.

Nothing here imports CALVADOS.
The tests compare these functions against the CALVADOS implementation.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import constants as sc
from scipy import special

from .config import ChainParams, ModelParams, SolutionParams


# ---------------------------------------------------------------- residues


@dataclass(frozen=True)
class ChainProperties:
    """Per-bead properties of one chain."""

    sequence: str
    masses: np.ndarray  # Da
    charges: np.ndarray  # e
    sigmas: np.ndarray  # nm
    lambdas: np.ndarray  # dimensionless
    bond_lengths: np.ndarray  # nm, one per bond

    @property
    def n(self) -> int:
        return len(self.sequence)


def chain_properties(chain: ChainParams, solution: SolutionParams) -> ChainProperties:
    """Bead masses, charges and Ashbaugh-Hatch parameters for a sequence.

    Charges follow the CALVADOS convention.
    K and R carry +1, D and E carry -1.
    His carries the Henderson-Hasselbalch fraction 1/(1+10^(pH-6)).
    Charged termini add +1 to the first bead and -1 to the last, plus 2 Da and 16 Da of mass.
    """
    table = pd.read_csv(chain.residues_file).set_index("one")
    seq = chain.sequence
    rows = table.loc[list(seq)]
    charges = rows["q"].to_numpy(dtype=float).copy()
    his = np.array([s == "H" for s in seq])
    charges[his] = 1.0 / (1.0 + 10 ** (solution.pH - 6.0))
    masses = rows["MW"].to_numpy(dtype=float).copy()
    if chain.charge_termini in ("N", "both"):
        charges[0] += 1.0
        masses[0] += 2.0
    if chain.charge_termini in ("C", "both"):
        charges[-1] -= 1.0
        masses[-1] += 16.0
    bl = rows["bondlength"].to_numpy(dtype=float)
    return ChainProperties(
        sequence=seq,
        masses=masses,
        charges=charges,
        sigmas=rows["sigmas"].to_numpy(dtype=float),
        lambdas=rows["lambdas"].to_numpy(dtype=float),
        bond_lengths=0.5 * (bl[:-1] + bl[1:]),
    )


# ---------------------------------------------------------------- electrostatics


def thermal_energy(temp: float) -> float:
    """kT in kJ/mol."""
    return sc.R * temp * 1e-3


def water_permittivity(temp: float) -> float:
    """Relative permittivity of water versus temperature (Akerlof & Oshry 1950 fit, as used in CALVADOS)."""
    t = temp
    return 5321 / t + 233.76 - 0.9297 * t + 0.1417e-2 * t**2 - 0.8292e-6 * t**3


def bjerrum_length(temp: float) -> float:
    """Bjerrum length in nm."""
    eps_r = water_permittivity(temp)
    return sc.e**2 / (4 * np.pi * sc.epsilon_0 * eps_r * sc.k * temp) * 1e9


def debye_huckel(solution: SolutionParams) -> tuple[float, float]:
    """Yukawa prefactor eps_yu = lB*kT (kJ/mol nm) and inverse Debye length kappa (1/nm).

    Monovalent salt is assumed, so kappa^2 = 8 pi lB I.
    """
    lb = bjerrum_length(solution.temp)
    number_density = solution.ionic * sc.N_A * 1e3 / 1e27  # mol/L -> ions per nm^3
    kappa = np.sqrt(8 * np.pi * lb * number_density)
    return lb * thermal_energy(solution.temp), kappa


def yukawa_pair(r, qi, qj, eps_yu: float, kappa: float, rc: float | None = None):
    """CALVADOS Debye-Hueckel pair energy, truncated and shifted at rc if given."""
    r = np.asarray(r, dtype=float)
    u = qi * qj * eps_yu * np.exp(-kappa * r) / r
    if rc is not None:
        u = np.where(r < rc, u - qi * qj * eps_yu * np.exp(-kappa * rc) / rc, 0.0)
    return u


def ashbaugh_hatch_pair(r, sigma: float, lam: float, eps: float, rc: float):
    """Ashbaugh-Hatch pair energy (truncated, shifted Lennard-Jones with tunable attraction)."""
    r = np.asarray(r, dtype=float)

    def lj(x):
        return 4 * eps * ((sigma / x) ** 12 - (sigma / x) ** 6)

    rmin = 2 ** (1 / 6) * sigma
    shift = lj(rc)
    u = np.where(r <= rmin, lj(r) - lam * shift + eps * (1 - lam), lam * (lj(r) - shift))
    return np.where(r < rc, u, 0.0)


# ---------------------------------------------------------------- cylinder


def cylinder_prefactor(cyl_radius: float, sigma: float, kappa: float, eps_yu: float, salt_inside: bool) -> float:
    """Amplitude A (kJ/mol per unit charge) in U(rho) = q * A * K0(kappa*rho) for rho >= R.

    salt_inside=True superposes CALVADOS Yukawa pairs over the charged shell.
    Using the Bessel addition theorem, A = 4 pi eps_yu sigma R I0(kappa R).
    salt_inside=False solves linearised Poisson-Boltzmann outside a salt-free cylinder.
    Gauss's law at the surface then gives A = 4 pi eps_yu sigma / (kappa K1(kappa R)).
    For kappa*R << 1 both reduce to a screened line charge.
    For kappa*R >> 1 the salt-inside amplitude is half the other, because the surface charge is screened from both sides.
    """
    if salt_inside:
        return 4 * np.pi * eps_yu * sigma * cyl_radius * special.i0(kappa * cyl_radius)
    return 4 * np.pi * eps_yu * sigma / (kappa * special.k1(kappa * cyl_radius))


def cylinder_potential(rho, cyl_radius: float, sigma: float, kappa: float, eps_yu: float, salt_inside: bool = True):
    """Energy (kJ/mol) of a unit charge at distance rho >= R from the axis of a uniformly charged cylinder.

    Evaluated with exponentially scaled Bessel functions so large kappa*R does not overflow.
    """
    rho = np.asarray(rho, dtype=float)
    a = kappa * cyl_radius
    b = kappa * rho
    if salt_inside:
        amp = 4 * np.pi * eps_yu * sigma * cyl_radius
        return amp * special.i0e(a) * special.k0e(b) * np.exp(a - b)
    amp = 4 * np.pi * eps_yu * sigma / kappa
    return amp * special.k0e(b) / special.k1e(a) * np.exp(a - b)


def cylinder_lattice(cyl_radius: float, length: float, spacing: float, sigma: float, center_xy, z0: float = 0.0):
    """Explicit point charges on the cylinder surface, for checking the continuum formula.

    Returns positions (N, 3) and the charge per site (e).
    Sites lie on rings spaced along z; each ring has round(2 pi R / spacing) sites.
    Alternate rings are rotated by half a site to reduce lattice artefacts.
    """
    n_theta = max(int(round(2 * np.pi * cyl_radius / spacing)), 3)
    n_z = max(int(round(length / spacing)), 1)
    dz = length / n_z
    theta = 2 * np.pi * np.arange(n_theta) / n_theta
    zs = z0 - 0.5 * length + dz * (np.arange(n_z) + 0.5)
    pos = []
    for k, z in enumerate(zs):
        th = theta + (np.pi / n_theta if k % 2 else 0.0)
        ring = np.column_stack(
            [center_xy[0] + cyl_radius * np.cos(th), center_xy[1] + cyl_radius * np.sin(th), np.full(n_theta, z)]
        )
        pos.append(ring)
    pos = np.concatenate(pos)
    q_site = sigma * (2 * np.pi * cyl_radius * length) / len(pos)
    return pos, q_site


def wall_energy(h, bead_sigma, eps: float):
    """Repulsive WCA wall between a bead of diameter bead_sigma and the cylinder surface, h = rho - R.

    The length scale is the bead radius s = bead_sigma/2, so the wall switches off at h = 2^(1/6) s.
    Below h = 0.8 s a linear ramp with matching slope takes over; this mirrors forces.cylinder_wall_force exactly.
    """
    h = np.asarray(h, dtype=float)
    s = 0.5 * float(bead_sigma)
    hlo = 0.8 * s
    hh = np.maximum(h, hlo)
    wca = 4 * eps * ((s / hh) ** 12 - (s / hh) ** 6) + eps
    slope = 4 * eps * (12 * s**12 / hlo**13 - 6 * s**6 / hlo**7)
    ramp = slope * np.clip(hlo - h, 0.0, None)
    return np.where(h < 2 ** (1 / 6) * s, wca + ramp, 0.0)
