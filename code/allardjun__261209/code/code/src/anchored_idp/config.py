"""Parameter containers for the anchored-chain simulation.

All lengths are in nm, energies in kJ/mol, times in ps, charges in units of e.

Geometry convention:
the anchor point sits at the centre of the periodic box,
and the cylinder axis runs parallel to z,
displaced along -x so that the anchor point is `anchor.gap` from the cylinder surface.
"""

from __future__ import annotations

import dataclasses
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

# Histatin 5, 24 residues.
# Experimental Rg = 1.38 +/- 0.05 nm at 293 K, 0.15 M salt, pH 7.5 (Cragnell et al. 2016, as tabulated by Tesei & Lindorff-Larsen 2022).
HST5_SEQUENCE = "DSHAKRHHGYKRKFHEKHHSHRGY"
HST5_RG_EXP = (1.38, 0.05)

DEFAULT_RESIDUES = Path(__file__).resolve().parents[2] / "data" / "residues_CALVADOS2.csv"


@dataclass(frozen=True)
class ChainParams:
    name: str = "Hst5"
    sequence: str = HST5_SEQUENCE
    charge_termini: str = "both"  # CALVADOS convention: "none", "N", "C" or "both".
    kb: float = 8033.0  # Bond spring constant, kJ/mol/nm^2 (CALVADOS default).
    residues_file: str = str(DEFAULT_RESIDUES)


@dataclass(frozen=True)
class SolutionParams:
    temp: float = 293.0  # K
    ionic: float = 0.15  # M
    pH: float = 7.5


@dataclass(frozen=True)
class ModelParams:
    eps_lj_kcal: float = 0.2  # Ashbaugh-Hatch energy scale, kcal/mol (CALVADOS 2).
    cutoff_lj: float = 2.0  # nm (CALVADOS 2).
    cutoff_yu: float = 4.0  # nm

    @property
    def eps_lj(self) -> float:
        """Ashbaugh-Hatch energy scale in kJ/mol."""
        return self.eps_lj_kcal * 4.184


@dataclass(frozen=True)
class CylinderParams:
    enabled: bool = True
    radius: float = 5.0  # nm
    sigma: float = -0.2  # Surface charge density, e/nm^2.
    # True: salt ions may sit inside the cylinder, which matches a sum of CALVADOS Yukawa pairs.
    # False: the interior excludes salt, the usual Debye-Hueckel boundary-value problem.
    salt_inside: bool = True
    wall_eps: float | None = None  # WCA wall energy, kJ/mol; None means use the CALVADOS eps_lj.


@dataclass(frozen=True)
class AnchorParams:
    enabled: bool = True
    k: float = 10_000.0  # Spring constant, kJ/mol/nm^2.
    gap: float = 1.0  # Distance from cylinder surface to anchor point, nm.
    bead: int = 0  # Index of the anchored bead (0 = N-terminus).


@dataclass(frozen=True)
class RunParams:
    dt: float = 0.01  # ps, CALVADOS default (10 fs).
    friction: float = 0.01  # 1/ps, CALVADOS default.
    n_equil: int = 100_000
    n_steps: int = 1_000_000
    save_every: int = 1_000
    seed: int = 1
    platform: str = "CPU"
    threads: int = 1


@dataclass(frozen=True)
class SimParams:
    chain: ChainParams = field(default_factory=ChainParams)
    solution: SolutionParams = field(default_factory=SolutionParams)
    model: ModelParams = field(default_factory=ModelParams)
    cylinder: CylinderParams = field(default_factory=CylinderParams)
    anchor: AnchorParams = field(default_factory=AnchorParams)
    run: RunParams = field(default_factory=RunParams)
    box: float = 50.0  # Cubic periodic box edge, nm.

    @property
    def anchor_point(self) -> np.ndarray:
        return np.full(3, 0.5 * self.box)

    @property
    def cylinder_axis_xy(self) -> np.ndarray:
        """(x, y) of the cylinder axis."""
        c = self.anchor_point
        return np.array([c[0] - self.cylinder.radius - self.anchor.gap, c[1]])

    def replace(self, **changes: dict) -> SimParams:
        """Return a copy with sub-dataclass fields changed, e.g. replace(cylinder={"sigma": -0.5})."""
        kwargs = {}
        for key, value in changes.items():
            current = getattr(self, key)
            if dataclasses.is_dataclass(current) and isinstance(value, dict):
                kwargs[key] = dataclasses.replace(current, **value)
            else:
                kwargs[key] = value
        return dataclasses.replace(self, **kwargs)

    def to_dict(self) -> dict:
        return dataclasses.asdict(self)

    def to_json(self, path: str | Path) -> None:
        Path(path).write_text(json.dumps(self.to_dict(), indent=2))

    @classmethod
    def from_dict(cls, d: dict) -> SimParams:
        return cls(
            chain=ChainParams(**d["chain"]),
            solution=SolutionParams(**d["solution"]),
            model=ModelParams(**d["model"]),
            cylinder=CylinderParams(**d["cylinder"]),
            anchor=AnchorParams(**d["anchor"]),
            run=RunParams(**d["run"]),
            box=d["box"],
        )
