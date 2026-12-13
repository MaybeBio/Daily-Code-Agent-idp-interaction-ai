"""Trajectory analysis: chain size, height above the cylinder, and error bars."""

from __future__ import annotations

import numpy as np

from .config import SimParams


def radius_of_gyration(pos: np.ndarray, masses: np.ndarray) -> np.ndarray:
    """Mass-weighted Rg per frame (nm), the same definition CALVADOS uses. pos has shape (T, N, 3)."""
    w = masses / masses.sum()
    com = np.einsum("tni,n->ti", pos, w)
    d2 = ((pos - com[:, None, :]) ** 2).sum(-1)
    return np.sqrt(d2 @ w)


def end_to_end(pos: np.ndarray) -> np.ndarray:
    return np.linalg.norm(pos[:, -1] - pos[:, 0], axis=-1)


def heights(pos: np.ndarray, params: SimParams) -> np.ndarray:
    """Distance of each bead centre from the cylinder surface, h = rho - R, shape (T, N)."""
    xc, yc = params.cylinder_axis_xy
    rho = np.hypot(pos[..., 0] - xc, pos[..., 1] - yc)
    return rho - params.cylinder.radius


def gyration_components(pos: np.ndarray, masses: np.ndarray, params: SimParams) -> dict[str, np.ndarray]:
    """Rg split into axial (z), radial and azimuthal parts, in the local cylinder frame at the chain centre of mass.

    The three squared parts add up to Rg^2.
    """
    w = masses / masses.sum()
    com = np.einsum("tni,n->ti", pos, w)
    d = pos - com[:, None, :]
    xc, yc = params.cylinder_axis_xy
    er = com[:, :2] - np.array([xc, yc])
    er /= np.linalg.norm(er, axis=1, keepdims=True)
    et = np.column_stack([-er[:, 1], er[:, 0]])
    dr = np.einsum("tni,ti->tn", d[..., :2], er)
    dt = np.einsum("tni,ti->tn", d[..., :2], et)
    dz = d[..., 2]
    return {
        "axial": np.sqrt(dz**2 @ w),
        "radial": np.sqrt(dr**2 @ w),
        "azimuthal": np.sqrt(dt**2 @ w),
    }


def block_sem(x: np.ndarray, min_blocks: int = 16) -> tuple[float, float]:
    """Mean and standard error by repeated block doubling (Flyvbjerg & Petersen 1989).

    The SEM grows with block size until blocks are longer than the correlation time, then plateaus.
    We report the largest SEM among levels with at least min_blocks blocks, a simple and conservative plateau estimate.
    """
    x = np.asarray(x, dtype=float)
    mean = x.mean()
    sems = []
    y = x.copy()
    while len(y) >= min_blocks:
        sems.append(y.std(ddof=1) / np.sqrt(len(y)))
        if len(y) % 2:
            y = y[:-1]
        y = 0.5 * (y[0::2] + y[1::2])
    return mean, max(sems) if sems else np.nan


def calvados_block_sem(x: np.ndarray) -> tuple[float, float]:
    """Mean and SEM using CALVADOS's BlockAnalysis (the package route)."""
    from calvados.BLOCKING.main import BlockAnalysis

    ba = BlockAnalysis(np.asarray(x, dtype=float))
    ba.SEM()
    return float(np.mean(x)), float(ba.sem)
