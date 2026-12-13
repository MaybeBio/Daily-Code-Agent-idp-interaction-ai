"""Sequence-composition features used in condensate and disorder studies (window-based, no external tools)."""
from __future__ import annotations

import numpy as np

from .regions import smooth

KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
      "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}
PRION_LIKE = set("QNSGY")   # residue classes enriched in prion-like domains (Alberti 2009; Lancaster 2014)


def windowed_entropy(seq: str, window: int = 25) -> np.ndarray:
    """Shannon entropy (bits) of residue composition in a centred window; low values = low complexity."""
    n = len(seq)
    half = window // 2
    out = np.zeros(n)
    for i in range(n):
        w = seq[max(0, i - half): i + half + 1]
        _, cnt = np.unique(list(w), return_counts=True)
        p = cnt / cnt.sum()
        out[i] = -(p * np.log2(p)).sum()
    return out


def prion_like_fraction(seq: str, window: int = 41) -> np.ndarray:
    return smooth([c in PRION_LIKE for c in seq], window)


def hydropathy(seq: str, window: int = 11) -> np.ndarray:
    return smooth([KD.get(c, 0.0) for c in seq], window)


def net_charge_per_residue(seq: str, window: int = 21) -> np.ndarray:
    q = [(c in "KR") - (c in "DE") for c in seq]
    return smooth(q, window)


def composition_table(seq: str) -> dict:
    n = len(seq)
    return {"length": n, "frac_QNSGY": sum(c in PRION_LIKE for c in seq) / n,
            "frac_G": seq.count("G") / n, "frac_aromatic": sum(c in "FWY" for c in seq) / n,
            "frac_charged": sum(c in "DEKR" for c in seq) / n, "frac_R": seq.count("R") / n,
            "frac_Y": seq.count("Y") / n, "mean_KD": float(np.mean([KD.get(c, 0.0) for c in seq]))}
