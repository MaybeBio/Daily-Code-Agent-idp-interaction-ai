"""Segment a per-residue confidence profile into ordered and low-confidence (likely disordered) regions."""
from __future__ import annotations

import numpy as np

BANDS = {"very low (<50)": (0, 50), "low (50-70)": (50, 70), "confident (70-90)": (70, 90), "very high (>=90)": (90, 101)}


def band_fractions(plddt) -> dict:
    p = np.asarray(plddt)
    return {k: float(np.mean((p >= lo) & (p < hi))) for k, (lo, hi) in BANDS.items()}


def smooth(x, window: int = 11) -> np.ndarray:
    """Centred running mean with edge handling (shrinking window), so no length change or edge bias."""
    x = np.asarray(x, float)
    if window <= 1:
        return x.copy()
    half = window // 2
    c = np.concatenate([[0.0], np.cumsum(x)])
    idx = np.arange(len(x))
    lo, hi = np.clip(idx - half, 0, len(x)), np.clip(idx + half + 1, 0, len(x))
    return (c[hi] - c[lo]) / (hi - lo)


def runs(mask) -> list[tuple[int, int]]:
    """Half-open (start, end) index intervals of consecutive True values."""
    m = np.concatenate([[False], np.asarray(mask, bool), [False]]).astype(int)
    d = np.diff(m)
    return list(zip(np.where(d == 1)[0].tolist(), np.where(d == -1)[0].tolist()))


def disordered_mask(plddt, threshold: float = 50.0, window: int = 11, min_len: int = 20, max_gap: int = 5) -> np.ndarray:
    """Residues in low-confidence stretches.

    Smoothed pLDDT < threshold, short gaps (<= max_gap) bridged, stretches shorter than min_len dropped
    (short loops are common inside folded domains and are not 'disordered regions').
    """
    low = smooth(plddt, window) < threshold
    bridged = low.copy()
    for s, e in runs(~low):
        if 0 < s and e < len(low) and (e - s) <= max_gap:
            bridged[s:e] = True
    out = np.zeros(len(low), bool)
    for s, e in runs(bridged):
        if e - s >= min_len:
            out[s:e] = True
    return out


def segments(plddt, **kw) -> list[dict]:
    """Alternate ordered / disordered segments, 1-based inclusive residue coordinates."""
    m = disordered_mask(plddt, **kw)
    bounds = [0] + [i for i in range(1, len(m)) if m[i] != m[i - 1]] + [len(m)]
    out = []
    for s, e in zip(bounds[:-1], bounds[1:]):
        out.append({"start": s + 1, "end": e, "length": e - s, "state": "disordered" if m[s] else "ordered",
                    "mean_plddt": float(np.mean(np.asarray(plddt)[s:e]))})
    return out
