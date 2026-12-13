"""Inter-chain confidence metrics for predicted complexes.

Works on any N x N PAE matrix whose rows/columns are the concatenated chains (the layout written by AlphaFold-Multimer,
ColabFold and other co-folding tools), so it can be used to rank predicted binding interfaces.
"""
from __future__ import annotations

import numpy as np


def chain_slices(lengths) -> list[slice]:
    ends = np.cumsum(lengths)
    return [slice(int(e - l), int(e)) for e, l in zip(ends, lengths)]


def chain_pair_pae(pae, lengths) -> np.ndarray:
    """Mean PAE (A) of scored chain i aligned on chain j, as a (chains x chains) matrix."""
    pae = np.asarray(pae, float)
    sl = chain_slices(lengths)
    return np.array([[pae[a, b].mean() for b in sl] for a in sl])


def interface_residues(ca_xyz, lengths, i: int, j: int, cutoff: float = 8.0) -> tuple[np.ndarray, np.ndarray]:
    """Indices (chain-local) of residues of chains i and j whose C-alpha atoms are within cutoff (A)."""
    sl = chain_slices(lengths)
    a, b = np.asarray(ca_xyz)[sl[i]], np.asarray(ca_xyz)[sl[j]]
    d = np.linalg.norm(a[:, None, :] - b[None, :, :], axis=-1)
    return np.where((d < cutoff).any(1))[0], np.where((d < cutoff).any(0))[0]


def interface_pae(pae, ca_xyz, lengths, i: int = 0, j: int = 1, cutoff: float = 8.0) -> dict:
    """Mean PAE restricted to interface residues, both directions, plus the fraction of interface pairs with PAE < 5 A."""
    pae = np.asarray(pae, float)
    ra, rb = interface_residues(ca_xyz, lengths, i, j, cutoff)
    if len(ra) == 0 or len(rb) == 0:
        return {"n_interface_a": 0, "n_interface_b": 0, "mean_pae": float("nan"), "frac_pairs_lt5": float("nan")}
    sl = chain_slices(lengths)
    block_ab = pae[sl[i], sl[j]][np.ix_(ra, rb)]
    block_ba = pae[sl[j], sl[i]][np.ix_(rb, ra)]
    both = np.concatenate([block_ab.ravel(), block_ba.ravel()])
    return {"n_interface_a": int(len(ra)), "n_interface_b": int(len(rb)), "mean_pae": float(both.mean()),
            "frac_pairs_lt5": float((both < 5).mean())}
