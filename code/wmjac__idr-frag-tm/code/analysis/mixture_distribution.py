"""
General-purpose sampling utilities for Dirichlet / Dirichlet–Multinomial style
mixture distributions.
"""

from __future__ import annotations

from typing import Optional, Tuple

import numpy as np

from sampling_utilities import _get_rng, _validate_positive

# -----------------------------
# Stick-breaking (GEM / PD) weights
# -----------------------------
def stick_breaking_weights(
    A: float,
    eps_mass: float = 1e-6,
    max_components: int = 100,
    rng: Optional[np.random.Generator] = None,
) -> np.ndarray:
    """
    Sample a truncated stick-breaking (GEM(A)) sequence:

        v_k ~ Beta(1, A)
        w_1 = v_1
        w_k = v_k * prod_{j<k}(1 - v_j)

    Truncate when remaining mass < eps_mass or when we reach max_components.

    Returns:
        weights: 1D array shape (K,), sum(weights) ~ 1 (renormalized)
    """
    _validate_positive("A", float(A))
    rng = _get_rng(rng)

    weights = []
    remaining = 1.0
    for _ in range(max_components):
        if remaining < eps_mass:
            break
        v = float(rng.beta(1.0, A))
        w = v * remaining
        weights.append(w)
        remaining -= w

    w_arr = np.asarray(weights, dtype=float)
    total = float(w_arr.sum())
    if total > 0.0:
        w_arr /= total
    return w_arr


# -----------------------------
# Sparse Dirichlet composition over n components
# -----------------------------
def sample_sparse_dirichlet_composition(
    n: int,
    A: float,
    eps_mass: float = 1e-6,
    max_components: int = 100,
    rng: Optional[np.random.Generator] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Approximate a sample from symmetric Dirichlet(A/n, ..., A/n) over n categories:

      1) Sample GEM(A) weights via stick-breaking (independent of n).
      2) Assign them to random distinct indices in {0, ..., n-1}.

    Returns:
        idx: int array shape (K,), distinct indices in [0, n)
        p:   float array shape (K,), nonnegative, sum(p) ~ 1
    """
    if n <= 0:
        raise ValueError(f"n must be > 0, got {n!r}")
    _validate_positive("A", float(A))
    rng = _get_rng(rng)

    p = stick_breaking_weights(A=A, eps_mass=eps_mass, max_components=max_components, rng=rng)
    K = int(len(p))
    if K == 0:
        return np.array([], dtype=int), np.array([], dtype=float)

    if K > n:
        # Extremely unlikely unless max_components > n and eps_mass is tiny,
        # but handle it defensively.
        K = n
        p = p[:K]
        p_sum = float(p.sum())
        if p_sum > 0:
            p = p / p_sum

    idx = rng.choice(n, size=K, replace=False)
    return idx.astype(int, copy=False), p.astype(float, copy=False)


# -----------------------------
# Dirichlet–Multinomial (sparse representation) over n components
# -----------------------------
def sample_sparse_dirichlet_multinomial(
    n: int,
    A: float,
    L: int,
    eps_mass: float = 1e-6,
    max_components: int = 100,
    rng: Optional[np.random.Generator] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Sample from a symmetric Dirichlet–Multinomial in n dimensions with:

        p ~ Dirichlet(A/n, ..., A/n)
        k | p ~ Multinomial(L, p)

    but keep the representation sparse by sampling a small support via
    stick-breaking and then drawing a multinomial only over that support.

    Returns:
        idx:    int array of indices with nonzero counts
        counts: int array of same length, positive counts summing to L
    """
    if L < 0:
        raise ValueError(f"L must be >= 0, got {L!r}")
    rng = _get_rng(rng)

    idx, p = sample_sparse_dirichlet_composition(
        n=n, A=A, eps_mass=eps_mass, max_components=max_components, rng=rng
    )
    K = int(len(idx))
    if K == 0:
        # Degenerate safety fallback: place all mass on one random index (if L>0)
        if L == 0:
            return np.array([], dtype=int), np.array([], dtype=int)
        j = int(rng.integers(0, n))
        return np.array([j], dtype=int), np.array([L], dtype=int)

    counts = rng.multinomial(int(L), p)
    mask = counts > 0
    return idx[mask].astype(int, copy=False), counts[mask].astype(int, copy=False)
