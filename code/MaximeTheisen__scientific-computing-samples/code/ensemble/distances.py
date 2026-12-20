"""Pairwise distances between trajectory frames."""

from __future__ import annotations

import numpy as np
from scipy.spatial.distance import pdist, squareform
from sklearn.preprocessing import StandardScaler

from .features import FeatureResult


def _zscore(x):
    sc = StandardScaler()
    return sc.fit_transform(x), sc


def concat_features(feature_results, weights=None, standardize=True):
    """
    Concatenate several per-frame FeatureResults into one feature block.

    Standardise individual columns if requested. Wider blocks can still
    dominate the distance. Use explicit block weights to control this.

    RMSD-style (precomputed distance matrix) featurizers cannot be
    concatenated this way -- raises ValueError if one is passed.
    """
    blocks = []
    names = []
    for fr in feature_results:
        if fr.is_distance_matrix:
            raise ValueError(
                f"Featurizer {fr.name!r} returns a precomputed distance "
                f"matrix and cannot be concatenated with per-frame features."
            )
        x = fr.data.astype(np.float64)
        if standardize:
            x, _ = _zscore(x)
        blocks.append(x)
        names.append(fr.name)
    if weights is not None:
        if len(weights) != len(blocks):
            raise ValueError("weights length must match number of blocks")
        blocks = [b * w for b, w in zip(blocks, weights)]
    data = np.concatenate(blocks, axis=1)
    return FeatureResult(
        data, is_distance_matrix=False,
        name="concat[" + "+".join(names) + "]",
        meta={"blocks": names, "weights": weights, "standardized": standardize},
    )


def build_distance_matrix(feature_result, metric="euclidean",
                          standardize=False):
    """
    Produce a symmetric (n_frames, n_frames) float32 distance matrix.

    Parameters
    ----------
    feature_result : FeatureResult
    metric : str
        One of: euclidean, rmsd_of_features, cosine, correlation,
        precomputed. (precomputed is auto-selected if the FeatureResult
        already is a distance matrix.)
    standardize : bool
        z-score per-frame features before computing distances. Ignored
        for precomputed distance matrices. Recommended False for
        rmsd_of_features (Appadurai uses raw energy RMSD), True can help
        euclidean on heterogeneous features.

    Returns
    -------
    np.ndarray (n, n) float32, symmetric, zero diagonal.
    """
    if feature_result.is_distance_matrix or metric == "precomputed":
        D = np.asarray(feature_result.data, dtype=np.float32)
        if D.ndim != 2 or D.shape[0] != D.shape[1]:
            raise ValueError("Precomputed distances must form a square matrix")
        if not np.isfinite(D).all() or (D < 0).any():
            raise ValueError("Distances must be finite and non-negative")
        D = 0.5 * (D + D.T)
        np.fill_diagonal(D, 0.0)
        return D

    X = feature_result.data.astype(np.float64)
    if standardize:
        X, _ = _zscore(X)

    if metric == "euclidean":
        D = squareform(pdist(X, metric="euclidean"))
    elif metric == "rmsd_of_features":
        # ||x_a - x_b|| / sqrt(n_features) -- Appadurai "RMSD of energies"
        n_feat = X.shape[1]
        D = squareform(pdist(X, metric="euclidean")) / np.sqrt(n_feat)
    elif metric == "cosine":
        D = squareform(pdist(X, metric="cosine"))
    elif metric == "correlation":
        D = squareform(pdist(X, metric="correlation"))
    else:
        raise ValueError(f"Unknown metric {metric!r}")

    D = D.astype(np.float32)
    D = 0.5 * (D + D.T)
    np.fill_diagonal(D, 0.0)
    return D


def save_distance_matrix(D, path):
    """Write in the flat binary float32 format the Appadurai script reads."""
    D.astype(np.float32).tofile(path)


def load_distance_matrix(path):
    """Read back the Appadurai-format flat binary matrix."""
    data = np.fromfile(path, np.float32)
    n = int(np.sqrt(len(data)))
    return data.reshape(n, n)
