"""Evaluate a fixed partition in the original geometry and in a projection."""

import numpy as np
from sklearn.metrics import (
    silhouette_score, davies_bouldin_score, calinski_harabasz_score,
)


def evaluate_clustering(D, labels, embedding=None):
    """
    Application-agnostic clustering quality metrics.

    Returns dict with silhouette_hd (on D, Appadurai's high-dim score),
    silhouette_ld (on embedding if given), davies_bouldin,
    calinski_harabasz, n_clusters, n_noise, population_entropy
    (1.0 means balanced among multiple groups). Undefined scores are NaN.
    Labels of -1 mark noise and are excluded from scoring.
    """
    labels = np.asarray(labels)
    D = np.asarray(D)
    if labels.ndim != 1 or D.shape != (labels.size, labels.size):
        raise ValueError("Provide one label per row of a square distance matrix")
    if embedding is not None:
        embedding = np.asarray(embedding)
        if embedding.ndim != 2 or embedding.shape[0] != labels.size:
            raise ValueError("Provide one embedding row per frame")
    out = {}
    mask = labels != -1  # ignore HDBSCAN noise in quality metrics
    uniq = np.unique(labels[mask])
    out["n_clusters"] = int(uniq.size)
    out["n_noise"] = int((labels == -1).sum())

    # Silhouette needs at least two clusters and one non-singleton.
    if 2 <= uniq.size < mask.sum():
        out["silhouette_hd"] = float(
            silhouette_score(D[np.ix_(mask, mask)], labels[mask],
                             metric="precomputed"))
        if embedding is not None:
            out["silhouette_ld"] = float(
                silhouette_score(embedding[mask], labels[mask]))
            out["dual_product"] = out["silhouette_hd"] * out["silhouette_ld"]
        # DB / CH need a vector space; use embedding if available
        if embedding is not None:
            out["davies_bouldin"] = float(
                davies_bouldin_score(embedding[mask], labels[mask]))
            out["calinski_harabasz"] = float(
                calinski_harabasz_score(embedding[mask], labels[mask]))
    else:
        out["silhouette_hd"] = float("nan")
        if embedding is not None:
            for key in ("silhouette_ld", "dual_product", "davies_bouldin",
                        "calinski_harabasz"):
                out[key] = float("nan")

    # population balance
    counts = np.array([(labels[mask] == c).sum() for c in uniq], float)
    if counts.size == 0:
        out["population_entropy"] = float("nan")
        return out
    p = counts / counts.sum()
    H = -(p * np.log(p)).sum()
    out["population_entropy"] = float(H / np.log(len(p))) if len(p) > 1 else 0.0
    return out
