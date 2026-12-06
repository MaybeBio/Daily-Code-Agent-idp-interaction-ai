"""Shared code for the GRAFENE-style comparison: loading features, PCA distance, pair labels.

Used by length_sensitivity.py (and later scripts), so all use identical steps to evaluate.py.
"""
import csv
from pathlib import Path

import numpy as np

P = Path("data/processed")


def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def load_features(domains, cutoffs=None):
    """feat[(name, cutoff, K)] = (n_domains x n_features); K is None for unordered sets.
    Adds the Norm versions (count / total)."""
    feat = {}
    keep = (lambda c: True) if cutoffs is None else (lambda c: c in set(cutoffs))
    for i, d in enumerate(domains):
        for r in read_tsv(P / "graphlets" / f"{d}.tsv"):
            if keep(float(r["cutoff"])):
                feat.setdefault(("Graphlet-3-4", float(r["cutoff"]), None), [None] * len(domains))[i] = \
                    [float(r[f"G{k}"]) for k in range(1, 9)]
        for r in read_tsv(P / "ordered_graphlets" / f"{d}.tsv"):
            if keep(float(r["cutoff"])):
                feat.setdefault(("OrderedGraphlet-3-4", float(r["cutoff"]), int(r["K"])),
                                [None] * len(domains))[i] = [float(x) for k, x in r.items() if k.startswith("O")]
        for r in read_tsv(P / "network_measures" / f"{d}.tsv"):
            if keep(float(r["cutoff"])):
                feat.setdefault(("Existing-all", float(r["cutoff"]), None), [None] * len(domains))[i] = \
                    [float(x) if x != "" else np.nan for k, x in r.items() if k != "cutoff"]
    feat = {k: np.array(v, dtype=float) for k, v in feat.items()}
    for (name, c, K) in [k for k in feat if k[0] in ("Graphlet-3-4", "OrderedGraphlet-3-4")]:
        X = feat[(name, c, K)]
        tot = X.sum(axis=1, keepdims=True)
        feat[("Norm" + name, c, K)] = np.divide(X, tot, out=np.zeros_like(X), where=tot > 0)
    return feat


def pca_distance(X, scale, ev):
    """GRAFENE: PCA, first r >= 2 PCs with >= 90% variance, distance = 1 - cosine."""
    X = X - X.mean(axis=0)
    if scale:
        sd = X.std(axis=0)
        X = np.divide(X, sd, out=np.zeros_like(X), where=sd > 0)
    U, S, _ = np.linalg.svd(X, full_matrices=False)
    var = S ** 2 / max((S ** 2).sum(), 1e-300)
    r = max(ev["pca_min_components"], int(np.searchsorted(np.cumsum(var), ev["pca_variance"]) + 1))
    r = min(r, len(S))
    Z = U[:, :r] * S[:r]
    norm = np.linalg.norm(Z, axis=1, keepdims=True)
    Zn = np.divide(Z, norm, out=np.zeros_like(Z), where=norm > 0)
    return 1 - Zn @ Zn.T, r, float(np.cumsum(var)[r - 1])


def level_targets(meta, iu):
    """level -> (y, keep): y = positive pair; keep = pairs used at that level."""
    lab = {k: np.array([m[k] for m in meta]) for k in ("class", "fold", "superfamily")}
    same = {k: (v[:, None] == v[None, :])[iu] for k, v in lab.items()}
    allp = np.ones_like(same["class"])
    return {"class": (same["class"], allp),
            "fold": (same["fold"], allp),
            "fold_nohomology": (same["fold"] & ~same["superfamily"], ~same["superfamily"])}
