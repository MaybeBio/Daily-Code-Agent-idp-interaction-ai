"""Benchmark: does AlphaFold confidence separate UniProt-annotated structured domains from disordered regions?"""
from __future__ import annotations

import numpy as np
from scipy.stats import rankdata


def auroc(scores_pos, scores_neg) -> float:
    """Probability that a random positive outscores a random negative (Mann-Whitney U / (n1*n2)); ties count 1/2."""
    pos, neg = np.asarray(scores_pos, float), np.asarray(scores_neg, float)
    r = rankdata(np.concatenate([pos, neg]))
    return float((r[: len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))


def annotation_masks(features: list[dict], length: int) -> tuple[np.ndarray, np.ndarray]:
    """(disordered, structured) boolean masks from UniProt features; residues in both classes are excluded from both."""
    dis = np.zeros(length, bool)
    stru = np.zeros(length, bool)
    for f in features:
        s, e = f["start"] - 1, f["end"]
        if f["type"] == "Region" and f["description"].lower().startswith("disordered"):
            dis[s:e] = True
        elif f["type"] in ("Domain", "Zinc finger", "DNA binding"):
            stru[s:e] = True
    both = dis & stru
    return dis & ~both, stru & ~both


def per_protein_auroc(per_protein: dict) -> dict:
    """AUROC within each protein that has both classes. per_protein: {name: (scores_pos, scores_neg)}."""
    return {k: auroc(p, n) for k, (p, n) in per_protein.items() if len(p) and len(n)}


def leave_one_protein_out_range(per_protein: dict) -> tuple[float, float]:
    """Min and max pooled AUROC when each protein is left out in turn (stability to any single protein)."""
    vals = []
    for out in per_protein:
        rest = {k: v for k, v in per_protein.items() if k != out and len(v[0]) and len(v[1])}
        vals.append(auroc(np.concatenate([v[0] for v in rest.values()]), np.concatenate([v[1] for v in rest.values()])))
    return float(min(vals)), float(max(vals))
