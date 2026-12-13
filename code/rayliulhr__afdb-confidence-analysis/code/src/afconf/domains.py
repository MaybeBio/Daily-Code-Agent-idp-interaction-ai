"""Domain segmentation from a predicted aligned error (PAE) matrix.

Residues inside one rigid domain have low mutual PAE; residues in different domains (or linked by flexible
linkers) have high PAE. Average-linkage hierarchical clustering on the symmetrised PAE, restricted to
confidently predicted residues, recovers domains without any structural alignment.
"""
from __future__ import annotations

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

from .regions import runs


def symmetrize(pae) -> np.ndarray:
    pae = np.asarray(pae, float)
    return (pae + pae.T) / 2.0


def pae_domains(pae, plddt, cutoff: float = 8.0, plddt_min: float = 70.0, min_size: int = 25,
                min_gap_merge: int = 3) -> list[dict]:
    """Return domains as dicts with 1-based inclusive residue ranges (contiguous pieces of one cluster).

    cutoff: mean intra-cluster PAE (A) at which the dendrogram is cut.
    plddt_min: only residues above this pLDDT take part (low-confidence residues have uninformative PAE).
    min_size: pieces shorter than this are discarded.
    """
    plddt = np.asarray(plddt, float)
    keep = np.where(plddt >= plddt_min)[0]
    if len(keep) < min_size:
        return []
    d = symmetrize(pae)[np.ix_(keep, keep)]
    np.fill_diagonal(d, 0.0)
    z = linkage(squareform(d, checks=False), method="average")
    labels = fcluster(z, t=cutoff, criterion="distance")
    lab_full = np.zeros(len(plddt), int)
    lab_full[keep] = labels
    out, k = [], 0
    for lab in np.unique(labels):
        mask = lab_full == lab
        # bridge tiny gaps (single low-confidence residues) inside a domain
        for s, e in runs(~mask):
            if 0 < s and e < len(mask) and (e - s) <= min_gap_merge:
                mask[s:e] = True
        for s, e in runs(mask):
            if e - s >= min_size:
                k += 1
                out.append({"start": s + 1, "end": e, "length": e - s,
                            "mean_plddt": float(plddt[s:e].mean()),
                            "mean_internal_pae": float(symmetrize(pae)[s:e, s:e].mean())})
    return sorted(out, key=lambda r: r["start"])
