"""Recover residue identities from scores in surface-atom order."""

from dataclasses import dataclass
import re

import numpy as np
from sklearn.neighbors import KDTree


@dataclass(frozen=True)
class Pocket:
    frame: str
    pocket_id: int
    residue_ids: tuple[str, ...]
    score_rows: tuple[int, ...]
    mean_probability: float


def _xyz(values):
    points = np.asarray(values, dtype=float)
    if points.ndim != 2 or points.shape[1] != 3 or not np.isfinite(points).all():
        raise ValueError("Expected finite coordinates with shape (n, 3)")
    return points


def _indices(values, size):
    idx = np.asarray(values)
    if idx.ndim != 1 or idx.dtype.kind not in "iu":
        raise ValueError("Expected a one-dimensional integer index")
    if np.any(idx < 0) or np.any(idx >= size):
        raise ValueError("Atom index outside the source array")
    return idx


def _match_residues(coords, pdb_coords, residue_ids, tolerance):
    if len(pdb_coords) == 0 or len(pdb_coords) != len(residue_ids):
        raise ValueError("Expected one residue ID per original heavy atom")
    if any(not re.fullmatch(r"-?\d+[A-Za-z]", rid) for rid in residue_ids):
        raise ValueError("Expected residue number followed by one chain letter")
    if not len(coords):
        return []

    # MOL2 can renumber residues. Look up each atom in the original frame.
    distances, indices = KDTree(pdb_coords).query(coords, k=min(2, len(pdb_coords)))
    if np.any(distances[:, 0] > tolerance):
        raise ValueError("No matching frame atom within tolerance")
    if distances.shape[1] == 2 and np.any(np.isclose(distances[:, 0], distances[:, 1])):
        raise ValueError("Ambiguous nearest frame atom")
    nearest = indices[:, 0]
    if len(np.unique(nearest)) != len(nearest):
        raise ValueError("Multiple scores map to the same frame atom")
    return [residue_ids[j] for j in nearest]


def cluster_pos_atoms(coords, eps=5.0, min_samples=5):
    """DBSCAN on positive atoms' xyz. Returns list of 1-D index arrays
    into `coords`, one per cluster, noise dropped."""
    from sklearn.cluster import DBSCAN
    if len(coords) < min_samples:
        return []
    labels = DBSCAN(eps=eps, min_samples=min_samples).fit_predict(coords)
    out = []
    for lbl in sorted(set(labels)):
        if lbl == -1:
            continue
        out.append(np.where(labels == lbl)[0])
    # Rank by atom count. Cluster size is not a confidence estimate.
    out.sort(key=lambda a: -len(a))
    return out


def pockets_for_frame(frame, probs, atom_indices, surf_mask, mol2_coords,
                      pdb_coords, residue_ids, *, threshold=0.3, eps=5.0,
                      min_samples=5, tolerance=1.0):
    """Use zero-based indices and coordinates in angstroms in a common frame.

    Each row of probs corresponds to a selected surface atom. A boolean mask
    selects rows in order. An integer selector can also reorder them.
    """
    if not frame or not 0 <= threshold <= 1:
        raise ValueError("Expected a frame identifier and a threshold in [0, 1]")
    if not np.isfinite(tolerance) or tolerance < 0:
        raise ValueError("Expected a finite nonnegative matching tolerance")
    probs = np.asarray(probs, dtype=float)
    if probs.ndim == 2 and probs.shape[1] == 2:
        probs = probs[:, 1]
    if probs.ndim != 1 or not np.all((0 <= probs) & (probs <= 1)):
        raise ValueError("Expected pocket probabilities in [0, 1], shape (n,) or (n, 2)")

    mol2_coords = _xyz(mol2_coords)
    atom_indices = _indices(atom_indices, len(mol2_coords))
    surf_mask = np.asarray(surf_mask)
    if surf_mask.dtype.kind == "b":
        if surf_mask.shape != atom_indices.shape:
            raise ValueError("Surface mask length differs from atom index length")
    else:
        surf_mask = _indices(surf_mask, len(atom_indices))
    mol2_idx_per_npy = atom_indices[surf_mask]
    if len(mol2_idx_per_npy) != len(probs):
        raise ValueError("Score count differs from surface atom count")
    coords = mol2_coords[mol2_idx_per_npy]
    per_atom_rid = _match_residues(coords, _xyz(pdb_coords), residue_ids, tolerance)

    # DBSCAN labels refer to the filtered array. Recover the input score rows.
    pos_idx = np.flatnonzero(probs > threshold)
    clusters = cluster_pos_atoms(coords[pos_idx], eps=eps, min_samples=min_samples)
    pockets = []
    for pid, cl in enumerate(clusters):
        atom_idx = pos_idx[cl]
        rids = sorted({per_atom_rid[int(i)] for i in atom_idx})
        pockets.append(Pocket(frame, pid, tuple(rids), tuple(map(int, atom_idx)),
                              float(probs[atom_idx].mean())))
    return pockets
