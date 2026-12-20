"""Per-frame backbone features or a precomputed pairwise distance matrix."""

import numpy as np


class FeatureResult:
    """
    Wraps featurizer output.

    Attributes
    ----------
    data : np.ndarray
        Either (n_frames, n_features) per-frame features, OR
        (n_frames, n_frames) precomputed distance matrix.
    is_distance_matrix : bool
        True if `data` is already a conformation x conformation distance
        matrix (RMSD-style featurizers); False if it is per-frame features.
    name : str
        Human-readable featurizer name (used in filenames / logs).
    meta : dict
        Free-form metadata (atoms used, parameters, caveats).
    """

    def __init__(self, data, is_distance_matrix, name, meta=None):
        self.data = np.asarray(data)
        self.is_distance_matrix = bool(is_distance_matrix)
        self.name = name
        self.meta = meta or {}

    def __repr__(self):
        kind = "distance_matrix" if self.is_distance_matrix else "features"
        return f"<FeatureResult {self.name!r} {kind} shape={self.data.shape}>"


def backbone_dihedrals(traj):
    """
    Per-frame [sin(phi), cos(phi), sin(psi), cos(psi)] vector.

    sin/cos encoding removes the -180/+180 wraparound discontinuity so
    Euclidean distance in this space is meaningful.
    """
    import mdtraj as md

    phi_idx, phi = md.compute_phi(traj)
    psi_idx, psi = md.compute_psi(traj)
    feat = np.concatenate(
        [np.sin(phi), np.cos(phi), np.sin(psi), np.cos(psi)], axis=1
    )
    return FeatureResult(
        feat.astype(np.float32), is_distance_matrix=False,
        name="backbone_dihedrals",
        meta={"n_phi": int(phi.shape[1]), "n_psi": int(psi.shape[1])},
    )
