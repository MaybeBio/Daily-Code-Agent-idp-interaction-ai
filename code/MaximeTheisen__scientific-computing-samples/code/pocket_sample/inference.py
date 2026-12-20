"""Pocket-only inference with an interchangeable encoder and no ligand input."""

from dataclasses import dataclass
from typing import Callable, Sequence

import numpy as np

from .mapping import Pocket


@dataclass(frozen=True)
class Frame:
    name: str
    xyz: np.ndarray
    residue_ids: tuple[str, ...]

    def select(self, pocket: Pocket) -> np.ndarray:
        """Gather the original coordinates in pocket residue order."""
        if pocket.frame != self.name:
            raise ValueError("Pocket and coordinates come from different frames")
        if self.xyz.shape != (len(self.residue_ids), 3) or not np.isfinite(self.xyz).all():
            raise ValueError("Expected one finite coordinate triple per atom")

        rows = {}
        for i, rid in enumerate(self.residue_ids):
            rows.setdefault(rid, []).append(i)
        if not pocket.residue_ids or set(pocket.residue_ids).difference(rows):
            raise ValueError("Pocket residues missing from frame")
        return self.xyz[[i for rid in pocket.residue_ids for i in rows[rid]]]


@dataclass(frozen=True)
class PocketVector:
    pocket: Pocket
    vector: np.ndarray


class PocketOnly:
    """Standalone adaptation of the pocket branch of my inference workflow.

    The injected encoder accepts a sequence of coordinate arrays, one per
    pocket, and returns a matrix in that order. Each array can have a
    different atom count if the encoder supports variable-sized inputs.
    """

    def __init__(self, encoder: Callable[[list[np.ndarray]], np.ndarray]):
        self.encoder = encoder

    def forward_p_only(self, inputs: Sequence[tuple[Frame, Pocket]]) -> list[PocketVector]:
        """Select residues, run only the pocket encoder and retain frame IDs."""
        if not inputs:
            return []
        keys = {(p.frame, p.pocket_id) for _, p in inputs}
        if len(keys) != len(inputs):
            raise ValueError("Duplicate pocket ID within a frame")

        coords = [frame.select(p) for frame, p in inputs]
        vectors = np.asarray(self.encoder(coords), dtype=float)
        if vectors.ndim != 2 or vectors.shape[0] != len(inputs) or not vectors.size:
            raise ValueError("Expected one nonempty vector per pocket")
        if not np.isfinite(vectors).all():
            raise ValueError("Non-finite pocket vector")
        return [PocketVector(p, row) for (_, p), row in zip(inputs, vectors)]
