from __future__ import annotations

import numpy as np

from ._common import (
    sequence_to_zero_based_indices,
    validate_sequence,
)


def encode_count(sequence: str) -> np.ndarray:
    """COUNT20: sequence-level raw residue counts, dtype int32."""
    sequence = validate_sequence(sequence)
    indices = sequence_to_zero_based_indices(sequence)

    counts = np.bincount(
        indices,
        minlength=20,
    ).astype(np.int32, copy=False)

    if counts.shape != (20,):
        raise RuntimeError("COUNT20 shape invariant failed.")

    if int(counts.sum()) != len(sequence):
        raise RuntimeError("COUNT20 length identity failed.")

    return counts


def encode_composition(sequence: str) -> np.ndarray:
    """
    COMP20: length-normalized count vector.

    Contract:
      - calculation in float64;
      - simplex validated before persistence conversion;
      - output dtype float32.
    """
    sequence = validate_sequence(sequence)

    counts64 = encode_count(sequence).astype(
        np.float64,
        copy=False,
    )

    denominator = float(len(sequence))

    frequencies64 = counts64 / denominator

    if not np.all(np.isfinite(frequencies64)):
        raise RuntimeError("COMP20 produced non-finite values.")

    if np.any(frequencies64 < 0.0) or np.any(
        frequencies64 > 1.0
    ):
        raise RuntimeError("COMP20 range invariant failed.")

    if abs(float(frequencies64.sum()) - 1.0) > 1e-12:
        raise RuntimeError(
            "COMP20 float64 simplex invariant failed."
        )

    return frequencies64.astype(
        np.float32,
        copy=False,
    )
