from __future__ import annotations

import numpy as np

from .ordinal import encode_ordinal20


def encode_onehot(sequence: str) -> np.ndarray:
    """OHE20: native-length 20-column residue identity matrix."""
    ordinal = encode_ordinal20(sequence)

    output = np.zeros(
        (ordinal.shape[0], 20),
        dtype=np.uint8,
    )

    rows = np.arange(
        ordinal.shape[0],
        dtype=np.int64,
    )

    cols = ordinal.astype(
        np.int64,
        copy=False,
    ) - 1

    output[rows, cols] = 1

    if not np.all(output.sum(axis=1) == 1):
        raise RuntimeError(
            "OHE20 row-sum invariant failed."
        )

    return output
