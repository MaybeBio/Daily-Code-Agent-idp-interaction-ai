from __future__ import annotations

import numpy as np

from ._common import (
    INDEX_TO_RESIDUE,
    RESIDUE_TO_INDEX,
    validate_sequence,
)


def encode_ordinal20(sequence: str) -> np.ndarray:
    """
    ORDINAL20.

    Residue IDs are exactly 1..20.
    ID 0 is reserved for downstream padding and is never emitted.
    """
    sequence = validate_sequence(sequence)

    codes = np.fromiter(
        (
            RESIDUE_TO_INDEX[aa]
            for aa in sequence
        ),
        dtype=np.uint8,
        count=len(sequence),
    )

    if np.any(codes == 0):
        raise RuntimeError(
            "ORDINAL20 emitted reserved padding ID 0."
        )

    return codes


def decode_ordinal20(codes: np.ndarray) -> str:
    arr = np.asarray(codes)

    if arr.ndim != 1:
        raise ValueError(
            "ordinal codes must be one-dimensional"
        )

    if arr.dtype.kind not in {"u", "i"}:
        raise TypeError(
            "ordinal codes must have an integer dtype"
        )

    arr64 = arr.astype(np.int64, copy=False)

    if np.any(arr64 < 1) or np.any(arr64 > 20):
        raise ValueError(
            "ordinal codes must lie in the closed interval [1,20]"
        )

    return "".join(
        INDEX_TO_RESIDUE[int(code)]
        for code in arr64
    )
