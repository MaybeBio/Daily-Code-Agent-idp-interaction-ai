from __future__ import annotations

import math
import numpy as np

from ._common import (
    sequence_to_zero_based_indices,
    validate_sequence,
)


DEFAULT_BETA = -0.5
DEFAULT_MIN_SEP = 2
AA_COUNT = 20
FLAT_DIM = 400


def encode_baai_directional(
    sequence: str,
    beta: float = DEFAULT_BETA,
    min_sep: int = DEFAULT_MIN_SEP,
) -> np.ndarray:
    """
    Directional BAAI.

    For every i < j with j-i >= min_sep:
        M[s_i, s_j] += (j-i)**beta

    Primary ResObj2 condition:
        beta = -0.5
        min_sep = 2
        no length normalization
        N->C directional accumulation
        row-major 400D persistence
    """
    sequence = validate_sequence(sequence)

    if not isinstance(min_sep, int):
        raise TypeError("min_sep must be an integer")

    if min_sep < 1:
        raise ValueError("min_sep must be >= 1")

    if not math.isfinite(float(beta)):
        raise ValueError("beta must be finite")

    indices = sequence_to_zero_based_indices(sequence)

    length = indices.shape[0]

    if length <= min_sep:
        return np.zeros(
            FLAT_DIM,
            dtype=np.float32,
        )

    i, j = np.triu_indices(
        length,
        k=min_sep,
    )

    distances = (
        j - i
    ).astype(np.float64, copy=False)

    weights = np.power(
        distances,
        float(beta),
    ).astype(np.float64, copy=False)

    left_residue = indices[i]
    right_residue = indices[j]

    flat_indices = (
        AA_COUNT * left_residue
        + right_residue
    )

    accumulator = np.zeros(
        FLAT_DIM,
        dtype=np.float64,
    )

    # np.triu_indices is ordered by ascending i then ascending j.
    # np.add.at consumes those positional pairs in that explicit order.
    np.add.at(
        accumulator,
        flat_indices,
        weights,
    )

    if not np.all(np.isfinite(accumulator)):
        raise RuntimeError(
            "BAAI accumulator contains non-finite values."
        )

    if np.any(accumulator < 0.0):
        raise RuntimeError(
            "BAAI accumulator contains negative values."
        )

    return accumulator.astype(
        np.float32,
        copy=False,
    )


def view_baai400(vector: np.ndarray) -> np.ndarray:
    array = np.asarray(vector)

    if array.shape != (400,):
        raise ValueError(
            "BAAI vector must have shape (400,)"
        )

    return array.reshape(
        20,
        20,
        order="C",
    )


def baai_total_weight(
    sequence_length: int,
    beta: float = DEFAULT_BETA,
    min_sep: int = DEFAULT_MIN_SEP,
) -> float:
    if not isinstance(sequence_length, int):
        raise TypeError("sequence_length must be int")

    if sequence_length < 1:
        raise ValueError("sequence_length must be >= 1")

    if min_sep < 1:
        raise ValueError("min_sep must be >= 1")

    if sequence_length <= min_sep:
        return 0.0

    return float(
        sum(
            (sequence_length - distance)
            * (float(distance) ** float(beta))
            for distance in range(
                min_sep,
                sequence_length,
            )
        )
    )
