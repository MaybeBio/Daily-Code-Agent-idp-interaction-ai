"""Phase-3 deterministic amino-acid and BAAI encoders.

Scientific scope
----------------
This module contains target-independent sequence representations only.
It does not load targets, split-specific statistics, graphs, models,
checkpoints, predictions, or XAI outputs.
"""

from __future__ import annotations

from typing import Iterable, Sequence
import math

import numpy as np


CANONICAL_AMINO_ACID_ORDER = "ACDEFGHIKLMNPQRSTVWY"
AMINO_ACID_TO_INDEX = {
    residue: index
    for index, residue in enumerate(CANONICAL_AMINO_ACID_ORDER)
}

ALPHABET_SIZE = 20
DEFAULT_RANDOM_DIMENSION = 20
DEFAULT_RANDOM_SEED = 20260709
BAAI_BETA = -0.5


def validate_sequence(sequence: str) -> str:
    """Validate and return one uppercase canonical amino-acid sequence."""
    if not isinstance(sequence, str):
        raise TypeError(
            "sequence must be a Python string, received "
            f"{type(sequence).__name__}"
        )

    if not sequence:
        raise ValueError("sequence must be non-empty")

    if sequence != sequence.upper():
        raise ValueError(
            "sequence must already be uppercase under the frozen "
            "Phase-2 sequence policy"
        )

    unsupported = sorted(
        set(sequence) - set(CANONICAL_AMINO_ACID_ORDER)
    )

    if unsupported:
        raise ValueError(
            "sequence contains unsupported residues: "
            + ", ".join(unsupported)
        )

    return sequence


def sequence_to_indices(sequence: str) -> np.ndarray:
    """Convert one canonical sequence to zero-based uint8 residue IDs."""
    sequence = validate_sequence(sequence)

    return np.fromiter(
        (
            AMINO_ACID_TO_INDEX[residue]
            for residue in sequence
        ),
        dtype=np.uint8,
        count=len(sequence),
    )


def count_encode(sequence: str) -> np.ndarray:
    """Return the 20-dimensional canonical amino-acid count vector."""
    residue_indices = sequence_to_indices(sequence)

    counts = np.bincount(
        residue_indices,
        minlength=ALPHABET_SIZE,
    )

    return counts.astype(np.int16, copy=False)


def composition_encode(sequence: str) -> np.ndarray:
    """Return canonical residue frequencies summing to one."""
    sequence = validate_sequence(sequence)
    counts = count_encode(sequence).astype(np.float32)

    return counts / np.float32(len(sequence))


def ordinal_encode(sequence: str) -> np.ndarray:
    """Return one uint8 canonical residue index per sequence position."""
    return sequence_to_indices(sequence)


def one_hot_encode(sequence: str) -> np.ndarray:
    """Return a residue-by-20 uint8 one-hot matrix."""
    indices = sequence_to_indices(sequence)
    identity = np.eye(ALPHABET_SIZE, dtype=np.uint8)

    return identity[indices]


def build_random_lookup(
    *,
    seed: int = DEFAULT_RANDOM_SEED,
    dimension: int = DEFAULT_RANDOM_DIMENSION,
) -> np.ndarray:
    """Build the frozen canonical random residue lookup table."""
    if not isinstance(seed, int) or isinstance(seed, bool):
        raise TypeError("seed must be an integer")

    if not isinstance(dimension, int) or isinstance(dimension, bool):
        raise TypeError("dimension must be an integer")

    if dimension <= 0:
        raise ValueError("dimension must be greater than zero")

    generator = np.random.Generator(
        np.random.PCG64(seed)
    )

    lookup = generator.normal(
        loc=0.0,
        scale=1.0 / math.sqrt(dimension),
        size=(ALPHABET_SIZE, dimension),
    )

    return lookup.astype(np.float32)


def random_frozen_encode(
    sequence: str,
    lookup: np.ndarray,
) -> np.ndarray:
    """Map each sequence residue through one frozen random lookup."""
    indices = sequence_to_indices(sequence)
    lookup = np.asarray(lookup)

    if lookup.ndim != 2:
        raise ValueError("lookup must be a two-dimensional array")

    if lookup.shape[0] != ALPHABET_SIZE:
        raise ValueError(
            "lookup first dimension must equal 20"
        )

    if lookup.dtype != np.float32:
        raise TypeError("lookup dtype must be float32")

    return lookup[indices]


def baai_encode_reference(
    sequence: str,
    *,
    beta: float = BAAI_BETA,
    flatten: bool = False,
    persisted_dtype: np.dtype = np.float32,
) -> np.ndarray:
    """Reference loop implementation of directional Chao-style BAAI."""
    sequence = validate_sequence(sequence)
    indices = sequence_to_indices(sequence)

    matrix = np.zeros(
        (ALPHABET_SIZE, ALPHABET_SIZE),
        dtype=np.float64,
    )

    sequence_length = len(sequence)

    for earlier_position in range(sequence_length):
        earlier_residue = int(indices[earlier_position])

        for later_position in range(
            earlier_position + 2,
            sequence_length,
        ):
            later_residue = int(indices[later_position])
            distance = later_position - earlier_position

            matrix[
                earlier_residue,
                later_residue,
            ] += float(distance) ** float(beta)

    matrix = matrix.astype(
        persisted_dtype,
        copy=False,
    )

    if flatten:
        return matrix.reshape(-1, order="C")

    return matrix


def baai_encode_vectorized(
    sequence: str,
    *,
    beta: float = BAAI_BETA,
    flatten: bool = False,
    persisted_dtype: np.dtype = np.float32,
) -> np.ndarray:
    """Vectorized BAAI exactly matching the reference pair contract."""
    sequence = validate_sequence(sequence)
    indices = sequence_to_indices(sequence)
    sequence_length = len(sequence)

    matrix = np.zeros(
        (ALPHABET_SIZE, ALPHABET_SIZE),
        dtype=np.float64,
    )

    if sequence_length >= 3:
        earlier_positions, later_positions = np.triu_indices(
            sequence_length,
            k=2,
        )

        distances = (
            later_positions - earlier_positions
        ).astype(np.float64)

        weights = np.power(
            distances,
            float(beta),
            dtype=np.float64,
        )

        np.add.at(
            matrix,
            (
                indices[earlier_positions],
                indices[later_positions],
            ),
            weights,
        )

    matrix = matrix.astype(
        persisted_dtype,
        copy=False,
    )

    if flatten:
        return matrix.reshape(-1, order="C")

    return matrix


def baai_valid_pair_weight_sum(
    sequence_length: int,
    *,
    beta: float = BAAI_BETA,
) -> float:
    """Return the analytical sum of all valid positional pair weights."""
    if (
        not isinstance(sequence_length, int)
        or isinstance(sequence_length, bool)
    ):
        raise TypeError("sequence_length must be an integer")

    if sequence_length < 1:
        raise ValueError(
            "sequence_length must be at least one"
        )

    return float(
        sum(
            (sequence_length - distance)
            * (float(distance) ** float(beta))
            for distance in range(2, sequence_length)
        )
    )


def pack_ragged_scalar(
    arrays: Sequence[np.ndarray],
    *,
    values_dtype: np.dtype,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Pack one-dimensional per-sequence arrays with offsets."""
    normalized: list[np.ndarray] = []

    for array in arrays:
        value = np.asarray(array)

        if value.ndim != 1:
            raise ValueError(
                "Every scalar ragged array must be one-dimensional"
            )

        normalized.append(
            value.astype(values_dtype, copy=False)
        )

    lengths = np.asarray(
        [len(value) for value in normalized],
        dtype=np.int32,
    )

    offsets = np.empty(
        len(normalized) + 1,
        dtype=np.int64,
    )
    offsets[0] = 0
    np.cumsum(
        lengths,
        dtype=np.int64,
        out=offsets[1:],
    )

    if normalized:
        values = np.concatenate(
            normalized,
            axis=0,
        ).astype(values_dtype, copy=False)
    else:
        values = np.empty(
            (0,),
            dtype=values_dtype,
        )

    return values, offsets, lengths


def pack_ragged_matrix(
    arrays: Sequence[np.ndarray],
    *,
    values_dtype: np.dtype,
    feature_dimension: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Pack residue-by-feature arrays with shared offsets."""
    if (
        not isinstance(feature_dimension, int)
        or isinstance(feature_dimension, bool)
        or feature_dimension <= 0
    ):
        raise ValueError(
            "feature_dimension must be a positive integer"
        )

    normalized: list[np.ndarray] = []

    for array in arrays:
        value = np.asarray(array)

        if value.ndim != 2:
            raise ValueError(
                "Every matrix ragged array must be two-dimensional"
            )

        if value.shape[1] != feature_dimension:
            raise ValueError(
                "Feature-dimension mismatch: "
                f"{value.shape[1]} != {feature_dimension}"
            )

        normalized.append(
            value.astype(values_dtype, copy=False)
        )

    lengths = np.asarray(
        [value.shape[0] for value in normalized],
        dtype=np.int32,
    )

    offsets = np.empty(
        len(normalized) + 1,
        dtype=np.int64,
    )
    offsets[0] = 0
    np.cumsum(
        lengths,
        dtype=np.int64,
        out=offsets[1:],
    )

    if normalized:
        values = np.concatenate(
            normalized,
            axis=0,
        ).astype(values_dtype, copy=False)
    else:
        values = np.empty(
            (0, feature_dimension),
            dtype=values_dtype,
        )

    return values, offsets, lengths
