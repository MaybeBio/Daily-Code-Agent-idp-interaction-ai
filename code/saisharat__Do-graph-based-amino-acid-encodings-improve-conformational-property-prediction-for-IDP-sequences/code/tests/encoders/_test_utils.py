from __future__ import annotations

from pathlib import Path
import numpy as np


AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"
TEST_SEED = 20260709
TEST_SEQUENCE_COUNT = 1000
MAX_LENGTH = 200


PROJECT_ROOT = Path(__file__).resolve().parents[2]


def random_sequence_panel(
    n: int = TEST_SEQUENCE_COUNT,
    seed: int = TEST_SEED,
):
    rng = np.random.Generator(
        np.random.PCG64(seed)
    )

    lengths = rng.integers(
        1,
        MAX_LENGTH + 1,
        size=n,
    )

    alphabet = np.asarray(
        list(AA_ORDER),
        dtype="<U1",
    )

    sequences = []

    for length in lengths:
        residues = rng.choice(
            alphabet,
            size=int(length),
            replace=True,
        )

        sequences.append(
            "".join(residues.tolist())
        )

    return sequences


def independently_shuffled_sequences(
    sequences,
    seed: int = TEST_SEED + 1,
):
    rng = np.random.Generator(
        np.random.PCG64(seed)
    )

    result = []

    for sequence in sequences:
        chars = np.asarray(
            list(sequence),
            dtype="<U1",
        )

        if len(chars) > 1:
            chars = chars[
                rng.permutation(len(chars))
            ]

        result.append(
            "".join(chars.tolist())
        )

    return result
