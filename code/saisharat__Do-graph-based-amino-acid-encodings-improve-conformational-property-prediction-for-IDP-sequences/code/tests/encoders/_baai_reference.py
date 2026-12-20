from __future__ import annotations

import numpy as np

AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_ZERO = {
    aa: idx
    for idx, aa in enumerate(AA_ORDER)
}


def baai_reference_matrix_float64(
    sequence: str,
    beta: float = -0.5,
    min_sep: int = 2,
) -> np.ndarray:
    """
    Explicit double-loop directional BAAI reference.

    Each positional pair i<j is visited once in ascending
    (i,j) order. Only j-i >= min_sep contributes.

    This routine intentionally does not call the production
    BAAI encoder.
    """

    matrix = np.zeros(
        (20, 20),
        dtype=np.float64,
    )

    length = len(sequence)

    for i in range(length):
        row = AA_TO_ZERO[sequence[i]]

        for j in range(i + min_sep, length):
            col = AA_TO_ZERO[sequence[j]]

            distance = np.float64(j - i)

            weight = np.power(
                distance,
                np.float64(beta),
            )

            matrix[row, col] += weight

    return matrix


def baai_reference_vector_float32(
    sequence: str,
    beta: float = -0.5,
    min_sep: int = 2,
) -> np.ndarray:

    return (
        baai_reference_matrix_float64(
            sequence,
            beta=beta,
            min_sep=min_sep,
        )
        .reshape(400, order="C")
        .astype(np.float32)
    )


def closed_form_total(
    length: int,
    beta: float = -0.5,
    min_sep: int = 2,
) -> float:

    if length <= min_sep:
        return 0.0

    total = np.float64(0.0)

    for distance in range(
        min_sep,
        length,
    ):
        total += (
            np.float64(length - distance)
            * np.power(
                np.float64(distance),
                np.float64(beta),
            )
        )

    return float(total)
