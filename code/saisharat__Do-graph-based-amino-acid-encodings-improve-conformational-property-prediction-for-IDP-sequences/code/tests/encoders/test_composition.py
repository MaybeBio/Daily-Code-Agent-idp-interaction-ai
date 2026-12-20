from __future__ import annotations

import unittest

import numpy as np

from src.encoders._common import (
    SequenceValidationError,
)
from src.encoders.count_composition import (
    encode_count,
    encode_composition,
)

from tests.encoders._test_utils import (
    random_sequence_panel,
    independently_shuffled_sequences,
)


class TestCompositionEncoding(unittest.TestCase):

    def test_T01_dimension_dtype(self):
        out = encode_composition("ACDE")

        self.assertEqual(out.shape, (20,))
        self.assertEqual(
            out.dtype,
            np.dtype("float32"),
        )

    def test_T02_range(self):
        for sequence in random_sequence_panel():
            out = encode_composition(sequence)

            self.assertTrue(
                np.all(out >= 0.0)
            )
            self.assertTrue(
                np.all(out <= 1.0)
            )

    def test_T03_float64_simplex_reference_1000(self):
        """
        Contract arithmetic check.

        The public artifact is float32, so this test independently
        reconstructs the pre-cast float64 quantity required by the
        contract and confirms the production float32 output equals
        its correctly cast form.
        """

        for sequence in random_sequence_panel():

            counts64 = (
                encode_count(sequence)
                .astype(np.float64)
            )

            expected64 = (
                counts64
                / float(len(sequence))
            )

            self.assertLess(
                abs(
                    float(expected64.sum())
                    - 1.0
                ),
                1e-9,
            )

            expected32 = (
                expected64.astype(np.float32)
            )

            self.assertTrue(
                np.array_equal(
                    encode_composition(sequence),
                    expected32,
                )
            )

    def test_T04_count_consistency_1000(self):
        for sequence in random_sequence_panel():

            expected = (
                encode_count(sequence)
                .astype(np.float64)
                / float(len(sequence))
            ).astype(np.float32)

            self.assertTrue(
                np.array_equal(
                    encode_composition(sequence),
                    expected,
                )
            )

    def test_T05_permutation_invariance(self):
        sequences = random_sequence_panel()
        shuffled = independently_shuffled_sequences(
            sequences
        )

        for original, permuted in zip(
            sequences,
            shuffled,
        ):
            self.assertTrue(
                np.array_equal(
                    encode_composition(original),
                    encode_composition(permuted),
                )
            )

    def test_T06_length_invariance(self):
        first = encode_composition("AC")
        second = encode_composition("ACAC")
        third = encode_composition("ACACAC")

        self.assertTrue(
            np.array_equal(first, second)
        )
        self.assertTrue(
            np.array_equal(first, third)
        )

    def test_T07_ACDE_golden(self):
        expected = np.zeros(
            20,
            dtype=np.float32,
        )
        expected[:4] = 0.25

        self.assertTrue(
            np.array_equal(
                encode_composition("ACDE"),
                expected,
            )
        )

    def test_T08_empty_fails(self):
        with self.assertRaises(
            SequenceValidationError
        ):
            encode_composition("")
