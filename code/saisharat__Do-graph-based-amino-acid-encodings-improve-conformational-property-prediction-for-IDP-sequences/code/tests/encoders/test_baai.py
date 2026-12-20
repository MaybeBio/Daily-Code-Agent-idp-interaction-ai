from __future__ import annotations

import unittest

import numpy as np

from src.encoders._common import (
    UnsupportedResidueError,
)
from src.encoders.baai import (
    encode_baai_directional,
    view_baai400,
)

from tests.encoders._baai_reference import (
    baai_reference_matrix_float64,
    baai_reference_vector_float32,
    closed_form_total,
)

from tests.encoders._test_utils import (
    random_sequence_panel,
)


AA_TO_ZERO = {
    aa: idx
    for idx, aa in enumerate(
        "ACDEFGHIKLMNPQRSTVWY"
    )
}


class TestDirectionalBAAI(unittest.TestCase):

    def test_T01_dimension(self):
        output = encode_baai_directional(
            "ACDE"
        )

        self.assertEqual(
            output.shape,
            (400,),
        )

        self.assertEqual(
            output.dtype,
            np.dtype("float32"),
        )

        self.assertEqual(
            view_baai400(
                output
            ).shape,
            (20, 20),
        )

    def test_T02_reverse_transpose_1000(self):
        for sequence in random_sequence_panel():

            forward = view_baai400(
                encode_baai_directional(
                    sequence
                )
            )

            reverse = view_baai400(
                encode_baai_directional(
                    sequence[::-1]
                )
            )

            self.assertTrue(
                np.array_equal(
                    reverse,
                    forward.T,
                )
            )

    def test_T03_nonnegative_finite_1000(self):
        for sequence in random_sequence_panel():

            output = encode_baai_directional(
                sequence
            )

            self.assertTrue(
                np.all(
                    np.isfinite(output)
                )
            )

            self.assertTrue(
                np.all(output >= 0.0)
            )

    def test_T04_adjacent_pair_exclusion(self):
        for sequence in (
            "A",
            "AA",
            "AC",
        ):
            self.assertEqual(
                int(
                    np.count_nonzero(
                        encode_baai_directional(
                            sequence
                        )
                    )
                ),
                0,
            )

        aca = view_baai400(
            encode_baai_directional(
                "ACA"
            )
        )

        a = AA_TO_ZERO["A"]

        self.assertAlmostEqual(
            float(aca[a, a]),
            2.0 ** -0.5,
            places=6,
        )

    def test_T05_author_ACACA_golden(self):
        matrix = view_baai400(
            encode_baai_directional(
                "ACACA"
            )
        )

        a = AA_TO_ZERO["A"]
        c = AA_TO_ZERO["C"]

        self.assertAlmostEqual(
            float(matrix[a, a]),
            1.91421356,
            places=6,
        )

        self.assertAlmostEqual(
            float(matrix[a, c]),
            0.57735027,
            places=6,
        )

        self.assertAlmostEqual(
            float(matrix[c, a]),
            0.57735027,
            places=6,
        )

        self.assertAlmostEqual(
            float(matrix[c, c]),
            0.70710678,
            places=6,
        )

        self.assertEqual(
            int(np.count_nonzero(matrix)),
            4,
        )

    def test_T06_closed_form_total_reference_1000(self):
        for sequence in random_sequence_panel():

            matrix64 = (
                baai_reference_matrix_float64(
                    sequence
                )
            )

            expected_total = closed_form_total(
                len(sequence)
            )

            observed_total = float(
                matrix64.sum(
                    dtype=np.float64
                )
            )

            self.assertLess(
                abs(
                    observed_total
                    - expected_total
                ),
                1e-9,
            )

    def test_T08_reference_equivalence_1000(self):
        for sequence in random_sequence_panel():

            production = (
                encode_baai_directional(
                    sequence
                )
            )

            reference = (
                baai_reference_vector_float32(
                    sequence
                )
            )

            self.assertTrue(
                np.array_equal(
                    production,
                    reference,
                )
            )

    def test_T09_bitwise_reproducibility(self):
        for sequence in (
            "ACDE",
            "AADD",
            "ADAD",
            "ADDA",
            "ACDEFGHIKLMNPQRSTVWY",
        ):
            first = encode_baai_directional(
                sequence
            )

            second = encode_baai_directional(
                sequence
            )

            self.assertTrue(
                np.array_equal(
                    first,
                    second,
                )
            )

    def test_T10_exponent_isolation(self):
        sequence = "ACDEFGHIKL"

        primary = encode_baai_directional(
            sequence,
            beta=-0.5,
        )

        alternative = encode_baai_directional(
            sequence,
            beta=-1.0,
        )

        self.assertFalse(
            np.array_equal(
                primary,
                alternative,
            )
        )

    def test_T11_ACD_directionality_guard(self):
        a = AA_TO_ZERO["A"]
        d = AA_TO_ZERO["D"]

        acd = view_baai400(
            encode_baai_directional(
                "ACD"
            )
        )

        dca = view_baai400(
            encode_baai_directional(
                "DCA"
            )
        )

        expected = 2.0 ** -0.5

        self.assertAlmostEqual(
            float(acd[a, d]),
            expected,
            places=6,
        )

        self.assertEqual(
            float(acd[d, a]),
            0.0,
        )

        self.assertAlmostEqual(
            float(dca[d, a]),
            expected,
            places=6,
        )

        self.assertEqual(
            float(dca[a, d]),
            0.0,
        )

    def test_T12_expected_failures_and_short_sequences(self):
        with self.assertRaises(
            UnsupportedResidueError
        ):
            encode_baai_directional(
                "ACX"
            )

        for sequence in (
            "A",
            "AC",
        ):
            self.assertEqual(
                int(
                    np.count_nonzero(
                        encode_baai_directional(
                            sequence
                        )
                    )
                ),
                0,
            )
