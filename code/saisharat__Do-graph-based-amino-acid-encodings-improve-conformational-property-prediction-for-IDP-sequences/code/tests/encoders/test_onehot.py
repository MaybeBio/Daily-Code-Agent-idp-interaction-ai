from __future__ import annotations

import unittest

import numpy as np

from src.encoders._common import (
    UnsupportedResidueError,
)
from src.encoders.count_composition import (
    encode_count,
)
from src.encoders.ordinal import (
    encode_ordinal20,
)
from src.encoders.one_hot import (
    encode_onehot,
)

from tests.encoders._test_utils import (
    random_sequence_panel,
)


class TestOneHotEncoding(unittest.TestCase):

    def test_T01_dimension(self):
        for sequence in (
            "A",
            "ACDE",
            "ACDEFGHIKLMNPQRSTVWY",
        ):
            out = encode_onehot(sequence)

            self.assertEqual(
                out.shape,
                (len(sequence), 20),
            )

            self.assertEqual(
                out.dtype,
                np.dtype("uint8"),
            )

    def test_T02_row_constraint_1000(self):
        for sequence in random_sequence_panel():
            output = encode_onehot(
                sequence
            )

            self.assertTrue(
                np.all(
                    output.sum(axis=1)
                    == 1
                )
            )

            self.assertTrue(
                np.all(
                    (output == 0)
                    | (output == 1)
                )
            )

    def test_T03_binary_domain(self):
        output = encode_onehot(
            "ACDEFGHIKLMNPQRSTVWY"
        )

        self.assertTrue(
            set(
                np.unique(output).tolist()
            ).issubset({0, 1})
        )

    def test_T04_round_trip_1000(self):
        canonical = np.asarray(
            list(
                "ACDEFGHIKLMNPQRSTVWY"
            )
        )

        for sequence in random_sequence_panel():

            output = encode_onehot(
                sequence
            )

            decoded = "".join(
                canonical[
                    output.argmax(axis=1)
                ].tolist()
            )

            self.assertEqual(
                decoded,
                sequence,
            )

    def test_T05_X01_column_sum_equals_count_1000(self):
        for sequence in random_sequence_panel():

            self.assertTrue(
                np.array_equal(
                    encode_onehot(
                        sequence
                    ).sum(axis=0),
                    encode_count(sequence),
                )
            )

    def test_X03_argmax_plus_one_equals_ordinal_1000(self):
        for sequence in random_sequence_panel():

            self.assertTrue(
                np.array_equal(
                    encode_onehot(
                        sequence
                    ).argmax(axis=1)
                    + 1,
                    encode_ordinal20(
                        sequence
                    ),
                )
            )

    def test_T06_order_sensitivity(self):
        self.assertFalse(
            np.array_equal(
                encode_onehot("AADD"),
                encode_onehot("ADAD"),
            )
        )

    def test_T07_ACDE_golden(self):
        output = encode_onehot(
            "ACDE"
        )

        expected = np.zeros(
            (4, 20),
            dtype=np.uint8,
        )

        expected[
            np.arange(4),
            np.arange(4),
        ] = 1

        self.assertTrue(
            np.array_equal(
                output,
                expected,
            )
        )

    def test_T08_invalid_residue_fails(self):
        with self.assertRaises(
            UnsupportedResidueError
        ):
            encode_onehot("ACDX")
