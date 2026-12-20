from __future__ import annotations

import unittest
import numpy as np

from src.encoders._common import UnsupportedResidueError
from src.encoders.one_hot import encode_onehot

from src.encoders.blosum import (
    encode_blosum62,
    load_blosum62_table,
)

from tests.encoders._test_utils import (
    AA_ORDER,
    random_sequence_panel,
)


class TestBLOSUM62Raw20(unittest.TestCase):

    def test_T01_shape_dtype_symmetry(self):

        table = load_blosum62_table()

        self.assertEqual(
            table.shape,
            (20, 20),
        )

        self.assertEqual(
            table.dtype,
            np.dtype("float32"),
        )

        self.assertTrue(
            np.array_equal(
                table,
                table.T,
            )
        )

    def test_T02_integer_valued_raw_scores(self):

        table = load_blosum62_table()

        self.assertTrue(
            np.array_equal(
                table,
                np.rint(table),
            )
        )

    def test_T03_single_residue_lookup_all_20(self):

        table = load_blosum62_table()

        for index, residue in enumerate(
            AA_ORDER
        ):

            observed = encode_blosum62(
                residue
            )

            self.assertEqual(
                observed.shape,
                (1, 20),
            )

            self.assertTrue(
                np.array_equal(
                    observed[0],
                    table[index],
                )
            )

    def test_T04_diagonal_goldens(self):

        expected = {
            "A":4, "C":9, "D":6, "E":5,
            "F":6, "G":6, "H":8, "I":4,
            "K":5, "L":4, "M":5, "N":6,
            "P":7, "Q":5, "R":5, "S":4,
            "T":5, "V":4, "W":11, "Y":7,
        }

        table = load_blosum62_table()

        for residue, score in expected.items():

            index = AA_ORDER.index(residue)

            self.assertEqual(
                float(table[index, index]),
                float(score),
            )

    def test_T05_ACDE_golden(self):

        expected = np.asarray(
            [
                [ 4, 0,-2,-1,-2, 0,-2,-1,-1,-1,-1,-2,-1,-1,-1, 1, 0, 0,-3,-2],
                [ 0, 9,-3,-4,-2,-3,-3,-1,-3,-1,-1,-3,-3,-3,-3,-1,-1,-1,-2,-2],
                [-2,-3, 6, 2,-3,-1,-1,-3,-1,-4,-3, 1,-1, 0,-2, 0,-1,-3,-4,-3],
                [-1,-4, 2, 5,-3,-2, 0,-3, 1,-3,-2, 0,-1, 2, 0, 0,-1,-2,-3,-2],
            ],
            dtype=np.float32,
        )

        observed = encode_blosum62(
            "ACDE"
        )

        self.assertTrue(
            np.array_equal(
                observed,
                expected,
            )
        )

    def test_T06_X04_onehot_identity_1000(self):

        table = load_blosum62_table()

        for sequence in random_sequence_panel():

            direct = encode_blosum62(
                sequence
            )

            expected = (
                encode_onehot(sequence)
                .astype(np.float32)
                @ table
            )

            self.assertTrue(
                np.array_equal(
                    direct,
                    expected,
                )
            )

    def test_T07_order_sensitivity(self):

        self.assertFalse(
            np.array_equal(
                encode_blosum62("AADD"),
                encode_blosum62("ADAD"),
            )
        )

    def test_T08_invalid_residue_fails(self):

        with self.assertRaises(
            UnsupportedResidueError
        ):
            encode_blosum62("ACDX")
