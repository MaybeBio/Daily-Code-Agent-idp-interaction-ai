from __future__ import annotations

import unittest

import numpy as np

from src.encoders._common import (
    UnsupportedResidueError,
)

from src.encoders.one_hot import (
    encode_onehot,
)

from src.encoders.atchley import (
    encode_atchley,
    load_atchley_table,
)

from tests.encoders._test_utils import (
    AA_ORDER,
    random_sequence_panel,
)


class TestAtchley5(
    unittest.TestCase
):

    def test_T01_table_shape_dtype_finite(self):

        table = (
            load_atchley_table()
        )

        self.assertEqual(
            table.shape,
            (20, 5),
        )

        self.assertEqual(
            table.dtype,
            np.dtype(
                "float32"
            ),
        )

        self.assertTrue(
            np.all(
                np.isfinite(
                    table
                )
            )
        )

    def test_T02_all_single_residue_rows(self):

        table = (
            load_atchley_table()
        )

        for index, residue in enumerate(
            AA_ORDER
        ):

            output = (
                encode_atchley(
                    residue
                )
            )

            self.assertEqual(
                output.shape,
                (1, 5),
            )

            self.assertEqual(
                output.dtype,
                np.dtype(
                    "float32"
                ),
            )

            self.assertTrue(
                np.array_equal(
                    output[0],
                    table[index],
                )
            )

    def test_T03_primary_source_goldens(self):

        expected = {
            "A": [-0.591,-1.302,-0.733, 1.570,-0.146],
            "D": [ 1.050, 0.302,-3.656,-0.259,-3.242],
            "K": [ 1.831,-0.561, 0.533,-0.277, 1.648],
            "W": [-0.595, 0.009, 0.672,-2.128,-0.184],
            "Y": [ 0.260, 0.830, 3.097,-0.838, 1.512],
        }

        table = (
            load_atchley_table()
        )

        for residue, vector in (
            expected.items()
        ):

            index = (
                AA_ORDER.index(
                    residue
                )
            )

            self.assertTrue(
                np.array_equal(
                    table[index],
                    np.asarray(
                        vector,
                        dtype=np.float32,
                    ),
                )
            )

    def test_T04_ACDE_golden(self):

        expected = np.asarray(
            [
                [-0.591,-1.302,-0.733, 1.570,-0.146],
                [-1.343, 0.465,-0.862,-1.020,-0.255],
                [ 1.050, 0.302,-3.656,-0.259,-3.242],
                [ 1.357,-1.453, 1.477, 0.113,-0.837],
            ],
            dtype=np.float32,
        )

        observed = (
            encode_atchley(
                "ACDE"
            )
        )

        self.assertTrue(
            np.array_equal(
                observed,
                expected,
            )
        )

    def test_T05_X05_onehot_identity_1000(self):

        table = (
            load_atchley_table()
        )

        for sequence in (
            random_sequence_panel()
        ):

            direct = (
                encode_atchley(
                    sequence
                )
            )

            matrix_product = (
                encode_onehot(
                    sequence
                )
                .astype(
                    np.float32
                )
                @ table
            )

            self.assertTrue(
                np.array_equal(
                    direct,
                    matrix_product,
                )
            )

    def test_T06_order_sensitivity(self):

        self.assertFalse(
            np.array_equal(
                encode_atchley(
                    "AADD"
                ),
                encode_atchley(
                    "ADAD"
                ),
            )
        )

    def test_T07_no_project_restandardization(self):

        table = (
            load_atchley_table()
        )

        expected_A = np.asarray(
            [
                -0.591,
                -1.302,
                -0.733,
                 1.570,
                -0.146,
            ],
            dtype=np.float32,
        )

        self.assertTrue(
            np.array_equal(
                table[
                    AA_ORDER.index(
                        "A"
                    )
                ],
                expected_A,
            )
        )

    def test_T08_invalid_residue_fails(self):

        with self.assertRaises(
            UnsupportedResidueError
        ):
            encode_atchley(
                "ACDX"
            )
