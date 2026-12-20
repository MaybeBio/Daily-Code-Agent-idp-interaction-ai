from __future__ import annotations

import unittest

import numpy as np

from src.encoders._common import (
    UnsupportedResidueError,
)

from src.encoders.one_hot import (
    encode_onehot,
)

from src.encoders.vhse import (
    encode_vhse8,
    load_vhse8_table,
)

from tests.encoders._test_utils import (
    AA_ORDER,
    random_sequence_panel,
)


class TestVHSE8(
    unittest.TestCase
):

    def test_T01_table_shape_dtype_finite(self):

        table = load_vhse8_table()

        self.assertEqual(
            table.shape,
            (20, 8),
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

        table = load_vhse8_table()

        for index, residue in enumerate(
            AA_ORDER
        ):

            output = encode_vhse8(
                residue
            )

            self.assertEqual(
                output.shape,
                (1, 8),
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

    def test_T03_author_source_goldens(self):

        expected = {
            "A": [
                 0.15,-1.11,-1.35,-0.92,
                 0.02,-0.91, 0.36,-0.48,
            ],
            "T": [
                -0.34,-0.51,-0.55,-1.06,
                 0.01,-0.01,-0.79, 0.39,
            ],
            "V": [
                 0.76,-0.92, 0.17,-1.91,
                 0.22,-1.40,-0.24,-0.03,
            ],
            "W": [
                 1.50, 2.06, 1.79, 0.75,
                 0.75,-0.13,-1.06,-0.85,
            ],
            "Y": [
                 0.61, 1.60, 1.17, 0.73,
                 0.53, 0.25,-0.96,-0.52,
            ],
        }

        table = load_vhse8_table()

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
                [ 0.15,-1.11,-1.35,-0.92, 0.02,-0.91, 0.36,-0.48],
                [ 0.18,-1.67,-0.46,-0.21, 0.00, 1.20,-1.61,-0.19],
                [-1.15, 0.67,-0.41,-0.01,-2.68, 1.31, 0.03, 0.56],
                [-1.18, 0.40, 0.10, 0.36,-2.16,-0.17, 0.91, 0.02],
            ],
            dtype=np.float32,
        )

        observed = (
            encode_vhse8(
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
            load_vhse8_table()
        )

        for sequence in (
            random_sequence_panel()
        ):

            direct = (
                encode_vhse8(
                    sequence
                )
            )

            expected = (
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
                    expected,
                )
            )

    def test_T06_order_sensitivity(self):

        self.assertFalse(
            np.array_equal(
                encode_vhse8(
                    "AADD"
                ),
                encode_vhse8(
                    "ADAD"
                ),
            )
        )

    def test_T07_no_project_restandardization(self):

        table = (
            load_vhse8_table()
        )

        threonine = table[
            AA_ORDER.index(
                "T"
            )
        ]

        self.assertEqual(
            float(
                threonine[4]
            ),
            float(
                np.float32(
                    0.01
                )
            ),
        )

        valine = table[
            AA_ORDER.index(
                "V"
            )
        ]

        self.assertEqual(
            float(
                valine[2]
            ),
            float(
                np.float32(
                    0.17
                )
            ),
        )

    def test_T08_invalid_residue_fails(self):

        with self.assertRaises(
            UnsupportedResidueError
        ):
            encode_vhse8(
                "ACDX"
            )
