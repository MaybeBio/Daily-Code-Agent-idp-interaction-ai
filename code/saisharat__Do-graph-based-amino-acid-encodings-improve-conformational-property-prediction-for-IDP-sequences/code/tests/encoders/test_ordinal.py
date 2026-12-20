from __future__ import annotations

import json
import unittest

import numpy as np

from src.encoders._common import (
    PROJECT_ROOT,
    RESIDUE_TO_INDEX,
    UnsupportedResidueError,
)
from src.encoders.ordinal import (
    encode_ordinal20,
    decode_ordinal20,
)

from tests.encoders._test_utils import (
    AA_ORDER,
    random_sequence_panel,
)


class TestOrdinalEncoding(unittest.TestCase):

    def test_T01_bijectivity(self):
        self.assertEqual(
            set(RESIDUE_TO_INDEX.keys()),
            set(AA_ORDER),
        )

        self.assertEqual(
            set(RESIDUE_TO_INDEX.values()),
            set(range(1, 21)),
        )

    def test_T02_round_trip_1000(self):
        for sequence in random_sequence_panel():
            encoded = encode_ordinal20(
                sequence
            )

            decoded = decode_ordinal20(
                encoded
            )

            self.assertEqual(
                decoded,
                sequence,
            )

    def test_T03_order_preservation(self):
        sequence = AA_ORDER

        expected = np.arange(
            1,
            21,
            dtype=np.uint8,
        )

        self.assertTrue(
            np.array_equal(
                encode_ordinal20(sequence),
                expected,
            )
        )

    def test_T04_padding_zero_never_emitted(self):
        for sequence in random_sequence_panel():
            output = encode_ordinal20(
                sequence
            )

            self.assertFalse(
                np.any(output == 0)
            )

    def test_T05_frozen_map(self):
        path = (
            PROJECT_ROOT
            / "configs"
            / "encoder_tables"
            / "canonical_aa_order.json"
        )

        payload = json.loads(
            path.read_text(encoding="utf-8")
        )

        self.assertEqual(
            payload["amino_acid_order"],
            AA_ORDER,
        )

        self.assertEqual(
            payload["index_base"],
            1,
        )

        self.assertEqual(
            payload["padding_index"],
            0,
        )

        self.assertEqual(
            payload["residue_to_index"],
            {
                aa: idx + 1
                for idx, aa in enumerate(
                    AA_ORDER
                )
            },
        )

    def test_T06_ACDE_golden(self):
        self.assertEqual(
            encode_ordinal20(
                "ACDE"
            ).tolist(),
            [1, 2, 3, 4],
        )

    def test_T07_invalid_residue_fails(self):
        with self.assertRaises(
            UnsupportedResidueError
        ):
            encode_ordinal20("ACDX")

    def test_T08_decode_zero_fails(self):
        with self.assertRaises(
            ValueError
        ):
            decode_ordinal20(
                np.asarray(
                    [1, 0, 2],
                    dtype=np.uint8,
                )
            )
