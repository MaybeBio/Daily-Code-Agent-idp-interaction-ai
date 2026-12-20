from __future__ import annotations

import json
import unittest

import numpy as np
import pandas as pd

from src.encoders._common import (
    SequenceValidationError,
    UnsupportedResidueError,
)
from src.encoders.count_composition import (
    encode_count,
)

from tests.encoders._test_utils import (
    PROJECT_ROOT,
    AA_ORDER,
    random_sequence_panel,
    independently_shuffled_sequences,
)


class TestCountEncoding(unittest.TestCase):

    def test_T01_dimension_and_dtype(self):
        out = encode_count("ACDE")
        self.assertEqual(out.shape, (20,))
        self.assertEqual(out.dtype, np.dtype("int32"))

    def test_T02_nonnegative_integer_domain(self):
        for sequence in random_sequence_panel():
            out = encode_count(sequence)
            self.assertTrue(np.all(out >= 0))
            self.assertEqual(out.dtype.kind, "i")

    def test_T03_length_identity_1000(self):
        for sequence in random_sequence_panel():
            out = encode_count(sequence)
            self.assertEqual(
                int(out.sum()),
                len(sequence),
            )

    def test_T04_permutation_invariance_1000(self):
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
                    encode_count(original),
                    encode_count(permuted),
                )
            )

    def test_T05_single_A_golden(self):
        expected = np.zeros(
            20,
            dtype=np.int32,
        )
        expected[0] = 1

        self.assertTrue(
            np.array_equal(
                encode_count("A"),
                expected,
            )
        )

    def test_T06_ACDE_golden(self):
        expected = np.asarray(
            [1, 1, 1, 1] + [0] * 16,
            dtype=np.int32,
        )

        self.assertTrue(
            np.array_equal(
                encode_count("ACDE"),
                expected,
            )
        )

    def test_T07_canonical_order_artifact(self):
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
            payload["padding_index"],
            0,
        )

        self.assertEqual(
            payload["index_base"],
            1,
        )

    def test_T08_expected_failures(self):
        with self.assertRaises(
            UnsupportedResidueError
        ):
            encode_count("ACDX")

        with self.assertRaises(
            SequenceValidationError
        ):
            encode_count("acde")

    def test_T09_all_patterning_pairs_count_equal(self):
        path = (
            PROJECT_ROOT
            / "data"
            / "processed"
            / "patterning_pairs.csv"
        )

        df = pd.read_csv(path)

        self.assertEqual(len(df), 627)

        for row in df.itertuples(
            index=False
        ):
            self.assertTrue(
                np.array_equal(
                    encode_count(row.original_sequence),
                    encode_count(row.variant_sequence),
                )
            )
