from __future__ import annotations

import hashlib
import subprocess
import sys
import unittest

import numpy as np

from src.encoders.random_frozen import (
    TableIntegrityError,
    build_random_table,
    load_random_table,
    encode_random_frozen,
)

from src.encoders.one_hot import (
    encode_onehot,
)

from tests.encoders._test_utils import (
    PROJECT_ROOT,
    AA_ORDER,
)


SEED = 20260709
DIMS = (5, 8, 20)


def table_relative_path(dim: int) -> str:
    return (
        "configs/encoder_tables/"
        f"random_frozen_d{dim}_"
        f"seed{SEED}.csv"
    )


class TestFrozenRandomEncoding(unittest.TestCase):

    def test_T01_table_shapes(self):
        for dim in DIMS:
            table = load_random_table(
                table_relative_path(dim)
            )

            self.assertEqual(
                table.shape,
                (20, dim),
            )

            self.assertEqual(
                table.dtype,
                np.dtype("float32"),
            )

    def test_T02_regeneration_determinism_same_process(self):
        for dim in DIMS:

            first = build_random_table(
                dim,
                SEED,
            )

            second = build_random_table(
                dim,
                SEED,
            )

            self.assertTrue(
                np.array_equal(
                    first,
                    second,
                )
            )

    def test_T02_fresh_process_regeneration(self):
        for dim in DIMS:

            local = build_random_table(
                dim,
                SEED,
            )

            local_hash = hashlib.sha256(
                local.tobytes(
                    order="C"
                )
            ).hexdigest()

            code = f"""
import hashlib
from src.encoders.random_frozen import build_random_table
array = build_random_table({dim}, {SEED})
print(hashlib.sha256(array.tobytes(order='C')).hexdigest())
"""

            completed = subprocess.run(
                [
                    sys.executable,
                    "-c",
                    code,
                ],
                cwd=str(PROJECT_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )

            self.assertEqual(
                completed.returncode,
                0,
                msg=completed.stderr,
            )

            fresh_hash = (
                completed.stdout.strip()
            )

            self.assertEqual(
                fresh_hash,
                local_hash,
            )

    def test_T03_table_integrity_via_registry(self):
        for dim in DIMS:
            table = load_random_table(
                table_relative_path(dim)
            )

            expected = build_random_table(
                dim,
                SEED,
            )

            self.assertTrue(
                np.array_equal(
                    table,
                    expected,
                )
            )

    def test_T04_uniform_bounds(self):
        for dim in DIMS:
            table = load_random_table(
                table_relative_path(dim)
            )

            self.assertTrue(
                np.all(
                    table >= -0.05
                )
            )

            self.assertTrue(
                np.all(
                    table <= 0.05
                )
            )

    def test_T05_unique_rows(self):
        for dim in DIMS:
            table = load_random_table(
                table_relative_path(dim)
            )

            self.assertEqual(
                np.unique(
                    table,
                    axis=0,
                ).shape[0],
                20,
            )

    def test_T06_single_residue_lookup_equality(self):
        for dim in DIMS:

            table = load_random_table(
                table_relative_path(dim)
            )

            for index, residue in enumerate(
                AA_ORDER
            ):
                output = encode_random_frozen(
                    residue,
                    table_relative_path(dim),
                )

                self.assertEqual(
                    output.shape,
                    (1, dim),
                )

                self.assertTrue(
                    np.array_equal(
                        output[0],
                        table[index],
                    )
                )

    def test_X06_onehot_matrix_product_identity(self):
        panel = (
            "A",
            "ACDE",
            "AADD",
            "ADAD",
            "ACDEFGHIKLMNPQRSTVWY",
        )

        for dim in DIMS:

            table = load_random_table(
                table_relative_path(dim)
            )

            for sequence in panel:

                encoded = encode_random_frozen(
                    sequence,
                    table_relative_path(dim),
                )

                expected = (
                    encode_onehot(sequence)
                    .astype(np.float32)
                    @ table
                )

                self.assertTrue(
                    np.array_equal(
                        encoded,
                        expected,
                    )
                )

    def test_T08_dimension_coverage(self):
        for dim in DIMS:
            path = (
                PROJECT_ROOT
                / table_relative_path(dim)
            )

            self.assertTrue(
                path.is_file()
            )

    def test_T09_unregistered_table_fails(self):
        fake_path = (
            PROJECT_ROOT
            / "configs"
            / "encoder_tables"
            / "not_registered_random_table.csv"
        )

        with self.assertRaises(
            (FileNotFoundError, TableIntegrityError)
        ):
            load_random_table(fake_path)
