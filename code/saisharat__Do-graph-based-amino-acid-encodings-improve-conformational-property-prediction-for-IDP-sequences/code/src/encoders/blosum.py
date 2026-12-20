from __future__ import annotations

from functools import lru_cache
from pathlib import Path
import csv
import hashlib

import numpy as np
import yaml

from ._common import (
    CANONICAL_ORDER,
    PROJECT_ROOT,
    sequence_to_zero_based_indices,
)


DEFAULT_TABLE_PATH = (
    PROJECT_ROOT
    / "configs"
    / "encoder_tables"
    / "blosum62_canonical.csv"
)


class BlosumTableIntegrityError(RuntimeError):
    pass


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()

    with path.open("rb") as handle:
        for block in iter(
            lambda: handle.read(1024 * 1024),
            b"",
        ):
            digest.update(block)

    return digest.hexdigest()


def _expected_hash_from_registry(
    table_path: Path,
) -> str:

    registry_path = (
        PROJECT_ROOT
        / "configs"
        / "phase3_encoder_registry.yaml"
    )

    registry = yaml.safe_load(
        registry_path.read_text(
            encoding="utf-8"
        )
    )

    relative_path = (
        table_path
        .relative_to(PROJECT_ROOT)
        .as_posix()
    )

    matches = [
        entry
        for entry in registry["encoders"]
        if (
            entry.get("encoder_id")
            == "BLOSUM62_RAW20"
            and entry.get("lookup_table_path")
            == relative_path
        )
    ]

    if len(matches) != 1:
        raise BlosumTableIntegrityError(
            "BLOSUM62 table does not have one unique registry entry."
        )

    expected = matches[0].get(
        "lookup_table_sha256"
    )

    if not isinstance(expected, str) or len(expected) != 64:
        raise BlosumTableIntegrityError(
            "BLOSUM62 registry hash is not frozen."
        )

    return expected


@lru_cache(maxsize=2)
def _load_cached(
    table_path_string: str,
    expected_hash: str,
) -> np.ndarray:

    table_path = Path(
        table_path_string
    ).resolve(strict=True)

    actual_hash = _sha256_file(
        table_path
    )

    if actual_hash != expected_hash:
        raise BlosumTableIntegrityError(
            "BLOSUM62 lookup-table SHA-256 mismatch."
        )

    with table_path.open(
        "r",
        encoding="utf-8",
        newline="",
    ) as handle:

        rows = list(
            csv.reader(handle)
        )

    if len(rows) != 21:
        raise BlosumTableIntegrityError(
            "BLOSUM62 table must contain header + 20 rows."
        )

    expected_header = (
        ["residue"]
        + list(CANONICAL_ORDER)
    )

    if rows[0] != expected_header:
        raise BlosumTableIntegrityError(
            "BLOSUM62 column order is invalid."
        )

    observed_row_order = "".join(
        row[0]
        for row in rows[1:]
    )

    if observed_row_order != CANONICAL_ORDER:
        raise BlosumTableIntegrityError(
            "BLOSUM62 row order is invalid."
        )

    matrix = np.asarray(
        [
            [
                float(value)
                for value in row[1:]
            ]
            for row in rows[1:]
        ],
        dtype=np.float32,
    )

    if matrix.shape != (20, 20):
        raise BlosumTableIntegrityError(
            "BLOSUM62 matrix must be 20 x 20."
        )

    if not np.all(np.isfinite(matrix)):
        raise BlosumTableIntegrityError(
            "BLOSUM62 contains non-finite values."
        )

    if not np.array_equal(
        matrix,
        np.rint(matrix),
    ):
        raise BlosumTableIntegrityError(
            "Raw BLOSUM62 values must remain integer-valued."
        )

    if not np.array_equal(
        matrix,
        matrix.T,
    ):
        raise BlosumTableIntegrityError(
            "BLOSUM62 matrix is not symmetric."
        )

    matrix.setflags(write=False)

    return matrix


def load_blosum62_table(
    table_path: str | Path = DEFAULT_TABLE_PATH,
) -> np.ndarray:

    path = Path(table_path)

    if not path.is_absolute():
        path = PROJECT_ROOT / path

    path = path.resolve(strict=True)

    expected_hash = (
        _expected_hash_from_registry(path)
    )

    return _load_cached(
        str(path),
        expected_hash,
    )


def encode_blosum62(
    sequence: str,
) -> np.ndarray:
    """
    BLOSUM62_RAW20.

    Output:
        shape = (L, 20)
        dtype = float32

    Raw substitution scores are used without normalization.
    """

    residue_indices = (
        sequence_to_zero_based_indices(
            sequence
        )
    )

    table = load_blosum62_table()

    return table[
        residue_indices
    ].astype(
        np.float32,
        copy=True,
    )
