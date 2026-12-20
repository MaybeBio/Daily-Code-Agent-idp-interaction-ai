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
    / "vhse8.csv"
)


class VHSETableIntegrityError(
    RuntimeError
):
    """Raised when the frozen VHSE8 lookup table fails integrity checks."""


def _sha256_file(
    path: Path,
) -> str:

    digest = hashlib.sha256()

    with path.open(
        "rb"
    ) as handle:

        for block in iter(
            lambda: handle.read(
                1024 * 1024
            ),
            b"",
        ):
            digest.update(
                block
            )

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
        .relative_to(
            PROJECT_ROOT
        )
        .as_posix()
    )

    matches = [
        entry
        for entry
        in registry["encoders"]
        if (
            entry.get(
                "encoder_id"
            )
            == "VHSE8"
            and entry.get(
                "lookup_table_path"
            )
            == relative_path
        )
    ]

    if len(matches) != 1:
        raise VHSETableIntegrityError(
            "VHSE8 table has no unique registry entry."
        )

    expected = (
        matches[0].get(
            "lookup_table_sha256"
        )
    )

    if (
        not isinstance(
            expected,
            str,
        )
        or len(expected) != 64
    ):
        raise VHSETableIntegrityError(
            "VHSE8 registry table hash is not frozen."
        )

    return expected


@lru_cache(
    maxsize=2
)
def _load_cached(
    path_string: str,
    expected_hash: str,
) -> np.ndarray:

    path = Path(
        path_string
    ).resolve(
        strict=True
    )

    actual_hash = (
        _sha256_file(
            path
        )
    )

    if actual_hash != expected_hash:
        raise VHSETableIntegrityError(
            "VHSE8 lookup-table SHA-256 mismatch."
        )

    with path.open(
        "r",
        encoding="utf-8",
        newline="",
    ) as handle:

        rows = list(
            csv.reader(
                handle
            )
        )

    if len(rows) != 21:
        raise VHSETableIntegrityError(
            "VHSE8 table must contain header + exactly 20 rows."
        )

    expected_header = [
        "residue",
        "vhse_1",
        "vhse_2",
        "vhse_3",
        "vhse_4",
        "vhse_5",
        "vhse_6",
        "vhse_7",
        "vhse_8",
    ]

    if rows[0] != expected_header:
        raise VHSETableIntegrityError(
            "VHSE8 table header is invalid."
        )

    residue_order = "".join(
        row[0]
        for row
        in rows[1:]
    )

    if (
        residue_order
        != CANONICAL_ORDER
    ):
        raise VHSETableIntegrityError(
            "VHSE8 row order differs from canonical order."
        )

    values = np.asarray(
        [
            [
                float(value)
                for value
                in row[1:]
            ]
            for row
            in rows[1:]
        ],
        dtype=np.float32,
    )

    if values.shape != (
        20,
        8,
    ):
        raise VHSETableIntegrityError(
            "VHSE8 matrix must have shape (20,8)."
        )

    if not np.all(
        np.isfinite(
            values
        )
    ):
        raise VHSETableIntegrityError(
            "VHSE8 matrix contains non-finite values."
        )

    values.setflags(
        write=False
    )

    return values


def load_vhse8_table(
    table_path: str | Path = DEFAULT_TABLE_PATH,
) -> np.ndarray:

    path = Path(
        table_path
    )

    if not path.is_absolute():
        path = (
            PROJECT_ROOT
            / path
        )

    path = path.resolve(
        strict=True
    )

    expected_hash = (
        _expected_hash_from_registry(
            path
        )
    )

    return _load_cached(
        str(path),
        expected_hash,
    )


def encode_vhse8(
    sequence: str,
) -> np.ndarray:
    """
    VHSE8 residue-level encoding.

    Each canonical amino acid is replaced by its eight published
    VHSE descriptors.

    Output:
        shape : (L, 8)
        dtype : float32

    No project-side restandardization is applied.
    """

    residue_indices = (
        sequence_to_zero_based_indices(
            sequence
        )
    )

    table = (
        load_vhse8_table()
    )

    return table[
        residue_indices
    ].astype(
        np.float32,
        copy=True,
    )
