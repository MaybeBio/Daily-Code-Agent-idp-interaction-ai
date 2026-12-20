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
    / "atchley_factors.csv"
)


class AtchleyTableIntegrityError(
    RuntimeError
):
    """Frozen ATCHLEY5 lookup-table integrity failure."""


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
        .relative_to(PROJECT_ROOT)
        .as_posix()
    )

    matches = [
        entry
        for entry in registry[
            "encoders"
        ]
        if (
            entry.get(
                "encoder_id"
            )
            == "ATCHLEY5"
            and entry.get(
                "lookup_table_path"
            )
            == relative_path
        )
    ]

    if len(matches) != 1:
        raise AtchleyTableIntegrityError(
            "ATCHLEY5 table has no unique registry entry."
        )

    expected_hash = (
        matches[0].get(
            "lookup_table_sha256"
        )
    )

    if (
        not isinstance(
            expected_hash,
            str,
        )
        or len(
            expected_hash
        ) != 64
    ):
        raise AtchleyTableIntegrityError(
            "ATCHLEY5 registry table hash is not frozen."
        )

    return expected_hash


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
        raise AtchleyTableIntegrityError(
            "ATCHLEY5 lookup-table SHA-256 mismatch."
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
        raise AtchleyTableIntegrityError(
            "ATCHLEY5 table must contain header + exactly 20 rows."
        )

    expected_header = [
        "residue",
        "factor_1",
        "factor_2",
        "factor_3",
        "factor_4",
        "factor_5",
    ]

    if rows[0] != expected_header:
        raise AtchleyTableIntegrityError(
            "ATCHLEY5 table header is invalid."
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
        raise AtchleyTableIntegrityError(
            "ATCHLEY5 row order differs from canonical order."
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
        5,
    ):
        raise AtchleyTableIntegrityError(
            "ATCHLEY5 matrix must have shape (20,5)."
        )

    if not np.all(
        np.isfinite(
            values
        )
    ):
        raise AtchleyTableIntegrityError(
            "ATCHLEY5 matrix contains non-finite values."
        )

    values.setflags(
        write=False
    )

    return values


def load_atchley_table(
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


def encode_atchley(
    sequence: str,
) -> np.ndarray:
    """
    ATCHLEY5.

    Each canonical residue is replaced by the five factor scores
    published by Atchley et al. (2005).

    Output:
        shape : (L, 5)
        dtype : float32

    No project-side restandardization is applied.
    """

    residue_indices = (
        sequence_to_zero_based_indices(
            sequence
        )
    )

    table = (
        load_atchley_table()
    )

    return table[
        residue_indices
    ].astype(
        np.float32,
        copy=True,
    )
