from __future__ import annotations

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


DEFAULT_SEED = 20260709
LOW = -0.05
HIGH = 0.05


class TableIntegrityError(RuntimeError):
    """Raised when a frozen lookup table does not match its registry hash."""


def build_random_table(
    dim: int,
    seed: int = DEFAULT_SEED,
) -> np.ndarray:
    if not isinstance(dim, int):
        raise TypeError("dim must be an integer")

    if dim <= 0:
        raise ValueError("dim must be > 0")

    rng = np.random.Generator(
        np.random.PCG64(int(seed))
    )

    table = rng.uniform(
        LOW,
        HIGH,
        size=(20, dim),
    ).astype(np.float32)

    return table


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()

    with path.open("rb") as handle:
        for block in iter(
            lambda: handle.read(1024 * 1024),
            b"",
        ):
            digest.update(block)

    return digest.hexdigest()


def _resolve_table_path(table_path: str | Path) -> Path:
    path = Path(table_path)

    if not path.is_absolute():
        path = PROJECT_ROOT / path

    return path.resolve(strict=True)


def _expected_hash_from_registry(
    table_path: Path,
) -> str:
    registry_path = (
        PROJECT_ROOT
        / "configs"
        / "phase3_encoder_registry.yaml"
    )

    registry = yaml.safe_load(
        registry_path.read_text(encoding="utf-8")
    )

    relative = table_path.relative_to(
        PROJECT_ROOT
    ).as_posix()

    matches = [
        entry
        for entry in registry["encoders"]
        if entry.get("lookup_table_path") == relative
    ]

    if len(matches) != 1:
        raise TableIntegrityError(
            "Frozen random table has no unique registry entry."
        )

    expected = matches[0].get(
        "lookup_table_sha256"
    )

    if not isinstance(expected, str) or len(expected) != 64:
        raise TableIntegrityError(
            "Frozen random registry hash is not yet authoritative."
        )

    return expected


def load_random_table(
    table_path: str | Path,
) -> np.ndarray:
    path = _resolve_table_path(table_path)

    expected_hash = _expected_hash_from_registry(
        path
    )

    actual_hash = _sha256_file(path)

    if actual_hash != expected_hash:
        raise TableIntegrityError(
            "Frozen random table SHA-256 mismatch."
        )

    with path.open(
        "r",
        encoding="utf-8",
        newline="",
    ) as handle:
        reader = csv.reader(handle)
        rows = list(reader)

    if len(rows) != 21:
        raise TableIntegrityError(
            "Random table must contain one header row plus 20 residue rows."
        )

    header = rows[0]

    if len(header) < 2 or header[0] != "residue":
        raise TableIntegrityError(
            "Random table header is invalid."
        )

    residues = [
        row[0]
        for row in rows[1:]
    ]

    if "".join(residues) != CANONICAL_ORDER:
        raise TableIntegrityError(
            "Random table residue order differs from canonical order."
        )

    values = np.asarray(
        [
            [float(value) for value in row[1:]]
            for row in rows[1:]
        ],
        dtype=np.float32,
    )

    if values.shape[0] != 20:
        raise TableIntegrityError(
            "Random table must contain exactly 20 residue vectors."
        )

    if not np.all(np.isfinite(values)):
        raise TableIntegrityError(
            "Random table contains non-finite values."
        )

    if np.any(values < LOW) or np.any(values > HIGH):
        raise TableIntegrityError(
            "Random table contains values outside [-0.05,+0.05]."
        )

    return values


def encode_random_frozen(
    sequence: str,
    table_path: str | Path,
) -> np.ndarray:
    table = load_random_table(table_path)

    indices = sequence_to_zero_based_indices(
        sequence
    )

    return table[indices].astype(
        np.float32,
        copy=True,
    )
