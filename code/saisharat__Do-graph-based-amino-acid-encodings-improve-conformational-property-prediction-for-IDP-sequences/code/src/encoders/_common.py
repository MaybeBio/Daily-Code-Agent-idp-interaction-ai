from __future__ import annotations

from pathlib import Path
import json
import numpy as np


class SequenceValidationError(ValueError):
    """Base error for Phase-3 amino-acid sequence contract violations."""


class UnsupportedResidueError(SequenceValidationError):
    """Raised when a residue is outside the frozen canonical alphabet."""


PROJECT_ROOT = Path(__file__).resolve().parents[2]

CANONICAL_TABLE_PATH = (
    PROJECT_ROOT
    / "configs"
    / "encoder_tables"
    / "canonical_aa_order.json"
)

if not CANONICAL_TABLE_PATH.is_file():
    raise FileNotFoundError(
        f"Missing canonical amino-acid table: {CANONICAL_TABLE_PATH}"
    )

_payload = json.loads(
    CANONICAL_TABLE_PATH.read_text(encoding="utf-8")
)

CANONICAL_ORDER = _payload["amino_acid_order"]

if CANONICAL_ORDER != "ACDEFGHIKLMNPQRSTVWY":
    raise RuntimeError(
        "Canonical amino-acid order differs from v1.1.1."
    )

if _payload.get("padding_index") != 0:
    raise RuntimeError("Padding index must be 0.")

if _payload.get("index_base") != 1:
    raise RuntimeError("Residue ordinal index base must be 1.")

RESIDUE_TO_INDEX = {
    aa: int(idx)
    for aa, idx in _payload["residue_to_index"].items()
}

INDEX_TO_RESIDUE = {
    int(idx): aa
    for idx, aa in _payload["index_to_residue"].items()
}

if set(RESIDUE_TO_INDEX.values()) != set(range(1, 21)):
    raise RuntimeError(
        "Canonical ordinal mapping must cover exactly IDs 1..20."
    )

AA_SET = frozenset(CANONICAL_ORDER)


def validate_sequence(sequence: str) -> str:
    if not isinstance(sequence, str):
        raise TypeError("sequence must be a Python str")

    if len(sequence) == 0:
        raise SequenceValidationError(
            "sequence must contain at least one canonical residue"
        )

    if sequence != sequence.upper():
        raise SequenceValidationError(
            "lowercase amino-acid symbols are not permitted"
        )

    if any(ch.isspace() for ch in sequence):
        raise UnsupportedResidueError(
            "whitespace is not permitted inside an encoder input"
        )

    invalid = sorted(set(sequence) - AA_SET)

    if invalid:
        raise UnsupportedResidueError(
            "unsupported/noncanonical residue(s): "
            + ", ".join(invalid)
        )

    return sequence


def sequence_to_zero_based_indices(
    sequence: str,
) -> np.ndarray:
    sequence = validate_sequence(sequence)

    return np.fromiter(
        (
            RESIDUE_TO_INDEX[aa] - 1
            for aa in sequence
        ),
        dtype=np.int64,
        count=len(sequence),
    )
