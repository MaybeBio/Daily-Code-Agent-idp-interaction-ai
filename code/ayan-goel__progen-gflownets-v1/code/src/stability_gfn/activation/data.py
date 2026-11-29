"""Prepare published, native-length activation tiles without running a predictor.

The Hummel library was selected using PADDLE before experimental measurement.
It is an external selected-library audit, not an unbiased proteome sample or a
clean homology holdout. Published predictions are retained only as reference data.
"""

import hashlib
import math
import re
from collections import Counter
from pathlib import Path
from typing import Iterable

from openpyxl import load_workbook

CANONICAL_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
HUMMEL_SOURCE_URL = (
    "https://raw.githubusercontent.com/shih-lab/Hummel_et_al_2024/"
    "264a04385f5f4b3580eb125370e98bf054e6c2d1/Tables/SI%20Table4.xlsx"
)
HUMMEL_SOURCE_SHA256 = (
    "6cafd526ddca3d4393a66bdece90d7f44707f76c48cf66255df263c1a7865514"
)
SANBORN_SOURCE_URL = (
    "https://cdn.elifesciences.org/articles/68068/elife-68068-fig1-data1-v3.xlsx"
)
SANBORN_SOURCE_SHA256 = (
    "089a060cfece0ced072c1866f00e05405feac05a3168b66f09e6f72fbcf62c1e"
)
REQUIRED_COLUMNS = {
    "Unique_tile_ID",
    "Locus",
    "Tile_position_in_parent_protein",
    "protein",
    "Activity_1mil_GFP_sort",
    "log2_activity",
}


def normalize_parent_id(parent_id: str) -> str:
    """Merge Arabidopsis transcript isoforms for parent-level uncertainty."""
    parent_id = parent_id.strip()
    if re.fullmatch(r"AT\dG\d+(?:\.\d+)?", parent_id):
        return parent_id.split(".")[0]
    return parent_id


def _finite_number(value):
    if value is None or value == "":
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def load_sanborn_references(
    raw_path: Path,
) -> tuple[set[str], set[str], set[str], dict]:
    """Read training-tile, training-protein-window, and broader-study references.

    Sanborn's released final ensemble reused the initial test set, so all named
    ``PADDLE split`` rows are conservatively included. Later experimental sheets
    are broader study references, not asserted to be model-training examples.
    All 53-residue windows of training TFs permit detecting overlapping windows
    that were not among the original spaced assay tiles. They do not constitute
    a homology search or prove complete knowledge of final model exposure.
    """
    raw_path = Path(raw_path)
    training_sequences = set()
    training_protein_windows = set()
    study_sequences = set()
    split_counts = {}
    full_protein_count = 0
    workbook = load_workbook(raw_path, read_only=True, data_only=True)
    for sheet in workbook:
        values = iter(sheet.iter_rows(values_only=True))
        header = next(values)
        if "protein sequence" not in header:
            continue
        sequence_index = header.index("protein sequence")
        split_index = header.index("PADDLE split") if "PADDLE split" in header else None
        counts = Counter()
        for row in values:
            sequence = row[sequence_index]
            if not isinstance(sequence, str) or not set(sequence).issubset(
                CANONICAL_AMINO_ACIDS
            ):
                continue
            if len(sequence) == 53:
                study_sequences.add(sequence)
            if sheet.title == "TF sequences, see Fig 1":
                full_protein_count += 1
                training_protein_windows.update(
                    sequence[start : start + 53] for start in range(len(sequence) - 52)
                )
            if split_index is not None:
                split = row[split_index]
                counts[str(split)] += 1
                if split is not None:
                    if not re.fullmatch(r"test|val[0-9]", str(split)):
                        workbook.close()
                        raise ValueError(f"Unrecognized PADDLE split: {split}")
                    if len(sequence) != 53:
                        workbook.close()
                        raise ValueError("Training reference is not a 53-residue tile")
                    training_sequences.add(sequence)
        if split_index is not None:
            split_counts[sheet.title] = dict(counts)
    workbook.close()
    if not training_sequences or not training_protein_windows:
        raise ValueError(
            "Sanborn source did not contain its expected training references"
        )
    audit = {
        "source_path": str(raw_path.resolve()),
        "source_sha256": hashlib.sha256(raw_path.read_bytes()).hexdigest(),
        "training_sequences": len(training_sequences),
        "training_tf_full_proteins": full_protein_count,
        "training_protein_windows": len(training_protein_windows),
        "broader_study_53mer_sequences": len(study_sequences),
        "split_counts": split_counts,
        "original_test_included": True,
        "complete_model_exposure_established": False,
    }
    return training_sequences, training_protein_windows, study_sequences, audit


def prepare_data(
    raw_path: Path,
    *,
    reference_sequences: Iterable[str] = (),
    reference_parent_ids: Iterable[str] = (),
    reference_protein_windows: Iterable[str] = (),
) -> tuple[list[dict], dict]:
    """Return valid 53-aa rows and an explicit source/exclusion audit.

    ``activity`` is measured log2 GFP-sort activity, not a model score. The raw
    activity remains available in ``measured_activity``. Exact-sequence and
    parent exclusions are conservative checks against caller-supplied references.
    When a tile matches a training reference or a window of a training protein,
    its entire source parent is excluded to avoid retaining neighboring tiles;
    even complete references cannot establish absence of homologous training data.
    No labels, thresholds, random splits, predictions, or performance statistics
    are fitted here.
    """
    raw_path = Path(raw_path)
    reference_sequences = set(reference_sequences)
    reference_protein_windows = set(reference_protein_windows)
    reference_parent_ids = {
        normalize_parent_id(parent_id) for parent_id in reference_parent_ids
    }
    workbook = load_workbook(raw_path, read_only=True, data_only=True)
    # The published file's only sheet is named "SI Table3", despite its Table4
    # title. Locate its header instead of depending on that misleading sheet name.
    worksheet = workbook.active
    source_rows = iter(worksheet.iter_rows(values_only=True))
    header = None
    header_row = None
    for row_number, values in enumerate(source_rows, start=1):
        if "Unique_tile_ID" in values:
            header = tuple(values)
            header_row = row_number
            break
        if row_number >= 20:
            break
    if header is None or not REQUIRED_COLUMNS.issubset(header):
        workbook.close()
        raise ValueError("Hummel table is missing its expected source columns")

    source_rows = list(source_rows)
    matching_parent_ids = set()
    for values in source_rows:
        raw = dict(zip(header, values))
        sequence = str(raw.get("protein") or "").strip()
        if sequence in reference_sequences or sequence in reference_protein_windows:
            source_parent_id = str(raw.get("Locus") or "").strip()
            if source_parent_id:
                matching_parent_ids.add(normalize_parent_id(source_parent_id))
    excluded_parent_ids = reference_parent_ids | matching_parent_ids

    rows = []
    exclusions = []
    seen_ids = set()
    source_count = 0
    for source_row, values in enumerate(source_rows, start=header_row + 1):
        if all(value is None for value in values):
            continue
        source_count += 1
        raw = dict(zip(header, values))
        identifier = str(raw.get("Unique_tile_ID") or "").strip()
        source_parent_id = str(raw.get("Locus") or "").strip()
        parent_id = normalize_parent_id(source_parent_id)
        sequence = str(raw.get("protein") or "").strip()
        measured_activity = _finite_number(raw.get("Activity_1mil_GFP_sort"))
        log2_activity = _finite_number(raw.get("log2_activity"))

        if identifier in seen_ids:
            workbook.close()
            raise ValueError(f"Duplicate source tile identifier: {identifier}")
        seen_ids.add(identifier)
        reason = None
        if not identifier or not parent_id:
            reason = "missing_identifier"
        elif not re.fullmatch(r"AT\dG\d+", parent_id) and not re.fullmatch(
            r"Y[A-Z]{2}\d{3}[CW](?:-[A-Z])?", parent_id
        ):
            reason = "control_or_unrecognized_parent"
        elif len(sequence) != 53 or not set(sequence).issubset(CANONICAL_AMINO_ACIDS):
            reason = "invalid_sequence"
        elif (
            measured_activity is None or measured_activity <= 0 or log2_activity is None
        ):
            reason = "invalid_measurement"
        elif abs(log2_activity - math.log2(measured_activity)) > 1e-6:
            workbook.close()
            raise ValueError(f"Inconsistent measured log2 activity for {identifier}")
        elif sequence in reference_sequences:
            reason = "reference_exact_sequence"
        elif sequence in reference_protein_windows:
            reason = "reference_protein_window"
        elif parent_id in excluded_parent_ids:
            reason = "reference_parent"

        if reason is not None:
            exclusions.append(
                {"id": identifier, "source_row_id": source_row, "reason": reason}
            )
            continue
        rows.append(
            {
                "id": identifier,
                "sequence": sequence,
                "parent_id": parent_id,
                "source_parent_id": source_parent_id,
                "species": "plant" if parent_id.startswith("AT") else "yeast",
                "activity": log2_activity,
                "measured_activity": measured_activity,
                "replicate_activity": _finite_number(raw.get("Activity_500k_GFP_sort")),
                "read_count": _finite_number(raw.get("reads_1mil_GFP_sort")),
                "replicate_read_count": _finite_number(raw.get("reads_500k_GFP_sort")),
                "published_paddle_z_score": _finite_number(raw.get("Z-score_PADDLE")),
                "position": raw.get("Tile_position_in_parent_protein"),
                "source_row_id": source_row,
            }
        )
    workbook.close()
    audit = {
        "source_path": str(raw_path.resolve()),
        "source_sha256": hashlib.sha256(raw_path.read_bytes()).hexdigest(),
        "source_rows": source_count,
        "retained_rows": len(rows),
        "unique_sequences": len({row["sequence"] for row in rows}),
        "parent_groups": len({row["parent_id"] for row in rows}),
        "source_parent_ids": len({row["source_parent_id"] for row in rows}),
        "species_counts": dict(Counter(row["species"] for row in rows)),
        "reference_sequence_count": len(reference_sequences),
        "reference_parent_count": len(reference_parent_ids),
        "reference_protein_window_count": len(reference_protein_windows),
        "automatically_excluded_parent_ids": sorted(matching_parent_ids),
        "exclusion_counts": dict(Counter(row["reason"] for row in exclusions)),
        "exclusions": exclusions,
        "activity_definition": "log2(Activity_1mil_GFP_sort)",
        "sampling_scope": "PADDLE-selected non-transcription-factor library",
        "homology_holdout_established": False,
    }
    return rows, audit
