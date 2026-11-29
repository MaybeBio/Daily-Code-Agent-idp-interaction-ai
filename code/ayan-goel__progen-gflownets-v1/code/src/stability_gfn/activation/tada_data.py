"""Build the TADA development cohort from pinned measurements and sequences.

Only measured labels and sequence metadata enter this audit. Published PADDLE
scores and completed prediction files are not inputs. Exclusions use exact
reference containment and known parents; they do not establish a homology-clean
holdout or independent biological validation.
"""

import csv
import hashlib
import math
import os
import re
import tempfile
import urllib.request
from collections import Counter
from pathlib import Path

from openpyxl import load_workbook

from .assets import project_path, sha256
from .data import (
    CANONICAL_AMINO_ACIDS,
    HUMMEL_SOURCE_SHA256,
    HUMMEL_SOURCE_URL,
    REQUIRED_COLUMNS,
    SANBORN_SOURCE_SHA256,
    SANBORN_SOURCE_URL,
    load_sanborn_references,
    normalize_parent_id,
)

DEFAULT_DATA_SOURCES = {
    "hummel": {
        "path": "data/activation-audit-v1/raw/hummel2024_table_s4.xlsx",
        "url": HUMMEL_SOURCE_URL,
        "sha256": HUMMEL_SOURCE_SHA256,
    },
    "sanborn": {
        "path": "data/activation-audit-v1/raw/sanborn2021_figure1_source_data1.xlsx",
        "url": SANBORN_SOURCE_URL,
        "sha256": SANBORN_SOURCE_SHA256,
    },
    "tada": {
        "path": "data/tada-provenance-v1/TrainingsData.csv",
        "url": "https://raw.githubusercontent.com/LisaVdB/TADA/"
        "b5501200dbadd4f8a77f79e8f00eaa4c2fe9ef90/data/TrainingsData.csv",
        "sha256": "513ec36ae79e69a373c17c3f9d1fd4297ee1195a0f6e3fe130919971f1eb4d38",
    },
}

# An explicit allowlist prevents upstream prediction columns from becoming an
# accidental input to reward selection or composition-control fitting.
MEASURED_ROW_FIELDS = (
    "id",
    "sequence",
    "parent_id",
    "source_parent_id",
    "species",
    "activity",
    "measured_activity",
    "replicate_activity",
    "read_count",
    "replicate_read_count",
    "position",
    "source_row_id",
)
SOURCE_COLUMNS = REQUIRED_COLUMNS | {
    "Activity_500k_GFP_sort",
    "reads_1mil_GFP_sort",
    "reads_500k_GFP_sort",
}


def sequence_windows(sequence, length=40):
    """Return exact contiguous windows, without padding or sequence changes."""
    if length < 1:
        raise ValueError("Window length must be positive")
    return {
        sequence[start : start + length] for start in range(len(sequence) - length + 1)
    }


def tada_parent_name(name):
    """Strip TADA tile coordinates and explicit Arabidopsis isoform suffixes.

    Controls without known locus mappings remain distinct: names such as RAP2.2
    and RAP2.3 are not interchangeable isoforms.
    """
    name = re.sub(r"_[0-9]+(?:-[0-9]+)?$", "", name.strip())
    if re.fullmatch(r"AT[1-5MC]G[0-9]+(?:\.[0-9]+)?", name):
        return name.split(".")[0]
    return name


def _finite_number(value):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def _measured_row(row):
    return {key: row[key] for key in MEASURED_ROW_FIELDS if key in row}


def summarize_rows(rows):
    """Count peptide and parent evidence units without examining activity."""
    species = sorted({row["species"] for row in rows})
    return {
        "rows": len(rows),
        "parents": len({row["parent_id"] for row in rows}),
        "unique_sequences": len({row["sequence"] for row in rows}),
        "species_counts": dict(Counter(row["species"] for row in rows)),
        "species_parent_counts": {
            name: len({row["parent_id"] for row in rows if row["species"] == name})
            for name in species
        },
    }


def load_measured_hummel(raw_path):
    """Read source measurements with no prediction-column projection.

    The assay and validity rules match the preserved activation audit. This
    separate reader deliberately never indexes or converts Z-score_PADDLE.
    """
    workbook = load_workbook(raw_path, read_only=True, data_only=True)
    try:
        source_rows = iter(workbook.active.iter_rows(values_only=True))
        header = None
        header_row = 0
        for header_row, cells in enumerate(source_rows, start=1):
            if "Unique_tile_ID" in cells:
                header = tuple(cells)
                break
            if header_row >= 20:
                break
        if header is None or not REQUIRED_COLUMNS.issubset(header):
            raise ValueError("Hummel table is missing its expected source columns")
        column_indices = {
            name: header.index(name) for name in SOURCE_COLUMNS if name in header
        }
        rows = []
        exclusions = []
        seen_ids = set()
        source_count = 0
        for source_row, cells in enumerate(source_rows, start=header_row + 1):
            if all(value is None for value in cells):
                continue
            source_count += 1
            raw = {name: cells[index] for name, index in column_indices.items()}
            identifier = str(raw.get("Unique_tile_ID") or "").strip()
            source_parent = str(raw.get("Locus") or "").strip()
            parent = normalize_parent_id(source_parent)
            sequence = str(raw.get("protein") or "").strip()
            activity = _finite_number(raw.get("Activity_1mil_GFP_sort"))
            log2_activity = _finite_number(raw.get("log2_activity"))
            if identifier in seen_ids:
                raise ValueError(f"Duplicate source tile identifier: {identifier}")
            seen_ids.add(identifier)
            reason = None
            if not identifier or not parent:
                reason = "missing_identifier"
            elif not re.fullmatch(r"AT\dG\d+", parent) and not re.fullmatch(
                r"Y[A-Z]{2}\d{3}[CW](?:-[A-Z])?", parent
            ):
                reason = "control_or_unrecognized_parent"
            elif len(sequence) != 53 or not set(sequence).issubset(
                CANONICAL_AMINO_ACIDS
            ):
                reason = "invalid_sequence"
            elif activity is None or activity <= 0 or log2_activity is None:
                reason = "invalid_measurement"
            elif abs(log2_activity - math.log2(activity)) > 1e-6:
                raise ValueError(f"Inconsistent measured log2 activity: {identifier}")
            if reason is not None:
                exclusions.append(
                    {"id": identifier, "source_row_id": source_row, "reason": reason}
                )
                continue
            rows.append(
                {
                    "id": identifier,
                    "sequence": sequence,
                    "parent_id": parent,
                    "source_parent_id": source_parent,
                    "species": "plant" if parent.startswith("AT") else "yeast",
                    "activity": log2_activity,
                    "measured_activity": activity,
                    "replicate_activity": _finite_number(
                        raw.get("Activity_500k_GFP_sort")
                    ),
                    "read_count": _finite_number(raw.get("reads_1mil_GFP_sort")),
                    "replicate_read_count": _finite_number(
                        raw.get("reads_500k_GFP_sort")
                    ),
                    "position": raw.get("Tile_position_in_parent_protein"),
                    "source_row_id": source_row,
                }
            )
    finally:
        workbook.close()
    return rows, {
        "source_rows": source_count,
        "valid_measurements": summarize_rows(rows),
        "exclusions": exclusions,
        "exclusion_counts": dict(Counter(row["reason"] for row in exclusions)),
        "activity_definition": "log2(Activity_1mil_GFP_sort)",
        "prediction_columns_read": [],
    }


def load_tada_references(raw_path):
    """Load only TADA identity/sequence data, excluding Score and Class labels."""
    rows = []
    with Path(raw_path).open(newline="") as handle:
        reader = csv.DictReader(handle)
        if not {"ID", "Name", "Sequence", "Length"}.issubset(reader.fieldnames or []):
            raise ValueError("TADA reference is missing required identity columns")
        for raw in reader:
            sequence = raw["Sequence"].strip()
            if not sequence or not set(sequence).issubset(CANONICAL_AMINO_ACIDS):
                raise ValueError(
                    "TADA reference contains an invalid amino-acid sequence"
                )
            if len(sequence) != int(raw["Length"]) or len(sequence) > 40:
                raise ValueError("Unexpected TADA reference sequence length")
            rows.append(
                {
                    "source_id": raw["ID"],
                    "name": raw["Name"],
                    "parent_id": tada_parent_name(raw["Name"]),
                    "sequence": sequence,
                }
            )
    if not rows:
        raise ValueError("Empty TADA reference table")
    return rows


def exclude_sanborn_exposure(rows, training_sequences, protein_windows):
    """Preserve original PADDLE source exclusions without accessing its scores."""
    training_sequences = set(training_sequences)
    protein_windows = set(protein_windows)
    exact_ids = {row["id"] for row in rows if row["sequence"] in training_sequences}
    window_ids = {row["id"] for row in rows if row["sequence"] in protein_windows}
    excluded_parents = {
        row["parent_id"] for row in rows if row["id"] in exact_ids | window_ids
    }
    kept = [
        _measured_row(row) for row in rows if row["parent_id"] not in excluded_parents
    ]
    excluded = [row for row in rows if row["parent_id"] in excluded_parents]
    return kept, {
        "excluded_parents": sorted(excluded_parents),
        "excluded_ids": sorted(row["id"] for row in excluded),
        "exact_reference_ids": sorted(exact_ids),
        "training_protein_window_ids": sorted(window_ids),
        "excluded": summarize_rows(excluded),
        "retained": summarize_rows(kept),
    }


def filter_tada_exposure(rows, reference_rows):
    """Remove whole parents matching any TADA fragment or known parent ID.

    Native 40-aa fragments are found at every offset within each 53-aa peptide.
    Short controls are also checked conservatively. Neighboring nonmatching tiles
    of a matched parent are excluded together, with no outcome-based selection.
    """
    sequences_by_length = {}
    for reference in reference_rows:
        sequence = reference["sequence"]
        sequences_by_length.setdefault(len(sequence), set()).add(sequence)
    reference_parents = {row["parent_id"] for row in reference_rows}
    reasons_by_id = {}
    for row in rows:
        reasons = []
        if row["parent_id"] in reference_parents:
            reasons.append("same_normalized_parent_id")
        for length, sequences in sorted(sequences_by_length.items()):
            if sequence_windows(row["sequence"], length) & sequences:
                reasons.append(
                    "exact_native_40mer_containment"
                    if length == 40
                    else "short_reference_containment"
                )
        if reasons:
            reasons_by_id[row["id"]] = sorted(set(reasons))
    excluded_parents = {row["parent_id"] for row in rows if row["id"] in reasons_by_id}
    excluded = [row for row in rows if row["parent_id"] in excluded_parents]
    kept = [
        _measured_row(row) for row in rows if row["parent_id"] not in excluded_parents
    ]
    return kept, {
        "input": summarize_rows(rows),
        "excluded": summarize_rows(excluded),
        "retained": summarize_rows(kept),
        "excluded_parents": sorted(excluded_parents),
        "excluded_ids": sorted(row["id"] for row in excluded),
        "direct_match_reasons_by_id": reasons_by_id,
        "indirect_parent_exclusion_ids": sorted(
            row["id"] for row in excluded if row["id"] not in reasons_by_id
        ),
        "exclusion_selection_uses_outcomes": False,
        "homology_holdout_established": False,
    }


def shared_reference_controls(reference_rows, sanborn_training_sequences):
    """Report shared source controls; filtering cannot remove them from weights."""
    native = {row["sequence"] for row in reference_rows if len(row["sequence"]) == 40}
    shared = set()
    matched_tiles = 0
    for sequence in sanborn_training_sequences:
        matches = sequence_windows(sequence) & native
        if matches:
            matched_tiles += 1
            shared.update(matches)
    return {
        "shared_unique_40mers": len(shared),
        "shared_tada_names": sorted(
            row["name"] for row in reference_rows if row["sequence"] in shared
        ),
        "sanborn_training_tiles_with_match": matched_tiles,
        "complete_training_membership_reconstructed": False,
        "strict_model_training_independence_established": False,
    }


def _verify_data_source(source, expected, fetch):
    """Fetch a missing pinned table without replacing an existing input."""
    if source["sha256"] != expected["sha256"] or source["url"] != expected["url"]:
        raise ValueError("Unexpected pinned data source URL or hash")
    path = project_path(source["path"])
    if not path.exists() and fetch:
        request = urllib.request.Request(
            source["url"], headers={"User-Agent": "tada-measured-audit/1.0"}
        )
        with urllib.request.urlopen(request, timeout=120) as response:
            payload = response.read()
        if hashlib.sha256(payload).hexdigest() != source["sha256"]:
            raise ValueError(f"Downloaded data hash mismatch: {path}")
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary = None
        try:
            with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as handle:
                temporary = Path(handle.name)
                handle.write(payload)
            # Exclusive publication also refuses a concurrent writer's file.
            os.link(temporary, path)
        finally:
            if temporary is not None:
                temporary.unlink(missing_ok=True)
    if not path.is_file():
        raise FileNotFoundError(
            f"Missing {path}; run scripts/run_tada_audit.sh --prepare first."
        )
    actual = sha256(path)
    if actual != source["sha256"]:
        raise ValueError(f"Local data hash mismatch: {path}")
    return path, {
        "path": str(path.resolve()),
        "sha256": actual,
        "url": source["url"],
    }


def prepare_tada_data(settings, fetch=False):
    """Verify pinned inputs and reconstruct the fixed 17,000-peptide cohort.

    This function is metadata-only and imports no scorer. Explicit fetch mode
    may install missing hash-pinned tables; existing inputs are never replaced.
    Paths come from the configuration, while URLs and hashes must match the
    audited release. Cohort assertions fail if parsing/exclusion behavior changes.
    """
    sources = settings["data_sources"]
    paths = {}
    source_audit = {}
    for name, expected in DEFAULT_DATA_SOURCES.items():
        source = sources[name]
        paths[name], source_audit[name] = _verify_data_source(source, expected, fetch)
    measured, measurements = load_measured_hummel(paths["hummel"])
    training, protein_windows, _, sanborn = load_sanborn_references(paths["sanborn"])
    previous_cohort, original_exclusions = exclude_sanborn_exposure(
        measured, training, protein_windows
    )
    references = load_tada_references(paths["tada"])
    rows, exposure = filter_tada_exposure(previous_cohort, references)
    counts = {
        "valid_hummel_rows": len(measured),
        "previous_cohort_rows": len(previous_cohort),
        "original_excluded_rows": original_exclusions["excluded"]["rows"],
        "original_excluded_parents": original_exclusions["excluded"]["parents"],
        "tada_reference_rows": len(references),
        "tada_native_40mer_rows": sum(len(row["sequence"]) == 40 for row in references),
        "tada_excluded_rows": exposure["excluded"]["rows"],
        "tada_excluded_parents": exposure["excluded"]["parents"],
        "retained_rows": len(rows),
        "retained_parents": exposure["retained"]["parents"],
        "retained_unique_sequences": exposure["retained"]["unique_sequences"],
    }
    expected_counts = {
        "valid_hummel_rows": 17553,
        "previous_cohort_rows": 17549,
        "original_excluded_rows": 4,
        "original_excluded_parents": 1,
        "tada_reference_rows": 70937,
        "tada_native_40mer_rows": 70859,
        "tada_excluded_rows": 549,
        "tada_excluded_parents": 16,
        "retained_rows": 17000,
        "retained_parents": 829,
        "retained_unique_sequences": 17000,
    }
    if counts != expected_counts:
        raise ValueError(f"Pinned TADA development cohort changed: {counts}")
    return rows, {
        "sources": source_audit,
        "counts": counts,
        "measurements": measurements,
        "sanborn_reference": sanborn,
        "preserved_sanborn_exclusions": original_exclusions,
        "tada_exposure": exposure,
        "shared_model_reference_controls": shared_reference_controls(
            references, training
        ),
        "data_role": "Previously inspected, PADDLE-selected measured development library",
        "reserved_evaluator_scores_used": False,
        "completed_prediction_files_read": False,
        "homology_holdout_established": False,
        "pretrained_model_exposure_completely_known": False,
        "limits": [
            "Exact/known-parent exclusion does not rule out homologs, shared motifs or unknown aliases.",
            "TADA reference membership is conservative development exposure, not reconstructed per-checkpoint gradient membership.",
            "Shared model controls and yeast-reporter biases limit evaluator independence.",
            "The source library was PADDLE-selected and is already inspected development evidence.",
            "ProGen and alphaPredict pretraining exposure is not fully known.",
        ],
    }
