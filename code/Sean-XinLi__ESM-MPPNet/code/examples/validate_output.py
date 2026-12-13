"""Validate the structure of output produced by the prediction example."""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path


SEQUENCE = "ACDEFGHIK"
CSV_FIELDS = [
    "protein_id",
    "residue_index",
    "amino_acid",
    "ss_prediction",
    "rsa_prediction",
    "disorder_probability",
    "disorder_prediction",
    "domain_probability",
    "domain_prediction",
]
SS_CODES = set("CTBEGIHS")


def validate(output_dir: Path) -> None:
    csv_path = output_dir / "predictions.csv"
    json_path = output_dir / "predictions.json"
    if not csv_path.is_file() or not json_path.is_file():
        raise ValueError("predictions.csv and predictions.json must both exist")

    with csv_path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != CSV_FIELDS:
            raise ValueError(f"unexpected CSV columns: {reader.fieldnames}")
        rows = list(reader)
    if len(rows) != len(SEQUENCE):
        raise ValueError(f"expected {len(SEQUENCE)} CSV rows, found {len(rows)}")

    for index, (row, amino_acid) in enumerate(zip(rows, SEQUENCE), 1):
        if row["protein_id"] != "example_protein":
            raise ValueError("unexpected protein_id in CSV")
        if int(row["residue_index"]) != index or row["amino_acid"] != amino_acid:
            raise ValueError(f"residue alignment failed at position {index}")
        if row["ss_prediction"] not in SS_CODES:
            raise ValueError(f"invalid SS prediction at position {index}")
        float(row["rsa_prediction"])
        for task in ("disorder", "domain"):
            probability = float(row[f"{task}_probability"])
            prediction = int(row[f"{task}_prediction"])
            if not 0.0 <= probability <= 1.0:
                raise ValueError(f"invalid {task} probability at position {index}")
            if prediction not in (0, 1):
                raise ValueError(f"invalid {task} prediction at position {index}")

    document = json.loads(json_path.read_text(encoding="utf-8"))
    proteins = document.get("proteins", [])
    if len(proteins) != 1 or proteins[0].get("sequence") != SEQUENCE:
        raise ValueError("JSON does not contain the expected example sequence")
    predictions = proteins[0].get("predictions", {})
    expected_arrays = {
        "secondary_structure",
        "rsa",
        "disorder_probability",
        "disorder_prediction",
        "domain_probability",
        "domain_prediction",
    }
    if set(predictions) != expected_arrays:
        raise ValueError(f"unexpected JSON prediction fields: {sorted(predictions)}")
    for name, values in predictions.items():
        if len(values) != len(SEQUENCE):
            raise ValueError(f"JSON field {name!r} is not residue-aligned")


def main() -> None:
    if len(sys.argv) != 2:
        raise SystemExit("usage: python3 examples/validate_output.py OUTPUT_DIR")
    try:
        validate(Path(sys.argv[1]))
    except (OSError, ValueError, TypeError, json.JSONDecodeError) as error:
        raise SystemExit(f"example output validation failed: {error}") from error


if __name__ == "__main__":
    main()
