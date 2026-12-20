#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
from collections import Counter
from pathlib import Path
from statistics import mean, median


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open("r")


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    current_id: str | None = None
    chunks: list[str] = []
    with open_text(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    seqs[current_id] = "".join(chunks)
                current_id = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if current_id is not None:
        seqs[current_id] = "".join(chunks)
    return seqs


def slice_seq(seq: str, start: int, end: int) -> str:
    return seq[start - 1 : end]


def position_class(start: int, end: int, full_len: int) -> str:
    if full_len <= 0:
        return "unknown"
    if start == 1 and end == full_len:
        return "full_length"
    if start == 1:
        return "n_terminal"
    if end == full_len:
        return "c_terminal"
    return "internal"


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True, help="MobiDB-lite interpro TSV")
    parser.add_argument("--fasta", required=True, help="Source FASTA used for prediction")
    parser.add_argument("--panel-id", required=True)
    parser.add_argument("--display-name", required=True)
    parser.add_argument("--scientific-label", required=True)
    parser.add_argument("--source-db", required=True)
    parser.add_argument("--source-release", required=True)
    parser.add_argument("--predictor-version", default="MobiDB-lite 4.0")
    parser.add_argument("--segmentation-rule", default="feature == '-' from interpro --extra output")
    parser.add_argument("--download-date", default="2026-03-27")
    parser.add_argument("--output-main", required=True)
    parser.add_argument("--output-feature-summary", required=True)
    parser.add_argument("--output-qc", required=True)
    args = parser.parse_args()

    input_path = Path(args.input)
    fasta_path = Path(args.fasta)
    seqs = read_fasta(fasta_path)

    main_rows: list[dict] = []
    feature_counts: Counter[str] = Counter()
    feature_lengths: Counter[str] = Counter()
    main_index: Counter[str] = Counter()
    proteins_with_any = set()
    proteins_with_main = set()
    proteins_missing_from_fasta = set()
    bad_residue_rows = 0
    bad_residues = set("XBZUJO*")

    with input_path.open() as handle:
        reader = csv.reader(handle, delimiter="\t")
        for row in reader:
            if len(row) < 4:
                continue
            protein_id, start_s, end_s, feature = row[:4]
            start = int(start_s)
            end = int(end_s)
            seg_len = end - start + 1
            proteins_with_any.add(protein_id)
            feature_counts[feature] += 1
            feature_lengths[feature] += seg_len

            if feature != "-":
                continue

            seq = seqs.get(protein_id)
            if seq is None:
                proteins_missing_from_fasta.add(protein_id)
                continue

            full_len = len(seq)
            main_index[protein_id] += 1
            proteins_with_main.add(protein_id)
            idr_seq = slice_seq(seq, start, end)
            has_bad = any(residue in bad_residues for residue in idr_seq)
            if has_bad:
                bad_residue_rows += 1

            main_rows.append(
                {
                    "panel_id": args.panel_id,
                    "display_name": args.display_name,
                    "scientific_label": args.scientific_label,
                    "protein_id": protein_id,
                    "idr_id": f"{protein_id}_{main_index[protein_id]}",
                    "idr_index": main_index[protein_id],
                    "start": start,
                    "end": end,
                    "length": seg_len,
                    "sequence": idr_seq,
                    "full_protein_length": full_len,
                    "position_class": position_class(start, end, full_len),
                    "source_db": args.source_db,
                    "source_release": args.source_release,
                    "download_date": args.download_date,
                    "predictor_version": args.predictor_version,
                    "predictor_output_mode": "interpro --extra",
                    "predictor_raw_feature": feature,
                    "segmentation_rule": args.segmentation_rule,
                    "has_bad_residue": "yes" if has_bad else "no",
                }
            )

    feature_rows = []
    for feature in sorted(feature_counts):
        feature_rows.append(
            {
                "panel_id": args.panel_id,
                "display_name": args.display_name,
                "scientific_label": args.scientific_label,
                "feature": feature,
                "segment_count": feature_counts[feature],
                "total_feature_length": feature_lengths[feature],
            }
        )

    lengths = [row["length"] for row in main_rows]
    multi_main = sum(1 for count in main_index.values() if count > 1)
    qc_rows = [
        {
            "panel_id": args.panel_id,
            "display_name": args.display_name,
            "scientific_label": args.scientific_label,
            "proteins_in_fasta": len(seqs),
            "proteins_with_any_output": len(proteins_with_any),
            "proteins_with_main_idr": len(proteins_with_main),
            "proteins_missing_from_fasta_for_main_rows": len(proteins_missing_from_fasta),
            "main_idr_count": len(main_rows),
            "proteins_with_multiple_main_idrs": multi_main,
            "main_idr_min_length": min(lengths) if lengths else 0,
            "main_idr_median_length": f"{median(lengths):.2f}" if lengths else "0.00",
            "main_idr_mean_length": f"{mean(lengths):.2f}" if lengths else "0.00",
            "main_idr_max_length": max(lengths) if lengths else 0,
            "main_idr_bad_residue_rows": bad_residue_rows,
            "raw_feature_count": len(feature_counts),
            "features_seen": ",".join(sorted(feature_counts)),
        }
    ]

    main_fields = [
        "panel_id",
        "display_name",
        "scientific_label",
        "protein_id",
        "idr_id",
        "idr_index",
        "start",
        "end",
        "length",
        "sequence",
        "full_protein_length",
        "position_class",
        "source_db",
        "source_release",
        "download_date",
        "predictor_version",
        "predictor_output_mode",
        "predictor_raw_feature",
        "segmentation_rule",
        "has_bad_residue",
    ]
    feature_fields = [
        "panel_id",
        "display_name",
        "scientific_label",
        "feature",
        "segment_count",
        "total_feature_length",
    ]
    qc_fields = list(qc_rows[0].keys())

    write_tsv(Path(args.output_main), main_rows, main_fields)
    write_tsv(Path(args.output_feature_summary), feature_rows, feature_fields)
    write_tsv(Path(args.output_qc), qc_rows, qc_fields)


if __name__ == "__main__":
    main()
