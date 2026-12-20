#!/usr/bin/env python3

from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

import pandas as pd


DISALLOWED = ("X", "U", "Z", "J", "B", "O")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Audit stage2 raw_idrs_main.tsv for disallowed residues and write clean_main_idrs.tsv.",
    )
    parser.add_argument("--manifest", required=True, help="TSV with panel_id, display_name, scientific_label, stage2_input_path.")
    parser.add_argument("--table-dir", required=True, help="Directory for audit summary tables.")
    parser.add_argument(
        "--output-manifest",
        required=True,
        help="Path to write a stage3-style manifest whose stage2_input_path points to clean_main_idrs.tsv.",
    )
    return parser.parse_args()


def build_bad_mask(sequence_series: pd.Series) -> pd.Series:
    return sequence_series.fillna("").str.contains(r"[XUZJBO]", regex=True)


def bad_letter_presence(sequence: str) -> Counter:
    seq = sequence or ""
    present = Counter()
    for letter in DISALLOWED:
        if letter in seq:
            present[letter] = 1
    return present


def bad_letter_occurrence(sequence: str) -> Counter:
    seq = sequence or ""
    return Counter({letter: seq.count(letter) for letter in DISALLOWED if letter in seq})


def main() -> None:
    args = parse_args()
    manifest = pd.read_csv(args.manifest, sep="\t", dtype=str).fillna("")
    required_cols = {"panel_id", "display_name", "scientific_label", "stage2_input_path"}
    missing = required_cols.difference(manifest.columns)
    if missing:
        raise ValueError(f"Manifest missing required columns: {sorted(missing)}")

    table_dir = Path(args.table_dir)
    table_dir.mkdir(parents=True, exist_ok=True)

    summary_rows: list[dict[str, object]] = []
    residue_rows: list[dict[str, object]] = []
    example_rows: list[dict[str, object]] = []

    clean_manifest = manifest.copy()

    for idx, row in manifest.iterrows():
        panel_id = row["panel_id"]
        display_name = row["display_name"]
        scientific_label = row["scientific_label"]
        input_path = Path(row["stage2_input_path"])
        if not input_path.exists():
            raise FileNotFoundError(f"Missing stage2 input: {input_path}")

        df = pd.read_csv(input_path, sep="\t", dtype=str).fillna("")
        if "sequence" not in df.columns:
            raise ValueError(f"{input_path} missing required column: sequence")

        bad_mask = build_bad_mask(df["sequence"])
        bad_df = df.loc[bad_mask].copy()
        clean_df = df.loc[~bad_mask].copy()

        # Preserve original schema for clean input. Keep an explicit no flag when column exists.
        if "has_bad_residue" in clean_df.columns:
            clean_df.loc[:, "has_bad_residue"] = "no"

        # Add audit-only columns to dropped rows.
        if not bad_df.empty:
            bad_df.loc[:, "bad_residue_letters"] = bad_df["sequence"].map(
                lambda seq: "".join(letter for letter in DISALLOWED if letter in seq),
            )
            bad_df.loc[:, "bad_residue_occurrence_count"] = bad_df["sequence"].map(
                lambda seq: sum(seq.count(letter) for letter in DISALLOWED),
            )

        clean_path = input_path.with_name("clean_main_idrs.tsv")
        dropped_path = input_path.with_name("dropped_bad_residue_idrs.tsv")
        clean_df.to_csv(clean_path, sep="\t", index=False)
        bad_df.to_csv(dropped_path, sep="\t", index=False)

        clean_manifest.at[idx, "stage2_input_path"] = str(clean_path)
        clean_manifest.at[idx, "note"] = (row.get("note", "") + ";clean_main_idrs").strip(";")

        presence_counter = Counter()
        occurrence_counter = Counter()
        for seq in bad_df["sequence"].tolist():
            presence_counter.update(bad_letter_presence(seq))
            occurrence_counter.update(bad_letter_occurrence(seq))

        for letter in DISALLOWED:
            residue_rows.append(
                {
                    "panel_id": panel_id,
                    "display_name": display_name,
                    "scientific_label": scientific_label,
                    "residue": letter,
                    "bad_idr_with_residue_count": int(presence_counter.get(letter, 0)),
                    "bad_residue_total_occurrence_count": int(occurrence_counter.get(letter, 0)),
                },
            )

        for _, bad_row in bad_df.head(20).iterrows():
            example_rows.append(
                {
                    "panel_id": panel_id,
                    "display_name": display_name,
                    "scientific_label": scientific_label,
                    "protein_id": bad_row.get("protein_id", ""),
                    "idr_id": bad_row.get("idr_id", ""),
                    "length": bad_row.get("length", ""),
                    "bad_residue_letters": bad_row.get("bad_residue_letters", ""),
                    "sequence": bad_row.get("sequence", ""),
                },
            )

        summary_rows.append(
            {
                "panel_id": panel_id,
                "display_name": display_name,
                "scientific_label": scientific_label,
                "raw_main_idr_count": int(len(df)),
                "bad_residue_idr_count": int(len(bad_df)),
                "clean_main_idr_count": int(len(clean_df)),
                "bad_residue_fraction": float(len(bad_df) / len(df)) if len(df) else 0.0,
                "input_path": str(input_path),
                "clean_main_idrs_path": str(clean_path),
                "dropped_bad_residue_path": str(dropped_path),
            },
        )

    summary_df = pd.DataFrame(summary_rows)
    residue_df = pd.DataFrame(residue_rows)
    example_df = pd.DataFrame(example_rows)

    summary_df.to_csv(table_dir / "all_species_bad_residue_audit.tsv", sep="\t", index=False)
    residue_df.to_csv(table_dir / "all_species_bad_residue_letters_long.tsv", sep="\t", index=False)
    example_df.to_csv(table_dir / "all_species_bad_residue_examples.tsv", sep="\t", index=False)
    clean_manifest.to_csv(args.output_manifest, sep="\t", index=False)

    print(summary_df.to_csv(sep="\t", index=False))


if __name__ == "__main__":
    main()
