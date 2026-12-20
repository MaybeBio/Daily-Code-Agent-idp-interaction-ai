#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def find_species_dir(species_root: Path, panel_id: str) -> Path:
    hits = sorted(species_root.glob(f"group*_rel62_mobidblite4/{panel_id}"))
    if len(hits) != 1:
        raise FileNotFoundError(f"expected 1 hit for {panel_id}, found {len(hits)}: {hits}")
    return hits[0]


def fmt_fraction(numerator: int, denominator: int) -> str:
    if denominator == 0:
        return "0.0000"
    return f"{numerator / denominator:.4f}"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--species-manifest", required=True)
    parser.add_argument("--species-root", required=True)
    parser.add_argument("--output-long", required=True)
    parser.add_argument("--output-wide", required=True)
    parser.add_argument("--thresholds", default="20,30,40,50,70,100,200,300")
    parser.add_argument("--window-min", type=int, default=100)
    parser.add_argument("--window-max", type=int, default=300)
    args = parser.parse_args()

    thresholds = [int(x) for x in args.thresholds.split(",") if x.strip()]
    species_manifest = read_tsv(Path(args.species_manifest))
    species_root = Path(args.species_root)

    long_rows: list[dict[str, object]] = []
    wide_rows: list[dict[str, object]] = []

    for species in species_manifest:
        panel_id = species["panel_id"]
        species_dir = find_species_dir(species_root, panel_id)
        main_rows = read_tsv(species_dir / "raw_idrs_main.tsv")
        qc = read_tsv(species_dir / "idr_qc_summary.tsv")[0]

        total_main_idrs = len(main_rows)
        total_proteins = len({row["protein_id"] for row in main_rows})

        wide_row: dict[str, object] = {
            "panel_id": panel_id,
            "display_name": species["display_name"],
            "scientific_label": species["scientific_label"],
            "clade": species["clade"],
            "group_dir": species_dir.parent.name,
            "species_dir": str(species_dir),
            "total_main_idrs": total_main_idrs,
            "total_proteins_with_main_idr": total_proteins,
            "reported_main_idr_min_length": qc["main_idr_min_length"],
            "reported_main_idr_median_length": qc["main_idr_median_length"],
            "reported_main_idr_mean_length": qc["main_idr_mean_length"],
            "reported_main_idr_max_length": qc["main_idr_max_length"],
        }

        for threshold in thresholds:
            kept = [row for row in main_rows if int(row["length"]) >= threshold]
            kept_proteins = {row["protein_id"] for row in kept}

            long_rows.append(
                {
                    "panel_id": panel_id,
                    "display_name": species["display_name"],
                    "scientific_label": species["scientific_label"],
                    "clade": species["clade"],
                    "group_dir": species_dir.parent.name,
                    "threshold_aa": threshold,
                    "total_main_idrs": total_main_idrs,
                    "kept_main_idrs": len(kept),
                    "kept_main_idr_fraction": fmt_fraction(len(kept), total_main_idrs),
                    "total_proteins_with_main_idr": total_proteins,
                    "kept_proteins_with_main_idr": len(kept_proteins),
                    "kept_protein_fraction": fmt_fraction(len(kept_proteins), total_proteins),
                    "reported_main_idr_median_length": qc["main_idr_median_length"],
                    "reported_main_idr_mean_length": qc["main_idr_mean_length"],
                }
            )

            wide_row[f"ge_{threshold}_main_idrs"] = len(kept)
            wide_row[f"ge_{threshold}_main_idr_fraction"] = fmt_fraction(len(kept), total_main_idrs)
            wide_row[f"ge_{threshold}_proteins_with_main_idr"] = len(kept_proteins)
            wide_row[f"ge_{threshold}_protein_fraction"] = fmt_fraction(len(kept_proteins), total_proteins)

        in_window = [
            row
            for row in main_rows
            if args.window_min <= int(row["length"]) <= args.window_max
        ]
        in_window_proteins = {row["protein_id"] for row in in_window}
        wide_row[f"between_{args.window_min}_{args.window_max}_main_idrs"] = len(in_window)
        wide_row[f"between_{args.window_min}_{args.window_max}_main_idr_fraction"] = fmt_fraction(
            len(in_window), total_main_idrs
        )
        wide_row[f"between_{args.window_min}_{args.window_max}_proteins_with_main_idr"] = len(
            in_window_proteins
        )
        wide_row[f"between_{args.window_min}_{args.window_max}_protein_fraction"] = fmt_fraction(
            len(in_window_proteins), total_proteins
        )

        wide_rows.append(wide_row)

    long_fieldnames = list(long_rows[0].keys())
    wide_fieldnames = list(wide_rows[0].keys())
    write_tsv(Path(args.output_long), long_rows, long_fieldnames)
    write_tsv(Path(args.output_wide), wide_rows, wide_fieldnames)


if __name__ == "__main__":
    main()
