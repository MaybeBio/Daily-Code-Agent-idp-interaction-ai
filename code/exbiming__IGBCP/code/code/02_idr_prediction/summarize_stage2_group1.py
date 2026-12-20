#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def read_tsv(path: Path) -> list[dict]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--species-tsv", required=True)
    parser.add_argument("--result-root", required=True)
    parser.add_argument("--output-main", required=True)
    parser.add_argument("--output-qc", required=True)
    parser.add_argument("--output-feature-summary", required=True)
    args = parser.parse_args()

    species_rows = read_tsv(Path(args.species_tsv))
    result_root = Path(args.result_root)

    all_main: list[dict] = []
    all_qc: list[dict] = []
    all_feature: list[dict] = []

    for species in species_rows:
        panel_id = species["panel_id"]
        species_dir = result_root / panel_id
        main_rows = read_tsv(species_dir / "raw_idrs_main.tsv")
        qc_rows = read_tsv(species_dir / "idr_qc_summary.tsv")
        feature_rows = read_tsv(species_dir / "extra_feature_summary.tsv")
        all_main.extend(main_rows)
        all_qc.extend(qc_rows)
        all_feature.extend(feature_rows)

    if all_main:
        write_tsv(Path(args.output_main), all_main, list(all_main[0].keys()))
    if all_qc:
        write_tsv(Path(args.output_qc), all_qc, list(all_qc[0].keys()))
    if all_feature:
        write_tsv(Path(args.output_feature_summary), all_feature, list(all_feature[0].keys()))


if __name__ == "__main__":
    main()
