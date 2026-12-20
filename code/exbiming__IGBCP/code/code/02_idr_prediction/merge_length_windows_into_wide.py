#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def window_sort_key(window_aa: str) -> tuple[int, int]:
    start_s, end_s = window_aa.split("-", 1)
    return int(start_s), int(end_s)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--wide-input", required=True)
    parser.add_argument("--windows-long", required=True)
    parser.add_argument("--wide-output", required=True)
    args = parser.parse_args()

    wide_rows = read_tsv(Path(args.wide_input))
    window_rows = read_tsv(Path(args.windows_long))

    windows_by_panel: dict[str, dict[str, dict[str, str]]] = {}
    all_windows: set[str] = set()
    for row in window_rows:
        panel_id = row["panel_id"]
        window_aa = row["window_aa"]
        windows_by_panel.setdefault(panel_id, {})[window_aa] = row
        all_windows.add(window_aa)

    ordered_windows = sorted(all_windows, key=window_sort_key)

    merged_rows: list[dict[str, str]] = []
    for row in wide_rows:
        merged = dict(row)
        panel_windows = windows_by_panel.get(row["panel_id"], {})
        for window_aa in ordered_windows:
            window_row = panel_windows.get(window_aa)
            start, end = window_aa.split("-", 1)
            prefix = f"between_{start}_{end}"
            if window_row is None:
                merged[f"{prefix}_main_idrs"] = ""
                merged[f"{prefix}_main_idr_fraction"] = ""
                merged[f"{prefix}_proteins_with_main_idr"] = ""
                merged[f"{prefix}_protein_fraction"] = ""
                continue
            merged[f"{prefix}_main_idrs"] = window_row["kept_main_idrs"]
            merged[f"{prefix}_main_idr_fraction"] = window_row["kept_main_idr_fraction"]
            merged[f"{prefix}_proteins_with_main_idr"] = window_row["kept_proteins_with_main_idr"]
            merged[f"{prefix}_protein_fraction"] = window_row["kept_protein_fraction"]
        merged_rows.append(merged)

    existing = list(wide_rows[0].keys())
    insert_after = "ge_300_protein_fraction"
    if insert_after not in existing:
        raise KeyError(f"missing expected column in wide table: {insert_after}")
    insert_idx = existing.index(insert_after) + 1
    new_fields: list[str] = []
    for window_aa in ordered_windows:
        start, end = window_aa.split("-", 1)
        prefix = f"between_{start}_{end}"
        new_fields.extend(
            [
                f"{prefix}_main_idrs",
                f"{prefix}_main_idr_fraction",
                f"{prefix}_proteins_with_main_idr",
                f"{prefix}_protein_fraction",
            ]
        )
    remaining = [field for field in existing if field not in new_fields]
    fieldnames = remaining[:insert_idx] + new_fields + remaining[insert_idx:]
    write_tsv(Path(args.wide_output), merged_rows, fieldnames)


if __name__ == "__main__":
    main()
