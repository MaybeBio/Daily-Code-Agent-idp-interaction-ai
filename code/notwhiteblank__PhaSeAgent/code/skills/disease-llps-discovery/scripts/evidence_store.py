#!/usr/bin/env python3
"""Merge literature-audit worker rows into one shared evidence store.

Workers write the same columns; the coordinator merges once at the end.
Rows are keyed by gene/category/source/query/hit, so rerunning a batch updates
status and evidence instead of duplicating the same observation.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

DEFAULT_KEY = ["gene", "category", "source", "query", "hit"]
REQUIRED = {"gene", "category", "source", "query", "hit", "status", "evidence"}


def read(path: Path) -> tuple[list[str], list[dict]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if not reader.fieldnames or not REQUIRED.issubset(reader.fieldnames):
            missing = sorted(REQUIRED - set(reader.fieldnames or []))
            raise ValueError(f"{path}: missing columns {missing}")
        return list(reader.fieldnames), list(reader)


def merge(store: Path, additions: Path, key_columns: list[str]) -> dict:
    if store.is_file():
        fields, rows = read(store)
    else:
        fields, rows = read(additions)
        store.parent.mkdir(parents=True, exist_ok=True)
        with store.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, delimiter="\t", fieldnames=fields)
            writer.writeheader()
            for row in rows:
                writer.writerow(row)
        return {"store": str(store), "rows": len(rows), "added": len(rows), "updated": 0}
    add_fields, additions_rows = read(additions)
    fields = fields + [name for name in add_fields if name not in fields]
    index = {tuple(row.get(name, "") for name in key_columns): position for position, row in enumerate(rows)}
    added = updated = 0
    for row in additions_rows:
        key = tuple(row.get(name, "") for name in key_columns)
        if key in index:
            rows[index[key]].update({name: value for name, value in row.items() if name in fields})
            updated += 1
        else:
            rows.append(row)
            index[key] = len(rows) - 1
            added += 1
    rows.sort(key=lambda row: tuple(row.get(name, "") for name in key_columns))
    temp = store.with_suffix(store.suffix + ".tmp")
    with temp.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, delimiter="\t", fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({name: row.get(name, "") for name in fields})
    temp.replace(store)
    return {"store": str(store), "rows": len(rows), "added": added, "updated": updated}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--store", type=Path, required=True)
    parser.add_argument("--add", type=Path, required=True, help="worker TSV with the shared columns")
    parser.add_argument("--key", default=",".join(DEFAULT_KEY))
    parser.add_argument("--summary", action="store_true")
    args = parser.parse_args()
    key_columns = [value.strip() for value in args.key.split(",") if value.strip()]
    result = merge(args.store, args.add, key_columns)
    if args.summary:
        _, rows = read(args.store)
        summary = {}
        for row in rows:
            summary.setdefault(row.get("category", ""), {}).setdefault(row.get("status", ""), 0)
            summary[row.get("category", "")][row.get("status", "")] += 1
        result["summary"] = summary
    print(json.dumps(result, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
