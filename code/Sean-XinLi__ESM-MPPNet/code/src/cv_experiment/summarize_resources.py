from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path
from typing import Any


def main() -> None:
    parser = argparse.ArgumentParser(description="Aggregate fold-level runtime and memory logs.")
    parser.add_argument("--runs-dir", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    runs_dir = Path(args.runs_dir)
    records: list[dict[str, Any]] = []
    for path in sorted(runs_dir.glob("**/fold_*/resource_summary.json")):
        payload = json.loads(path.read_text(encoding="utf-8"))
        payload["path"] = str(path)
        payload["scope"] = (
            f"single_{payload['tasks'][0]}"
            if payload["model_type"] == "single"
            else "multi"
        )
        records.append(payload)
    if not records:
        raise FileNotFoundError("no fold resource_summary.json files found")

    grouped: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for record in records:
        grouped[record["scope"]].append(record)
    summary = []
    for scope, values in sorted(grouped.items()):
        summary.append(
            {
                "scope": scope,
                "folds": len(values),
                "total_training_seconds": sum(v["training_seconds"] for v in values),
                "total_wall_seconds": sum(v["wall_seconds"] for v in values),
                "peak_gpu_allocated_gib": max(v["peak_gpu_allocated_gib"] for v in values),
                "peak_gpu_reserved_gib": max(v["peak_gpu_reserved_gib"] for v in values),
                "peak_process_tree_rss_gib": max(
                    v["peak_process_tree_rss_gib"] for v in values
                ),
                "parameters": values[0]["parameters"],
            }
        )
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with open(output, "w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

