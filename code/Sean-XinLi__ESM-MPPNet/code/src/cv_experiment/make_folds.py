from __future__ import annotations

import argparse
import csv
import json
import random
from collections import defaultdict
from pathlib import Path

from .common import atomic_json_dump, sha256_file


def disorder_bin(fasta_path: Path) -> str:
    lines = fasta_path.read_text(encoding="utf-8").splitlines()
    if len(lines) < 5 or not lines[4]:
        return "missing"
    labels = lines[4].strip()
    positive = sum(label in {"T", "D"} for label in labels)
    ratio = positive / len(labels)
    if ratio == 0:
        return "0"
    if ratio <= 0.05:
        return "0-0.05"
    if ratio <= 0.20:
        return "0.05-0.20"
    if ratio <= 0.50:
        return "0.20-0.50"
    return "0.50-1"


def assign_folds(items: list[dict[str, object]], n_folds: int, seed: int) -> None:
    rng = random.Random(seed)
    strata: dict[tuple[str, int], list[dict[str, object]]] = defaultdict(list)
    for item in items:
        length_bin = min(int(item["length"]) // 200, 5)
        strata[(str(item["disorder_bin"]), length_bin)].append(item)
    offsets = list(range(n_folds))
    rng.shuffle(offsets)
    for stratum_index, group in enumerate(sorted(strata.values(), key=len, reverse=True)):
        rng.shuffle(group)
        offset = offsets[stratum_index % n_folds]
        for index, item in enumerate(group):
            item["fold"] = (index + offset) % n_folds + 1


def main() -> None:
    parser = argparse.ArgumentParser(description="Create one immutable protein-level CV manifest.")
    parser.add_argument("--data-dir", required=True)
    parser.add_argument("--fasta-dir", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--folds", type=int, default=5)
    parser.add_argument("--seed", type=int, default=34)
    args = parser.parse_args()

    import torch

    data_dir = Path(args.data_dir).resolve()
    fasta_dir = Path(args.fasta_dir).resolve()
    output_dir = Path(args.output_dir)
    pt_files = sorted(data_dir.glob("*.pt"))
    if len(pt_files) < args.folds:
        raise ValueError("number of proteins must be at least the number of folds")

    items: list[dict[str, object]] = []
    seen: set[str] = set()
    for pt_path in pt_files:
        payload = torch.load(pt_path, map_location="cpu")
        protein_id = str(payload["identifier"])
        if protein_id in seen:
            raise ValueError(f"duplicate protein identifier: {protein_id}")
        seen.add(protein_id)
        feature = payload["representations"][36]
        fasta_path = fasta_dir / f"{protein_id}.fasta"
        if not fasta_path.exists():
            raise FileNotFoundError(fasta_path)
        items.append(
            {
                "protein_id": protein_id,
                "split": "development",
                "length": int(feature.shape[0]),
                "disorder_bin": disorder_bin(fasta_path),
            }
        )

    assign_folds(items, args.folds, args.seed)
    output_dir.mkdir(parents=True, exist_ok=True)
    manifest = output_dir / "dataset_manifest.csv"
    with open(manifest, "w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=["protein_id", "split", "fold", "length", "disorder_bin"],
        )
        writer.writeheader()
        writer.writerows(sorted(items, key=lambda item: str(item["protein_id"])))

    for fold in range(1, args.folds + 1):
        val_ids = sorted(str(item["protein_id"]) for item in items if item["fold"] == fold)
        train_ids = sorted(str(item["protein_id"]) for item in items if item["fold"] != fold)
        atomic_json_dump(
            {"fold": fold, "train_ids": train_ids, "val_ids": val_ids},
            output_dir / f"fold_{fold}.json",
        )
    atomic_json_dump(
        {
            "n_folds": args.folds,
            "seed": args.seed,
            "split_unit": "protein",
            "stratification": "disorder_ratio_bin + length_bin",
            "dataset_dir": str(data_dir),
            "fasta_dir": str(fasta_dir),
            "manifest_sha256": sha256_file(manifest),
        },
        output_dir / "split_metadata.json",
    )
    counts = defaultdict(int)
    for item in items:
        counts[int(item["fold"])] += 1
    print(json.dumps({"manifest": str(manifest), "fold_counts": counts}, indent=2))


if __name__ == "__main__":
    main()
