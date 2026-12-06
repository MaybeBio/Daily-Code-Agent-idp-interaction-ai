#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path
from typing import Dict, List


STRUCTURE_EXTS = {".pdb", ".ent", ".cif", ".mmcif"}
TSV_EXT = ".tsv"


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(
        description="Discover AFflecto input structures and optional region TSV files."
    )
    ap.add_argument("--input-dir", required=True, help="Directory containing PDB/CIF/mmCIF/ENT files and optional TSV files.")
    ap.add_argument("--region-mode", required=True, choices=["auto", "tsv"], help="auto = classify regions; tsv = use provided TSV regions.")
    ap.add_argument("--manifest", default="input_manifest.tsv", help="Output manifest TSV.")
    ap.add_argument("--summary", default="input_discovery_summary.json", help="Output summary JSON.")
    return ap.parse_args()


def collect_files(input_dir: Path, allowed_exts: set[str]) -> Dict[str, List[Path]]:
    files_by_stem: Dict[str, List[Path]] = defaultdict(list)

    for p in sorted(input_dir.iterdir()):
        if not p.is_file():
            continue
        if p.suffix.lower() in allowed_exts:
            files_by_stem[p.stem].append(p.absolute())

    return files_by_stem


def write_manifest(rows: List[dict], manifest_path: Path) -> None:
    manifest_path.parent.mkdir(parents=True, exist_ok=True)

    fields = ["accession", "structure_path", "tsv_path", "status", "reason"]

    with open(manifest_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def write_summary(summary: dict, summary_path: Path) -> None:
    summary_path.parent.mkdir(parents=True, exist_ok=True)

    with open(summary_path, "w") as fh:
        json.dump(summary, fh, indent=2)


def print_report(summary: dict) -> None:
    print("\nAFflecto input discovery")
    print("------------------------")
    print(f"Input directory: {summary['input_dir']}")
    print(f"Region mode: {summary['region_mode']}")
    print(f"Structure files found: {summary['n_structure_files']}")
    print(f"TSV files found: {summary['n_tsv_files']}")

    if summary["region_mode"] == "auto":
        print(f"Usable proteins: {summary['n_usable']}")
        print(f"Ignored TSV files: {summary['n_ignored_tsv']}")
        print(f"Skipped structures: {summary['n_skipped_structures']}")
    else:
        print(f"Usable protein/TSV pairs: {summary['n_usable']}")
        print(f"Structures skipped because TSV missing: {summary['n_structures_without_tsv']}")
        print(f"TSV files ignored because structure missing: {summary['n_tsv_without_structure']}")

    print(f"Manifest: {summary['manifest']}")
    print(f"Summary JSON: {summary['summary_json']}\n")


def main() -> None:
    args = parse_args()

    input_dir = Path(args.input_dir).resolve()
    manifest_path = Path(args.manifest).resolve()
    summary_path = Path(args.summary).resolve()

    if not input_dir.exists():
        raise SystemExit(f"ERROR: input directory does not exist: {input_dir}")

    if not input_dir.is_dir():
        raise SystemExit(f"ERROR: input path is not a directory: {input_dir}")

    structures_by_stem = collect_files(input_dir, STRUCTURE_EXTS)
    tsv_by_stem = collect_files(input_dir, {TSV_EXT})

    structure_stems = set(structures_by_stem)
    tsv_stems = set(tsv_by_stem)
    rows = []
    stems = structure_stems if args.region_mode == "auto" else structure_stems | tsv_stems
    for stem in sorted(stems):
        structures = structures_by_stem.get(stem, [])
        annotations = tsv_by_stem.get(stem, []) if args.region_mode == "tsv" else []
        reason = ""
        if len(structures) > 1 or len(annotations) > 1:
            status = "ambiguous_input"
            reason = "Ambiguous files: " + ", ".join(p.name for p in structures + annotations)
        elif not structures:
            status, reason = "ignored_missing_structure", "Annotation has no matching structure"
        elif args.region_mode == "tsv" and not annotations:
            status, reason = "skipped_missing_tsv", "Structure has no matching annotation TSV"
        else:
            status = "usable_" + args.region_mode
        rows.append(dict(accession=stem, structure_path=str(structures[0]) if len(structures) == 1 else "NA",
                         tsv_path=str(annotations[0]) if len(annotations) == 1 else "NA",
                         status=status, reason=reason))

    usable_rows = [r for r in rows if r["status"] in {"usable_auto", "usable_tsv"}]

    if not rows:
        raise SystemExit(
            f"ERROR: no usable inputs found in {input_dir} with region_mode={args.region_mode}"
        )

    summary = {
        "input_dir": str(input_dir),
        "region_mode": args.region_mode,
        "n_structure_files": sum(len(v) for v in structures_by_stem.values()),
        "n_tsv_files": sum(len(v) for v in tsv_by_stem.values()),
        "n_usable": len(usable_rows),
        "n_ignored_tsv": len(tsv_by_stem) if args.region_mode == "auto" else 0,
        "n_skipped_structures": 0 if args.region_mode == "auto" else len(structure_stems - tsv_stems),
        "n_structures_without_tsv": len(structure_stems - tsv_stems),
        "n_tsv_without_structure": len(tsv_stems - structure_stems),
        "manifest": str(manifest_path),
        "summary_json": str(summary_path),
    }

    write_manifest(rows, manifest_path)
    write_summary(summary, summary_path)
    print_report(summary)


if __name__ == "__main__":
    main()
