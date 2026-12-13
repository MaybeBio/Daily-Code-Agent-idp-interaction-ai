#!/usr/bin/env python3
"""Freeze a final deliverable once and write its manifest, completion and optional package.

Run once after the result set is final (or pass --refresh after an explicit scope/rule
revision approved by the user). Optionally verifies 100% primary-key closure between
the candidate table and literature status columns/tables before freezing.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import zipfile
from datetime import datetime, timezone
from pathlib import Path


def digest(path: Path) -> str:
    with path.open("rb") as stream:
        if hasattr(hashlib, "file_digest"):
            return hashlib.file_digest(stream, "sha256").hexdigest()
        hasher = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            hasher.update(chunk)
        return hasher.hexdigest()


def row_count(path: Path) -> int | None:
    if path.suffix.lower() not in {".tsv", ".csv", ".jsonl"}:
        return None
    with path.open(encoding="utf-8", errors="replace") as stream:
        return sum(1 for _ in stream) - (1 if path.suffix.lower() in {".tsv", ".csv"} else 0)


def read_rows(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    suffix = path.suffix.lower()
    if suffix == ".jsonl":
        with path.open(encoding="utf-8", errors="replace") as stream:
            rows = [json.loads(line) for line in stream if line.strip()]
        fields = list(rows[0].keys()) if rows else []
        return fields, [{k: str(v) if v is not None else "" for k, v in r.items()} for r in rows]
    delimiter = "\t" if suffix == ".tsv" else ","
    with path.open(encoding="utf-8", errors="replace", newline="") as stream:
        reader = csv.DictReader(stream, delimiter=delimiter)
        fields = list(reader.fieldnames or [])
        return fields, list(reader)


def read_freeze(path: Path, id_column: str) -> dict:
    fields, rows = read_rows(path)
    if id_column not in fields:
        raise ValueError(f"freeze file has no column {id_column!r}: {path}")
    ids = [str(row[id_column]) for row in rows]
    if not ids:
        raise ValueError(f"freeze file has no rows: {path}")
    return {
        "source": str(path),
        "id_column": id_column,
        "count": len(ids),
        "sha256": digest(path),
        "ids": ids,
    }


def check_literature_closure(
    candidates_path: Path,
    id_column: str,
    status_column: str | None,
    lit_table: Path | None,
    lit_id_column: str,
) -> None:
    fields, rows = read_rows(candidates_path)
    if id_column not in fields:
        raise SystemExit(f"candidates table missing id column {id_column!r}: {candidates_path}")
    cand_ids = [r[id_column].strip() for r in rows if r.get(id_column, "").strip()]
    if status_column:
        if status_column not in fields:
            raise SystemExit(f"candidates table missing literature status column {status_column!r}: {candidates_path}")
        missing_status = [
            r[id_column]
            for r in rows
            if not r.get(status_column, "").strip() or r.get(status_column, "").strip().upper() in {"NA", "NAN", "NONE"}
        ]
        if missing_status:
            sample = ", ".join(missing_status[:10])
            raise SystemExit(
                f"literature status incomplete: {len(missing_status)}/{len(cand_ids)} candidates have empty/NA "
                f"{status_column!r} (sample: {sample})"
            )
    if lit_table is not None:
        if not lit_table.is_file():
            raise SystemExit(f"literature evidence table not found: {lit_table}")
        lit_fields, lit_rows = read_rows(lit_table)
        if lit_id_column not in lit_fields:
            raise SystemExit(f"literature table missing id column {lit_id_column!r}: {lit_table}")
        covered = {r[lit_id_column].strip() for r in lit_rows if r.get(lit_id_column, "").strip()}
        uncovered = [cid for cid in cand_ids if cid not in covered]
        if uncovered:
            sample = ", ".join(uncovered[:10])
            raise SystemExit(
                f"literature table closure failed: {len(uncovered)}/{len(cand_ids)} candidates missing from "
                f"{lit_table.name} (sample: {sample})"
            )


_FORBIDDEN_MAX_LLPS_COLS = {
    "max_llps_percentile",
    "max_saps_pdps",
    "llps_max_percentile",
    "max_mode_percentile",
    "max_hsaps_hpdps",
    "hsaps_hpdps_max",
}


def check_scientific_guardrails(
    path: Path,
    *,
    is_shortlist: bool = False,
    exclude_structural_filaments: bool = False,
) -> list[str]:
    warnings: list[str] = []
    fields, rows = read_rows(path)
    lower_fields = {f.strip().lower(): f for f in fields}
    forbidden = [lower_fields[k] for k in _FORBIDDEN_MAX_LLPS_COLS if k in lower_fields]
    if forbidden:
        raise SystemExit(
            f"scientific guardrail failed ({path.name}): forbidden cross-mode max LLPS column(s) {forbidden}; "
            "retain self-assembling and partner-dependent modes separately without taking max()"
        )

    if is_shortlist and rows:
        arch_col = lower_fields.get("architecture_class") or lower_fields.get("architecture_tags")
        if arch_col:
            filaments = [
                r.get(fields[0], "?")
                for r in rows
                if "cytoskeletal_or_structural_filament_reference" in (r.get(arch_col) or "").lower()
            ]
            if filaments:
                msg = (
                    f"{path.name}: structural filament protein(s) present in shortlist ({filaments[:10]}); "
                    "verify compatibility with the target condensate system"
                )
                if exclude_structural_filaments:
                    raise SystemExit(f"scientific guardrail failed ({msg})")
                warnings.append(msg)
    return warnings


def write_json(path: Path, value: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + ".tmp")
    temp.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    temp.replace(path)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--delivery", type=Path, required=True, help="final delivery directory (e.g. deliverables/)")
    parser.add_argument("--freeze", type=Path, help="final candidate table; frozen once unless --refresh is set")
    parser.add_argument("--id-column", default="candidate_id")
    parser.add_argument("--refresh", action="store_true", help="update existing freeze.json in place after approved revision")
    parser.add_argument("--status-column", help="optional column in --freeze that must be non-empty for every row")
    parser.add_argument("--literature-table", type=Path, help="optional literature TSV/CSV that must cover all candidate IDs")
    parser.add_argument("--literature-id-column", default=None, help="ID column in --literature-table (defaults to --id-column)")
    parser.add_argument("--shortlist", type=Path, help="optional shortlist TSV/CSV to check cross-mode max columns and surface context-compatibility warnings")
    parser.add_argument("--exclude-structural-filaments", action="store_true", help="fail if cytoskeletal/structural filament reference proteins appear in --shortlist (use for non-filament intracellular droplet screens)")
    parser.add_argument("--manifest", default="delivery_manifest.json")
    parser.add_argument("--completion", default="completion.json")
    parser.add_argument("--package", type=Path, help="optional zip path (omit for standard deliverables/ directory contract)")
    parser.add_argument("--version", default="1.0")
    args = parser.parse_args()

    root = args.delivery.resolve()
    if not root.is_dir():
        parser.error(f"delivery directory does not exist: {root}")
    manifest_path = root / args.manifest
    completion_path = root / args.completion

    guardrail_warnings: list[str] = []
    if args.freeze:
        guardrail_warnings.extend(check_scientific_guardrails(args.freeze.resolve(), is_shortlist=False))
    if args.shortlist:
        if not args.shortlist.resolve().is_file():
            raise SystemExit(f"shortlist table not found: {args.shortlist}")
        guardrail_warnings.extend(
            check_scientific_guardrails(
                args.shortlist.resolve(),
                is_shortlist=True,
                exclude_structural_filaments=args.exclude_structural_filaments,
            )
        )

    if args.freeze and (args.status_column or args.literature_table):
        check_literature_closure(
            args.freeze.resolve(),
            args.id_column,
            args.status_column,
            args.literature_table.resolve() if args.literature_table else None,
            args.literature_id_column or args.id_column,
        )

    freeze = None
    freeze_path = root / "freeze.json"
    if args.freeze:
        current = read_freeze(args.freeze, args.id_column)
        if freeze_path.is_file() and not args.refresh:
            previous = json.loads(freeze_path.read_text(encoding="utf-8"))
            if previous.get("sha256") != current["sha256"]:
                raise SystemExit(
                    "freeze already exists with a different candidate table; "
                    "refusing to replace the frozen order (pass --refresh for an approved revision)"
                )
            freeze = previous
        else:
            freeze = {**current, "created_at": datetime.now(timezone.utc).isoformat()}
            write_json(freeze_path, freeze)
    elif freeze_path.is_file():
        freeze = json.loads(freeze_path.read_text(encoding="utf-8"))

    excluded = {manifest_path.resolve(), completion_path.resolve(), freeze_path.resolve()}
    if args.package:
        excluded.add(args.package.resolve())
    files = []
    for path in sorted(root.rglob("*")):
        if not path.is_file() or path.resolve() in excluded:
            continue
        files.append(
            {
                "path": str(path.relative_to(root)),
                "sha256": digest(path),
                "bytes": path.stat().st_size,
                "rows": row_count(path),
            }
        )

    manifest = {
        "version": args.version,
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "delivery": str(root),
        "file_count": len(files),
        "total_bytes": sum(item["bytes"] for item in files),
        "files": files,
        "freeze": freeze,
        "warnings": guardrail_warnings,
    }
    write_json(manifest_path, manifest)
    completion = {
        "status": "completed",
        "version": args.version,
        "completed_at": manifest["generated_at"],
        "manifest": manifest_path.name,
        "manifest_sha256": digest(manifest_path),
        "file_count": len(files),
        "total_bytes": manifest["total_bytes"],
        "freeze": {"count": freeze["count"], "sha256": freeze["sha256"]} if freeze else None,
    }
    write_json(completion_path, completion)

    if args.package:
        args.package.parent.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(args.package, "w", compression=zipfile.ZIP_DEFLATED) as archive:
            for item in files:
                archive.write(root / item["path"], item["path"])
            archive.write(manifest_path, manifest_path.name)
            archive.write(completion_path, completion_path.name)
            if freeze:
                archive.write(root / "freeze.json", "freeze.json")

    print(
        json.dumps(
            {
                "manifest": str(manifest_path),
                "completion": str(completion_path),
                "files": len(files),
                "freeze": freeze["count"] if freeze else None,
                "package": str(args.package) if args.package else None,
            },
            ensure_ascii=False,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
