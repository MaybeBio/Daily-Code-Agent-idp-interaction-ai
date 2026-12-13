#!/usr/bin/env python3
"""Validate and merge claim-level entailment verdicts with citation_metadata_audit.tsv."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

VALID_VERDICTS = {
    "SUPPORTED",
    "PARTIALLY_SUPPORTED",
    "CONTRADICTED",
    "NOT_IN_SOURCE",
    "FULLTEXT_UNAVAILABLE",
    "SKIPPED_NO_CLAIM",
}
QUOTE_REQUIRED_VERDICTS = {"SUPPORTED", "PARTIALLY_SUPPORTED", "CONTRADICTED"}


def load_verdicts(path: Path) -> list[dict]:
    if path.suffix.lower() == ".jsonl":
        return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if path.suffix.lower() == ".json":
        obj = json.loads(path.read_text(encoding="utf-8"))
        return obj if isinstance(obj, list) else obj.get("verdicts") or []
    delim = "\t" if path.suffix.lower() == ".tsv" else ","
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter=delim))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Merge and validate claim-level citation audit verdicts.")
    parser.add_argument("--metadata-audit", required=True, type=Path, help="citation_metadata_audit.tsv from verify_citations.py.")
    parser.add_argument("--verdicts", required=True, type=Path, help="Claim entailment verdicts (.jsonl, .json, .tsv, .csv).")
    parser.add_argument("--out-dir", required=True, type=Path, help="Output directory for citation_claim_audit.tsv.")
    args = parser.parse_args(argv)

    with args.metadata_audit.resolve().open("r", encoding="utf-8", newline="") as f:
        meta_rows = list(csv.DictReader(f, delimiter="\t"))
    meta_by_ref = {r["ref_id"]: r for r in meta_rows}

    verdicts = load_verdicts(args.verdicts.resolve())
    errors: list[str] = []
    merged_rows: list[dict[str, str]] = []
    verdict_counts: dict[str, int] = {}
    flagged: list[str] = []

    for i, v in enumerate(verdicts, 1):
        ref_id = str(v.get("ref_id") or "").strip()
        claim_id = str(v.get("claim_id") or f"claim-{i:03d}").strip()
        verdict = str(v.get("verdict") or "").strip().upper()
        quote = str(v.get("source_quote") or "").strip()
        locator = str(v.get("source_locator") or "").strip()
        claim_text = str(v.get("claim_text") or "").strip()
        rationale = str(v.get("rationale") or "").strip()

        if ref_id not in meta_by_ref:
            errors.append(f"{claim_id}: unknown ref_id {ref_id!r}")
            continue
        if verdict not in VALID_VERDICTS:
            errors.append(f"{claim_id}: invalid verdict {verdict!r} (allowed: {sorted(VALID_VERDICTS)})")
            continue
        if verdict in QUOTE_REQUIRED_VERDICTS and (not quote or not locator):
            errors.append(f"{claim_id}: verdict {verdict} requires non-empty source_quote and source_locator")
            continue

        meta = meta_by_ref[ref_id]
        verdict_counts[verdict] = verdict_counts.get(verdict, 0) + 1
        if verdict in {"CONTRADICTED", "NOT_IN_SOURCE"} or meta["status"] in {"MAJOR_INCONSISTENCY", "NOT_FOUND"}:
            flagged.append(f"{ref_id}/{claim_id} ({meta['status']} | {verdict})")

        merged_rows.append(
            {
                "claim_id": claim_id,
                "ref_id": ref_id,
                "metadata_status": meta["status"],
                "matched_doi": meta["matched_doi"],
                "matched_pmid": meta["matched_pmid"],
                "matched_title": meta["matched_title"],
                "claim_text": (claim_text or meta["claim_text"]).replace("\t", " "),
                "verdict": verdict,
                "source_locator": locator or "NA",
                "source_quote": quote.replace("\t", " ") or "NA",
                "rationale": rationale.replace("\t", " ") or "NA",
            }
        )

    if errors:
        raise SystemExit("Claim verdict validation failed:\n  - " + "\n  - ".join(errors))

    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    cols = [
        "claim_id",
        "ref_id",
        "metadata_status",
        "matched_doi",
        "matched_pmid",
        "matched_title",
        "claim_text",
        "verdict",
        "source_locator",
        "source_quote",
        "rationale",
    ]
    out_tsv = out_dir / "citation_claim_audit.tsv"
    with out_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(merged_rows)

    summary = {
        "total_claims": len(merged_rows),
        "verdict_counts": verdict_counts,
        "high_risk_flags": flagged,
        "citation_claim_audit_tsv": str(out_tsv),
    }
    (out_dir / "claim_audit_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
