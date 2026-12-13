#!/usr/bin/env python3
"""Deterministically verify curated dataset provenance quotes against an unpacked paper bundle.

Exports clean publication-ready TSV (and optional XLSX) dataset tables plus a
per-record / per-field provenance audit table. Enforces Zero-Mock grounding.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import unicodedata
from difflib import SequenceMatcher
from pathlib import Path

_UNICODE_TRANSLATION = str.maketrans(
    {
        "\u2010": "-",
        "\u2011": "-",
        "\u2012": "-",
        "\u2013": "-",
        "\u2014": "-",
        "\u2212": "-",
        "\u2018": "'",
        "\u2019": "'",
        "\u201c": '"',
        "\u201d": '"',
        "\u00a0": " ",
        "\u00b5": "u",
        "\u03bc": "u",
    }
)


def normalize_text(text: str) -> str:
    s = unicodedata.normalize("NFKC", text or "").translate(_UNICODE_TRANSLATION)
    s = re.sub(r"-\s*\n\s*", "", s)  # rejoin PDF hyphenated line-wraps
    s = re.sub(r"\s+", " ", s).strip().lower()
    return s


def canonical_locator(loc: str) -> str:
    s = (loc or "").strip()
    if not s:
        return ""
    m = re.match(r"^(?:page|pg|p)\.?\s*(\d+)\b", s, flags=re.IGNORECASE)
    if m:
        return f"p.{int(m.group(1))}"
    if "!" in s:
        return s.split("!", 1)[0].strip()
    return s


def match_quote_in_text(quote: str, haystack: str) -> tuple[str, float]:
    q_raw = (quote or "").strip()
    if not q_raw:
        return "EMPTY_QUOTE", 0.0
    if q_raw in haystack:
        return "EXACT_MATCH", 1.0
    q_norm = normalize_text(q_raw)
    h_norm = normalize_text(haystack)
    if not q_norm:
        return "EMPTY_QUOTE", 0.0
    if q_norm in h_norm:
        return "NORMALIZED_MATCH", 0.98

    # Punctuation-stripped containment for table cell / PDF spacing quirks
    q_alnum = re.sub(r"[^a-z0-9.]+", " ", q_norm).strip()
    h_alnum = re.sub(r"[^a-z0-9.]+", " ", h_norm).strip()
    if len(q_alnum) >= 6 and q_alnum in h_alnum:
        return "NORMALIZED_MATCH", 0.95

    # Token-window fuzzy check for minor OCR / hyphenation artifacts
    q_tokens = q_alnum.split()
    h_tokens = h_alnum.split()
    if len(q_tokens) >= 4 and len(h_tokens) >= len(q_tokens):
        win = len(q_tokens)
        best = 0.0
        q_set = set(q_tokens)
        for i in range(0, len(h_tokens) - win + 1):
            window = h_tokens[i : i + win]
            overlap = len(q_set.intersection(window)) / len(q_set)
            if overlap >= 0.70:
                ratio = SequenceMatcher(None, " ".join(q_tokens), " ".join(window)).ratio()
                if ratio > best:
                    best = ratio
        if best >= 0.88:
            return "NORMALIZED_MATCH", round(best, 3)
        return "UNVERIFIED", round(best, 3)
    return "UNVERIFIED", 0.0


def load_records(path: Path) -> list[dict]:
    if path.suffix.lower() == ".jsonl":
        return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if path.suffix.lower() == ".json":
        obj = json.loads(path.read_text(encoding="utf-8"))
        if isinstance(obj, list):
            return obj
        if isinstance(obj, dict):
            for key in ("records", "data", "items", "answer"):
                if isinstance(obj.get(key), list):
                    return obj[key]
        raise SystemExit(f"Unsupported JSON structure in {path}")
    delim = "\t" if path.suffix.lower() == ".tsv" else ","
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter=delim))


def resolve_doc(source_file: str, docs: list[dict]) -> dict | None:
    if not source_file:
        return None
    s_clean = source_file.strip()
    s_base = Path(s_clean).name
    for d in docs:
        if s_clean in {d.get("source_file"), d.get("relative_path"), d.get("absolute_path"), d.get("doc_id")}:
            return d
        if s_base == d.get("source_file"):
            return d
    return None


def verify_single_quote(
    quote: str,
    source_file: str,
    locator: str,
    docs: list[dict],
    bundle_dir: Path,
    text_cache: dict[str, str],
) -> tuple[str, str, float]:
    doc = resolve_doc(source_file, docs)
    if doc is None:
        return "SOURCE_MISSING", "", 0.0
    locators: dict[str, str] = doc.get("locators") or {}
    if not locators:
        return "SOURCE_MISSING", "", 0.0

    def get_text(rel_p: str) -> str:
        if rel_p not in text_cache:
            full = bundle_dir / rel_p
            text_cache[rel_p] = full.read_text(encoding="utf-8", errors="replace") if full.is_file() else ""
        return text_cache[rel_p]

    target_loc = canonical_locator(locator)
    matched_key = None
    if target_loc:
        if target_loc in locators:
            matched_key = target_loc
        else:
            for k in locators:
                if k.lower() == target_loc.lower():
                    matched_key = k
                    break

    if matched_key:
        status, score = match_quote_in_text(quote, get_text(locators[matched_key]))
        if status in {"EXACT_MATCH", "NORMALIZED_MATCH"}:
            return status, matched_key, score

    # Search all locators of the same document to detect page/sheet mismatch
    best_status, best_loc, best_score = "UNVERIFIED", "", 0.0
    for k, rel_p in locators.items():
        if k == matched_key:
            continue
        st, sc = match_quote_in_text(quote, get_text(rel_p))
        if st in {"EXACT_MATCH", "NORMALIZED_MATCH"}:
            return (f"LOCATOR_MISMATCH_FOUND_IN_{k}" if matched_key else st), k, sc
        if sc > best_score:
            best_score = sc
            best_loc = k
            best_status = st
    return best_status, best_loc, best_score


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Verify verbatim provenance of curated literature records.")
    parser.add_argument("--records", required=True, type=Path, help="Curated records (.jsonl, .json, .tsv, .csv).")
    parser.add_argument("--bundle-dir", required=True, type=Path, help="Directory generated by unpack_paper_bundle.py.")
    parser.add_argument("--out-dir", required=True, type=Path, help="Output directory for dataset and audit tables.")
    parser.add_argument("--xlsx", action="store_true", help="Also export curated_dataset.xlsx when openpyxl is available.")
    parser.add_argument("--strict", action="store_true", help="Exit non-zero if any record/field fails verification.")
    args = parser.parse_args(argv)

    bundle_dir = args.bundle_dir.resolve()
    index_path = bundle_dir / "bundle_index.json"
    if not index_path.is_file():
        raise SystemExit(f"bundle_index.json not found under {bundle_dir}; run unpack_paper_bundle.py first.")
    docs = json.loads(index_path.read_text(encoding="utf-8")).get("documents", [])
    records = load_records(args.records.resolve())
    if not records:
        raise SystemExit(f"No records found in {args.records}")

    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    text_cache: dict[str, str] = {}

    schema_cols: list[str] = []
    reserved = {"provenance", "provenance_status", "source_file", "locator", "row_anchor", "verbatim_quote"}
    for rec in records:
        for k in rec.keys():
            if k not in reserved and k not in schema_cols:
                schema_cols.append(k)

    dataset_rows: list[dict[str, str]] = []
    audit_rows: list[dict[str, object]] = []
    status_counts: dict[str, int] = {}

    for idx, rec in enumerate(records, 1):
        rec_id = str(rec.get("record_id") or f"rec_{idx:04d}")
        prov = rec.get("provenance") if isinstance(rec.get("provenance"), dict) else {}
        src_file = str(prov.get("source_file") or prov.get("file_path") or rec.get("source_file") or "").strip()
        locator = str(prov.get("locator") or prov.get("page_number") or rec.get("locator") or "").strip()
        if locator.isdigit():
            locator = f"p.{locator}"
        row_anchor = str(prov.get("row_anchor") or rec.get("row_anchor") or "").strip()
        quote = str(prov.get("verbatim_quote") or prov.get("target_text") or rec.get("verbatim_quote") or "").strip()
        paper_id = str(prov.get("paper_id") or rec.get("paper_id") or "").strip()

        rec_status, matched_loc, score = verify_single_quote(quote, src_file, locator, docs, bundle_dir, text_cache)
        audit_rows.append(
            {
                "record_id": rec_id,
                "field_name": "__record__",
                "paper_id": paper_id,
                "source_file": src_file,
                "cited_locator": locator,
                "matched_locator": matched_loc,
                "row_anchor": row_anchor,
                "verbatim_quote": quote,
                "normalized_value": "",
                "status": rec_status,
                "match_score": score,
            }
        )

        field_statuses = [rec_status]
        fields_map = prov.get("fields") if isinstance(prov.get("fields"), dict) else {}
        for fname, fspec in fields_map.items():
            if not isinstance(fspec, dict):
                continue
            f_src = str(fspec.get("source_file") or fspec.get("file_path") or src_file).strip()
            f_loc = str(fspec.get("locator") or fspec.get("page_number") or locator).strip()
            if f_loc.isdigit():
                f_loc = f"p.{f_loc}"
            f_quote = str(fspec.get("verbatim_quote") or fspec.get("target_text") or "").strip()
            f_norm = "" if fspec.get("normalized") is None else str(fspec.get("normalized"))
            f_st, f_mloc, f_sc = verify_single_quote(f_quote, f_src, f_loc, docs, bundle_dir, text_cache)
            field_statuses.append(f_st)
            audit_rows.append(
                {
                    "record_id": rec_id,
                    "field_name": fname,
                    "paper_id": paper_id,
                    "source_file": f_src,
                    "cited_locator": f_loc,
                    "matched_locator": f_mloc,
                    "row_anchor": str(fspec.get("row_anchor") or row_anchor),
                    "verbatim_quote": f_quote,
                    "normalized_value": f_norm,
                    "status": f_st,
                    "match_score": f_sc,
                }
            )

        if all(s in {"EXACT_MATCH", "NORMALIZED_MATCH"} for s in field_statuses):
            overall = "VERIFIED"
        elif any(s == "SOURCE_MISSING" for s in field_statuses):
            overall = "SOURCE_MISSING"
        elif any(s.startswith("LOCATOR_MISMATCH") for s in field_statuses) and not any(
            s in {"UNVERIFIED", "EMPTY_QUOTE"} for s in field_statuses
        ):
            overall = "LOCATOR_MISMATCH"
        else:
            overall = "UNVERIFIED"
        status_counts[overall] = status_counts.get(overall, 0) + 1

        row_out: dict[str, str] = {}
        for col in schema_cols:
            v = rec.get(col)
            row_out[col] = "NA" if v is None or str(v).strip() == "" else str(v).replace("\r", " ").replace("\n", " ")
        row_out["provenance_status"] = overall
        row_out["source_file"] = src_file or "NA"
        row_out["locator"] = locator or "NA"
        row_out["row_anchor"] = row_anchor or "NA"
        row_out["verbatim_quote"] = quote.replace("\r", " ").replace("\n", " ") if quote else "NA"
        dataset_rows.append(row_out)

    dataset_cols = schema_cols + ["provenance_status", "source_file", "locator", "row_anchor", "verbatim_quote"]
    dataset_tsv = out_dir / "curated_dataset.tsv"
    with dataset_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=dataset_cols, delimiter="\t")
        w.writeheader()
        w.writerows(dataset_rows)

    audit_cols = [
        "record_id",
        "field_name",
        "paper_id",
        "source_file",
        "cited_locator",
        "matched_locator",
        "row_anchor",
        "verbatim_quote",
        "normalized_value",
        "status",
        "match_score",
    ]
    audit_tsv = out_dir / "provenance_audit.tsv"
    with audit_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=audit_cols, delimiter="\t")
        w.writeheader()
        w.writerows(audit_rows)

    xlsx_path = None
    if args.xlsx:
        try:
            import openpyxl  # type: ignore

            wb = openpyxl.Workbook()
            ws = wb.active
            ws.title = "curated_dataset"
            ws.append(dataset_cols)
            for r in dataset_rows:
                ws.append([r[c] for c in dataset_cols])
            ws2 = wb.create_sheet("provenance_audit")
            ws2.append(audit_cols)
            for r in audit_rows:
                ws2.append([r[c] for c in audit_cols])
            xlsx_path = out_dir / "curated_dataset.xlsx"
            wb.save(xlsx_path)
        except Exception as exc:
            print(f"WARNING: openpyxl export skipped ({exc})", flush=True)

    verified_n = status_counts.get("VERIFIED", 0)
    summary = {
        "total_records": len(records),
        "verified_records": verified_n,
        "verified_rate": round(verified_n / len(records), 4),
        "status_counts": status_counts,
        "audit_entries": len(audit_rows),
        "curated_dataset_tsv": str(dataset_tsv),
        "provenance_audit_tsv": str(audit_tsv),
        "curated_dataset_xlsx": str(xlsx_path) if xlsx_path else None,
    }
    (out_dir / "curation_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False))

    if args.strict and verified_n < len(records):
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
