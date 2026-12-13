#!/usr/bin/env python3
"""ClinVar query via NCBI E-utilities (esearch + esummary, db=clinvar).

Subcommands: search / summary / query.
Output is one JSON object on stdout: {"ok": true, ...} or {"ok": false, "error": {...}}.
Exit codes: 0 ok, 1 runtime/source failure, 2 invalid input.
Optional NCBI_API_KEY env var raises the rate limit.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time

import requests

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
UA = {"User-Agent": "clinvar-query-skill/1.0"}


def fail(code: str, message: str) -> dict:
    return {"ok": False, "error": {"code": code, "message": message}}


def _get(url: str, params: dict, timeout: int) -> dict:
    params = dict(params)
    key = os.environ.get("NCBI_API_KEY")
    if key:
        params["api_key"] = key
    params["retmode"] = "json"
    resp = requests.get(url, params=params, headers=UA, timeout=timeout)
    resp.raise_for_status()
    data = resp.json()
    error = data.get("error")
    if error:
        raise ValueError(f"esummary error: {error}")
    return data


def esearch(term: str, retmax: int, timeout: int) -> tuple[list[str], int, str]:
    data = _get(f"{EUTILS}/esearch.fcgi", {"db": "clinvar", "term": term, "retmax": retmax}, timeout)
    r = data["esearchresult"]
    return r.get("idlist", []), int(r.get("count", 0)), r.get("querytranslation", "")


def _locs(variation: dict) -> dict:
    out: dict = {}
    for loc in variation.get("variation_loc", []):
        asm = loc.get("assembly_name")
        if asm in ("GRCh38", "GRCh37"):
            out[asm] = {
                "chr": loc.get("chr"),
                "start": loc.get("start"),
                "stop": loc.get("stop"),
                "ref": loc.get("ref") or None,
                "alt": loc.get("alt") or None,
            }
    return out


def _classification(rec: dict, key: str) -> dict | None:
    cls = rec.get(key)
    if not cls or not cls.get("description"):
        return None
    traits = []
    omim = []
    for trait in cls.get("trait_set", []):
        traits.append(trait.get("trait_name"))
        for xref in trait.get("trait_xrefs", []):
            if xref.get("db_source") == "OMIM":
                omim.append(xref.get("db_id"))
    return {
        "description": cls.get("description"),
        "review_status": cls.get("review_status"),
        "last_evaluated": cls.get("last_evaluated"),
        "traits": [t for t in traits if t],
        "omim_trait_xrefs": omim,
    }


def parse_record(rec: dict) -> dict:
    variation = (rec.get("variation_set") or [{}])[0]
    xrefs = {}
    for xref in variation.get("variation_xrefs", []):
        src = xref.get("db_source")
        if src in ("dbSNP", "OMIM"):
            xrefs.setdefault(src.lower(), []).append(xref.get("db_id"))
    dbsnp = xrefs.get("dbsnp")
    return {
        "uid": rec.get("uid"),
        "accession": rec.get("accession_version") or rec.get("accession"),
        "title": rec.get("title"),
        "obj_type": rec.get("obj_type"),
        "record_status": rec.get("record_status"),
        "genes": [g.get("symbol") for g in rec.get("genes", [])],
        "protein_change": rec.get("protein_change") or None,
        "cdna_change": variation.get("cdna_change") or None,
        "molecular_consequence": rec.get("molecular_consequence_list") or [],
        "germline_classification": _classification(rec, "germline_classification"),
        "clinical_impact_classification": _classification(rec, "clinical_impact_classification"),
        "oncogenicity_classification": _classification(rec, "oncogenicity_classification"),
        "locations": _locs(variation),
        "rs_id": (f"rs{dbsnp[0]}" if dbsnp and str(dbsnp[0]).isdigit() else None),
        "omim_allele_xrefs": xrefs.get("omim", []),
    }


def esummary(ids: list[str], timeout: int) -> list[dict]:
    if not ids:
        return []
    data = _get(f"{EUTILS}/esummary.fcgi", {"db": "clinvar", "id": ",".join(ids)}, timeout)
    result = data["result"]
    return [parse_record(result[uid]) for uid in result.get("uids", []) if uid in result]


def _match_significance(rec: dict, significance: str) -> bool:
    needle = significance.lower()
    for key in ("germline_classification", "clinical_impact_classification", "oncogenicity_classification"):
        cls = rec.get(key)
        if cls and needle in cls["description"].lower():
            return True
    return False


def cmd_search(args) -> dict:
    ids, count, translation = esearch(args.term, args.max_fetch, args.timeout)
    return {
        "ok": True,
        "source": "ClinVar esearch",
        "term": args.term,
        "querytranslation": translation,
        "total_matches": count,
        "ids_returned": ids,
    }


def cmd_summary(args) -> dict:
    ids = [i.strip() for i in args.ids.split(",") if i.strip()]
    records = esummary(ids, args.timeout)
    return {"ok": True, "source": "ClinVar esummary", "requested": len(ids), "records": records}


def cmd_query(args) -> dict:
    term = f"{args.gene}[gene]"
    ids, count, translation = esearch(term, args.max_fetch, args.timeout)
    time.sleep(0.4 if not os.environ.get("NCBI_API_KEY") else 0.1)
    records = esummary(ids, args.timeout)
    matched = records
    if args.significance:
        matched = [r for r in records if _match_significance(r, args.significance)]
    return {
        "ok": True,
        "source": "ClinVar esearch+esummary",
        "gene": args.gene,
        "querytranslation": translation,
        "total_matches_for_gene": count,
        "fetched": len(records),
        "significance_filter": args.significance,
        "matched": len(matched),
        "truncated": count > len(records),
        "records": matched[: args.limit],
        "note": "significance filtered client-side on classification description; "
        "truncated=true means more records exist than fetched" if args.significance or count > len(records) else None,
    }


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--timeout", type=int, default=60)
    sub = p.add_subparsers(dest="cmd", required=True)

    ss = sub.add_parser("search", help="esearch only, returns uid list")
    ss.add_argument("--term", required=True, help='Entrez term, e.g. "BRAF[gene] AND V600E"')
    ss.add_argument("--max-fetch", type=int, default=200)
    ss.set_defaults(func=cmd_search)

    su = sub.add_parser("summary", help="esummary for explicit uids")
    su.add_argument("--ids", required=True, help="comma-separated ClinVar uids")
    su.set_defaults(func=cmd_summary)

    sq = sub.add_parser("query", help="gene search + parsed summaries in one step")
    sq.add_argument("--gene", required=True, help="HGNC symbol, e.g. BRAF")
    sq.add_argument(
        "--significance",
        help="substring filter on classification, e.g. pathogenic / benign / uncertain",
    )
    sq.add_argument("--max-fetch", type=int, default=200)
    sq.add_argument("--limit", type=int, default=20)
    sq.set_defaults(func=cmd_query)
    return p


def main() -> int:
    args = build_parser().parse_args()
    try:
        out = args.func(args)
    except requests.RequestException as exc:
        out = fail("network_error", f"E-utilities request failed: {exc}")
    except ValueError as exc:
        out = fail("invalid_response", str(exc))
    sys.stdout.write(json.dumps(out, ensure_ascii=False))
    sys.stdout.write("\n")
    return 0 if out.get("ok") else 1


if __name__ == "__main__":
    raise SystemExit(main())
