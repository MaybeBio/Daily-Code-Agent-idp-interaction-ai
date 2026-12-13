#!/usr/bin/env python3
"""TCGA query via the NCI GDC REST API (https://api.gdc.cancer.gov).

Subcommands: projects / cases / files / download / mutations.
Output is one JSON object on stdout: {"ok": true, ...} or {"ok": false, "error": {...}}.
Exit codes: 0 ok, 1 runtime/source failure, 2 invalid input.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import requests

GDC = "https://api.gdc.cancer.gov"
UA = {"User-Agent": "tcga-query-skill/1.0"}
SSM_FIELDS = [
    "ssm_id",
    "genomic_dna_change",
    "mutation_type",
    "most_severe_consequence",
    "chromosome",
    "start_position",
    "reference_allele",
    "tumor_allele",
    "gene_aa_change",
]


def fail(code: str, message: str) -> dict:
    return {"ok": False, "error": {"code": code, "message": message}}


def gdc_get(path: str, params: dict, timeout: int) -> dict:
    resp = requests.get(f"{GDC}/{path}", params=params, headers=UA, timeout=timeout)
    resp.raise_for_status()
    return resp.json()


def flt(op: str, field: str, value) -> dict:
    return {"op": op, "content": {"field": field, "value": value}}


def andf(*parts: dict) -> dict:
    parts = [p for p in parts if p]
    if not parts:
        return {}
    if len(parts) == 1:
        return parts[0]
    return {"op": "and", "content": parts}


def cmd_projects(args) -> dict:
    filters = flt("=", "program.name", "TCGA") if args.tcga_only else {}
    params = {
        "size": args.limit,
        "fields": "project_id,name,primary_site,disease_type,program.name",
        "sort": "project_id:asc",
    }
    if filters:
        params["filters"] = json.dumps(filters)
    data = gdc_get("projects", params, args.timeout)["data"]
    return {
        "ok": True,
        "source": "GDC projects",
        "count_returned": len(data["hits"]),
        "total": data["pagination"]["total"],
        "projects": data["hits"],
    }


def cmd_cases(args) -> dict:
    filters = andf(flt("=", "project.project_id", args.project))
    params = {
        "filters": json.dumps(filters),
        "size": args.limit,
        "fields": "submitter_id,primary_diagnosis,disease_type,gender,vital_status,tissue_or_organ_of_origin",
    }
    data = gdc_get("cases", params, args.timeout)["data"]
    hits = data["hits"]
    if args.diagnosis_contains:
        needle = args.diagnosis_contains.lower()
        hits = [
            h
            for h in hits
            if needle in (h.get("primary_diagnosis") or "").lower()
            or needle in (h.get("tissue_or_organ_of_origin") or "").lower()
        ]
    return {
        "ok": True,
        "source": "GDC cases",
        "project": args.project,
        "count_returned": len(hits),
        "total_in_project": data["pagination"]["total"],
        "note": "total_in_project is the unfiltered project total when --diagnosis-contains is used",
        "cases": hits,
    }


def cmd_files(args) -> dict:
    filters = andf(
        flt("=", "cases.project.project_id", args.project),
        flt("in", "data_category", [args.data_category]) if args.data_category else None,
        flt("in", "data_type", [args.data_type]) if args.data_type else None,
    )
    params = {
        "filters": json.dumps(filters),
        "size": args.limit,
        "fields": "file_id,file_name,data_category,data_type,file_size,md5sum,access,data_format",
    }
    data = gdc_get("files", params, args.timeout)["data"]
    return {
        "ok": True,
        "source": "GDC files",
        "project": args.project,
        "count_returned": len(data["hits"]),
        "total": data["pagination"]["total"],
        "files": data["hits"],
    }


def cmd_download(args) -> dict:
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    ids = [i.strip() for i in args.file_ids.split(",") if i.strip()]
    if not ids:
        return fail("invalid_input", "no file ids given")
    saved = []
    for fid in ids:
        resp = requests.post(
            f"{GDC}/data", json={"ids": [fid]}, headers=UA, timeout=args.timeout, stream=True
        )
        resp.raise_for_status()
        disp = resp.headers.get("content-disposition", "")
        name = fid
        if "filename=" in disp:
            name = disp.split("filename=")[-1].strip('" ')
        dest = out_dir / name
        with open(dest, "wb") as fh:
            fh.writelines(resp.iter_content(chunk_size=1 << 20))
        saved.append({"file_id": fid, "path": str(dest), "bytes": dest.stat().st_size})
    return {"ok": True, "source": "GDC data", "downloaded": saved}


def _fetch_gene_ssms(gene: str, max_ssms: int, timeout: int) -> tuple[list[dict], int]:
    hits: list[dict] = []
    total = 0
    frm = 0
    page = min(max_ssms, 1000)
    while len(hits) < max_ssms:
        params = {
            "filters": json.dumps(flt("in", "genes.symbol", [gene])),
            "fields": ",".join(SSM_FIELDS),
            "size": min(page, max_ssms - len(hits)),
            "from": frm,
        }
        data = gdc_get("ssms", params, timeout)["data"]
        total = data["pagination"]["total"]
        batch = data["hits"]
        if not batch:
            break
        hits.extend(batch)
        frm += len(batch)
    return hits, total


def cmd_mutations(args) -> dict:
    gene = args.gene.upper()
    ssms, total = _fetch_gene_ssms(gene, args.max_ssms, args.timeout)
    out = {
        "ok": True,
        "source": "GDC ssms",
        "gene": gene,
        "ssm_total_unique": total,
        "ssm_returned": len(ssms),
    }
    if not args.project:
        out["mutations"] = ssms[: args.limit]
        out["note"] = "unique SSM records across all GDC projects; pass --project for case counts"
        return out

    id_list = [s["ssm_id"] for s in ssms]
    occ_counts: dict[str, dict] = {}
    cases: set[str] = set()
    batch = 100
    for i in range(0, len(id_list), batch):
        chunk = id_list[i : i + batch]
        params = {
            "filters": json.dumps(
                andf(
                    flt("in", "ssm.ssm_id", chunk),
                    flt("in", "case.project.project_id", [args.project]),
                )
            ),
            "fields": "ssm.ssm_id,case.submitter_id",
            "size": 1000,
        }
        frm = 0
        while True:
            params["from"] = frm
            data = gdc_get("ssm_occurrences", params, args.timeout)["data"]
            for hit in data["hits"]:
                sid = hit.get("ssm", {}).get("ssm_id")
                case = hit.get("case", {}).get("submitter_id")
                if not sid:
                    continue
                entry = occ_counts.setdefault(sid, {"occurrences": 0, "cases": set()})
                entry["occurrences"] += 1
                if case:
                    entry["cases"].add(case)
                    cases.add(case)
            if frm + data["pagination"]["count"] >= data["pagination"]["total"]:
                break
            frm += data["pagination"]["count"]
    by_ssm = {s["ssm_id"]: s for s in ssms}
    ranked = sorted(occ_counts.items(), key=lambda kv: kv[1]["occurrences"], reverse=True)
    mutations = []
    for sid, agg in ranked[: args.limit]:
        rec = dict(by_ssm.get(sid, {"ssm_id": sid}))
        rec["occurrences_in_project"] = agg["occurrences"]
        rec["cases_in_project"] = sorted(agg["cases"])[:50]
        rec["case_count"] = len(agg["cases"])
        mutations.append(rec)
    out.update(
        {
            "project": args.project,
            "cases_with_any_mutation_in_gene": len(cases),
            "mutations": mutations,
            "note": "ranked by occurrence count in project; case lists truncated at 50 per SSM",
        }
    )
    return out


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--timeout", type=int, default=60)
    sub = p.add_subparsers(dest="cmd", required=True)

    sp = sub.add_parser("projects", help="list GDC projects")
    sp.add_argument("--tcga-only", action="store_true", help="only program.name=TCGA")
    sp.add_argument("--limit", type=int, default=50)
    sp.set_defaults(func=cmd_projects)

    sc = sub.add_parser("cases", help="search cases in one project")
    sc.add_argument("--project", required=True, help="e.g. TCGA-GBM")
    sc.add_argument("--limit", type=int, default=20)
    sc.add_argument("--diagnosis-contains", help="post-filter on diagnosis/organ text")
    sc.set_defaults(func=cmd_cases)

    sf = sub.add_parser("files", help="search data files in one project")
    sf.add_argument("--project", required=True)
    sf.add_argument("--data-category", help="e.g. Transcriptome Profiling")
    sf.add_argument("--data-type", help="e.g. Gene Expression Quantification")
    sf.add_argument("--limit", type=int, default=20)
    sf.set_defaults(func=cmd_files)

    sd = sub.add_parser("download", help="download files by file_id")
    sd.add_argument("--file-ids", required=True, help="comma-separated GDC file ids")
    sd.add_argument("--out-dir", required=True)
    sd.set_defaults(func=cmd_download)

    sm = sub.add_parser("mutations", help="somatic mutations (SSMs) for a gene")
    sm.add_argument("--gene", required=True, help="HGNC symbol, e.g. BRAF")
    sm.add_argument("--project", help="restrict counts to one project, e.g. TCGA-SKCM")
    sm.add_argument("--limit", type=int, default=20)
    sm.add_argument("--max-ssms", type=int, default=500, help="max unique SSMs to scan")
    sm.set_defaults(func=cmd_mutations)
    return p


def main() -> int:
    args = build_parser().parse_args()
    try:
        out = args.func(args)
    except requests.RequestException as exc:
        out = fail("network_error", f"GDC request failed: {exc}")
    except ValueError as exc:
        out = fail("invalid_response", str(exc))
    sys.stdout.write(json.dumps(out, ensure_ascii=False))
    sys.stdout.write("\n")
    return 0 if out.get("ok") else 1


if __name__ == "__main__":
    raise SystemExit(main())
