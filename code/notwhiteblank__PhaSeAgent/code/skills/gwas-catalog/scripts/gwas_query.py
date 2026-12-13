#!/usr/bin/env python3
"""GWAS Catalog query via REST API v2 (https://www.ebi.ac.uk/gwas/rest/api/v2).

Subcommands: snp / gene / trait / traits / study.
Output is one JSON object on stdout: {"ok": true, ...} or {"ok": false, "error": {...}}.
Exit codes: 0 ok, 1 runtime/source failure, 2 invalid input.
API rate limit: 15 req/s and 100 req/min per IP.
"""

from __future__ import annotations

import argparse
import json
import sys
import time

import requests

BASE = "https://www.ebi.ac.uk/gwas/rest/api/v2"
UA = {"User-Agent": "gwas-catalog-query-skill/1.0", "Accept": "application/json"}
PAGE_SIZE = 100


def fail(code: str, message: str) -> dict:
    return {"ok": False, "error": {"code": code, "message": message}}


def _get(path: str, params: dict | None, timeout: int) -> dict:
    resp = requests.get(f"{BASE}/{path}", params=params or {}, headers=UA, timeout=timeout)
    resp.raise_for_status()
    return resp.json()


def _strip(record: dict) -> dict:
    return {k: v for k, v in record.items() if k not in ("_links", "bg_efo_traits")}


def _paged(path: str, params: dict, limit: int, timeout: int, embed_key: str) -> tuple[list[dict], int]:
    """Follow pagination up to `limit` records; returns (records, total)."""
    records: list[dict] = []
    total = 0
    page = 0
    while len(records) < limit:
        p = dict(params, page=page, size=min(PAGE_SIZE, limit - len(records)))
        data = _get(path, p, timeout)
        total = data.get("page", {}).get("totalElements", 0)
        batch = data.get("_embedded", {}).get(embed_key, [])
        if not batch:
            break
        records.extend(batch)
        page += 1
        time.sleep(0.1)
    return [_strip(r) for r in records[:limit]], total


def cmd_snp(args) -> dict:
    rs = args.rs_id if args.rs_id.startswith("rs") else f"rs{args.rs_id}"
    variant = _get(f"single-nucleotide-polymorphisms/{rs}", None, args.timeout)
    if "errorCode" in variant:
        return fail(
            "not_found",
            f"{rs}: {variant.get('errorMessage')}. rs 号可能已被 dbSNP 合并(merged)，"
            "用 Ensembl/dbSNP 查当前号后重试",
        )
    associations, total = _paged(
        "associations", {"rs_id": rs}, args.limit, args.timeout, "associations"
    )
    return {
        "ok": True,
        "source": "GWAS Catalog v2",
        "variant": _strip(variant),
        "association_total": total,
        "associations_returned": len(associations),
        "associations": associations,
    }


def cmd_gene(args) -> dict:
    gene = _get(f"genes/{args.symbol}", None, args.timeout)
    gene_out = None if "errorCode" in gene else _strip(gene)
    params = {"mapped_gene": args.symbol, "extended_geneset": str(bool(args.extended)).lower()}
    associations, total = _paged("associations", params, args.limit, args.timeout, "associations")
    return {
        "ok": True,
        "source": "GWAS Catalog v2",
        "gene": gene_out,
        "extended_geneset": bool(args.extended),
        "association_total": total,
        "associations_returned": len(associations),
        "associations": associations,
        "note": "extended_geneset=false 只含变异映射基因及最近上下游基因(与网站一致)；true 为 v1 的扩展基因集"
        if not args.extended
        else None,
    }


def cmd_trait(args) -> dict:
    if not args.efo_id and not args.name:
        return fail("invalid_input", "provide --efo-id or --name")
    params: dict = {"show_child_traits": str(bool(args.child_traits)).lower()}
    if args.efo_id:
        params["efo_id"] = args.efo_id
    else:
        params["efo_trait"] = args.name
    associations, total = _paged("associations", params, args.limit, args.timeout, "associations")
    return {
        "ok": True,
        "source": "GWAS Catalog v2",
        "query": params,
        "association_total": total,
        "associations_returned": len(associations),
        "associations": associations,
        "note": "文本 trait 名可能歧义；先用 traits 子命令找到 efo_id 再精确查询" if args.name else None,
    }


def cmd_traits(args) -> dict:
    data = _get("efo-traits", {"efo_trait": args.search, "size": args.limit}, args.timeout)
    traits = [_strip(t) for t in data.get("_embedded", {}).get("efo_traits", [])]
    return {
        "ok": True,
        "source": "GWAS Catalog v2",
        "search": args.search,
        "total": data.get("page", {}).get("totalElements", len(traits)),
        "traits": traits,
        "note": "多个候选时呈现给用户选择，不要自行取第一条",
    }


def cmd_study(args) -> dict:
    if args.accession:
        study = _get(f"studies/{args.accession}", None, args.timeout)
        if "errorCode" in study:
            return fail("not_found", study.get("errorMessage", "study not found"))
        out = {"ok": True, "source": "GWAS Catalog v2", "studies": [_strip(study)]}
        ancestries = _get(f"studies/{args.accession}/ancestries", None, args.timeout)
        out["ancestries"] = _strip(ancestries) if isinstance(ancestries, dict) else ancestries
        return out
    studies, total = _paged(
        "studies", {"pubmed_id": args.pubmed}, args.limit, args.timeout, "studies"
    )
    return {
        "ok": True,
        "source": "GWAS Catalog v2",
        "pubmed_id": args.pubmed,
        "study_total": total,
        "studies": studies,
    }


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--timeout", type=int, default=60)
    sub = p.add_subparsers(dest="cmd", required=True)

    ss = sub.add_parser("snp", help="variant record + associations for one rs id")
    ss.add_argument("--rs-id", required=True, help="e.g. rs7903146")
    ss.add_argument("--limit", type=int, default=20, help="max associations to page through")
    ss.set_defaults(func=cmd_snp)

    sg = sub.add_parser("gene", help="associations mapped to a gene symbol")
    sg.add_argument("--symbol", required=True, help="HGNC symbol, e.g. TCF7L2")
    sg.add_argument("--extended", action="store_true", help="use extended gene set (v1 behaviour)")
    sg.add_argument("--limit", type=int, default=20)
    sg.set_defaults(func=cmd_gene)

    st = sub.add_parser("trait", help="associations for one EFO trait")
    st.add_argument("--efo-id", help="e.g. MONDO_0004979 (preferred)")
    st.add_argument("--name", help="free-text trait name, e.g. asthma")
    st.add_argument("--child-traits", action="store_true", help="include descendant ontology traits")
    st.add_argument("--limit", type=int, default=20)
    st.set_defaults(func=cmd_trait)

    sts = sub.add_parser("traits", help="search trait names to find efo_id (disambiguation)")
    sts.add_argument("--search", required=True, help="substring, e.g. asthma")
    sts.add_argument("--limit", type=int, default=20)
    sts.set_defaults(func=cmd_traits)

    ssu = sub.add_parser("study", help="study by accession or pubmed id")
    ssu.add_argument("--accession", help="e.g. GCST006413")
    ssu.add_argument("--pubmed", help="e.g. 29971594")
    ssu.add_argument("--limit", type=int, default=20)
    ssu.set_defaults(func=cmd_study)
    return p


def main() -> int:
    args = build_parser().parse_args()
    try:
        out = args.func(args)
    except requests.RequestException as exc:
        out = fail("network_error", f"GWAS Catalog request failed: {exc}")
    except ValueError as exc:
        out = fail("invalid_response", str(exc))
    sys.stdout.write(json.dumps(out, ensure_ascii=False))
    sys.stdout.write("\n")
    return 0 if out.get("ok") else 1


if __name__ == "__main__":
    raise SystemExit(main())
