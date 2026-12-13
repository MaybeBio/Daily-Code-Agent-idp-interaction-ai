#!/usr/bin/env python3
"""OMIM query: NCBI E-utilities (db=omim/db=gene) + local mim2gene_medgen table.

The full OMIM site (omim.org) requires registration and has no open API; the
public mirror table mim2gene_medgen is downloaded from NCBI FTP by this script.
Optional genemap2.txt (user-registered download from omim.org) is used when present.

Subcommands: download / search / mim / gene / genemap2.
Output is one JSON object on stdout: {"ok": true, ...} or {"ok": false, "error": {...}}.
Exit codes: 0 ok, 1 runtime/source failure, 2 invalid input.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import time
from pathlib import Path

import requests

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
MIM2GENE_URL = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/mim2gene_medgen"
MIM2GENE_NAME = "mim2gene_medgen"
UA = {"User-Agent": "omim-query-skill/1.0"}


def fail(code: str, message: str) -> dict:
    return {"ok": False, "error": {"code": code, "message": message}}


def _get(url: str, params: dict, timeout: int) -> dict:
    params = dict(params, retmode="json")
    key = os.environ.get("NCBI_API_KEY")
    if key:
        params["api_key"] = key
    resp = requests.get(url, params=params, headers=UA, timeout=timeout)
    resp.raise_for_status()
    return resp.json()


def cmd_download(args) -> dict:
    data_dir = Path(args.data_dir)
    data_dir.mkdir(parents=True, exist_ok=True)
    dest = data_dir / MIM2GENE_NAME
    resp = requests.get(MIM2GENE_URL, headers=UA, timeout=args.timeout, stream=True)
    resp.raise_for_status()
    with open(dest, "wb") as fh:
        fh.writelines(resp.iter_content(chunk_size=1 << 20))
    with open(dest, encoding="utf-8", errors="replace") as fh:
        lines = sum(1 for _ in fh)
    return {
        "ok": True,
        "source": MIM2GENE_URL,
        "path": str(dest),
        "bytes": dest.stat().st_size,
        "lines": lines,
        "note": "mim2gene_medgen 是 NCBI 公开镜像，每日更新；OMIM 官方全量文件"
        "(genemap2/morbidmap 等)需在 omim.org 注册后手动下载，放入同一 data-dir 即可被 genemap2 子命令使用",
    }


def _load_mim2gene(data_dir: str) -> list[dict]:
    path = Path(data_dir) / MIM2GENE_NAME
    if not path.exists():
        raise FileNotFoundError(
            f"{path} 不存在；先运行 download 子命令: omim_query.py download --data-dir {data_dir}"
        )
    with open(path, encoding="utf-8") as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh if not line.startswith("#")]
    return [
        {"mim": r[0], "gene_id": r[1], "type": r[2], "source": r[3].strip(), "medgen_cui": r[4]}
        for r in rows
        if len(r) >= 5
    ]


def _omim_summaries(ids: list[str], timeout: int) -> list[dict]:
    if not ids:
        return []
    data = _get(f"{EUTILS}/esummary.fcgi", {"db": "omim", "id": ",".join(ids)}, timeout)
    result = data["result"]
    out = []
    for uid in result.get("uids", []):
        rec = result.get(uid, {})
        oid = rec.get("oid", "")
        out.append(
            {
                "mim": uid,
                "prefix": oid[0] if oid and oid[0] in "#*+%" else None,
                "title": rec.get("title"),
                "alttitles": rec.get("alttitles") or None,
                "locus": rec.get("locus") or None,
            }
        )
    return out


def _gene_id_for_symbol(symbol: str, timeout: int) -> str | None:
    data = _get(f"{EUTILS}/esearch.fcgi", {"db": "gene", "term": f"{symbol}[sym] AND human[orgn]"}, timeout)
    ids = data["esearchresult"].get("idlist", [])
    return ids[0] if ids else None


def cmd_search(args) -> dict:
    data = _get(f"{EUTILS}/esearch.fcgi", {"db": "omim", "term": args.term, "retmax": args.limit}, args.timeout)
    r = data["esearchresult"]
    ids = r.get("idlist", [])
    time.sleep(0.4 if not os.environ.get("NCBI_API_KEY") else 0.1)
    records = _omim_summaries(ids, args.timeout)
    return {
        "ok": True,
        "source": "NCBI OMIM (E-utilities)",
        "term": args.term,
        "querytranslation": r.get("querytranslation"),
        "total_matches": int(r.get("count", 0)),
        "records": records,
        "note": "prefix: #=表型(分子机制已知) *=基因 %=表型(机制未知) +=表型并入其他条目",
    }


def cmd_mim(args) -> dict:
    number = args.number.lstrip("#*+%")
    summaries = _omim_summaries([number], args.timeout)
    rows = []
    warning = None
    try:
        rows = [r for r in _load_mim2gene(args.data_dir) if r["mim"] == number]
    except FileNotFoundError as exc:
        warning = str(exc)
    return {
        "ok": True,
        "source": "NCBI OMIM + mim2gene_medgen",
        "mim_number": number,
        "entry": summaries[0] if summaries else None,
        "gene_links": rows,
        "warning": warning,
    }


def cmd_gene(args) -> dict:
    gene_id = _gene_id_for_symbol(args.symbol, args.timeout)
    if not gene_id:
        return fail("not_found", f"NCBI Gene 无法解析符号 {args.symbol}（限人类）")
    time.sleep(0.4 if not os.environ.get("NCBI_API_KEY") else 0.1)
    rows = [r for r in _load_mim2gene(args.data_dir) if r["gene_id"] == gene_id]
    mim_ids = [r["mim"] for r in rows]
    summaries = _omim_summaries(mim_ids[: args.limit], args.timeout)
    return {
        "ok": True,
        "source": "NCBI Gene + mim2gene_medgen + OMIM",
        "gene_symbol": args.symbol,
        "entrez_gene_id": gene_id,
        "mim_entries": summaries,
        "gene_links": rows,
        "note": "type=gene 为基因条目(*)，phenotype 为疾病条目(#)，gene/phenotype 兼有",
    }


GENEMAP2_HINT = (
    "genemap2.txt 不存在于 data-dir。它需要在 https://omim.org/static/omim/data/download/ "
    "免费注册并同意条款后手动下载（genemap2.txt），放到 data-dir 后重试"
)


def _load_genemap2(data_dir: str) -> list[dict]:
    path = Path(data_dir) / "genemap2.txt"
    if not path.exists():
        raise FileNotFoundError(GENEMAP2_HINT)
    with open(path, encoding="utf-8", errors="replace") as fh:
        header = None
        for line in fh:
            if line.startswith("#"):
                header = [c.strip() for c in line.lstrip("#").split("\t")]
                continue
            break
        if header is None:
            raise ValueError("genemap2.txt 缺少表头")
        fh.seek(0)
        reader = csv.DictReader(
            (l for l in fh if not l.startswith("#")), fieldnames=header, delimiter="\t"
        )
        return [dict(r) for r in reader]


def cmd_genemap2(args) -> dict:
    rows = _load_genemap2(args.data_dir)
    if args.gene:
        rows = [r for r in rows if (r.get("Approved Gene Symbol") or "").upper() == args.gene.upper()]
    elif args.mim:
        number = args.mim.lstrip("#*+%")
        rows = [r for r in rows if (r.get("Mim Number") or "").strip() == number]
    else:
        return fail("invalid_input", "provide --gene or --mim")
    keep = [
        "Mim Number",
        "Title",
        "Approved Symbol",
        "Approved Gene Symbol",
        "Phenotype Mapping Key",
        "Chromosome",
        "Genomic Position Start",
        "Genomic Position End",
        "Cyto Location",
        "Computed Cyto Location",
        "Gene ID Number",
        "Mouse Gene Symbol/ID",
        "Comments",
    ]
    slim = [{k: (r.get(k) or "").strip() for k in keep if r.get(k) is not None} for r in rows[: args.limit]]
    return {
        "ok": True,
        "source": "genemap2.txt (OMIM, user download)",
        "matched": len(rows),
        "returned": len(slim),
        "rows": slim,
        "note": "使用日期以文件内 OMIM 版本为准；引用需遵守 OMIM 数据使用条款",
    }


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--timeout", type=int, default=60)
    sub = p.add_subparsers(dest="cmd", required=True)

    sd = sub.add_parser("download", help="download mim2gene_medgen from NCBI FTP")
    sd.add_argument("--data-dir", required=True)
    sd.set_defaults(func=cmd_download)

    ss = sub.add_parser("search", help="free-text search of OMIM entries via E-utilities")
    ss.add_argument("--term", required=True, help='e.g. "marfan syndrome"')
    ss.add_argument("--limit", type=int, default=20)
    ss.set_defaults(func=cmd_search)

    sm = sub.add_parser("mim", help="one MIM number: entry summary + gene links")
    sm.add_argument("--number", required=True, help="e.g. 154700 or #154700")
    sm.add_argument("--data-dir", required=True, help="dir holding mim2gene_medgen")
    sm.set_defaults(func=cmd_mim)

    sg = sub.add_parser("gene", help="MIM entries linked to a gene symbol")
    sg.add_argument("--symbol", required=True, help="HGNC symbol, e.g. FBN1")
    sg.add_argument("--data-dir", required=True, help="dir holding mim2gene_medgen")
    sg.add_argument("--limit", type=int, default=50)
    sg.set_defaults(func=cmd_gene)

    s2 = sub.add_parser("genemap2", help="query user-downloaded genemap2.txt (optional)")
    s2.add_argument("--data-dir", required=True)
    s2.add_argument("--gene", help="approved gene symbol")
    s2.add_argument("--mim", help="MIM number")
    s2.add_argument("--limit", type=int, default=50)
    s2.set_defaults(func=cmd_genemap2)
    return p


def main() -> int:
    args = build_parser().parse_args()
    try:
        out = args.func(args)
    except requests.RequestException as exc:
        out = fail("network_error", f"request failed: {exc}")
    except FileNotFoundError as exc:
        out = fail("missing_data", str(exc))
    except ValueError as exc:
        out = fail("invalid_response", str(exc))
    sys.stdout.write(json.dumps(out, ensure_ascii=False))
    sys.stdout.write("\n")
    return 0 if out.get("ok") else 1


if __name__ == "__main__":
    raise SystemExit(main())
