#!/usr/bin/env python3
"""DepMap query: download release files, then query the local CSVs with pandas.

The depmap.org portal and figshare both sit behind bot verification for
non-browser clients; `download` therefore tries the portal API first, accepts
an explicit --url fallback, and otherwise prints honest manual-download
instructions. Query subcommands work purely offline on the downloaded CSVs.

Subcommands: download / gene-effect / models.
Output is one JSON object on stdout: {"ok": true, ...} or {"ok": false, "error": {...}}.
Exit codes: 0 ok, 1 runtime/source failure, 2 invalid input.
Requires: python3 + requests + pandas.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import requests

PORTAL_API = "https://depmap.org/portal/download/api/download"
PORTAL_PAGE = "https://depmap.org/portal/download/all"
UA = {"User-Agent": "Mozilla/5.0 (depmap-query-skill/1.0)"}
DEFAULT_EFFECT_FILE = "Chronos_gene_effect.csv"
DEFAULT_MODEL_FILE = "Model.csv"


def fail(code: str, message: str) -> dict:
    return {"ok": False, "error": {"code": code, "message": message}}


def _save_stream(resp, dest: Path) -> int:
    dest.parent.mkdir(parents=True, exist_ok=True)
    with open(dest, "wb") as fh:
        fh.writelines(resp.iter_content(chunk_size=1 << 20))
    return dest.stat().st_size


def cmd_download(args) -> dict:
    dest = Path(args.data_dir) / args.file
    if args.url:
        resp = requests.get(args.url, headers=UA, timeout=args.timeout, stream=True)
        resp.raise_for_status()
        size = _save_stream(resp, dest)
        return {"ok": True, "source": args.url, "path": str(dest), "bytes": size}
    try:
        resp = requests.post(
            PORTAL_API,
            json={"fileName": args.file, "bucketName": "public"},
            headers={"Content-Type": "application/json", "User-Agent": UA["User-Agent"]},
            timeout=args.timeout,
        )
        ctype = resp.headers.get("content-type", "")
        if "json" in ctype:
            payload = resp.json()
            url = payload.get("url") or payload.get("downloadUrl")
            if url:
                data_resp = requests.get(url, headers=UA, timeout=args.timeout, stream=True)
                data_resp.raise_for_status()
                size = _save_stream(data_resp, dest)
                return {"ok": True, "source": PORTAL_API, "path": str(dest), "bytes": size}
        return fail(
            "bot_verification",
            "depmap.org 返回了验证页面（反爬），脚本无法直接下载。请手动处理："
            f"(1) 浏览器打开 {PORTAL_PAGE} 下载 {args.file}（选择 release），"
            f"放入 {args.data_dir}/；或 (2) 找到该 release 在 figshare 的文件直链后用 "
            f"--url <直链> 重试。文件就位后直接运行查询子命令。",
        )
    except requests.RequestException as exc:
        return fail(
            "network_error",
            f"下载失败: {exc}。请手动从 {PORTAL_PAGE} 下载 {args.file} 放入 {args.data_dir}/ 后重试查询",
        )


def _resolve(data_dir: str, name: str, aliases: list[str]) -> Path:
    d = Path(data_dir)
    for cand in [name] + aliases:
        for suffix in ("", ".gz"):
            p = d / f"{cand}{suffix}"
            if p.exists():
                return p
    raise FileNotFoundError(
        f"{d} 下找不到 {name}（也尝试了 {aliases} 及 .gz）；先运行 download 或手动放入该文件"
    )


def _name_map(model_path: Path | None) -> dict[str, dict]:
    if model_path is None:
        return {}
    import pandas as pd

    df = pd.read_csv(model_path, dtype=str)
    df = df.rename(columns={c: c.strip() for c in df.columns})
    out = {}
    for _, row in df.iterrows():
        depmap_id = str(row.get("DepMap_ID", "")).strip()
        if depmap_id:
            out[depmap_id] = {
                "cell_line_name": row.get("Cell_Line_Name"),
                "oncotree_primary_disease": row.get("Oncotree_Primary_Disease"),
                "lineage": row.get("Lineage"),
            }
    return out


def cmd_gene_effect(args) -> dict:
    import pandas as pd

    effect_path = _resolve(args.data_dir, args.file, [DEFAULT_EFFECT_FILE])
    model_path = None
    try:
        model_path = _resolve(args.data_dir, DEFAULT_MODEL_FILE, ["model.csv"])
    except FileNotFoundError:
        pass

    header = pd.read_csv(effect_path, nrows=0).columns.tolist()
    gene_cols = []
    for col in header:
        symbol = col.split(" (")[0].strip()
        if symbol.upper() == args.gene.upper():
            gene_cols.append(col)
    if not gene_cols:
        return fail(
            "gene_not_found",
            f"{effect_path.name} 中没有基因 {args.gene}；列名格式为 SYMBOL (HGNC_ID)，"
            "确认符号拼写或该基因不在筛选库中",
        )
    col = gene_cols[0]
    df = pd.read_csv(effect_path, usecols=["DepMap_ID", col])
    series = df.set_index("DepMap_ID")[col].astype(float)

    names = _name_map(model_path)

    def annotate(depmap_id: str, value: float) -> dict:
        rec = {"depmap_id": depmap_id, "chronos_score": round(float(value), 4)}
        rec.update(names.get(depmap_id, {}))
        return rec

    out = {
        "ok": True,
        "source": effect_path.name,
        "gene": args.gene,
        "column": col,
        "cell_lines_screened": int(series.notna().sum()),
        "stats": {
            "min": round(float(series.min()), 4),
            "median": round(float(series.median()), 4),
            "mean": round(float(series.mean()), 4),
            "frac_below_-0.5": round(float((series < -0.5).mean()), 4),
            "frac_below_-1.0": round(float((series < -1.0).mean()), 4),
        },
        "interpretation": "Chronos 分数越负代表依赖越强；常用阈值 -0.5（依赖）/ -1.0（强依赖）",
    }
    if args.cell_line:
        needle = args.cell_line.upper()
        hits = []
        for depmap_id, value in series.dropna().items():
            info = names.get(depmap_id, {})
            text = f"{depmap_id} {info.get('cell_line_name') or ''}".upper()
            if needle in text:
                hits.append(annotate(depmap_id, value))
        out["cell_line_matches"] = hits
        if not hits:
            out["warning"] = f"没有匹配 {args.cell_line} 的细胞系（需要 {DEFAULT_MODEL_FILE} 才能按名称匹配）"
    top = series.dropna().sort_values().head(args.top)
    out["most_dependent"] = [annotate(i, v) for i, v in top.items()]
    return out


def cmd_models(args) -> dict:
    import pandas as pd

    model_path = _resolve(args.data_dir, args.file, [DEFAULT_MODEL_FILE, "model.csv"])
    df = pd.read_csv(model_path, dtype=str)
    df = df.rename(columns={c: c.strip() for c in df.columns})
    total = len(df)
    if args.search:
        needle = args.search.upper()
        mask = df.apply(
            lambda row: any(needle in str(v).upper() for v in row.values), axis=1
        )
        df = df[mask]
    elif args.disease:
        cols = [c for c in df.columns if "disease" in c.lower() or "lineage" in c.lower() or "oncotree" in c.lower()]
        needle = args.disease.lower()
        mask = df[cols].apply(lambda col: col.astype(str).str.lower().str.contains(needle)).any(axis=1)
        df = df[mask]
    keep = [
        c
        for c in [
            "DepMap_ID",
            "Cell_Line_Name",
            "Stripped_Cell_Line_Name",
            "Sex",
            "Age_Category",
            "Primary_or_Metastasis",
            "Lineage",
            "Lineage_Subtype",
            "Oncotree_Primary_Disease",
            "Oncotree_Tissue",
            "Oncotree_Subtype",
        ]
        if c in df.columns
    ]
    records = df[keep].head(args.limit).where(df[keep].notna(), None).to_dict(orient="records")
    return {
        "ok": True,
        "source": model_path.name,
        "total_models": total,
        "matched": len(df),
        "returned": len(records),
        "models": records,
    }


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--timeout", type=int, default=120)
    sub = p.add_subparsers(dest="cmd", required=True)

    sd = sub.add_parser("download", help="download a DepMap release file")
    sd.add_argument("--data-dir", required=True)
    sd.add_argument("--file", default=DEFAULT_EFFECT_FILE, help="e.g. Chronos_gene_effect.csv / Model.csv")
    sd.add_argument("--url", help="direct file URL (e.g. figshare ndownloader) when portal is blocked")
    sd.set_defaults(func=cmd_download)

    sg = sub.add_parser("gene-effect", help="Chronos gene effect for one gene")
    sg.add_argument("--data-dir", required=True)
    sg.add_argument("--gene", required=True, help="HGNC symbol, e.g. SOX10")
    sg.add_argument("--cell-line", help="filter a cell line by name/DepMap_ID substring")
    sg.add_argument("--file", default=DEFAULT_EFFECT_FILE)
    sg.add_argument("--top", type=int, default=10, help="most dependent cell lines to list")
    sg.set_defaults(func=cmd_gene_effect)

    sm = sub.add_parser("models", help="search cell line model metadata")
    sm.add_argument("--data-dir", required=True)
    sm.add_argument("--file", default=DEFAULT_MODEL_FILE)
    sm.add_argument("--search", help="free-text match across all metadata columns, e.g. A549")
    sm.add_argument("--disease", help="substring match on disease/lineage/oncotree columns")
    sm.add_argument("--limit", type=int, default=20)
    sm.set_defaults(func=cmd_models)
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
