#!/usr/bin/env python3
"""GIN (Grammars Inferred using NARDINI+) query: download data from the GitHub
repo, then query the local xlsx tables with pandas.

GIN has no REST API. Data source:
https://github.com/kierstenruff/RUFF_KING_Grammars_of_IDRs_using_NARDINI-
(Ruff, King et al., Cell 2025 - molecular grammars of 24,508 human IDRs,
30 GIN clusters, 90-feature NARDINI+ Z-score vectors).

Subcommands: download / idrs / batch / clusters / cluster.
Output is one JSON object on stdout: {"ok": true, ...} or {"ok": false, "error": {...}}.
Exit codes: 0 ok, 1 runtime/source failure, 2 invalid input.
Requires: python3 + requests + pandas + openpyxl.
"""

from __future__ import annotations

import argparse
import csv
import errno
import hashlib
import json
import math
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

import requests

REPO_RAW = "https://raw.githubusercontent.com/kierstenruff/RUFF_KING_Grammars_of_IDRs_using_NARDINI-/main"
MIRRORS = [
    REPO_RAW,
    "https://ghfast.top/" + REPO_RAW,
    "https://gh-proxy.com/" + REPO_RAW,
]
UA = {"User-Agent": "gin-query-skill/1.1"}

MAIN_FILE = "All_sapiens_IDRs_clustermap_using_centroids_w_function_process.xlsx"
ZSCORE_FILE = "All_sapiens_IDRs_clustermap_using_centroids_w_zscores.xlsx"
GENE_MAP_FILE = "sapiens_uniprot_gene_name.tsv"
SPECIES = [
    "cerevisiae",
    "discoideum",
    "melanogaster",
    "mississippiensis",
    "musculus",
    "rerio",
    "taurus",
    "tropicalis",
]

_META_COLUMNS = {
    "unnamed: 0",
    "index",
    "uniprot w idrnum",
    "uniprot",
    "gene",
    "cluster number",
    "idr length",
    "start pos",
    "end pos",
    "full protein length",
    "idr position",
    "hpa location",
    "molecular function",
    "biological process",
    "sequence",
}

_NARDINI_GROUPS = ("pol", "hyd", "pos", "neg", "aro", "ala", "pro", "gly")
_PATTERNING_RE = re.compile(
    r"^(?:z[_-]?)?(" + "|".join(_NARDINI_GROUPS) + r")[-_](" + "|".join(_NARDINI_GROUPS) + r")$",
    re.IGNORECASE,
)


def fail(code: str, message: str) -> dict:
    return {"ok": False, "error": {"code": code, "message": message}}


def _resolve_data_dir(explicit: str | None) -> Path:
    if explicit:
        return Path(explicit)
    datalake = os.environ.get("PHASEAGENT_DATALAKE_ROOT", "").strip()
    if datalake:
        return Path(datalake) / "gin"
    raise ValueError("Provide --data-dir or set PHASEAGENT_DATALAKE_ROOT")


def _temporary_data_dir(data_dir: Path) -> Path:
    key = hashlib.sha256(os.fsencode(Path.home()) + b"\0" + os.fsencode(data_dir.resolve())).hexdigest()
    return Path(tempfile.gettempdir()) / f"phaseagent-gin-{key}"


def _cached_size(candidate: Path) -> int:
    try:
        info = candidate.stat()
    except (FileNotFoundError, PermissionError):
        return 0
    return info.st_size if stat.S_ISREG(info.st_mode) else 0


def _cached_file(data_dir: Path, name: str, min_bytes: int = 1) -> Path | None:
    primary = data_dir / name
    if _cached_size(primary) >= min_bytes:
        return primary
    fallback = _temporary_data_dir(data_dir) / name
    return fallback if _cached_size(fallback) >= min_bytes else None


def _fetch(base: str, rel: str, dest: Path, timeout: int) -> int:
    import time

    deadline = time.monotonic() + timeout
    with requests.get(
        f"{base}/general_data/{rel}", headers=UA, timeout=(20, timeout), stream=True
    ) as resp, dest.open("wb") as fh:
        resp.raise_for_status()
        for chunk in resp.iter_content(chunk_size=1 << 20):
            if time.monotonic() > deadline:
                raise ValueError(f"download exceeded {timeout}s budget (mirror too slow)")
            fh.write(chunk)
    return dest.stat().st_size


def _fetch_with_mirrors(
    rel: str, dest: Path, timeout: int, min_bytes: int, preferred: str | None = None
) -> tuple[str, int]:
    bases = [m for m in MIRRORS if m != preferred]
    if preferred:
        bases.insert(0, preferred)
    errors = []
    for base in bases:
        try:
            size = _fetch(base, rel, dest, timeout)
            if size < min_bytes:
                raise ValueError(f"truncated download: {size} bytes")
            if dest.suffix == ".xlsx":
                import zipfile

                if not zipfile.is_zipfile(dest):
                    raise ValueError("downloaded file is not a valid xlsx")
            return base, size
        except (requests.RequestException, ValueError) as exc:
            errors.append(f"{base}: {exc}")
    raise RuntimeError("all mirrors failed -> " + " | ".join(errors))


def _download_file(dest: Path, timeout: int, preferred: str | None) -> tuple[str, int]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    # Open the staging file before contacting the server. Publish only a validated download.
    with tempfile.NamedTemporaryFile(dir=dest.parent, suffix=dest.suffix, delete=False) as tmp:
        staged = Path(tmp.name)
    try:
        result = _fetch_with_mirrors(dest.name, staged, timeout, min_bytes=1000, preferred=preferred)
        staged.replace(dest)
        return result
    finally:
        staged.unlink(missing_ok=True)


def cmd_download(args) -> dict:
    data_dir = _resolve_data_dir(args.data_dir)
    wanted = [GENE_MAP_FILE, MAIN_FILE]
    if args.zscores:
        wanted.append(ZSCORE_FILE)
    if args.species:
        if args.species not in SPECIES:
            return fail("invalid_input", f"species must be one of {SPECIES} (human files are the default)")
        wanted.append(f"All_{args.species}_IDRs_w_zscores.xlsx")
    downloaded = []
    winner = None
    temporary_dir = None
    fallback_reason = None
    try:
        for name in wanted:
            cached = None if args.force else _cached_file(data_dir, name, min_bytes=1000)
            if cached is not None:
                downloaded.append({"file": name, "path": str(cached), "bytes": cached.stat().st_size, "cached": True})
                continue
            dest = (temporary_dir or data_dir) / name
            try:
                base, size = _download_file(dest, args.timeout, winner)
            except OSError as exc:
                if temporary_dir is not None or exc.errno not in (errno.EROFS, errno.EACCES, errno.EPERM):
                    raise
                fallback_reason = str(exc)
                temporary_dir = _temporary_data_dir(data_dir)
                temporary_dir.mkdir(mode=0o700, exist_ok=True)
                dest = temporary_dir / name
                base, size = _download_file(dest, args.timeout, winner)
            winner = base
            downloaded.append({"file": name, "path": str(dest), "bytes": size, "mirror": base})
    except RuntimeError as exc:
        return fail("network_error", str(exc))
    locations = {Path(entry["path"]).parent for entry in downloaded}
    return {
        "ok": True,
        "source": "github:kierstenruff/RUFF_KING_Grammars_of_IDRs_using_NARDINI-",
        "data_dir": str(next(iter(locations)) if len(locations) == 1 else data_dir),
        "downloaded": downloaded,
        **({"fallback_reason": fallback_reason} if fallback_reason else {}),
        "note": "GIN 数据来自 Cell 2025 论文仓库 general_data/；zscores 文件含每条 IDR 的 90 维 ZSV",
    }


def _load_excel(path: Path, hint: str):
    try:
        import pandas as pd
    except ImportError as exc:
        raise RuntimeError("pandas/openpyxl not installed; run gin_query.py inside env='llps-cpu' or env='bio-core'") from exc

    if not path.exists():
        raise FileNotFoundError(f"{path} 不存在；先运行: {hint}")
    df = pd.read_excel(path)
    df.columns = [str(c).strip() for c in df.columns]
    return df


def _load_main(data_dir: Path):
    return _load_excel(
        _cached_file(data_dir, MAIN_FILE) or data_dir / MAIN_FILE,
        f"gin_query.py download --data-dir {data_dir}",
    )


def _load_zscores(data_dir: Path):
    return _load_excel(
        _cached_file(data_dir, ZSCORE_FILE) or data_dir / ZSCORE_FILE,
        f"gin_query.py download --data-dir {data_dir} --zscores",
    )


def pd_isna(value) -> bool:
    if value is None:
        return True
    if isinstance(value, float) and math.isnan(value):
        return True
    try:
        import pandas as pd

        return bool(pd.isna(value))
    except ImportError:
        return False


def _classify_feature_columns(columns: list[str]) -> tuple[list[str], list[str]]:
    patterning: list[str] = []
    composition: list[str] = []
    for col in columns:
        norm = col.strip().lower()
        if norm in _META_COLUMNS:
            continue
        token = re.sub(r"\s+", "", col.strip())
        if _PATTERNING_RE.match(token):
            patterning.append(col)
        else:
            composition.append(col)
    return patterning, composition


def _summarize_zsv_row(
    zrow,
    patterning_cols: list[str],
    composition_cols: list[str],
    *,
    top_k: int = 5,
    z_threshold: float = 1.5,
    full_zscores: bool = False,
) -> dict:
    pat_vals: list[tuple[str, float]] = []
    comp_vals: list[tuple[str, float]] = []
    all_map: dict[str, float | None] = {}

    for col, bucket in [(c, pat_vals) for c in patterning_cols] + [(c, comp_vals) for c in composition_cols]:
        raw = zrow.get(col)
        if raw is None or pd_isna(raw):
            all_map[col] = None
            continue
        try:
            val = float(raw)
        except (TypeError, ValueError):
            continue
        if not math.isfinite(val):
            all_map[col] = None
            continue
        all_map[col] = round(val, 4)
        bucket.append((col, val))

    pat_sorted = sorted(pat_vals, key=lambda kv: abs(kv[1]), reverse=True)
    comp_sorted = sorted(comp_vals, key=lambda kv: abs(kv[1]), reverse=True)
    sig_pat = [{"feature": k, "z": round(v, 4)} for k, v in pat_sorted if abs(v) >= z_threshold]
    sig_comp = [{"feature": k, "z": round(v, 4)} for k, v in comp_sorted if abs(v) >= z_threshold]

    summary: dict = {
        "patterning_feature_count": len(pat_vals),
        "composition_feature_count": len(comp_vals),
        "max_abs_patterning_z": round(abs(pat_sorted[0][1]), 4) if pat_sorted else None,
        "max_abs_composition_z": round(abs(comp_sorted[0][1]), 4) if comp_sorted else None,
        "significant_patterning": sig_pat[:top_k],
        "significant_composition": sig_comp[:top_k],
        "top_patterning": [{"feature": k, "z": round(v, 4)} for k, v in pat_sorted[:top_k]],
        "top_composition": [{"feature": k, "z": round(v, 4)} for k, v in comp_sorted[:top_k]],
    }
    if full_zscores:
        summary["zscores"] = all_map
    return summary


def _idr_record(row, with_sequence: bool, zsv_summary: dict | None = None) -> dict:
    seq = row.get("Sequence")
    rec = {
        "idr_id": row.get("Uniprot w IDRnum"),
        "uniprot": row.get("Uniprot"),
        "gene_idr": row.get("Gene"),
        "gin_cluster": None if pd_isna(row.get("Cluster Number")) else int(row["Cluster Number"]),
        "idr_length": None if pd_isna(row.get("IDR Length")) else int(row["IDR Length"]),
        "start_pos": None if pd_isna(row.get("Start Pos")) else int(row["Start Pos"]),
        "end_pos": None if pd_isna(row.get("End Pos")) else int(row["End Pos"]),
        "full_protein_length": None if pd_isna(row.get("Full Protein Length")) else int(row["Full Protein Length"]),
        "idr_position": None if pd_isna(row.get("IDR Position")) else str(row.get("IDR Position")),
        "hpa_location": None if pd_isna(row.get("HPA Location")) else str(row.get("HPA Location")),
        "molecular_function": None if pd_isna(row.get("Molecular Function")) else str(row.get("Molecular Function")),
        "biological_process": None if pd_isna(row.get("Biological Process")) else str(row.get("Biological Process")),
        "sequence": (
            str(seq)
            if with_sequence and seq is not None and not pd_isna(seq)
            else (str(seq)[:20] + "..." if seq is not None and not pd_isna(seq) else None)
        ),
    }
    if zsv_summary is not None:
        rec["zsv"] = zsv_summary
    return rec


def _build_zsv_lookup(data_dir: Path) -> tuple[dict[str, object], list[str], list[str]]:
    zdf = _load_zscores(data_dir)
    pat_cols, comp_cols = _classify_feature_columns(list(zdf.columns))
    key_col = "Uniprot w IDRnum" if "Uniprot w IDRnum" in zdf.columns else None
    lookup: dict[str, object] = {}
    if key_col:
        for _, r in zdf.iterrows():
            kid = r.get(key_col)
            if kid is not None and not pd_isna(kid):
                lookup[str(kid).strip()] = r
    else:
        for _, r in zdf.iterrows():
            u = str(r.get("Uniprot", "")).strip().upper()
            s = str(r.get("Start Pos", "")).strip()
            e = str(r.get("End Pos", "")).strip()
            lookup[f"{u}:{s}-{e}"] = r
    return lookup, pat_cols, comp_cols


def _match_zrow(row, zlookup: dict[str, object]):
    kid = row.get("Uniprot w IDRnum")
    if kid is not None and not pd_isna(kid) and str(kid).strip() in zlookup:
        return zlookup[str(kid).strip()]
    u = str(row.get("Uniprot", "")).strip().upper()
    s = str(row.get("Start Pos", "")).strip()
    e = str(row.get("End Pos", "")).strip()
    return zlookup.get(f"{u}:{s}-{e}")


def cmd_idrs(args) -> dict:
    data_dir = _resolve_data_dir(args.data_dir)
    df = _load_main(data_dir)
    if args.gene:
        token = args.gene.upper()
        mask = df["Gene"].astype(str).str.upper().str.match(rf"^{re.escape(token)}( IDR\d+)?$")
        subset = df[mask]
        if subset.empty:
            return fail(
                "gene_not_found",
                f"GIN 表中没有基因 {args.gene} 的 IDR（覆盖 24,508 条人类 IDR，长度>=30 的预测无序区；"
                "无 IDR 或符号不匹配都会为空，先用 uniprot skill 核对符号）",
            )
    elif args.uniprot:
        subset = df[df["Uniprot"].astype(str).str.upper() == args.uniprot.upper()]
        if subset.empty:
            return fail("accession_not_found", f"GIN 表中没有 UniProt accession {args.uniprot}")
    else:
        return fail("invalid_input", "provide --gene or --uniprot")

    zlookup, pat_cols, comp_cols = ({}, [], [])
    if args.with_zscores or args.full_zscores:
        zlookup, pat_cols, comp_cols = _build_zsv_lookup(data_dir)

    records = []
    for _, row in subset.iterrows():
        zsummary = None
        if args.with_zscores or args.full_zscores:
            zrow = _match_zrow(row, zlookup)
            if zrow is not None:
                zsummary = _summarize_zsv_row(
                    zrow,
                    pat_cols,
                    comp_cols,
                    top_k=args.top_features,
                    z_threshold=args.z_threshold,
                    full_zscores=args.full_zscores,
                )
        records.append(_idr_record(row, args.with_sequence, zsummary))

    sources = [MAIN_FILE] + ([ZSCORE_FILE] if (args.with_zscores or args.full_zscores) else [])
    return {
        "ok": True,
        "source": sources if len(sources) > 1 else MAIN_FILE,
        "query": {"gene": args.gene, "uniprot": args.uniprot},
        "idr_count": len(records),
        "idrs": records[: args.limit],
        "truncated": len(records) > args.limit,
        "note": "GIN cluster 为 1-30（0 为未分配）；坐标为 UniProt canonical 序列上的 Start/End Pos；"
        "HPA Location/MF/BP 为论文富集注释，可能为空",
    }


def _read_batch_queries(args) -> tuple[str, list[str]]:
    if args.uniprots:
        items = [x.strip() for x in args.uniprots.split(",") if x.strip()]
        return "uniprot", items
    if args.genes:
        items = [x.strip() for x in args.genes.split(",") if x.strip()]
        return "gene", items
    if not args.input:
        raise ValueError("Provide --input, --uniprots, or --genes for batch query")

    in_path = Path(args.input)
    if not in_path.exists():
        raise FileNotFoundError(f"batch input file not found: {in_path}")
    text = in_path.read_text(encoding="utf-8").strip()
    if not text:
        raise ValueError(f"batch input file is empty: {in_path}")

    lines = [ln for ln in text.splitlines() if ln.strip()]
    delim = "\t" if "\t" in lines[0] else ("," if "," in lines[0] else None)
    if delim is None and not args.id_col:
        items = [ln.strip().split()[0] for ln in lines if not ln.strip().startswith("#")]
        mode = args.id_type or ("uniprot" if all(re.match(r"^[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]", x) for x in items[:5]) else "gene")
        return mode, items

    reader = csv.DictReader(lines, delimiter=delim or "\t")
    fieldnames = reader.fieldnames or []
    col = args.id_col
    mode = args.id_type
    if not col:
        lower_map = {f.lower(): f for f in fieldnames}
        for cand, inferred_mode in [
            ("uniprot", "uniprot"),
            ("accession", "uniprot"),
            ("uniprot_id", "uniprot"),
            ("gene_symbol", "gene"),
            ("gene", "gene"),
            ("symbol", "gene"),
        ]:
            if cand in lower_map:
                col = lower_map[cand]
                mode = mode or inferred_mode
                break
    if not col or col not in fieldnames:
        raise ValueError(f"Cannot resolve ID column from {fieldnames}; pass --id-col explicitly")
    mode = mode or ("uniprot" if "uniprot" in col.lower() or "accession" in col.lower() else "gene")
    seen: list[str] = []
    seen_set: set[str] = set()
    for row in reader:
        val = (row.get(col) or "").strip()
        if val and val not in seen_set:
            seen_set.add(val)
            seen.append(val)
    return mode, seen


def cmd_batch(args) -> dict:
    data_dir = _resolve_data_dir(args.data_dir)
    mode, queries = _read_batch_queries(args)
    if not queries:
        return fail("invalid_input", "no query identifiers found")

    df = _load_main(data_dir)
    zlookup, pat_cols, comp_cols = ({}, [], [])
    use_z = bool(args.with_zscores)
    if use_z:
        zlookup, pat_cols, comp_cols = _build_zsv_lookup(data_dir)

    by_uniprot: dict[str, list[object]] = {}
    by_gene: dict[str, list[object]] = {}
    for _, row in df.iterrows():
        u = str(row.get("Uniprot", "")).strip().upper()
        if u:
            by_uniprot.setdefault(u, []).append(row)
        g_raw = str(row.get("Gene", "")).strip().upper()
        if g_raw:
            g_base = re.sub(r"\s+IDR\d+$", "", g_raw)
            by_gene.setdefault(g_base, []).append(row)

    summary_rows: list[dict] = []
    matched_count = 0
    for q in queries:
        key = q.strip().upper()
        if mode == "uniprot":
            base_acc = key.split("-")[0]
            rows = by_uniprot.get(key) or by_uniprot.get(base_acc) or []
        else:
            rows = by_gene.get(key, [])

        if not rows:
            summary_rows.append(
                {
                    "query_id": q,
                    "id_type": mode,
                    "gin_status": "not_in_gin_human_idrome",
                    "idr_count": 0,
                    "uniprot": None,
                    "clusters": "",
                    "idr_regions": "",
                    "max_abs_patterning_z": None,
                    "top_patterning_features": "",
                    "top_composition_features": "",
                    "idrs": [],
                }
            )
            continue

        matched_count += 1
        idr_records = []
        clusters = []
        regions = []
        best_pat_z: float | None = None
        top_pat_tokens: list[str] = []
        top_comp_tokens: list[str] = []

        for r in rows:
            zsummary = None
            if use_z:
                zrow = _match_zrow(r, zlookup)
                if zrow is not None:
                    zsummary = _summarize_zsv_row(
                        zrow,
                        pat_cols,
                        comp_cols,
                        top_k=args.top_features,
                        z_threshold=args.z_threshold,
                        full_zscores=False,
                    )
                    mz = zsummary.get("max_abs_patterning_z")
                    if mz is not None and (best_pat_z is None or mz > best_pat_z):
                        best_pat_z = mz
                    for item in zsummary.get("significant_patterning", [])[:3]:
                        tok = f"{item['feature']}={item['z']:+.2f}"
                        if tok not in top_pat_tokens:
                            top_pat_tokens.append(tok)
                    for item in zsummary.get("significant_composition", [])[:3]:
                        tok = f"{item['feature']}={item['z']:+.2f}"
                        if tok not in top_comp_tokens:
                            top_comp_tokens.append(tok)

            rec = _idr_record(r, args.with_sequence, zsummary)
            idr_records.append(rec)
            cnum = rec["gin_cluster"]
            clusters.append("unassigned(0)" if cnum == 0 else str(cnum))
            regions.append(f"{rec['start_pos']}-{rec['end_pos']}(c{cnum})")

        summary_rows.append(
            {
                "query_id": q,
                "id_type": mode,
                "gin_status": "matched",
                "idr_count": len(idr_records),
                "uniprot": idr_records[0]["uniprot"],
                "clusters": ";".join(clusters),
                "idr_regions": ";".join(regions),
                "max_abs_patterning_z": best_pat_z,
                "top_patterning_features": ";".join(top_pat_tokens[:6]),
                "top_composition_features": ";".join(top_comp_tokens[:6]),
                "idrs": idr_records,
            }
        )

    if args.out:
        out_path = Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        if out_path.suffix.lower() == ".json":
            out_path.write_text(
                json.dumps({"ok": True, "query_count": len(queries), "matched_count": matched_count, "results": summary_rows}, ensure_ascii=False, indent=2) + "\n",
                encoding="utf-8",
            )
        else:
            tsv_cols = [
                "query_id",
                "id_type",
                "gin_status",
                "uniprot",
                "idr_count",
                "clusters",
                "idr_regions",
                "max_abs_patterning_z",
                "top_patterning_features",
                "top_composition_features",
            ]
            with out_path.open("w", encoding="utf-8", newline="") as fh:
                writer = csv.DictWriter(fh, fieldnames=tsv_cols, delimiter="\t", extrasaction="ignore")
                writer.writeheader()
                for srow in summary_rows:
                    writer.writerow({k: ("" if srow.get(k) is None else srow.get(k)) for k in tsv_cols})

    return {
        "ok": True,
        "source": [MAIN_FILE, ZSCORE_FILE] if use_z else MAIN_FILE,
        "id_type": mode,
        "query_count": len(queries),
        "matched_count": matched_count,
        "unmatched_count": len(queries) - matched_count,
        "out": str(args.out) if args.out else None,
        "results": summary_rows[: args.limit],
        "truncated": len(summary_rows) > args.limit,
        "note": "batch 一次加载本地 GIN 表完成百/千级蛋白秒级查询；cluster 0 为未分配，not_in_gin_human_idrome 须交由 seq-properties 对实际序列补充物理语法计算，不直接当成无相分离能力",
    }


def cmd_clusters(args) -> dict:
    data_dir = _resolve_data_dir(args.data_dir)
    df = _load_main(data_dir)
    counts = df["Cluster Number"].value_counts().sort_index()
    return {
        "ok": True,
        "source": MAIN_FILE,
        "total_idrs": len(df),
        "clusters": [
            {"cluster": int(k), "idr_count": int(v)} for k, v in counts.items() if not pd_isna(k)
        ],
        "note": "聚类基于 100-300aa IDR 的 ZSV k-means，其余长度 IDR 经 centroid 映射到 30 簇；"
        "cluster 0 为未分配（离全部 centroid 过远），有效簇为 1-30",
    }


def cmd_cluster(args) -> dict:
    data_dir = _resolve_data_dir(args.data_dir)
    df = _load_main(data_dir)
    subset = df[df["Cluster Number"] == args.number]
    if subset.empty:
        return fail("cluster_not_found", f"没有 GIN cluster {args.number}（有效范围 1-30）")

    def top(col: str, n: int = 5) -> list:
        s = subset[col].dropna().astype(str)
        s = s[s.str.strip() != ""]
        return [{"value": k, "count": int(v)} for k, v in s.value_counts().head(n).items()]

    examples = []
    for _, row in subset.head(args.limit).iterrows():
        examples.append(
            {
                "gene_idr": row.get("Gene"),
                "uniprot": row.get("Uniprot"),
                "idr_length": row.get("IDR Length"),
                "idr_position": row.get("IDR Position"),
            }
        )
    return {
        "ok": True,
        "source": MAIN_FILE,
        "cluster": args.number,
        "idr_count": len(subset),
        "median_idr_length": float(subset["IDR Length"].median()),
        "idr_position_breakdown": top("IDR Position"),
        "top_hpa_location": top("HPA Location"),
        "top_molecular_function": top("Molecular Function"),
        "top_biological_process": top("Biological Process"),
        "examples": examples,
        "note": "每个 GIN cluster 的定义性语法特征（90 维 ZSV 均值）见论文 Figure 1 与 zscores 文件",
    }


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--timeout", type=int, default=90, help="per-file, per-mirror time budget in seconds")
    sub = p.add_subparsers(dest="cmd", required=True)

    sd = sub.add_parser("download", help="download GIN tables from GitHub (with mirrors)")
    sd.add_argument("--data-dir", help="local directory (defaults to $PHASEAGENT_DATALAKE_ROOT/gin if set)")
    sd.add_argument("--zscores", action="store_true", help="also fetch 90-feature ZSV table (~22MB)")
    sd.add_argument("--species", help=f"also fetch ortholog species table: {SPECIES}")
    sd.add_argument("--force", action="store_true", help="re-download even if cached")
    sd.set_defaults(func=cmd_download)

    si = sub.add_parser("idrs", help="IDRs of one gene / UniProt accession with GIN clusters and optional ZSV")
    si.add_argument("--data-dir", help="local directory (defaults to $PHASEAGENT_DATALAKE_ROOT/gin if set)")
    si.add_argument("--gene", help="HGNC symbol, e.g. FUS")
    si.add_argument("--uniprot", help="UniProt accession, e.g. P35637")
    si.add_argument("--limit", type=int, default=50)
    si.add_argument("--with-sequence", action="store_true", help="include full IDR sequences")
    si.add_argument("--with-zscores", action="store_true", help="attach 36 patterning + 54 composition ZSV summary from zscores table")
    si.add_argument("--full-zscores", action="store_true", help="include full 90-feature ZSV map per IDR")
    si.add_argument("--top-features", type=int, default=5, help="number of top |z| features per category")
    si.add_argument("--z-threshold", type=float, default=1.5, help="|z| threshold for significant_patterning/composition")
    si.set_defaults(func=cmd_idrs)

    sb = sub.add_parser("batch", help="fast batch lookup across hundreds of genes / UniProt accessions")
    sb.add_argument("--data-dir", help="local directory (defaults to $PHASEAGENT_DATALAKE_ROOT/gin if set)")
    sb.add_argument("--input", help="TSV/CSV/TXT candidate file")
    sb.add_argument("--id-col", help="column name in TSV/CSV (auto-detects uniprot/accession/gene_symbol/gene)")
    sb.add_argument("--id-type", choices=["uniprot", "gene"], help="identifier type override")
    sb.add_argument("--uniprots", help="comma-separated UniProt accessions")
    sb.add_argument("--genes", help="comma-separated gene symbols")
    sb.add_argument("--with-sequence", action="store_true", help="include full IDR sequences in JSON records")
    sb.add_argument("--with-zscores", action="store_true", help="parse 90-feature ZSV table for patterning/composition block grammar")
    sb.add_argument("--top-features", type=int, default=5)
    sb.add_argument("--z-threshold", type=float, default=1.5)
    sb.add_argument("--limit", type=int, default=50, help="max records echoed to stdout JSON (full table written to --out)")
    sb.add_argument("--out", help="output TSV or JSON path for all queried candidates")
    sb.set_defaults(func=cmd_batch)

    sc = sub.add_parser("clusters", help="all 30 GIN cluster sizes")
    sc.add_argument("--data-dir", help="local directory (defaults to $PHASEAGENT_DATALAKE_ROOT/gin if set)")
    sc.set_defaults(func=cmd_clusters)

    sn = sub.add_parser("cluster", help="summary of one GIN cluster")
    sn.add_argument("--data-dir", help="local directory (defaults to $PHASEAGENT_DATALAKE_ROOT/gin if set)")
    sn.add_argument("--number", type=int, required=True, help="1-30")
    sn.add_argument("--limit", type=int, default=20, help="example IDRs to list")
    sn.set_defaults(func=cmd_cluster)
    return p


def main() -> int:
    args = build_parser().parse_args()
    try:
        out = args.func(args)
    except requests.RequestException as exc:
        out = fail("network_error", f"download failed: {exc}")
    except FileNotFoundError as exc:
        out = fail("missing_data", str(exc))
    except OSError as exc:
        out = fail("storage_error", str(exc))
    except (ValueError, RuntimeError) as exc:
        out = fail("invalid_response", str(exc))
    sys.stdout.write(json.dumps(out, ensure_ascii=False, default=str))
    sys.stdout.write("\n")
    return 0 if out.get("ok") else 1


if __name__ == "__main__":
    raise SystemExit(main())
