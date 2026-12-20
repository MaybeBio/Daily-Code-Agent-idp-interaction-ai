#!/usr/bin/env python3

from __future__ import annotations

import argparse
import itertools
import json
import math
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd


GO_SOURCES = ["GO_BP", "GO_MF", "GO_CC", "KEGG"]

IFC_SUMMARY_COLUMNS = [
    "ifc_candidate_id",
    "community_n",
    "community_ids",
    "member_n_sum",
    "species_n_union",
    "broad_clade_n_union",
    "fine_clade_n_union",
    "duplicate_burden_mean",
    "centroid_cosine_min",
    "centroid_cosine_mean",
    "centroid_pearson_min",
    "centroid_pearson_mean",
    "go_bp_weighted_jaccard_max",
    "go_bp_weighted_jaccard_mean",
    "go_mf_weighted_jaccard_max",
    "go_mf_weighted_jaccard_mean",
    "go_cc_weighted_jaccard_max",
    "go_cc_weighted_jaccard_mean",
    "kegg_weighted_jaccard_max",
    "kegg_weighted_jaccard_mean",
    "all_source_weighted_jaccard_mean",
]


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(
        description=(
            "Run stage08 C -> IFC merge support: pvclust on species-balanced "
            "community centroids, then GIN and GO/KEGG audit tables."
        )
    )
    ap.add_argument("--ifc-input-dir", required=True, type=Path, help="Directory from prepare_stage08_ifc_merge_inputs_v1.py")
    ap.add_argument("--output-dir", required=True, type=Path, help="Output directory")
    ap.add_argument("--rscript", default="Rscript", help="Rscript executable [default: Rscript]")
    ap.add_argument("--pvclust-r", required=True, type=Path, help="Path to run_stage08_ifc_pvclust.R")
    ap.add_argument("--nboot", type=int, default=1000, help="pvclust bootstrap count [default: 1000]")
    ap.add_argument("--seed", type=int, default=1, help="Random seed [default: 1]")
    ap.add_argument("--au-threshold", type=float, default=0.95, help="AU threshold for supported branches [default: 0.95]")
    ap.add_argument("--pvclust-jobs", type=int, default=1, help="Parallel workers for pvclust bootstrap [default: 1]")
    return ap.parse_args()


def read_centroids(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    if "community_id" not in df.columns:
        raise ValueError(f"{path} is missing community_id")
    feature_cols = [c for c in df.columns if c.startswith("gin_")]
    if not feature_cols:
        raise ValueError(f"{path} has no gin_* columns")
    return df[["community_id", *feature_cols]].copy()


def cosine(a: np.ndarray, b: np.ndarray) -> float:
    denom = float(np.linalg.norm(a) * np.linalg.norm(b))
    if denom == 0:
        return 0.0
    return float(np.dot(a, b) / denom)


def pearson(a: np.ndarray, b: np.ndarray) -> float:
    if np.std(a) == 0 or np.std(b) == 0:
        return 0.0
    return float(np.corrcoef(a, b)[0, 1])


def pairwise_geometry(centroids: pd.DataFrame) -> pd.DataFrame:
    feature_cols = [c for c in centroids.columns if c.startswith("gin_")]
    feature_mat = centroids.set_index("community_id")[feature_cols].astype(float)
    vecs = {idx: feature_mat.loc[idx].to_numpy(dtype=float) for idx in feature_mat.index}
    rows = []
    for a, b in itertools.combinations(vecs, 2):
        rows.append(
            {
                "community_id_a": a,
                "community_id_b": b,
                "centroid_cosine": cosine(vecs[a], vecs[b]),
                "centroid_pearson": pearson(vecs[a], vecs[b]),
            }
        )
    return pd.DataFrame(rows)


def parse_signature(path: Path) -> dict[str, dict[str, dict[str, float]]]:
    sig = pd.read_csv(path, sep="\t")
    required = {"community_id", "source", "top_term", "species_support_n"}
    missing = required - set(sig.columns)
    if missing:
        raise ValueError(f"{path} missing columns: {sorted(missing)}")
    out: dict[str, dict[str, dict[str, float]]] = {}
    for row in sig.itertuples(index=False):
        community = getattr(row, "community_id")
        source = getattr(row, "source")
        term = getattr(row, "top_term")
        weight = getattr(row, "species_support_n")
        if pd.isna(term) or str(term).strip() == "":
            continue
        out.setdefault(community, {}).setdefault(source, {})[str(term)] = float(weight or 0)
    return out


def weighted_jaccard(a: dict[str, float], b: dict[str, float]) -> float:
    keys = set(a) | set(b)
    if not keys:
        return math.nan
    min_sum = sum(min(a.get(k, 0.0), b.get(k, 0.0)) for k in keys)
    max_sum = sum(max(a.get(k, 0.0), b.get(k, 0.0)) for k in keys)
    if max_sum == 0:
        return math.nan
    return float(min_sum / max_sum)


def pairwise_function(sig: dict[str, dict[str, dict[str, float]]], community_ids: list[str]) -> pd.DataFrame:
    rows = []
    for a, b in itertools.combinations(community_ids, 2):
        row = {"community_id_a": a, "community_id_b": b}
        vals = []
        for source in GO_SOURCES:
            value = weighted_jaccard(sig.get(a, {}).get(source, {}), sig.get(b, {}).get(source, {}))
            row[f"{source.lower()}_weighted_jaccard"] = value
            if not math.isnan(value):
                vals.append(value)
        row["all_source_weighted_jaccard_mean"] = float(np.mean(vals)) if vals else math.nan
        rows.append(row)
    return pd.DataFrame(rows)


def summarize_branch(
    branch_id: str,
    community_ids: list[str],
    geom: pd.DataFrame,
    func: pd.DataFrame,
    candidates: pd.DataFrame,
) -> dict[str, object]:
    pairs = {tuple(sorted((a, b))) for a, b in itertools.combinations(community_ids, 2)}

    def subset_pairs(df: pd.DataFrame) -> pd.DataFrame:
        if df.empty:
            return df
        keys = df.apply(lambda r: tuple(sorted((r["community_id_a"], r["community_id_b"]))), axis=1)
        return df.loc[keys.isin(pairs)].copy()

    geom_sub = subset_pairs(geom)
    func_sub = subset_pairs(func)
    cand_sub = candidates.loc[candidates["community_id"].isin(community_ids)].copy()

    out: dict[str, object] = {
        "ifc_candidate_id": branch_id,
        "community_n": len(community_ids),
        "community_ids": ",".join(community_ids),
        "member_n_sum": int(cand_sub.get("member_n", pd.Series(dtype=float)).fillna(0).sum()),
        "species_n_union": len(set(",".join(cand_sub.get("species_ids", pd.Series(dtype=str)).fillna("")).split(",")) - {""}),
        "broad_clade_n_union": len(set(",".join(cand_sub.get("broad_clades", pd.Series(dtype=str)).fillna("")).split(",")) - {""}),
        "fine_clade_n_union": len(set(",".join(cand_sub.get("fine_clades", pd.Series(dtype=str)).fillna("")).split(",")) - {""}),
        "duplicate_burden_mean": float(cand_sub.get("duplicate_burden", pd.Series(dtype=float)).fillna(0).mean()) if not cand_sub.empty else math.nan,
    }
    for col in ["centroid_cosine", "centroid_pearson"]:
        out[f"{col}_min"] = float(geom_sub[col].min()) if not geom_sub.empty else math.nan
        out[f"{col}_mean"] = float(geom_sub[col].mean()) if not geom_sub.empty else math.nan
    for source in GO_SOURCES:
        col = f"{source.lower()}_weighted_jaccard"
        out[f"{col}_max"] = float(func_sub[col].max()) if not func_sub.empty and col in func_sub.columns else math.nan
        out[f"{col}_mean"] = float(func_sub[col].mean()) if not func_sub.empty and col in func_sub.columns else math.nan
    out["all_source_weighted_jaccard_mean"] = (
        float(func_sub["all_source_weighted_jaccard_mean"].mean())
        if not func_sub.empty and "all_source_weighted_jaccard_mean" in func_sub.columns
        else math.nan
    )
    return out


def run_pvclust(args: argparse.Namespace, centroid_path: Path, outdir: Path) -> None:
    cmd = [
        args.rscript,
        str(args.pvclust_r),
        "--centroid-tsv",
        str(centroid_path),
        "--output-dir",
        str(outdir),
        "--nboot",
        str(args.nboot),
        "--seed",
        str(args.seed),
        "--au-threshold",
        str(args.au_threshold),
        "--parallel-jobs",
        str(max(1, int(args.pvclust_jobs))),
    ]
    subprocess.run(cmd, check=True)


def main() -> None:
    args = parse_args()
    outdir = args.output_dir
    outdir.mkdir(parents=True, exist_ok=True)

    candidate_path = args.ifc_input_dir / "ifc_candidate_communities.tsv"
    centroid_path = args.ifc_input_dir / "community_species_balanced_centroids.tsv"
    signature_path = args.ifc_input_dir / "community_go_signature.tsv"

    candidates = pd.read_csv(candidate_path, sep="\t")
    centroids = read_centroids(centroid_path)
    community_ids = centroids["community_id"].tolist()

    pv_outdir = outdir / "pvclust"
    run_pvclust(args, centroid_path, pv_outdir)

    geom = pairwise_geometry(centroids)
    func = pairwise_function(parse_signature(signature_path), community_ids)
    geom.to_csv(outdir / "community_pairwise_geometry.tsv", sep="\t", index=False)
    func.to_csv(outdir / "community_pairwise_function_similarity.tsv", sep="\t", index=False)

    branches = pd.read_csv(pv_outdir / "pvclust_supported_branches.tsv", sep="\t")
    summaries = []
    if not branches.empty:
        for row in branches.itertuples(index=False):
            ids = [x for x in str(row.community_ids).split(",") if x]
            if len(ids) < 2:
                continue
            summaries.append(summarize_branch(row.pv_branch_id, ids, geom, func, candidates))
    pd.DataFrame(summaries, columns=IFC_SUMMARY_COLUMNS).to_csv(
        outdir / "ifc_merge_candidate_summary.tsv",
        sep="\t",
        index=False,
    )

    metadata = pd.DataFrame(
        [
            {"key": "ifc_input_dir", "value": str(args.ifc_input_dir)},
            {"key": "pvclust_r", "value": str(args.pvclust_r)},
            {"key": "nboot", "value": args.nboot},
            {"key": "seed", "value": args.seed},
            {"key": "au_threshold", "value": args.au_threshold},
            {"key": "pvclust_jobs", "value": max(1, int(args.pvclust_jobs))},
            {"key": "community_n", "value": len(community_ids)},
        ]
    )
    metadata.to_csv(outdir / "ifc_merge_run_metadata.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
