#!/usr/bin/env python3

from __future__ import annotations

import argparse
import json
import platform
import sys
from importlib import metadata
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist


def safe_version(pkg_name: str) -> str:
    try:
        return metadata.version(pkg_name)
    except metadata.PackageNotFoundError:
        return "NA"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-zsv", required=True)
    parser.add_argument("--feature-manifest", required=True)
    parser.add_argument("--centroids", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--branch-name", required=True)
    parser.add_argument("--clip-cutoff", type=float, default=3.0)
    parser.add_argument("--human-terminus-window", type=int, default=10)
    parser.add_argument("--representatives-per-cluster", type=int, default=10)
    return parser.parse_args()


def load_feature_columns(path: Path) -> list[str]:
    manifest = pd.read_csv(path, sep="\t").sort_values("feature_order")
    return manifest["feature"].tolist()


def load_ok_df(zsv_path: Path, feature_columns: list[str]) -> pd.DataFrame:
    df = pd.read_csv(zsv_path, sep="\t")
    df = df[df["status"].eq("ok")].copy().reset_index(drop=True)
    cols = [col for col in df.columns if col not in feature_columns] + feature_columns
    return df.loc[:, cols]


def clip_matrix(df: pd.DataFrame, feature_columns: list[str], cutoff: float) -> np.ndarray:
    matrix = df[feature_columns].to_numpy(dtype=float)
    return np.clip(matrix, -cutoff, cutoff)


def normalize_gene_id(series: pd.Series) -> pd.Series:
    return series.astype(str).str.replace(r"\.\d+$", "", regex=True)


def derive_gene_id(full_df: pd.DataFrame) -> tuple[pd.Series, pd.Series]:
    if "gene_id" in full_df.columns:
        explicit = full_df["gene_id"].fillna("").astype(str)
        keep = explicit.str.strip() != ""
        derived = normalize_gene_id(full_df["protein_id"])
        gene_id = explicit.where(keep, derived)
        source = pd.Series(
            np.where(keep, "explicit_from_input", "derived_from_protein_id"),
            index=full_df.index,
            dtype="object",
        )
        return normalize_gene_id(gene_id), source
    gene_id = normalize_gene_id(full_df["protein_id"])
    source = pd.Series("derived_from_protein_id", index=full_df.index, dtype="object")
    return gene_id, source


def derive_position_class_human10(df: pd.DataFrame, window: int) -> pd.Series:
    near_n = df["start"] < window
    near_c = df["end"] > (df["full_protein_length"] - window)
    labels = np.where(
        near_n & near_c,
        "IDR",
        np.where(
            near_n,
            "N-terminal IDR",
            np.where(near_c, "C-terminal IDR", "Linker IDR"),
        ),
    )
    return pd.Series(labels, index=df.index, dtype="object")


def compute_mapping(
    matrix: np.ndarray,
    centroids: np.ndarray,
    cluster_labels: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    dist_mat = cdist(matrix, centroids, metric="sqeuclidean")
    order = np.argsort(dist_mat, axis=1)
    nearest_idx = order[:, 0]
    second_idx = order[:, 1]
    d_intra = dist_mat[np.arange(len(dist_mat)), nearest_idx]
    d_inter_min = dist_mat[np.arange(len(dist_mat)), second_idx]
    d_min = d_inter_min - d_intra
    assigned_cluster = cluster_labels[nearest_idx]
    return assigned_cluster, d_intra, d_inter_min, d_min


def build_assignment_df(
    full_df: pd.DataFrame,
    assigned_cluster: np.ndarray,
    d_intra: np.ndarray,
    d_inter_min: np.ndarray,
    d_min: np.ndarray,
    branch_name: str,
    human_terminus_window: int,
) -> pd.DataFrame:
    gene_id, gene_id_source = derive_gene_id(full_df)
    out = full_df[
        [
            "panel_id",
            "display_name",
            "scientific_label",
            "protein_id",
            "idr_id",
            "idr_index",
            "start",
            "end",
            "length",
            "sequence",
            "full_protein_length",
            "position_class",
            "source_db",
            "source_release",
            "download_date",
            "predictor_version",
            "predictor_output_mode",
            "predictor_raw_feature",
            "segmentation_rule",
        ]
    ].copy()
    out["gene_id"] = gene_id
    out["gene_id_source"] = gene_id_source
    out["branch_name"] = branch_name
    out["position_class_human10"] = derive_position_class_human10(out, human_terminus_window)
    out["assigned_cluster"] = assigned_cluster.astype(int)
    out["nearest_centroid_sqdist"] = d_intra
    out["d_inter_min_sqdist"] = d_inter_min
    out["d_min"] = d_min
    out["second_nearest_centroid_sqdist"] = d_inter_min
    out["d_min_sqdist"] = d_min
    out["nearest_centroid_euclid"] = np.sqrt(d_intra)
    out["second_nearest_centroid_euclid"] = np.sqrt(d_inter_min)
    out["d_min_euclid"] = np.sqrt(d_inter_min) - np.sqrt(d_intra)
    out["d_min_ge_1_5"] = out["d_min"] >= 1.5

    non_linker = out["position_class_human10"] != "Linker IDR"
    out["stage7_no_length_gate_keep"] = True
    out["stage7_nonlinker35_linker45_keep"] = np.where(non_linker, out["length"] >= 35, out["length"] >= 45)
    out["stage7_nonlinker30_linker40_keep"] = np.where(non_linker, out["length"] >= 30, out["length"] >= 40)
    out["stage7_nonlinker20_linker50_keep"] = np.where(non_linker, out["length"] >= 20, out["length"] >= 50)
    out["humanstyle_50_70_keep"] = np.where(non_linker, out["length"] >= 50, out["length"] >= 70)
    out["stage7_no_length_dmin15_keep"] = out["stage7_no_length_gate_keep"] & out["d_min_ge_1_5"]
    out["stage7_nonlinker35_linker45_dmin15_keep"] = out["stage7_nonlinker35_linker45_keep"] & out["d_min_ge_1_5"]
    out["stage7_nonlinker30_linker40_dmin15_keep"] = out["stage7_nonlinker30_linker40_keep"] & out["d_min_ge_1_5"]
    out["stage7_nonlinker20_linker50_dmin15_keep"] = out["stage7_nonlinker20_linker50_keep"] & out["d_min_ge_1_5"]
    out["humanstyle_strong_mapping_keep"] = out["humanstyle_50_70_keep"] & out["d_min_ge_1_5"]
    out["humanstyle_mapping_label"] = np.where(
        out["humanstyle_strong_mapping_keep"],
        "humanstyle_strong_mapping_candidate",
        np.where(out["humanstyle_50_70_keep"], "humanstyle_length_only_candidate", "full_map_only"),
    )
    return out


def summarize_mapping(assign_df: pd.DataFrame, output_dir: Path) -> None:
    cluster_counts = assign_df["assigned_cluster"].value_counts().sort_index()
    cluster_summary = (
        assign_df.groupby("assigned_cluster", as_index=False)
        .agg(
            idr_count=("idr_id", "count"),
            protein_count=("protein_id", "nunique"),
            gene_count=("gene_id", "nunique"),
            d_min_median=("d_min", "median"),
            d_min_mean=("d_min", "mean"),
            d_min_q05=("d_min", lambda s: float(np.quantile(s, 0.05))),
            d_min_q95=("d_min", lambda s: float(np.quantile(s, 0.95))),
            d_min_ge_1_5_n=("d_min_ge_1_5", "sum"),
            humanstyle_keep_n=("humanstyle_strong_mapping_keep", "sum"),
        )
        .sort_values("assigned_cluster")
        .reset_index(drop=True)
    )
    cluster_summary["idr_fraction"] = cluster_summary["idr_count"] / len(assign_df)
    cluster_summary.to_csv(output_dir / "cluster_summary.tsv", sep="\t", index=False)

    qc = pd.DataFrame(
        [
            {
                "row_count": int(len(assign_df)),
                "cluster_count": int(cluster_counts.size),
                "distance_metric_primary": "sqeuclidean",
                "d_min_definition": "second_nearest_sqdist_minus_nearest_sqdist",
                "d_min_min": float(assign_df["d_min"].min()),
                "d_min_median": float(assign_df["d_min"].median()),
                "d_min_mean": float(assign_df["d_min"].mean()),
                "d_min_q05": float(np.quantile(assign_df["d_min"], 0.05)),
                "d_min_q95": float(np.quantile(assign_df["d_min"], 0.95)),
                "d_min_ge_1_5_n": int(assign_df["d_min_ge_1_5"].sum()),
                "d_min_ge_1_5_fraction": float(assign_df["d_min_ge_1_5"].mean()),
                "stage7_no_length_dmin15_keep_n": int(assign_df["stage7_no_length_dmin15_keep"].sum()),
                "stage7_no_length_dmin15_keep_fraction": float(assign_df["stage7_no_length_dmin15_keep"].mean()),
                "stage7_nonlinker35_linker45_dmin15_keep_n": int(assign_df["stage7_nonlinker35_linker45_dmin15_keep"].sum()),
                "stage7_nonlinker35_linker45_dmin15_keep_fraction": float(assign_df["stage7_nonlinker35_linker45_dmin15_keep"].mean()),
                "stage7_nonlinker30_linker40_dmin15_keep_n": int(assign_df["stage7_nonlinker30_linker40_dmin15_keep"].sum()),
                "stage7_nonlinker30_linker40_dmin15_keep_fraction": float(assign_df["stage7_nonlinker30_linker40_dmin15_keep"].mean()),
                "stage7_nonlinker20_linker50_dmin15_keep_n": int(assign_df["stage7_nonlinker20_linker50_dmin15_keep"].sum()),
                "stage7_nonlinker20_linker50_dmin15_keep_fraction": float(assign_df["stage7_nonlinker20_linker50_dmin15_keep"].mean()),
                "humanstyle_50_70_keep_n": int(assign_df["humanstyle_50_70_keep"].sum()),
                "humanstyle_50_70_keep_fraction": float(assign_df["humanstyle_50_70_keep"].mean()),
                "humanstyle_strong_mapping_keep_n": int(assign_df["humanstyle_strong_mapping_keep"].sum()),
                "humanstyle_strong_mapping_keep_fraction": float(assign_df["humanstyle_strong_mapping_keep"].mean()),
            }
        ]
    )
    qc.to_csv(output_dir / "mapping_qc_summary.tsv", sep="\t", index=False)

    human10_summary = (
        assign_df.groupby("position_class_human10", as_index=False)
        .agg(
            idr_count=("idr_id", "count"),
            d_min_median=("d_min", "median"),
            d_min_ge_1_5_n=("d_min_ge_1_5", "sum"),
            stage7_nonlinker35_linker45_dmin15_keep_n=("stage7_nonlinker35_linker45_dmin15_keep", "sum"),
            stage7_nonlinker30_linker40_dmin15_keep_n=("stage7_nonlinker30_linker40_dmin15_keep", "sum"),
            stage7_nonlinker20_linker50_dmin15_keep_n=("stage7_nonlinker20_linker50_dmin15_keep", "sum"),
            humanstyle_keep_n=("humanstyle_strong_mapping_keep", "sum"),
        )
        .sort_values("idr_count", ascending=False)
        .reset_index(drop=True)
    )
    human10_summary["idr_fraction"] = human10_summary["idr_count"] / len(assign_df)
    human10_summary.to_csv(output_dir / "position_class_human10_summary.tsv", sep="\t", index=False)


def save_representatives(assign_df: pd.DataFrame, n: int, output_dir: Path) -> None:
    rep = (
        assign_df.sort_values(
            ["assigned_cluster", "d_min", "length", "idr_id"],
            ascending=[True, False, False, True],
        )
        .groupby("assigned_cluster", as_index=False, group_keys=False)
        .head(n)
        .reset_index(drop=True)
    )
    rep.to_csv(output_dir / "representative_idrs_per_cluster.tsv", sep="\t", index=False)


def save_plots(assign_df: pd.DataFrame, output_dir: Path) -> None:
    plot_dir = output_dir / "plots"
    plot_dir.mkdir(parents=True, exist_ok=True)

    plt.figure(figsize=(8, 5))
    plt.hist(assign_df["d_min"], bins=80, color="#355c7d", alpha=0.9)
    plt.axvline(1.5, color="#c0392b", linestyle="--", linewidth=1.5)
    plt.xlabel("d_min")
    plt.ylabel("IDR count")
    plt.title("d_min distribution")
    plt.tight_layout()
    plt.savefig(plot_dir / "dmin_histogram.png", dpi=200)
    plt.close()

    cluster_counts = assign_df["assigned_cluster"].value_counts().sort_index()
    plt.figure(figsize=(10, 5))
    plt.bar(cluster_counts.index.astype(str), cluster_counts.values, color="#4f8a8b")
    plt.xlabel("Cluster")
    plt.ylabel("IDR count")
    plt.title("Cluster size distribution")
    plt.tight_layout()
    plt.savefig(plot_dir / "cluster_size_distribution.png", dpi=200)
    plt.close()


def write_run_metadata(output_path: Path, args: argparse.Namespace, feature_columns: list[str]) -> None:
    payload = {
        "added_item_2026_03_31": True,
        "purpose": "stage06 reviewer-oriented metadata addition",
        "script_name": Path(__file__).name,
        "python_version": sys.version.split()[0],
        "platform": platform.platform(),
        "package_versions": {
            "numpy": safe_version("numpy"),
            "pandas": safe_version("pandas"),
            "matplotlib": safe_version("matplotlib"),
            "scipy": safe_version("scipy"),
        },
        "input_zsv": str(Path(args.input_zsv).resolve()),
        "feature_manifest": str(Path(args.feature_manifest).resolve()),
        "centroids": str(Path(args.centroids).resolve()),
        "output_dir": str(Path(args.output_dir).resolve()),
        "branch_name": args.branch_name,
        "clip_cutoff": args.clip_cutoff,
        "human_terminus_window": args.human_terminus_window,
        "representatives_per_cluster": args.representatives_per_cluster,
        "feature_count": len(feature_columns),
        "distance_metric_primary": "sqeuclidean",
        "d_min_definition": "second_nearest_sqdist_minus_nearest_sqdist",
    }
    output_path.write_text(json.dumps(payload, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")


def main() -> None:
    args = parse_args()
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    feature_columns = load_feature_columns(Path(args.feature_manifest))
    full_df = load_ok_df(Path(args.input_zsv), feature_columns)
    matrix = clip_matrix(full_df, feature_columns, args.clip_cutoff)

    centroids_df = pd.read_csv(args.centroids, sep="\t")
    cluster_labels = centroids_df["cluster"].to_numpy(dtype=int)
    centroids = centroids_df[feature_columns].to_numpy(dtype=float)

    assigned_cluster, d_intra, d_inter_min, d_min = compute_mapping(
        matrix=matrix,
        centroids=centroids,
        cluster_labels=cluster_labels,
    )
    assign_df = build_assignment_df(
        full_df=full_df,
        assigned_cluster=assigned_cluster,
        d_intra=d_intra,
        d_inter_min=d_inter_min,
        d_min=d_min,
        branch_name=args.branch_name,
        human_terminus_window=args.human_terminus_window,
    )
    assign_df.to_csv(output_dir / "all_idr_cluster_assignment.tsv", sep="\t", index=False)
    write_run_metadata(output_dir / "run_metadata.json", args, feature_columns)

    summarize_mapping(assign_df, output_dir)
    save_representatives(assign_df, args.representatives_per_cluster, output_dir)
    save_plots(assign_df, output_dir)


if __name__ == "__main__":
    main()
