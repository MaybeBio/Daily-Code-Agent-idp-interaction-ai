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
from sklearn.cluster import KMeans
from sklearn.metrics import (
    calinski_harabasz_score,
    davies_bouldin_score,
    silhouette_score,
)


SOURCE_RANDOM_STATES = [1, 11, 21, 31, 41]


def safe_version(pkg_name: str) -> str:
    try:
        return metadata.version(pkg_name)
    except metadata.PackageNotFoundError:
        return "NA"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-zsv", required=True)
    parser.add_argument("--feature-manifest", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--branch-name", required=True)
    parser.add_argument("--length-min", type=int, default=None)
    parser.add_argument("--length-max", type=int, default=None)
    parser.add_argument("--clip-cutoff", type=float, default=3.0)
    parser.add_argument("--elbow-k-max", type=int, default=49)
    parser.add_argument("--metric-k-min", type=int, default=10)
    parser.add_argument("--metric-k-max", type=int, default=99)
    parser.add_argument("--silhouette-sample-size", type=int, default=5000)
    parser.add_argument(
        "--result-scope",
        choices=["preexperiment", "formal"],
        default="preexperiment",
    )
    return parser.parse_args()


def load_feature_columns(path: Path) -> list[str]:
    manifest = pd.read_csv(path, sep="\t").sort_values("feature_order")
    return manifest["feature"].tolist()


def load_branch_df(
    zsv_path: Path,
    feature_columns: list[str],
    length_min: int | None,
    length_max: int | None,
) -> pd.DataFrame:
    df = pd.read_csv(zsv_path, sep="\t")
    keep = df["status"].eq("ok")
    if length_min is not None:
        keep &= df["length"] >= length_min
    if length_max is not None:
        keep &= df["length"] <= length_max
    cols = [col for col in df.columns if col not in feature_columns] + feature_columns
    return df.loc[keep, cols].reset_index(drop=True)


def clip_matrix(df: pd.DataFrame, feature_columns: list[str], cutoff: float) -> np.ndarray:
    matrix = df[feature_columns].to_numpy(dtype=float)
    return np.clip(matrix, -cutoff, cutoff)


def summarize_branch(
    df: pd.DataFrame,
    branch_name: str,
    cutoff: float,
    silhouette_sample_size: int,
    feature_count: int,
    result_scope: str,
) -> pd.DataFrame:
    summary = pd.DataFrame(
        [
            {
                "branch_name": branch_name,
                "row_count": int(len(df)),
                "length_min": int(df["length"].min()),
                "length_median": float(df["length"].median()),
                "length_max": int(df["length"].max()),
                "clip_cutoff": cutoff,
                "feature_count": int(feature_count),
                "kmeans_random_states": ",".join(str(x) for x in SOURCE_RANDOM_STATES),
                "silhouette_sample_size": int(min(silhouette_sample_size, len(df))),
                "result_scope": result_scope,
            }
        ]
    )
    return summary


def compute_elbow_profile(matrix: np.ndarray, k_max: int) -> pd.DataFrame:
    rows: list[dict[str, float]] = []
    for k in range(1, k_max + 1):
        model = KMeans(init="random", n_clusters=k, n_init=10, random_state=1)
        model.fit(matrix)
        rows.append({"k": k, "inertia_random_state1": float(model.inertia_)})
    elbow_df = pd.DataFrame(rows)
    elbow_df["inertia_drop_from_previous"] = (
        elbow_df["inertia_random_state1"].shift(1) - elbow_df["inertia_random_state1"]
    )
    return elbow_df


def compute_metric_profile(
    matrix: np.ndarray,
    k_min: int,
    k_max: int,
    silhouette_sample_size: int,
) -> pd.DataFrame:
    rows: list[dict[str, float | int | str]] = []
    sample_size = min(silhouette_sample_size, len(matrix))
    for k in range(k_min, k_max + 1):
        row: dict[str, float | int | str] = {
            "k": k,
            "random_states": ",".join(str(x) for x in SOURCE_RANDOM_STATES),
            "silhouette_sample_size": sample_size,
        }
        sil_values = []
        ch_values = []
        db_values = []
        for random_state in SOURCE_RANDOM_STATES:
            model = KMeans(init="random", n_clusters=k, n_init=10, random_state=random_state)
            labels = model.fit_predict(matrix)
            sil = silhouette_score(
                matrix,
                labels,
                sample_size=sample_size,
                random_state=random_state,
            )
            ch = calinski_harabasz_score(matrix, labels)
            db = davies_bouldin_score(matrix, labels)
            sil_values.append(float(sil))
            ch_values.append(float(ch))
            db_values.append(float(db))
            row[f"silhouette_rs_{random_state}"] = float(sil)
        row["silhouette_mean"] = float(np.mean(sil_values))
        row["silhouette_std"] = float(np.std(sil_values, ddof=0))
        row["calinski_harabasz_mean"] = float(np.mean(ch_values))
        row["calinski_harabasz_std"] = float(np.std(ch_values, ddof=0))
        row["davies_bouldin_mean"] = float(np.mean(db_values))
        row["davies_bouldin_std"] = float(np.std(db_values, ddof=0))
        rows.append(row)
    return pd.DataFrame(rows)


def save_plots(metric_df: pd.DataFrame, elbow_df: pd.DataFrame, output_dir: Path) -> None:
    plot_dir = output_dir / "plots"
    plot_dir.mkdir(parents=True, exist_ok=True)

    plt.figure(figsize=(8, 5))
    plt.plot(elbow_df["k"], elbow_df["inertia_random_state1"], marker="o", color="black")
    plt.xlabel("K")
    plt.ylabel("Inertia (random_state=1)")
    plt.title("Elbow profile")
    plt.tight_layout()
    plt.savefig(plot_dir / "elbow_plot.png", dpi=200)
    plt.close()

    plt.figure(figsize=(8, 5))
    for random_state in SOURCE_RANDOM_STATES:
        plt.plot(
            metric_df["k"],
            metric_df[f"silhouette_rs_{random_state}"],
            linewidth=1,
            alpha=0.5,
            label=f"rs={random_state}",
        )
    plt.plot(metric_df["k"], metric_df["silhouette_mean"], color="black", linewidth=2, label="mean")
    plt.xlabel("K")
    plt.ylabel("Silhouette")
    plt.title("Silhouette vs K")
    plt.legend(ncol=3, fontsize=8)
    plt.tight_layout()
    plt.savefig(plot_dir / "silhouette_vs_k.png", dpi=200)
    plt.close()

    plt.figure(figsize=(8, 5))
    plt.plot(metric_df["k"], metric_df["calinski_harabasz_mean"], marker="o", label="CH")
    plt.plot(metric_df["k"], metric_df["davies_bouldin_mean"], marker="o", label="DB")
    plt.xlabel("K")
    plt.ylabel("Score")
    plt.title("CH / DB vs K")
    plt.legend()
    plt.tight_layout()
    plt.savefig(plot_dir / "ch_db_vs_k.png", dpi=200)
    plt.close()


def write_summary(
    output_path: Path,
    branch_name: str,
    row_count: int,
    length_min: int,
    length_median: float,
    length_max: int,
    silhouette_sample_size: int,
    result_scope: str,
) -> None:
    if result_scope == "formal":
        scope_line = "- This is a formal group or panel analysis summary; use species-comparative validation before promoting any rule to a plant-wide standard."
    else:
        scope_line = "- This is a local Arabidopsis preexperiment summary, not yet a plant-wide formal rule."
    lines = [
        "# Stage4 Branch Input Summary",
        "",
        f"- Branch: {branch_name}",
        f"- Row count: {row_count}",
        f"- Length range: min {length_min}, median {length_median:.1f}, max {length_max}",
        "- 90D vectors are clipped to [-3, 3] before clustering, following the source-style baseline.",
        f"- Silhouette is evaluated with sklearn `sample_size={silhouette_sample_size}` for computational tractability.",
        scope_line,
    ]
    output_path.write_text("\n".join(lines) + "\n")


def write_run_metadata(
    output_path: Path,
    args: argparse.Namespace,
    feature_columns: list[str],
    row_count: int,
) -> None:
    payload = {
        "added_item_2026_03_31": True,
        "purpose": "stage04 reviewer-oriented metadata addition",
        "script_name": Path(__file__).name,
        "python_version": sys.version.split()[0],
        "platform": platform.platform(),
        "package_versions": {
            "numpy": safe_version("numpy"),
            "pandas": safe_version("pandas"),
            "matplotlib": safe_version("matplotlib"),
            "scikit-learn": safe_version("scikit-learn"),
        },
        "input_zsv": str(Path(args.input_zsv).resolve()),
        "feature_manifest": str(Path(args.feature_manifest).resolve()),
        "output_dir": str(Path(args.output_dir).resolve()),
        "branch_name": args.branch_name,
        "length_min": args.length_min,
        "length_max": args.length_max,
        "clip_cutoff": args.clip_cutoff,
        "elbow_k_max": args.elbow_k_max,
        "metric_k_min": args.metric_k_min,
        "metric_k_max": args.metric_k_max,
        "silhouette_sample_size": args.silhouette_sample_size,
        "result_scope": args.result_scope,
        "feature_count": len(feature_columns),
        "row_count": row_count,
        "kmeans_baseline": {
            "init": "random",
            "n_init": 10,
            "random_state": 1,
        },
        "silhouette_random_states": SOURCE_RANDOM_STATES,
    }
    output_path.write_text(json.dumps(payload, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")


def main() -> None:
    args = parse_args()
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    feature_columns = load_feature_columns(Path(args.feature_manifest))
    df = load_branch_df(
        Path(args.input_zsv),
        feature_columns,
        args.length_min,
        args.length_max,
    )
    matrix = clip_matrix(df, feature_columns, args.clip_cutoff)

    summary_df = summarize_branch(
        df,
        args.branch_name,
        args.clip_cutoff,
        args.silhouette_sample_size,
        len(feature_columns),
        args.result_scope,
    )
    summary_df.to_csv(output_dir / "branch_input_summary.tsv", sep="\t", index=False)
    write_run_metadata(output_dir / "run_metadata.json", args, feature_columns, int(len(df)))
    write_summary(
        output_dir / "branch_input_summary.md",
        args.branch_name,
        int(len(df)),
        int(df["length"].min()),
        float(df["length"].median()),
        int(df["length"].max()),
        int(min(args.silhouette_sample_size, len(df))),
        args.result_scope,
    )

    elbow_df = compute_elbow_profile(matrix, args.elbow_k_max)
    elbow_df.to_csv(output_dir / "elbow_profile.tsv", sep="\t", index=False)
    metric_df = compute_metric_profile(
        matrix,
        args.metric_k_min,
        args.metric_k_max,
        args.silhouette_sample_size,
    )
    cluster_model_df = metric_df.merge(elbow_df, on="k", how="left")
    cluster_model_df.to_csv(output_dir / "cluster_model_selection.tsv", sep="\t", index=False)
    save_plots(metric_df, elbow_df, output_dir)


if __name__ == "__main__":
    main()
