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
from joblib import Parallel, delayed
from kneed import KneeLocator
from sklearn.cluster import KMeans
from sklearn.linear_model import LinearRegression
from sklearn.metrics import adjusted_rand_score, silhouette_score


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
    parser.add_argument("--model-selection", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--branch-name", required=True)
    parser.add_argument("--length-min", type=int, default=None)
    parser.add_argument("--length-max", type=int, default=None)
    parser.add_argument("--clip-cutoff", type=float, default=3.0)
    parser.add_argument("--candidate-k-min", type=int, default=10)
    parser.add_argument("--tail-min-points", type=int, default=6)
    parser.add_argument("--silhouette-sample-size", type=int, default=5000)
    parser.add_argument("--stability-max-samples", type=int, default=10000)
    parser.add_argument("--prediction-splits", type=int, default=20)
    parser.add_argument("--bootstrap-reps", type=int, default=20)
    parser.add_argument("--gap-ref-count", type=int, default=10)
    parser.add_argument("--n-jobs", type=int, default=12)
    parser.add_argument("--seed", type=int, default=1)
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


def load_inertia_profile(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    inertia_df = (
        df.loc[df["inertia_random_state1"].notna(), ["k", "inertia_random_state1"]]
        .drop_duplicates(subset=["k"])
        .sort_values("k")
        .reset_index(drop=True)
    )
    inertia_df["k"] = inertia_df["k"].astype(int)
    return inertia_df


def run_kneedle(inertia_df: pd.DataFrame) -> dict[float, int | None]:
    results = {}
    k_values = inertia_df["k"].to_numpy(dtype=float)
    inertia_values = inertia_df["inertia_random_state1"].to_numpy(dtype=float)
    for sensitivity in [1.0, 2.0, 3.0]:
        locator = KneeLocator(
            k_values,
            inertia_values,
            curve="convex",
            direction="decreasing",
            S=sensitivity,
        )
        knee = locator.knee
        results[sensitivity] = None if knee is None else int(round(float(knee)))
    return results


def fit_line(x: np.ndarray, y: np.ndarray):
    model = LinearRegression()
    model.fit(x.reshape(-1, 1), y)
    pred = model.predict(x.reshape(-1, 1))
    sse = float(np.sum((y - pred) ** 2))
    rmse = float(np.sqrt(sse / len(y)))
    return model, pred, sse, rmse


def evaluate_tailfit_candidates(
    inertia_df: pd.DataFrame,
    candidate_k_min: int,
    tail_min_points: int,
) -> pd.DataFrame:
    k_values = inertia_df["k"].to_numpy(dtype=int)
    inertia_values = inertia_df["inertia_random_state1"].to_numpy(dtype=float)
    candidate_start = max(candidate_k_min, int(k_values[1]))
    candidate_end = int(k_values[-1]) - tail_min_points + 1
    rows = []
    total_points = len(k_values)
    for k0 in range(candidate_start, candidate_end + 1):
        head_mask = k_values <= k0
        tail_mask = k_values >= k0
        head_x = k_values[head_mask].astype(float)
        head_y = inertia_values[head_mask]
        tail_x = k_values[tail_mask].astype(float)
        tail_y = inertia_values[tail_mask]
        head_model, head_pred, head_sse, _ = fit_line(head_x, head_y)
        tail_model, tail_pred, tail_sse, _ = fit_line(tail_x, tail_y)
        tail_r2 = float(1.0 - np.sum((tail_y - tail_pred) ** 2) / np.sum((tail_y - tail_y.mean()) ** 2))
        segmented_sse = float(head_sse + tail_sse)
        segmented_rmse = float(np.sqrt(segmented_sse / total_points))
        rows.append(
            {
                "k0": int(k0),
                "tail_r2": tail_r2,
                "segmented_sse": segmented_sse,
                "segmented_rmse": segmented_rmse,
                "tail_slope": float(tail_model.coef_[0]),
                "tail_intercept": float(tail_model.intercept_),
                "head_slope": float(head_model.coef_[0]),
            }
        )
    df = pd.DataFrame(rows).sort_values("k0").reset_index(drop=True)
    selected_idx = (
        df.sort_values(["segmented_sse", "tail_r2", "k0"], ascending=[True, False, True]).index[0]
    )
    df["tailfit_selected"] = False
    df.loc[selected_idx, "tailfit_selected"] = True
    return df


def derive_candidate_k_set(kneedle_k: int | None, tailfit_k: int, k_min: int, k_max: int) -> list[int]:
    if kneedle_k is not None and kneedle_k != tailfit_k:
        midpoint = int(round((kneedle_k + tailfit_k) / 2))
        candidates = sorted({tailfit_k, kneedle_k, midpoint})
        while len(candidates) < 3:
            last = candidates[-1] + 1
            if last <= k_max:
                candidates.append(last)
            else:
                break
        return candidates[:3]
    anchor = tailfit_k if kneedle_k is None else kneedle_k
    neighbors = [max(k_min, anchor - 2), anchor, min(k_max, anchor + 2)]
    candidates = sorted(set(neighbors))
    while len(candidates) < 3:
        trial = candidates[-1] + 1
        if trial <= k_max:
            candidates.append(trial)
        else:
            trial = candidates[0] - 1
            if trial >= k_min:
                candidates = [trial] + candidates
            else:
                break
    return sorted(candidates[:3])


def fit_kmeans(data: np.ndarray, k: int, random_state: int = 1) -> KMeans:
    model = KMeans(init="random", n_clusters=k, n_init=10, random_state=random_state)
    model.fit(data)
    return model


def cluster_strength(labels_fit: np.ndarray, labels_pred: np.ndarray) -> float:
    strengths = []
    for cluster_id in np.unique(labels_fit):
        idx = np.flatnonzero(labels_fit == cluster_id)
        n = len(idx)
        if n < 2:
            strengths.append(0.0)
            continue
        pred_counts = np.unique(labels_pred[idx], return_counts=True)[1]
        same_pairs = np.sum(pred_counts * (pred_counts - 1) / 2.0)
        total_pairs = n * (n - 1) / 2.0
        strengths.append(float(same_pairs / total_pairs))
    return float(np.min(strengths))


def prediction_strength_for_k(
    data: np.ndarray,
    k: int,
    n_splits: int,
    seed: int,
) -> tuple[dict[str, float], pd.DataFrame]:
    rng = np.random.default_rng(seed + 2000 * k)
    scores = []
    split_rows = []
    n = len(data)
    for split_id in range(n_splits):
        perm = rng.permutation(n)
        half = n // 2
        idx_a = perm[:half]
        idx_b = perm[half:]
        data_a = data[idx_a]
        data_b = data[idx_b]
        model_a = fit_kmeans(data_a, k, random_state=1)
        model_b = fit_kmeans(data_b, k, random_state=1)
        strength_ab = cluster_strength(model_a.labels_, model_b.predict(data_a))
        strength_ba = cluster_strength(model_b.labels_, model_a.predict(data_b))
        pred_strength = min(strength_ab, strength_ba)
        scores.append(pred_strength)
        split_rows.append(
            {
                "split_id": int(split_id),
                "strength_ab": float(strength_ab),
                "strength_ba": float(strength_ba),
                "prediction_strength_split": float(pred_strength),
            }
        )
    arr = np.asarray(scores, dtype=float)
    return (
        {
            "prediction_strength_mean": float(arr.mean()),
            "prediction_strength_median": float(np.median(arr)),
            "prediction_strength_q05": float(np.quantile(arr, 0.05)),
            "prediction_strength_std": float(arr.std(ddof=0)),
        },
        pd.DataFrame(split_rows),
    )


def bootstrap_ari_for_k(
    data: np.ndarray,
    k: int,
    n_boot: int,
    seed: int,
) -> tuple[dict[str, float], pd.DataFrame]:
    rng = np.random.default_rng(seed + 3000 * k)
    ref_model = fit_kmeans(data, k, random_state=1)
    ref_labels = ref_model.predict(data)
    n = len(data)
    aris = []
    rows = []
    for rep_id in range(n_boot):
        sample_idx = rng.choice(n, size=n, replace=True)
        boot_data = data[sample_idx]
        boot_model = fit_kmeans(boot_data, k, random_state=1)
        boot_labels_full = boot_model.predict(data)
        ari = adjusted_rand_score(ref_labels, boot_labels_full)
        aris.append(ari)
        rows.append({"bootstrap_rep": int(rep_id), "bootstrap_ari": float(ari)})
    arr = np.asarray(aris, dtype=float)
    return (
        {
            "bootstrap_ari_mean": float(arr.mean()),
            "bootstrap_ari_median": float(np.median(arr)),
            "bootstrap_ari_q05": float(np.quantile(arr, 0.05)),
            "bootstrap_ari_std": float(arr.std(ddof=0)),
        },
        pd.DataFrame(rows),
    )


def gap_statistic_for_k(
    data: np.ndarray,
    k: int,
    n_refs: int,
    seed: int,
) -> tuple[dict[str, float], pd.DataFrame]:
    model = fit_kmeans(data, k, random_state=1)
    data_inertia = float(model.inertia_)
    mins = data.min(axis=0)
    maxs = data.max(axis=0)
    rng = np.random.default_rng(seed + 1000 * k)
    ref_inertias = []
    ref_rows = []
    for ref_id in range(n_refs):
        ref = rng.uniform(mins, maxs, size=data.shape)
        ref_model = fit_kmeans(ref, k, random_state=1)
        inertia = float(ref_model.inertia_)
        ref_inertias.append(inertia)
        ref_rows.append(
            {
                "ref_id": int(ref_id),
                "ref_inertia": inertia,
                "log_ref_inertia": float(np.log(inertia)),
            }
        )
    log_ref = np.log(np.asarray(ref_inertias))
    gap = float(log_ref.mean() - np.log(data_inertia))
    sdk = float(log_ref.std(ddof=1) * np.sqrt(1.0 + 1.0 / n_refs))
    return ({"gap_statistic": gap, "gap_sdk": sdk}, pd.DataFrame(ref_rows))


def choose_stability_matrix(matrix: np.ndarray, max_samples: int, seed: int) -> tuple[np.ndarray, int]:
    if len(matrix) <= max_samples:
        return matrix, len(matrix)
    rng = np.random.default_rng(seed)
    idx = np.sort(rng.choice(len(matrix), size=max_samples, replace=False))
    return matrix[idx], len(idx)


def candidate_metrics_for_k(
    k: int,
    full_matrix: np.ndarray,
    stability_matrix: np.ndarray,
    full_df: pd.DataFrame,
    feature_columns: list[str],
    silhouette_sample_size: int,
    prediction_splits: int,
    bootstrap_reps: int,
    gap_ref_count: int,
    seed: int,
    output_dir: Path,
) -> dict[str, float | int]:
    model = fit_kmeans(full_matrix, k, random_state=1)
    labels = model.predict(full_matrix)
    cluster_sizes = pd.Series(labels).value_counts().sort_index()
    sample_size = min(silhouette_sample_size, len(full_matrix))
    silhouette = float(
        silhouette_score(full_matrix, labels, sample_size=sample_size, random_state=1)
    )
    pred_metrics, pred_df = prediction_strength_for_k(stability_matrix, k, prediction_splits, seed)
    ari_metrics, ari_df = bootstrap_ari_for_k(stability_matrix, k, bootstrap_reps, seed)
    gap_metrics, gap_df = gap_statistic_for_k(stability_matrix, k, n_refs=gap_ref_count, seed=seed)

    k_dir = output_dir / f"k{k}"
    k_dir.mkdir(parents=True, exist_ok=True)
    centroids_df = pd.DataFrame(model.cluster_centers_, columns=feature_columns)
    centroids_df.insert(0, "cluster", np.arange(k))
    centroids_df.to_csv(k_dir / "centroids.tsv", sep="\t", index=False)

    assignments_df = full_df[
        ["idr_id", "protein_id", "idr_index", "start", "end", "length", "position_class"]
    ].copy()
    assignments_df["assigned_cluster"] = labels
    assignments_df.to_csv(k_dir / "cluster_assignment.tsv", sep="\t", index=False)
    pred_df.to_csv(k_dir / "prediction_strength_split_scores.tsv", sep="\t", index=False)
    ari_df.to_csv(k_dir / "bootstrap_ari_scores.tsv", sep="\t", index=False)
    gap_df.to_csv(k_dir / "gap_reference_inertias.tsv", sep="\t", index=False)

    return {
        "k": int(k),
        "silhouette_prelim": silhouette,
        "mapped_cluster_count": int(cluster_sizes.size),
        "mapped_min_size": int(cluster_sizes.min()),
        "mapped_median_size": float(cluster_sizes.median()),
        "mapped_max_size": int(cluster_sizes.max()),
        "mapped_clusters_lt_10": int((cluster_sizes < 10).sum()),
        "mapped_clusters_lt_25": int((cluster_sizes < 25).sum()),
        "mapped_clusters_lt_50": int((cluster_sizes < 50).sum()),
        "mapped_clusters_lt_100": int((cluster_sizes < 100).sum()),
        **pred_metrics,
        **ari_metrics,
        **gap_metrics,
    }


def save_candidate_plot(summary_df: pd.DataFrame, output_path: Path) -> None:
    x = np.arange(len(summary_df))
    width = 0.22
    plt.figure(figsize=(8, 5))
    plt.bar(x - width, summary_df["mapped_min_size"], width=width, label="Min")
    plt.bar(x, summary_df["mapped_median_size"], width=width, label="Median")
    plt.bar(x + width, summary_df["mapped_max_size"], width=width, label="Max")
    plt.xticks(x, [f"K={int(k)}" for k in summary_df["k"]])
    plt.ylabel("Cluster size")
    plt.title("Candidate K cluster size comparison")
    plt.legend()
    plt.tight_layout()
    plt.savefig(output_path, dpi=200)
    plt.close()


def write_summary(
    output_path: Path,
    branch_name: str,
    kneedle_results: dict[float, int | None],
    tailfit_df: pd.DataFrame,
    candidate_df: pd.DataFrame,
    preferred_k: int,
    stability_n: int,
    result_scope: str,
) -> None:
    tailfit_row = tailfit_df.loc[tailfit_df["tailfit_selected"]].iloc[0]
    if result_scope == "formal":
        scope_line = "- This is a formal group or panel analysis result; retain species-comparative validation before promoting any K-selection rule to a plant-wide standard."
    else:
        scope_line = "- This is a local Arabidopsis preexperiment result and must not yet be promoted to a plant-wide formal rule."
    lines = [
        "# Stage5 Candidate Summary",
        "",
        f"- Branch: {branch_name}",
        f"- Kneedle elbow (S=1.0): {kneedle_results.get(1.0)}",
        f"- Kneedle elbow (S=2.0): {kneedle_results.get(2.0)}",
        f"- Kneedle elbow (S=3.0): {kneedle_results.get(3.0)}",
        f"- Tail-fit elbow: {int(tailfit_row['k0'])}",
        f"- Stability matrix size used for prediction-strength / bootstrap / gap: {stability_n}",
        f"- Preliminary preferred K: {preferred_k}",
        scope_line,
        "",
        "## Candidate rows",
    ]
    for row in candidate_df.itertuples(index=False):
        lines.append(
            f"- K={row.k}: pred_strength_median={row.prediction_strength_median:.6f}, "
            f"bootstrap_ari_median={row.bootstrap_ari_median:.6f}, "
            f"clusters_lt_50={row.mapped_clusters_lt_50}, min_size={row.mapped_min_size}, "
            f"gap={row.gap_statistic:.6f}, silhouette_prelim={row.silhouette_prelim:.6f}"
        )
    output_path.write_text("\n".join(lines) + "\n")


def write_run_metadata(
    output_path: Path,
    args: argparse.Namespace,
    candidate_ks: list[int],
    stability_n: int,
    kneedle_results: dict[float, int | None],
) -> None:
    payload = {
        "added_item_2026_03_31": True,
        "purpose": "stage05 reviewer-oriented metadata addition",
        "script_name": Path(__file__).name,
        "python_version": sys.version.split()[0],
        "platform": platform.platform(),
        "package_versions": {
            "numpy": safe_version("numpy"),
            "pandas": safe_version("pandas"),
            "matplotlib": safe_version("matplotlib"),
            "scikit-learn": safe_version("scikit-learn"),
            "joblib": safe_version("joblib"),
            "kneed": safe_version("kneed"),
        },
        "input_zsv": str(Path(args.input_zsv).resolve()),
        "feature_manifest": str(Path(args.feature_manifest).resolve()),
        "model_selection": str(Path(args.model_selection).resolve()),
        "output_dir": str(Path(args.output_dir).resolve()),
        "branch_name": args.branch_name,
        "length_min": args.length_min,
        "length_max": args.length_max,
        "clip_cutoff": args.clip_cutoff,
        "candidate_k_min": args.candidate_k_min,
        "tail_min_points": args.tail_min_points,
        "silhouette_sample_size": args.silhouette_sample_size,
        "stability_max_samples": args.stability_max_samples,
        "prediction_splits": args.prediction_splits,
        "bootstrap_reps": args.bootstrap_reps,
        "gap_ref_count": args.gap_ref_count,
        "n_jobs": args.n_jobs,
        "seed": args.seed,
        "result_scope": args.result_scope,
        "candidate_ks": candidate_ks,
        "stability_matrix_size": stability_n,
        "kneedle_results": {str(k): v for k, v in kneedle_results.items()},
        "kmeans_baseline": {
            "init": "random",
            "n_init": 10,
            "random_state": 1,
        },
    }
    output_path.write_text(json.dumps(payload, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")


def main() -> None:
    args = parse_args()
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    feature_columns = load_feature_columns(Path(args.feature_manifest))
    full_df = load_branch_df(
        Path(args.input_zsv),
        feature_columns,
        args.length_min,
        args.length_max,
    )
    full_matrix = clip_matrix(full_df, feature_columns, args.clip_cutoff)
    stability_matrix, stability_n = choose_stability_matrix(
        full_matrix, args.stability_max_samples, args.seed
    )

    inertia_df = load_inertia_profile(Path(args.model_selection))
    kneedle_results = run_kneedle(inertia_df)
    tailfit_df = evaluate_tailfit_candidates(
        inertia_df,
        candidate_k_min=args.candidate_k_min,
        tail_min_points=args.tail_min_points,
    )
    tailfit_df["kneedle_elbow_k"] = kneedle_results.get(1.0)
    tailfit_df.to_csv(output_dir / "elbow_detection.tsv", sep="\t", index=False)

    candidate_ks = derive_candidate_k_set(
        kneedle_results.get(1.0),
        int(tailfit_df.loc[tailfit_df["tailfit_selected"], "k0"].iloc[0]),
        args.candidate_k_min,
        int(inertia_df["k"].max()),
    )
    pd.DataFrame({"branch_name": [args.branch_name] * len(candidate_ks), "candidate_k": candidate_ks}).to_csv(
        output_dir / "candidate_k_list.tsv", sep="\t", index=False
    )

    metrics = Parallel(n_jobs=args.n_jobs)(
        delayed(candidate_metrics_for_k)(
            k,
            full_matrix,
            stability_matrix,
            full_df,
            feature_columns,
            args.silhouette_sample_size,
            args.prediction_splits,
            args.bootstrap_reps,
            args.gap_ref_count,
            args.seed,
            output_dir,
        )
        for k in candidate_ks
    )
    candidate_df = pd.DataFrame(metrics).sort_values("k").reset_index(drop=True)
    candidate_df["preferred_prelim"] = False
    preferred_k = int(
        candidate_df.sort_values(
            [
                "prediction_strength_median",
                "bootstrap_ari_median",
                "mapped_clusters_lt_50",
                "mapped_min_size",
                "k",
            ],
            ascending=[False, False, True, False, True],
        ).iloc[0]["k"]
    )
    candidate_df.loc[candidate_df["k"] == preferred_k, "preferred_prelim"] = True
    candidate_df.to_csv(output_dir / "k_candidate_summary.tsv", sep="\t", index=False)
    write_run_metadata(output_dir / "run_metadata.json", args, candidate_ks, stability_n, kneedle_results)
    save_candidate_plot(candidate_df, output_dir / "k_cluster_size_comparison.png")
    write_summary(
        output_dir / "k_choice_record.md",
        args.branch_name,
        kneedle_results,
        tailfit_df,
        candidate_df,
        preferred_k,
        stability_n,
        args.result_scope,
    )


if __name__ == "__main__":
    main()
