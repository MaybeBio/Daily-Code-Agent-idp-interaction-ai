#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans

from run_branch_kmeans_profiles import clip_matrix, load_feature_columns


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser()
    ap.add_argument("--project-root", required=True, type=Path)
    ap.add_argument("--stage4-root", required=True, type=Path)
    ap.add_argument("--branch-name", choices=["all_main", "relaxed_70_300"], default=None)
    return ap.parse_args()


def branch_length_window(branch_name: str) -> tuple[int | None, int | None]:
    if branch_name == "all_main":
        return None, None
    if branch_name == "relaxed_70_300":
        return 70, 300
    raise ValueError(f"unsupported branch: {branch_name}")


def load_branch_matrix(
    zsv_path: Path,
    feature_manifest: Path,
    branch_name: str,
    clip_cutoff: float,
) -> tuple[pd.DataFrame, list[str]]:
    feature_columns = load_feature_columns(feature_manifest)
    df = pd.read_csv(zsv_path, sep="\t")
    keep = df["status"].eq("ok")
    length_min, length_max = branch_length_window(branch_name)
    if length_min is not None:
        keep &= df["length"] >= length_min
    if length_max is not None:
        keep &= df["length"] <= length_max
    branch_df = df.loc[keep].reset_index(drop=True)
    matrix = clip_matrix(branch_df, feature_columns, clip_cutoff)
    return pd.DataFrame(matrix, columns=feature_columns), feature_columns


def infer_stage3_paths(project_root: Path, species: str) -> tuple[Path, Path]:
    stage3_table = project_root / "result" / "species" / "stage3_90d" / species / "tables" / "all_idrs_w_zscores.tsv.gz"
    feature_manifest = project_root / "result" / "species" / "stage3_90d" / species / "tables" / "feature_manifest.tsv"
    if not stage3_table.exists():
        raise FileNotFoundError(stage3_table)
    if not feature_manifest.exists():
        raise FileNotFoundError(feature_manifest)
    return stage3_table, feature_manifest


def compute_missing_elbow_rows(matrix: np.ndarray, missing_ks: list[int]) -> pd.DataFrame:
    rows: list[dict[str, float]] = []
    previous_inertia: float | None = None
    for k in missing_ks:
        model = KMeans(init="random", n_clusters=k, n_init=10, random_state=1)
        model.fit(matrix)
        inertia = float(model.inertia_)
        row = {"k": k, "inertia_random_state1": inertia, "inertia_drop_from_previous": pd.NA}
        if previous_inertia is not None:
            row["inertia_drop_from_previous"] = previous_inertia - inertia
        previous_inertia = inertia
        rows.append(row)
    return pd.DataFrame(rows)


def main() -> None:
    args = parse_args()
    stage4_dirs = sorted(args.stage4_root.glob("*/*/*"))
    written = 0
    skipped = 0

    for branch_dir in stage4_dirs:
        if not branch_dir.is_dir():
            continue
        panel = branch_dir.parents[1].name
        species = branch_dir.parents[0].name
        branch_name = branch_dir.name
        if args.branch_name is not None and branch_name != args.branch_name:
            continue
        cluster_model = branch_dir / "cluster_model_selection.tsv"
        if not cluster_model.exists():
            continue
        elbow_profile = branch_dir / "elbow_profile.tsv"
        if elbow_profile.exists():
            skipped += 1
            continue

        stage3_table, feature_manifest = infer_stage3_paths(args.project_root, species)
        model_df = pd.read_csv(cluster_model, sep="\t")
        existing = model_df.loc[:, ["k", "inertia_random_state1", "inertia_drop_from_previous"]].copy()
        existing["k"] = existing["k"].astype(int)
        existing_k = sorted(existing["k"].tolist())
        if not existing_k:
            raise RuntimeError(f"no existing K rows in {cluster_model}")
        min_existing_k = min(existing_k)
        missing_ks = list(range(1, min_existing_k))

        if missing_ks:
            matrix_df, _ = load_branch_matrix(stage3_table, feature_manifest, branch_name, clip_cutoff=3.0)
            missing_df = compute_missing_elbow_rows(matrix_df.to_numpy(dtype=float), missing_ks)
            elbow_df = pd.concat([missing_df, existing], ignore_index=True)
        else:
            elbow_df = existing.copy()
        elbow_df = elbow_df.sort_values("k").reset_index(drop=True)
        elbow_df.to_csv(elbow_profile, sep="\t", index=False)
        print(f"wrote\t{panel}\t{species}\t{branch_name}\t{elbow_profile}")
        written += 1

    print(f"summary\twritten={written}\tskipped_existing={skipped}")


if __name__ == "__main__":
    main()
