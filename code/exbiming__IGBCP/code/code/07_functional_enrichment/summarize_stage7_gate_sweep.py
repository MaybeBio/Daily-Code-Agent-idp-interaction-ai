#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def load_source_summary(path: Path, branch_label: str, gate_id: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    df["branch_label"] = branch_label
    df["gate_id"] = gate_id
    return df


def load_status(path: Path, branch_label: str, gate_id: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    df["branch_label"] = branch_label
    df["gate_id"] = gate_id
    return df


def compute_gate_keep_metrics(assignment_tsv: Path, gate_label: str, non_thr: int, link_thr: int) -> dict[str, float]:
    df = pd.read_csv(assignment_tsv, sep="\t")
    df["is_linker"] = df["position_class_human10"] == "Linker IDR"
    if gate_label == "no_length":
        pass_length = pd.Series(True, index=df.index)
    else:
        pass_length = (df["is_linker"] & (df["length"] >= link_thr)) | (~df["is_linker"] & (df["length"] >= non_thr))
    pass_subset = pass_length & df["d_min_ge_1_5"].astype(bool)
    non_df = df.loc[~df["is_linker"]]
    link_df = df.loc[df["is_linker"]]
    return {
        "total_idr_n": int(len(df)),
        "keep_idr_n": int(pass_subset.sum()),
        "keep_fraction_total": float(pass_subset.mean()),
        "nonlinker_total_n": int(len(non_df)),
        "nonlinker_keep_n": int(((~df["is_linker"]) & pass_subset).sum()),
        "nonlinker_keep_fraction": float((((~df["is_linker"]) & pass_subset).sum()) / len(non_df)) if len(non_df) else 0.0,
        "linker_total_n": int(len(link_df)),
        "linker_keep_n": int(((df["is_linker"]) & pass_subset).sum()),
        "linker_keep_fraction": float((((df["is_linker"]) & pass_subset).sum()) / len(link_df)) if len(link_df) else 0.0,
        "keep_gene_n": int(df.loc[pass_subset, "gene_id"].dropna().astype(str).nunique()),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gate-manifest", required=True)
    parser.add_argument("--output-root", required=True)
    args = parser.parse_args()

    gate_manifest = pd.read_csv(args.gate_manifest, sep="\t")
    output_root = Path(args.output_root).resolve()

    source_rows = []
    status_rows = []
    metric_rows = []

    for row in gate_manifest.to_dict(orient="records"):
        branch = row["branch_label"]
        gate_id = row["gate_id"]
        branch_dir = output_root / branch / gate_id
        source_path = branch_dir / "source_universe_summary.tsv"
        status_path = branch_dir / "cluster_enrichment_test_status.tsv"
        for required in (source_path, status_path):
            if not required.is_file():
                raise FileNotFoundError(f"Incomplete enrichment sweep: {required}")
        source_rows.append(load_source_summary(source_path, branch, gate_id))
        status_rows.append(load_status(status_path, branch, gate_id))
        metrics = compute_gate_keep_metrics(
            Path(row["assignment_tsv"]),
            row["gate_label"],
            int(row["nonlinker_threshold"]),
            int(row["linker_threshold"]),
        )
        metrics.update(
            {
                "branch_label": branch,
                "gate_id": gate_id,
                "gate_label": row["gate_label"],
                "nonlinker_threshold": int(row["nonlinker_threshold"]),
                "linker_threshold": int(row["linker_threshold"]),
            }
        )
        metric_rows.append(metrics)

    source_df = pd.concat(source_rows, ignore_index=True)
    status_df = pd.concat(status_rows, ignore_index=True)
    metric_df = pd.DataFrame(metric_rows)

    source_df.to_csv(output_root / "gate_sweep_source_summary_long.tsv", sep="\t", index=False)
    status_df.to_csv(output_root / "gate_sweep_cluster_status_long.tsv", sep="\t", index=False)
    metric_df.to_csv(output_root / "gate_sweep_keep_metrics.tsv", sep="\t", index=False)

    coverage_wide = (
        source_df.pivot_table(
            index=["branch_label", "gate_id"],
            columns="source",
            values="membership_fraction_within_stage7_subset",
            fill_value=0,
        )
        .reset_index()
    )
    coverage_wide.columns = [
        col if isinstance(col, str) and col in {"branch_label", "gate_id"} else f"{col}_membership_fraction"
        for col in coverage_wide.columns
    ]
    coverage_wide.to_csv(output_root / "gate_sweep_source_coverage_wide.tsv", sep="\t", index=False)

    sig_cluster_df = (
        status_df.loc[status_df["status"] == "significant"]
        .groupby(["branch_label", "gate_id", "source"], as_index=False)
        .agg(significant_cluster_n=("cluster_label", "nunique"))
    )
    sig_cluster_df.to_csv(output_root / "gate_sweep_significant_clusters_by_source.tsv", sep="\t", index=False)

    sig_cluster_wide = (
        sig_cluster_df.pivot_table(
            index=["branch_label", "gate_id"],
            columns="source",
            values="significant_cluster_n",
            fill_value=0,
        )
        .reset_index()
    )
    sig_cluster_wide.columns = [
        col if isinstance(col, str) and col in {"branch_label", "gate_id"} else f"{col}_cluster"
        for col in sig_cluster_wide.columns
    ]

    sig_row_wide = (
        source_df.pivot_table(
            index=["branch_label", "gate_id"],
            columns="source",
            values="significant_row_n",
            fill_value=0,
        )
        .reset_index()
    )
    sig_row_wide.columns = [
        col if isinstance(col, str) and col in {"branch_label", "gate_id"} else f"{col}_row"
        for col in sig_row_wide.columns
    ]

    final_df = metric_df.merge(sig_cluster_wide, on=["branch_label", "gate_id"], how="left").merge(
        sig_row_wide, on=["branch_label", "gate_id"], how="left", suffixes=("_cluster", "_row")
    )
    final_df = final_df.fillna(0)

    source_names = ["GO_BP", "GO_MF", "GO_CC", "KEGG", "SUBA5_EXPERIMENTAL"]
    for source in source_names:
        cluster_col = f"{source}_cluster"
        row_col = f"{source}_row"
        if cluster_col not in final_df.columns:
            final_df[cluster_col] = 0
        if row_col not in final_df.columns:
            final_df[row_col] = 0

    final_df["significant_cluster_total"] = final_df[
        ["GO_BP_cluster", "GO_MF_cluster", "GO_CC_cluster", "KEGG_cluster", "SUBA5_EXPERIMENTAL_cluster"]
    ].sum(axis=1)
    final_df["significant_row_total"] = final_df[["GO_BP_row", "GO_MF_row", "GO_CC_row", "KEGG_row", "SUBA5_EXPERIMENTAL_row"]].sum(axis=1)
    final_df["significant_source_n"] = (
        final_df[
            ["GO_BP_cluster", "GO_MF_cluster", "GO_CC_cluster", "KEGG_cluster", "SUBA5_EXPERIMENTAL_cluster"]
        ] > 0
    ).sum(axis=1)
    final_df = final_df.sort_values(
        by=[
            "significant_source_n",
            "significant_cluster_total",
            "significant_row_total",
            "keep_fraction_total",
        ],
        ascending=[False, False, False, False],
    )
    # Do not report placeholder columns for a source absent from the run.
    if "SUBA5_EXPERIMENTAL" not in set(source_df["source"]):
        final_df = final_df.drop(columns=["SUBA5_EXPERIMENTAL_cluster", "SUBA5_EXPERIMENTAL_row"])
    final_df.to_csv(output_root / "gate_sweep_comparison.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
