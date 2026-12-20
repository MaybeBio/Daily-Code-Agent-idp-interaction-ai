#!/usr/bin/env python3
"""Summarize stage7 filter losses and source-specific universes for the 20-species panel."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]


def read_stage6_counts(path: Path) -> dict[str, int]:
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    total_idr_n = int(len(df))
    dmin_pass = df["d_min_ge_1_5"].astype(str).str.lower().eq("true")
    is_linker = df["position_class_human10"].eq("Linker IDR")
    length_num = pd.to_numeric(df["length"], errors="coerce").fillna(0)
    length_pass = (is_linker & length_num.ge(45)) | (~is_linker & length_num.ge(35))
    combined_keep = dmin_pass & length_pass
    dmin_pass_n = int(dmin_pass.sum())
    combined_keep_n = int(combined_keep.sum())
    length_removed_after_dmin_n = int((dmin_pass & ~length_pass).sum())
    combined_gene_n = int(df.loc[combined_keep, "gene_id"].astype(str).str.strip().replace("", pd.NA).dropna().nunique())
    return {
        "total_idr_n": total_idr_n,
        "d1_5_removed_idr_n": total_idr_n - dmin_pass_n,
        "d1_5_pass_idr_n": dmin_pass_n,
        "length_removed_after_d1_5_idr_n": length_removed_after_dmin_n,
        "combined_keep_idr_n": combined_keep_n,
        "combined_keep_gene_n": combined_gene_n,
    }


def read_source_summary(path: Path) -> dict[str, dict[str, int]]:
    df = pd.read_csv(path, sep="\t", dtype={"source": str})
    out: dict[str, dict[str, int]] = {}
    for row in df.to_dict(orient="records"):
        out[row["source"]] = {
            "filtered_subset_gene_n": int(row["filtered_subset_gene_n"]),
            "universe_gene_n": int(row["universe_gene_n"]),
            "annotation_gene_n": int(row["annotation_gene_n"]),
            "term_n": int(row["term_n"]),
            "tested_cluster_n": int(row["tested_cluster_n"]),
            "significant_cluster_n": int(row.get("significant_cluster_n", 0)),
            "significant_row_n": int(row.get("significant_row_n", 0)),
        }
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-tsv", type=Path, required=True)
    args = parser.parse_args()
    out_tsv = args.out_tsv.resolve()
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    training = pd.read_csv(ROOT / "data/reference/training_manifest.tsv", sep="\t")
    rows: list[dict[str, object]] = []
    for entry in training.itertuples(index=False):
        species, panel, final_k = entry.species, entry.source_cohort, entry.final_k
        folder = ROOT / "results/species" / species
        stage6_counts = read_stage6_counts(folder / "all_idr_cluster_assignment.tsv.gz")
        stage7_sources = read_source_summary(folder / "source_universe_summary.tsv")

        row: dict[str, object] = {
            "species": species,
            "panel": panel,
            "branch": "relaxed_70_300",
            "final_k": final_k,
            **stage6_counts,
        }
        for label, prefix in [("GO_BP", "go_bp"), ("GO_MF", "go_mf"), ("GO_CC", "go_cc"), ("KEGG", "kegg")]:
            src = stage7_sources[label]
            row[f"{prefix}_universe_gene_n"] = src["universe_gene_n"]
            row[f"{prefix}_annotation_gene_n"] = src["annotation_gene_n"]
            row[f"{prefix}_term_n"] = src["term_n"]
            row[f"{prefix}_tested_cluster_n"] = src["tested_cluster_n"]
        rows.append(row)

    out_df = pd.DataFrame(rows).sort_values("species", kind="stable")
    out_df.to_csv(out_tsv, sep="\t", index=False)


if __name__ == "__main__":
    main()
