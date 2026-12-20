#!/usr/bin/env python3
"""Summarize raw GO coverage, GO slim counts, and canonical stage7 GO outcomes for the 20-species panel."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]


def count_go_raw(go_fetch_tsv: Path) -> tuple[int, int, int]:
    df = pd.read_csv(go_fetch_tsv, sep="\t", dtype=str).fillna("")
    total_rows = int(len(df))
    if "GO term accession" not in df.columns:
        return total_rows, 0, 0
    go = df["GO term accession"].astype(str).str.strip()
    mask = go.ne("")
    rows_with_go = int(mask.sum())
    protein_keys = 0
    if "Protein stable ID" in df.columns:
        vals = df.loc[mask, "Protein stable ID"].astype(str).str.strip()
        vals = vals[vals.ne("")]
        protein_keys = int(vals.nunique())
    return total_rows, rows_with_go, protein_keys


def read_go_slim_summary(go_slim_summary_tsv: Path) -> dict[str, dict[str, int]]:
    df = pd.read_csv(go_slim_summary_tsv, sep="\t", dtype={"namespace": str})
    out: dict[str, dict[str, int]] = {}
    for row in df.to_dict(orient="records"):
        out[row["namespace"]] = {
            "gene_count": int(row["gene_count"]),
            "term_count": int(row["term_count"]),
            "gene_term_pairs": int(row["gene_term_pairs"]),
        }
    return out


def read_stage7_summary(source_summary_tsv: Path) -> dict[str, dict[str, int]]:
    df = pd.read_csv(source_summary_tsv, sep="\t", dtype={"source": str})
    out: dict[str, dict[str, int]] = {}
    for row in df.to_dict(orient="records"):
        out[row["source"]] = {
            "filtered_subset_gene_n": int(row["filtered_subset_gene_n"]),
            "universe_gene_n": int(row["universe_gene_n"]),
            "annotation_gene_n": int(row["annotation_gene_n"]),
            "filtered_annotation_row_n": int(row["filtered_annotation_row_n"]),
            "term_n": int(row["term_n"]),
            "tested_cluster_n": int(row["tested_cluster_n"]),
            "significant_cluster_n": int(row["significant_cluster_n"]),
            "significant_row_n": int(row["significant_row_n"]),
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
        ann_root = ROOT / "data/annotations" / species
        total_rows, rows_with_go, go_peptide_keys = count_go_raw(ann_root / "go_fetch/go_annotations.tsv.gz")
        slim = read_go_slim_summary(ann_root / "go_slim/goslim_plant_summary.tsv")
        source_summary = read_stage7_summary(folder / "source_universe_summary.tsv")

        row: dict[str, object] = {
            "species": species,
            "panel": panel,
            "branch": "relaxed_70_300",
            "final_k": final_k,
            "go_raw_total_rows": total_rows,
            "go_raw_rows_with_go": rows_with_go,
            "go_raw_peptide_keys_with_go": go_peptide_keys,
        }
        for ns_key, source_label in [
            ("biological_process", "GO_BP"),
            ("molecular_function", "GO_MF"),
            ("cellular_component", "GO_CC"),
        ]:
            short = {"biological_process": "bp", "molecular_function": "mf", "cellular_component": "cc"}[ns_key]
            row[f"go_slim_{short}_gene_count"] = slim[ns_key]["gene_count"]
            row[f"go_slim_{short}_term_count"] = slim[ns_key]["term_count"]
            row[f"go_slim_{short}_gene_term_pairs"] = slim[ns_key]["gene_term_pairs"]
            row[f"stage7_{short}_filtered_subset_gene_n"] = source_summary[source_label]["filtered_subset_gene_n"]
            row[f"stage7_{short}_universe_gene_n"] = source_summary[source_label]["universe_gene_n"]
            row[f"stage7_{short}_annotation_gene_n"] = source_summary[source_label]["annotation_gene_n"]
            row[f"stage7_{short}_tested_cluster_n"] = source_summary[source_label]["tested_cluster_n"]
            row[f"stage7_{short}_significant_cluster_n"] = source_summary[source_label]["significant_cluster_n"]
            row[f"stage7_{short}_significant_row_n"] = source_summary[source_label]["significant_row_n"]
        rows.append(row)

    out_df = pd.DataFrame(rows).sort_values("species", kind="stable")
    out_df.to_csv(out_tsv, sep="\t", index=False)


if __name__ == "__main__":
    main()
