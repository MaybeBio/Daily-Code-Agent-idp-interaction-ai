#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def load_stage5(stage5_root: Path, branch_name: str) -> pd.DataFrame:
    rows: list[dict] = []
    pattern = f"*/{branch_name}/k_candidate_summary.tsv"
    for path in sorted(stage5_root.glob(pattern)):
        species = path.parts[-3]
        df = pd.read_csv(path, sep="\t")
        df["species"] = species
        rows.append(df)
    return pd.concat(rows, ignore_index=True)


def load_stage6(stage6_root: Path, branch_name: str) -> pd.DataFrame:
    rows: list[dict] = []
    pattern = f"*/{branch_name}_k*/mapping_qc_summary.tsv"
    for path in sorted(stage6_root.glob(pattern)):
        species = path.parts[-3]
        branch_dir = path.parts[-2]
        k = int(branch_dir.split("_k")[-1])
        df = pd.read_csv(path, sep="\t")
        row = df.iloc[0].to_dict()
        row["species"] = species
        row["k"] = k
        rows.append(row)
    return pd.DataFrame(rows)


def load_stage7(stage7_comp_path: Path, branch_name: str) -> pd.DataFrame:
    df = pd.read_csv(stage7_comp_path, sep="\t")
    df = df[df["branch_label"].str.contains(f"/{branch_name}_k", regex=False)].copy()
    df["species"] = df["branch_label"].str.split("/").str[0]
    df["k"] = df["branch_label"].str.extract(r"_k(\d+)$").astype(int)
    return df


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage5-root", required=True)
    parser.add_argument("--stage6-root", required=True)
    parser.add_argument("--stage7-comparison", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--branch-name", default="relaxed_70_300")
    args = parser.parse_args()

    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    st5 = load_stage5(Path(args.stage5_root).resolve(), args.branch_name)
    st6 = load_stage6(Path(args.stage6_root).resolve(), args.branch_name)
    st7 = load_stage7(Path(args.stage7_comparison).resolve(), args.branch_name)

    # Every candidate needs both mapping and enrichment evidence before ranking.
    expected = set(zip(st5["species"], st5["k"]))
    for stage, frame in (("05", st5), ("06", st6), ("07", st7)):
        actual = set(zip(frame["species"], frame["k"]))
        if len(frame) != len(actual):
            raise ValueError(f"Duplicate species/K in Stage {stage}")
        if actual != expected:
            raise ValueError(f"Stage {stage}: missing {sorted(expected - actual)}, "
                             f"unexpected {sorted(actual - expected)}")

    merged = (
        st5[
            [
                "species",
                "k",
                "preferred_prelim",
                "silhouette_prelim",
                "mapped_min_size",
                "mapped_median_size",
                "mapped_clusters_lt_50",
                "prediction_strength_mean",
                "prediction_strength_median",
                "bootstrap_ari_mean",
                "bootstrap_ari_median",
                "gap_statistic",
            ]
        ]
        .merge(
            st6[
                [
                    "species",
                    "k",
                    "d_min_median",
                    "d_min_mean",
                    "d_min_ge_1_5_fraction",
                ]
            ],
            on=["species", "k"],
            how="left",
        )
        .merge(
            st7[
                [
                    "species",
                    "k",
                    "keep_fraction_total",
                    "keep_gene_n",
                    "GO_BP_cluster",
                    "GO_CC_cluster",
                    "GO_MF_cluster",
                    "KEGG_cluster",
                    "GO_BP_row",
                    "GO_CC_row",
                    "GO_MF_row",
                    "KEGG_row",
                    "significant_cluster_total",
                    "significant_row_total",
                    "significant_source_n",
                ]
            ],
            on=["species", "k"],
            how="left",
        )
        .sort_values(["species", "k"])
        .reset_index(drop=True)
    )

    merged["stage7_rank_by_cluster_total"] = (
        merged.groupby("species")["significant_cluster_total"]
        .rank(method="min", ascending=False)
        .astype(int)
    )
    merged["stage7_rank_by_row_total"] = (
        merged.groupby("species")["significant_row_total"]
        .rank(method="min", ascending=False)
        .astype(int)
    )
    merged["species_best_dmin_ge15_fraction"] = merged.groupby("species")["d_min_ge_1_5_fraction"].transform("max")

    per_species_rows = []
    final_rows = []
    for species, sub in merged.groupby("species", sort=True):
        chosen = sub.loc[sub["preferred_prelim"] == True].iloc[0]
        best_cluster = sub.sort_values(
            ["significant_cluster_total", "significant_row_total", "d_min_ge_1_5_fraction", "k"],
            ascending=[False, False, False, True],
        ).iloc[0]
        best_row = sub.sort_values(
            ["significant_row_total", "significant_cluster_total", "d_min_ge_1_5_fraction", "k"],
            ascending=[False, False, False, True],
        ).iloc[0]
        final_choice = sub.sort_values(
            [
                "significant_cluster_total",
                "significant_row_total",
                "prediction_strength_median",
                "bootstrap_ari_median",
                "k",
            ],
            ascending=[False, False, False, False, True],
        ).iloc[0]
        per_species_rows.append(
            {
                "species": species,
                "branch_name": args.branch_name,
                "stage5_selected_k": int(chosen["k"]),
                "stage5_selected_cluster_total": float(chosen["significant_cluster_total"]),
                "stage5_selected_row_total": float(chosen["significant_row_total"]),
                "stage5_selected_dmin_ge15_fraction": float(chosen["d_min_ge_1_5_fraction"]),
                "best_stage7_cluster_k": int(best_cluster["k"]),
                "best_stage7_cluster_total": float(best_cluster["significant_cluster_total"]),
                "best_stage7_cluster_row_total": float(best_cluster["significant_row_total"]),
                "best_stage7_cluster_dmin_ge15_fraction": float(best_cluster["d_min_ge_1_5_fraction"]),
                "best_stage7_row_k": int(best_row["k"]),
                "best_stage7_row_total": float(best_row["significant_row_total"]),
                "best_stage7_row_cluster_total": float(best_row["significant_cluster_total"]),
                "best_stage7_row_dmin_ge15_fraction": float(best_row["d_min_ge_1_5_fraction"]),
                "selected_matches_best_cluster": bool(int(chosen["k"]) == int(best_cluster["k"])),
                "selected_matches_best_row": bool(int(chosen["k"]) == int(best_row["k"])),
                "eligible_candidate_n": int(len(sub)),
                "final_k_after_stage6_stage7_rule": int(final_choice["k"]),
                "final_k_significant_cluster_total": float(final_choice["significant_cluster_total"]),
                "final_k_significant_row_total": float(final_choice["significant_row_total"]),
                "final_k_dmin_ge15_fraction": float(final_choice["d_min_ge_1_5_fraction"]),
            }
        )
        final_rows.append(
            {
                "species": species,
                f"final_k_{args.branch_name}": int(final_choice["k"]),
                "decision_rule": "stage7_cluster_first_all_candidates",
            }
        )

    per_species = pd.DataFrame(per_species_rows)
    final_k = pd.DataFrame(final_rows).sort_values("species").reset_index(drop=True)

    merged.to_csv(outdir / f"{args.prefix}_{args.branch_name}_k_sweep_joint_summary.tsv", sep="\t", index=False)
    per_species.to_csv(outdir / f"{args.prefix}_{args.branch_name}_k_sweep_species_decision.tsv", sep="\t", index=False)
    final_k.to_csv(outdir / f"{args.prefix}_{args.branch_name}_final_k.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
