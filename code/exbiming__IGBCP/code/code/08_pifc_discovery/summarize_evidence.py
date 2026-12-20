#!/usr/bin/env python3

from __future__ import annotations

import argparse
import math
from pathlib import Path

import pandas as pd


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(
        description=(
            "Build stage08 pIFC evidence tables without changing the primary "
            "C -> pIFC promotion logic."
        )
    )
    ap.add_argument("--communities-tsv", required=True, type=Path, help="panel17_final_communities.tsv")
    ap.add_argument("--promotion-tsv", required=True, type=Path, help="c_to_pifc_promotion_assessment.tsv")
    ap.add_argument("--output-dir", required=True, type=Path, help="Output directory")
    ap.add_argument("--go-species-convergence-frac", type=float, default=0.40)
    ap.add_argument("--go-fine-convergence-frac", type=float, default=0.50)
    return ap.parse_args()


def kegg_thresholds(df: pd.DataFrame, species_frac: float, fine_frac: float) -> pd.DataFrame:
    out = df.copy()
    out["required_kegg_species_support_n"] = out["species_n"].apply(lambda x: max(3, math.ceil(species_frac * int(x))))
    out["required_kegg_fine_support_n"] = out["fine_clade_n"].apply(lambda x: max(1, math.ceil(fine_frac * int(x))))
    out["kegg_annotation_present"] = out["top_kegg"].fillna("").astype(str).str.strip() != ""
    out["kegg_species_convergent"] = out["kegg_annotation_present"] & (
        out["kegg_species_support_n"].fillna(0).astype(int) >= out["required_kegg_species_support_n"].astype(int)
    )
    out["kegg_cladeaware_convergent"] = out["kegg_species_convergent"] & (
        out["kegg_fine_clade_support_n"].fillna(0).astype(int) >= out["required_kegg_fine_support_n"].astype(int)
    )
    return out


def promoted_evidence_table(df: pd.DataFrame) -> pd.DataFrame:
    promoted = df.loc[df["direct_pifc_promoted"]].copy()
    promoted["evidence_tier"] = promoted["go_cladeaware_convergent_n"].apply(
        lambda x: "strong_pIFC" if int(x) >= 2 else "supported_pIFC"
    )
    promoted = promoted.sort_values(
        [
            "go_cladeaware_convergent_n",
            "broad_clade_n",
            "species_n",
            "bootstrap_best_match_jaccard_mean",
            "duplicate_burden",
            "community_id",
        ],
        ascending=[False, False, False, False, True, True],
    ).reset_index(drop=True)
    promoted["table_order"] = range(1, len(promoted) + 1)
    promoted["pifc_id"] = [f"pIFC-{i:03d}" for i in promoted["table_order"]]
    cols = [
        "table_order",
        "pifc_id",
        "community_id",
        "evidence_tier",
        "species_n",
        "broad_clade_n",
        "fine_clade_n",
        "bootstrap_best_match_jaccard_mean",
        "species_leaveout_pass_fraction",
        "fine_clade_leaveout_pass_fraction",
        "duplicate_burden",
        "go_cladeaware_convergent_n",
        "top_go_bp",
        "go_bp_species_support_n",
        "go_bp_fine_clade_support_n",
        "top_go_mf",
        "go_mf_species_support_n",
        "go_mf_fine_clade_support_n",
        "top_go_cc",
        "go_cc_species_support_n",
        "go_cc_fine_clade_support_n",
        "top_kegg",
        "top_kegg_source_term_ids",
        "top_kegg_raw_description_examples",
        "top_kegg_tied_base_terms",
        "top_kegg_tied_base_term_n",
        "kegg_species_support_n",
        "kegg_fine_clade_support_n",
        "required_kegg_species_support_n",
        "required_kegg_fine_support_n",
        "kegg_species_convergent",
        "kegg_cladeaware_convergent",
        "species_ids",
    ]
    return promoted[[c for c in cols if c in promoted.columns]]


def reserve_candidate_table(df: pd.DataFrame) -> pd.DataFrame:
    reserves = df.loc[df["promotion_status"].eq("singleton_IFC_equivalent_pan_reserve")].copy()
    reserves["candidate_pifc"] = reserves["kegg_annotation_present"]
    reserves["candidate_basis"] = reserves.apply(
        lambda r: (
            "candidate_pIFC_KEGG_cladeaware"
            if bool(r["kegg_cladeaware_convergent"])
            else "candidate_pIFC_KEGG_annotation_only"
            if bool(r["kegg_annotation_present"])
            else "pan_reserve_no_KEGG"
        ),
        axis=1,
    )
    reserves = reserves.sort_values(
        [
            "candidate_pifc",
            "kegg_cladeaware_convergent",
            "kegg_species_support_n",
            "kegg_fine_clade_support_n",
            "species_n",
            "community_id",
        ],
        ascending=[False, False, False, False, False, True],
    ).reset_index(drop=True)
    reserves["table_order"] = range(1, len(reserves) + 1)
    cols = [
        "table_order",
        "community_id",
        "candidate_pifc",
        "candidate_basis",
        "species_n",
        "broad_clade_n",
        "fine_clade_n",
        "bootstrap_best_match_jaccard_mean",
        "species_leaveout_pass_fraction",
        "fine_clade_leaveout_pass_fraction",
        "duplicate_burden",
        "go_cladeaware_convergent_n",
        "top_kegg",
        "top_kegg_source_term_ids",
        "top_kegg_raw_description_examples",
        "top_kegg_tied_base_terms",
        "top_kegg_tied_base_term_n",
        "kegg_species_support_n",
        "kegg_fine_clade_support_n",
        "required_kegg_species_support_n",
        "required_kegg_fine_support_n",
        "kegg_species_convergent",
        "kegg_cladeaware_convergent",
        "species_ids",
    ]
    return reserves[[c for c in cols if c in reserves.columns]]


def promoted_mapping_table(promoted: pd.DataFrame) -> pd.DataFrame:
    cols = [
        "pifc_id",
        "community_id",
        "evidence_tier",
        "table_order",
        "species_n",
        "broad_clade_n",
        "go_cladeaware_convergent_n",
        "bootstrap_best_match_jaccard_mean",
        "duplicate_burden",
    ]
    return promoted[cols].copy()


def summary_table(df: pd.DataFrame) -> pd.DataFrame:
    promoted_n = int(df["direct_pifc_promoted"].sum())
    reserve_df = df.loc[df["promotion_status"].eq("singleton_IFC_equivalent_pan_reserve")].copy()
    summary = pd.DataFrame(
        [
            {
                "high_confidence_C_n": int(df["high_confidence_community"].sum()),
                "ifc_equivalent_pan_pass_n": int(df["ifc_equivalent_pan_pass"].sum()),
                "promoted_pifc_n": promoted_n,
                "reserve_pan_unit_n": int(len(reserve_df)),
                "reserve_candidate_pifc_n": int(reserve_df["kegg_annotation_present"].sum()),
                "reserve_kegg_cladeaware_candidate_n": int(reserve_df["kegg_cladeaware_convergent"].sum()),
            }
        ]
    )
    return summary


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    communities = pd.read_csv(args.communities_tsv, sep="\t")
    promotion = pd.read_csv(args.promotion_tsv, sep="\t")
    kegg_cols = [
        "community_id",
        "top_kegg",
        "top_kegg_source_term_ids",
        "top_kegg_raw_description_examples",
        "top_kegg_tied_base_terms",
        "top_kegg_tied_base_term_n",
        "kegg_species_support_n",
        "kegg_fine_clade_support_n",
    ]
    merged = promotion.merge(
        communities[[c for c in kegg_cols if c in communities.columns]],
        on="community_id",
        how="left",
    )
    merged = kegg_thresholds(merged, args.go_species_convergence_frac, args.go_fine_convergence_frac)

    promoted = promoted_evidence_table(merged)
    reserves = reserve_candidate_table(merged)
    summary = summary_table(merged)
    mapping = promoted_mapping_table(promoted)

    promoted.to_csv(args.output_dir / "promoted_pifc_evidence_profile.tsv", sep="\t", index=False)
    mapping.to_csv(args.output_dir / "promoted_pifc_id_mapping.tsv", sep="\t", index=False)
    reserves.to_csv(args.output_dir / "reserve_candidate_pifc_kegg_table.tsv", sep="\t", index=False)
    summary.to_csv(args.output_dir / "pifc_evidence_summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
