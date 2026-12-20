#!/usr/bin/env python3

from __future__ import annotations

import argparse
import math
from pathlib import Path

import pandas as pd


GO_NAMESPACES = ["go_bp", "go_mf", "go_cc"]


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(
        description=(
            "Assess C -> pIFC promotion for stage08 graph-community results. "
            "When no non-root C -> IFC merge is supported, each retained high-confidence "
            "C is treated as a singleton IFC-equivalent unit for pIFC promotion."
        )
    )
    ap.add_argument("--communities-tsv", required=True, type=Path, help="panel17_final_communities.tsv")
    ap.add_argument("--output-dir", required=True, type=Path, help="Output directory")
    ap.add_argument("--panel-species-n", type=int, default=0, help="Total species in discovery panel; infer if 0")
    ap.add_argument("--panel-broad-clade-n", type=int, default=0, help="Total broad clades in discovery panel; infer if 0")
    ap.add_argument("--species-coverage-frac", type=float, default=0.75, help="Required fraction of panel species [default: 0.75]")
    ap.add_argument("--broad-clade-coverage-frac", type=float, default=0.80, help="Required fraction of panel broad clades [default: 0.80]")
    ap.add_argument("--go-species-convergence-frac", type=float, default=0.40, help="Required fraction of member species supporting a top GO term [default: 0.40]")
    ap.add_argument("--go-fine-convergence-frac", type=float, default=0.50, help="Required fraction of member fine clades supporting a top GO term [default: 0.50]")
    ap.add_argument("--promotion-min-go-namespaces", type=int, default=1, help="Minimum clade-aware convergent GO namespaces required for pIFC promotion [default: 1]")
    return ap.parse_args()


def split_csv_ids(raw: object) -> list[str]:
    if pd.isna(raw):
        return []
    return [x for x in str(raw).split(",") if x]


def infer_panel_species_n(df: pd.DataFrame) -> int:
    species = set()
    for raw in df["species_ids"]:
        species.update(split_csv_ids(raw))
    return len(species)


def infer_panel_broad_clade_n(df: pd.DataFrame) -> int:
    clades = set()
    for raw in df["broad_clades"]:
        clades.update(split_csv_ids(raw))
    return len(clades)


def build_namespace_flags(df: pd.DataFrame, go_species_frac: float, go_fine_frac: float) -> pd.DataFrame:
    out = df.copy()
    out["required_go_species_support_n"] = out["species_n"].apply(lambda x: max(3, math.ceil(go_species_frac * int(x))))
    out["required_go_fine_support_n"] = out["fine_clade_n"].apply(lambda x: max(1, math.ceil(go_fine_frac * int(x))))

    species_conv_cols: list[str] = []
    cladeaware_cols: list[str] = []
    species_sum_cols: list[str] = []
    fine_sum_cols: list[str] = []
    effective_support_cols: list[str] = []
    for ns in GO_NAMESPACES:
        top_col = f"top_{ns}"
        species_col = f"{ns}_species_support_n"
        fine_col = f"{ns}_fine_clade_support_n"
        species_pass_col = f"{ns}_species_convergent"
        cladeaware_pass_col = f"{ns}_cladeaware_convergent"
        species_sum_col = f"{ns}_species_support_used"
        fine_sum_col = f"{ns}_fine_support_used"
        score_col = f"{ns}_effective_support_score"

        nonempty = out[top_col].fillna("").astype(str).str.strip() != ""
        out[species_pass_col] = nonempty & (out[species_col].astype(int) >= out["required_go_species_support_n"].astype(int))
        out[cladeaware_pass_col] = out[species_pass_col] & (out[fine_col].astype(int) >= out["required_go_fine_support_n"].astype(int))
        out[species_sum_col] = out[species_col].where(out[cladeaware_pass_col], 0).astype(int)
        out[fine_sum_col] = out[fine_col].where(out[cladeaware_pass_col], 0).astype(int)
        species_ratio = out[species_col].astype(float) / out["species_n"].astype(float)
        fine_ratio = out[fine_col].astype(float) / out["fine_clade_n"].astype(float)
        out[score_col] = species_ratio.combine(fine_ratio, min).where(out[cladeaware_pass_col], 0.0)

        species_conv_cols.append(species_pass_col)
        cladeaware_cols.append(cladeaware_pass_col)
        species_sum_cols.append(species_sum_col)
        fine_sum_cols.append(fine_sum_col)
        effective_support_cols.append(score_col)

    out["go_species_convergent_n_recomputed"] = out[species_conv_cols].sum(axis=1).astype(int)
    out["go_cladeaware_convergent_n"] = out[cladeaware_cols].sum(axis=1).astype(int)
    out["go_cladeaware_species_support_sum"] = out[species_sum_cols].sum(axis=1).astype(int)
    out["go_cladeaware_fine_support_sum"] = out[fine_sum_cols].sum(axis=1).astype(int)
    out["go_cladeaware_effective_support_score"] = out[effective_support_cols].sum(axis=1).astype(float)
    return out


def assign_status(df: pd.DataFrame, required_species_n: int, required_broad_clade_n: int, promotion_min_go_namespaces: int) -> pd.DataFrame:
    out = df.copy()
    out["ifc_equivalent_unit"] = out["high_confidence_community"].astype(bool)
    out["pan_species_pass"] = out["species_n"].astype(int) >= required_species_n
    out["pan_broad_clade_pass"] = out["broad_clade_n"].astype(int) >= required_broad_clade_n
    out["ifc_equivalent_pan_pass"] = (
        out["ifc_equivalent_unit"]
        & out["pan_species_pass"]
        & out["pan_broad_clade_pass"]
    )
    out["direct_pifc_promoted"] = out["ifc_equivalent_pan_pass"] & (out["go_cladeaware_convergent_n"] >= promotion_min_go_namespaces)
    out["direct_pifc_candidate"] = (
        out["ifc_equivalent_pan_pass"]
        & (out["go_cladeaware_convergent_n"] > 0)
        & (out["go_cladeaware_convergent_n"] < promotion_min_go_namespaces)
    )

    statuses = []
    for row in out.itertuples(index=False):
        if not bool(row.ifc_equivalent_unit):
            statuses.append("non_high_confidence_C")
        elif not bool(row.ifc_equivalent_pan_pass):
            statuses.append("singleton_IFC_equivalent_non_pan")
        elif bool(row.direct_pifc_promoted):
            statuses.append("promoted_pIFC")
        elif bool(row.direct_pifc_candidate):
            statuses.append("pIFC_candidate")
        else:
            statuses.append("singleton_IFC_equivalent_pan_reserve")
    out["promotion_status"] = statuses
    return out


def add_ranking(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    rank_df = out.loc[out["ifc_equivalent_pan_pass"]].copy()
    rank_df = rank_df.sort_values(
        [
            "go_cladeaware_effective_support_score",
            "broad_clade_n",
            "species_n",
            "bootstrap_best_match_jaccard_mean",
            "duplicate_burden",
            "community_id",
        ],
        ascending=[False, False, False, False, True, True],
    ).reset_index(drop=True)
    rank_df["promotion_rank_among_pan_C"] = range(1, len(rank_df) + 1)
    out = out.merge(
        rank_df[["community_id", "promotion_rank_among_pan_C"]],
        on="community_id",
        how="left",
    )

    promoted = out.loc[out["direct_pifc_promoted"]].copy()
    promoted = promoted.sort_values(
        [
            "go_cladeaware_effective_support_score",
            "broad_clade_n",
            "species_n",
            "bootstrap_best_match_jaccard_mean",
            "duplicate_burden",
            "community_id",
        ],
        ascending=[False, False, False, False, True, True],
    ).reset_index(drop=True)
    promoted["promoted_pifc_rank"] = range(1, len(promoted) + 1)
    out = out.merge(
        promoted[["community_id", "promoted_pifc_rank"]],
        on="community_id",
        how="left",
    )
    return out


def build_output_columns() -> list[str]:
    cols = [
        "community_id",
        "member_n",
        "species_n",
        "broad_clade_n",
        "fine_clade_n",
        "duplicate_burden",
        "seed_best_match_jaccard_mean",
        "bootstrap_best_match_jaccard_mean",
        "species_leaveout_pass_fraction",
        "fine_clade_leaveout_pass_fraction",
        "high_confidence_community",
        "ifc_equivalent_unit",
        "pan_species_pass",
        "pan_broad_clade_pass",
        "ifc_equivalent_pan_pass",
        "required_go_species_support_n",
        "required_go_fine_support_n",
    ]
    for ns in GO_NAMESPACES:
        cols.extend(
            [
                f"top_{ns}",
                f"{ns}_species_support_n",
                f"{ns}_fine_clade_support_n",
                f"{ns}_species_convergent",
                f"{ns}_cladeaware_convergent",
                f"{ns}_effective_support_score",
            ]
        )
    cols.extend(
        [
            "go_namespace_convergent_n",
            "go_species_convergent_n_recomputed",
            "go_cladeaware_convergent_n",
            "go_cladeaware_species_support_sum",
            "go_cladeaware_fine_support_sum",
            "go_cladeaware_effective_support_score",
            "direct_pifc_candidate",
            "direct_pifc_promoted",
            "promotion_status",
            "promotion_rank_among_pan_C",
            "promoted_pifc_rank",
            "species_ids",
        ]
    )
    return cols


def main() -> None:
    args = parse_args()
    outdir = args.output_dir
    outdir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.communities_tsv, sep="\t")
    required = {
        "community_id",
        "species_n",
        "broad_clade_n",
        "fine_clade_n",
        "high_confidence_community",
        "species_ids",
        "broad_clades",
        "top_go_bp",
        "go_bp_species_support_n",
        "go_bp_fine_clade_support_n",
        "top_go_mf",
        "go_mf_species_support_n",
        "go_mf_fine_clade_support_n",
        "top_go_cc",
        "go_cc_species_support_n",
        "go_cc_fine_clade_support_n",
        "go_namespace_convergent_n",
    }
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")

    panel_species_n = int(args.panel_species_n) if int(args.panel_species_n) > 0 else infer_panel_species_n(df)
    panel_broad_clade_n = int(args.panel_broad_clade_n) if int(args.panel_broad_clade_n) > 0 else infer_panel_broad_clade_n(df)
    required_species_n = math.ceil(args.species_coverage_frac * panel_species_n)
    required_broad_clade_n = math.ceil(args.broad_clade_coverage_frac * panel_broad_clade_n)

    assessed = build_namespace_flags(df, args.go_species_convergence_frac, args.go_fine_convergence_frac)
    assessed = assign_status(assessed, required_species_n, required_broad_clade_n, int(args.promotion_min_go_namespaces))
    assessed = add_ranking(assessed)

    out_cols = [c for c in build_output_columns() if c in assessed.columns]
    assessed[out_cols].sort_values(
        [
            "direct_pifc_promoted",
            "direct_pifc_candidate",
            "go_cladeaware_effective_support_score",
            "broad_clade_n",
            "species_n",
            "bootstrap_best_match_jaccard_mean",
            "duplicate_burden",
            "community_id",
        ],
        ascending=[False, False, False, False, False, False, True, True],
    ).to_csv(outdir / "c_to_pifc_promotion_assessment.tsv", sep="\t", index=False)

    assessed.loc[assessed["direct_pifc_promoted"], out_cols].sort_values(
        ["promoted_pifc_rank", "community_id"], ascending=[True, True]
    ).to_csv(outdir / "promoted_pifc.tsv", sep="\t", index=False)

    assessed.loc[assessed["direct_pifc_candidate"], out_cols].sort_values(
        ["promotion_rank_among_pan_C", "community_id"], ascending=[True, True]
    ).to_csv(outdir / "pifc_candidates.tsv", sep="\t", index=False)

    summary = pd.DataFrame(
        [
            {"key": "communities_tsv", "value": str(args.communities_tsv)},
            {"key": "panel_species_n", "value": panel_species_n},
            {"key": "panel_broad_clade_n", "value": panel_broad_clade_n},
            {"key": "species_coverage_frac", "value": args.species_coverage_frac},
            {"key": "broad_clade_coverage_frac", "value": args.broad_clade_coverage_frac},
            {"key": "go_species_convergence_frac", "value": args.go_species_convergence_frac},
            {"key": "go_fine_convergence_frac", "value": args.go_fine_convergence_frac},
            {"key": "promotion_min_go_namespaces", "value": int(args.promotion_min_go_namespaces)},
            {"key": "promotion_backbone", "value": "C_as_singleton_IFC_equivalent_when_no_nonroot_C_to_IFC_merge"},
            {"key": "required_species_n", "value": required_species_n},
            {"key": "required_broad_clade_n", "value": required_broad_clade_n},
            {"key": "high_confidence_community_n", "value": int(assessed["high_confidence_community"].sum())},
            {"key": "ifc_equivalent_pan_pass_n", "value": int(assessed["ifc_equivalent_pan_pass"].sum())},
            {"key": "direct_pifc_candidate_n", "value": int(assessed["direct_pifc_candidate"].sum())},
            {"key": "direct_pifc_promoted_n", "value": int(assessed["direct_pifc_promoted"].sum())},
        ]
    )
    summary.to_csv(outdir / "promotion_run_metadata.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
