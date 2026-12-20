#!/usr/bin/env python3

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


GO_SOURCES = ["GO_BP", "GO_MF", "GO_CC", "KEGG"]


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(
        description=(
            "Prepare high-confidence community centroids and GO/KEGG support signatures "
            "for stage08 C -> IFC merge."
        )
    )
    ap.add_argument("--communities-tsv", required=True, type=Path, help="panel17_final_communities.tsv from graph-community v3")
    ap.add_argument("--output-dir", required=True, type=Path, help="Output directory for IFC merge inputs")
    return ap.parse_args()


def parse_centroid_series(df: pd.DataFrame, column: str, prefix: str) -> pd.DataFrame:
    rows = []
    for _, row in df.iterrows():
        vec = json.loads(row[column])
        out = {"community_id": row["community_id"]}
        for i, value in enumerate(vec, start=1):
            out[f"{prefix}_{i:02d}"] = float(value)
        rows.append(out)
    return pd.DataFrame(rows)


def normalize_community_schema(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    rename_map = {
        "node_n": "member_n",
        "node_ids": "member_ids",
        "primary_species_n": "species_n",
        "primary_species": "species_ids",
        "primary_clade_n": "broad_clade_n",
        "primary_clades": "broad_clades",
        "community_centroid_json": "species_balanced_centroid_json",
        "go_bp_support_n": "go_bp_species_support_n",
        "go_mf_support_n": "go_mf_species_support_n",
        "go_cc_support_n": "go_cc_species_support_n",
        "kegg_support_n": "kegg_species_support_n",
        "leave_one_out_robust": "species_leaveout_robust",
    }
    for old, new in rename_map.items():
        if old in out.columns and new not in out.columns:
            out = out.rename(columns={old: new})
    if "species_multi_member_n" not in out.columns:
        if "member_n" in out.columns and "species_n" in out.columns:
            out["species_multi_member_n"] = (out["member_n"] - out["species_n"]).clip(lower=0)
        else:
            out["species_multi_member_n"] = 0
    if "fine_clade_n" not in out.columns:
        out["fine_clade_n"] = pd.NA
    if "fine_clades" not in out.columns:
        out["fine_clades"] = ""
    if "clade_balanced_centroid_json" not in out.columns:
        out["clade_balanced_centroid_json"] = out["species_balanced_centroid_json"]
    for source in GO_SOURCES:
        sp_col = f"{source.lower()}_species_support_n"
        if sp_col not in out.columns:
            out[sp_col] = 0
        fc_col = f"{source.lower()}_fine_clade_support_n"
        if fc_col not in out.columns:
            out[fc_col] = pd.NA
    if "fine_clade_leaveout_robust" not in out.columns:
        out["fine_clade_leaveout_robust"] = pd.NA
    if "fine_clade_leaveout_jaccard_mean" not in out.columns:
        out["fine_clade_leaveout_jaccard_mean"] = pd.NA
    if "fine_clade_leaveout_pass_fraction" not in out.columns:
        out["fine_clade_leaveout_pass_fraction"] = pd.NA
    return out


def build_signature_rows(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for _, row in df.iterrows():
        for source in GO_SOURCES:
            rows.append(
                {
                    "community_id": row["community_id"],
                    "source": source,
                    "top_term": row.get(f"top_{source.lower()}", ""),
                    "species_support_n": int(row.get(f"{source.lower()}_species_support_n", 0) or 0),
                    "fine_clade_support_n": (
                        int(row.get(f"{source.lower()}_fine_clade_support_n", 0))
                        if pd.notna(row.get(f"{source.lower()}_fine_clade_support_n", pd.NA))
                        else pd.NA
                    ),
                }
            )
    return pd.DataFrame(rows)


def main() -> None:
    args = parse_args()
    outdir = args.output_dir
    outdir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.communities_tsv, sep="\t")
    df = normalize_community_schema(df)
    hc = df.loc[df["high_confidence_community"] == True].copy()
    hc = hc.sort_values(
        ["species_n", "broad_clade_n", "fine_clade_n", "go_namespace_convergent_n", "community_id"],
        ascending=[False, False, False, False, True],
    ).reset_index(drop=True)

    hc.to_csv(outdir / "ifc_candidate_communities.tsv", sep="\t", index=False)
    parse_centroid_series(hc, "species_balanced_centroid_json", "gin").to_csv(
        outdir / "community_species_balanced_centroids.tsv",
        sep="\t",
        index=False,
    )
    parse_centroid_series(hc, "clade_balanced_centroid_json", "gin").to_csv(
        outdir / "community_clade_balanced_centroids.tsv",
        sep="\t",
        index=False,
    )
    build_signature_rows(hc).to_csv(outdir / "community_go_signature.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
