#!/usr/bin/env python3

from __future__ import annotations

import argparse
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd


DEFAULT_GRAPH_DIR = Path(
    "./result/species/stage8_pan/graph_community"
)
DEFAULT_COMMUNITIES = (
    DEFAULT_GRAPH_DIR
    / "formal_2026-04-21_pooled17_v3_keggbase_ties_parallel52"
    / "panel17_final_communities.tsv"
)
DEFAULT_TRAINING_MANIFEST = (
    DEFAULT_GRAPH_DIR
    / "formal_2026-04-21_pooled17_v3_keggbase_ties_parallel52"
    / "training_manifest.tsv"
)
DEFAULT_PIFC_MAPPING = (
    DEFAULT_GRAPH_DIR
    / "pifc_evidence_2026-04-21_keggbase_ties_v1"
    / "promoted_pifc_id_mapping.tsv"
)
DEFAULT_OUTPUT_DIR = (
    DEFAULT_GRAPH_DIR
    / "pifc_representative_idrs_2026-04-21_keggbase_ties_v1"
)


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(
        description=(
            "Build a stage08 supplementary table of representative IDR sequences "
            "for each promoted pIFC member species/cluster."
        )
    )
    ap.add_argument("--communities-tsv", type=Path, default=DEFAULT_COMMUNITIES)
    ap.add_argument("--training-manifest-tsv", type=Path, default=DEFAULT_TRAINING_MANIFEST)
    ap.add_argument("--pifc-mapping-tsv", type=Path, default=DEFAULT_PIFC_MAPPING)
    ap.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    ap.add_argument("--top-n", type=int, default=10)
    ap.add_argument("--gate-column", default="stage7_nonlinker35_linker45_dmin15_keep")
    return ap.parse_args()


def parse_bool_series(series: pd.Series) -> pd.Series:
    return series.fillna(False).astype(str).str.lower().isin({"true", "1", "yes", "y", "t"})


def cluster_label_to_int(cluster_label: str) -> int:
    return int(str(cluster_label).split("_", 1)[1])


def format_cluster_label(cluster: int | str) -> str:
    return f"Cluster_{int(cluster):02d}"


def sha1_text(text: object) -> str:
    return hashlib.sha1(str(text).encode("utf-8")).hexdigest()


def clean_text(value: object) -> str:
    if pd.isna(value):
        return ""
    return str(value).strip()


def linker_or_nonlinker(position_class: object) -> str:
    raw = clean_text(position_class).lower()
    if "linker" in raw:
        return "linker"
    return "non_linker"


def build_target_members(pifc_map: pd.DataFrame, communities: pd.DataFrame) -> pd.DataFrame:
    merged = pifc_map.merge(
        communities[["community_id", "member_ids"]],
        on="community_id",
        how="left",
        validate="one_to_one",
    )
    if merged["member_ids"].isna().any():
        missing = merged.loc[merged["member_ids"].isna(), "community_id"].tolist()
        raise ValueError(f"Missing communities for promoted pIFC entries: {missing}")

    rows: list[dict[str, object]] = []
    for row in merged.itertuples(index=False):
        for member_id in str(row.member_ids).split(","):
            if not member_id:
                continue
            species, cluster_label = member_id.split("|", 1)
            rows.append(
                {
                    "pifc_id": row.pifc_id,
                    "community_id": row.community_id,
                    "evidence_tier": row.evidence_tier,
                    "table_order": int(row.table_order),
                    "species": species,
                    "cluster_label": cluster_label,
                    "assigned_cluster": cluster_label_to_int(cluster_label),
                }
            )
    return pd.DataFrame(rows).sort_values(["table_order", "species", "cluster_label"]).reset_index(drop=True)


def sort_for_typicality(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out["nearest_centroid_euclid_sort"] = pd.to_numeric(out["nearest_centroid_euclid"], errors="coerce").fillna(float("inf"))
    out["d_min_sort"] = pd.to_numeric(out["d_min"], errors="coerce").fillna(float("-inf"))
    return out.sort_values(
        [
            "nearest_centroid_euclid_sort",
            "d_min_sort",
            "gene_key_used",
            "protein_id",
            "idr_id",
        ],
        ascending=[True, False, True, True, True],
    ).reset_index(drop=True)


def collapse_duplicates(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df.copy()
    rows = []
    for _key, sub in df.groupby("dedup_key", sort=False):
        sub_sorted = sort_for_typicality(sub)
        rep = sub_sorted.iloc[0].copy()
        rep["collapsed_idr_n"] = int(len(sub_sorted))
        rep["collapsed_idr_ids"] = ";".join(sorted({clean_text(x) for x in sub_sorted["idr_id"] if clean_text(x)}))
        rep["collapsed_protein_ids"] = ";".join(sorted({clean_text(x) for x in sub_sorted["protein_id"] if clean_text(x)}))
        coords = {
            f"{clean_text(r.protein_id)}:{clean_text(r.start)}-{clean_text(r.end)}"
            for r in sub_sorted.itertuples(index=False)
            if clean_text(r.protein_id)
        }
        rep["collapsed_coordinates"] = ";".join(sorted(coords))
        rows.append(rep)
    return sort_for_typicality(pd.DataFrame(rows))


def load_stage6(path: Path, gate_column: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    required = {
        "protein_id",
        "idr_id",
        "idr_index",
        "start",
        "end",
        "length",
        "sequence",
        "gene_id",
        "assigned_cluster",
        "nearest_centroid_euclid",
        "d_min",
        gate_column,
    }
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"{path} missing columns: {sorted(missing)}")
    df["assigned_cluster"] = pd.to_numeric(df["assigned_cluster"], errors="raise").astype(int)
    df["cluster_label"] = df["assigned_cluster"].map(format_cluster_label)
    df["gate_keep"] = parse_bool_series(df[gate_column])
    df["sequence"] = df["sequence"].astype(str)
    df["sequence_sha1"] = df["sequence"].map(sha1_text)
    df["gene_id_clean"] = df["gene_id"].map(clean_text)
    df["protein_id_clean"] = df["protein_id"].map(clean_text)
    df["gene_key_source"] = df["gene_id_clean"].map(lambda x: "gene_id" if x else "protein_id")
    df["gene_key_used"] = df["gene_id_clean"].where(df["gene_id_clean"] != "", df["protein_id_clean"])
    df["dedup_key"] = df["gene_key_used"] + "|" + df["sequence_sha1"]
    pos_col = "position_class_human10" if "position_class_human10" in df.columns else "position_class"
    df["linker_or_nonlinker"] = df[pos_col].map(linker_or_nonlinker)
    return df


def build_tables(args: argparse.Namespace) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, object]]:
    if args.top_n < 1:
        raise ValueError("--top-n must be >= 1")
    communities = pd.read_csv(args.communities_tsv, sep="\t")
    pifc_map = pd.read_csv(args.pifc_mapping_tsv, sep="\t")
    manifest = pd.read_csv(args.training_manifest_tsv, sep="\t")

    target_members = build_target_members(pifc_map, communities)
    manifest_lookup = manifest.set_index("species").to_dict(orient="index")

    output_rows: list[dict[str, object]] = []
    audit_rows: list[dict[str, object]] = []
    stage6_cache: dict[str, pd.DataFrame] = {}

    for target in target_members.itertuples(index=False):
        species_meta = manifest_lookup[target.species]
        stage6_path = Path(species_meta["stage6_assignment_path"])
        if target.species not in stage6_cache:
            stage6_cache[target.species] = load_stage6(stage6_path, args.gate_column)
        df = stage6_cache[target.species]
        cluster_df = df.loc[df["assigned_cluster"].eq(int(target.assigned_cluster))].copy()
        gate_df = cluster_df.loc[cluster_df["gate_keep"]].copy()
        collapsed = collapse_duplicates(gate_df)
        top = collapsed.head(args.top_n).copy()

        audit_rows.append(
            {
                "pifc_id": target.pifc_id,
                "community_id": target.community_id,
                "species": target.species,
                "scientific_name": species_meta["scientific_name"],
                "chinese_name": species_meta["chinese_name"],
                "final_k": int(species_meta["final_k"]),
                "cluster_label": target.cluster_label,
                "raw_assigned_idr_n": int(len(cluster_df)),
                "gate_pass_idr_n": int(len(gate_df)),
                "deduplicated_gate_pass_idr_n": int(len(collapsed)),
                "output_idr_n": int(len(top)),
                "short_of_top_n": bool(len(top) < args.top_n),
                "no_gate_pass_idr": bool(len(gate_df) == 0),
                "gate_column": args.gate_column,
                "stage6_assignment_path": str(stage6_path),
            }
        )

        for rank, row in enumerate(top.itertuples(index=False), start=1):
            output_rows.append(
                {
                    "pifc_id": target.pifc_id,
                    "community_id": target.community_id,
                    "evidence_tier": target.evidence_tier,
                    "species": target.species,
                    "scientific_name": species_meta["scientific_name"],
                    "chinese_name": species_meta["chinese_name"],
                    "final_k": int(species_meta["final_k"]),
                    "broad_clade": species_meta.get("broad_clade", ""),
                    "fine_clade": species_meta.get("fine_clade", ""),
                    "cluster_label": target.cluster_label,
                    "rank_within_species_cluster": rank,
                    "gene_id": clean_text(row.gene_id),
                    "gene_key_used": clean_text(row.gene_key_used),
                    "gene_key_source": clean_text(row.gene_key_source),
                    "protein_id": clean_text(row.protein_id),
                    "idr_id": clean_text(row.idr_id),
                    "idr_index": row.idr_index,
                    "start": row.start,
                    "end": row.end,
                    "length": row.length,
                    "position_class_human10": clean_text(getattr(row, "position_class_human10", "")),
                    "linker_or_nonlinker": clean_text(row.linker_or_nonlinker),
                    "nearest_centroid_euclid": row.nearest_centroid_euclid,
                    "d_min": row.d_min,
                    "sequence_sha1": clean_text(row.sequence_sha1),
                    "sequence": clean_text(row.sequence),
                    "dedup_key": clean_text(row.dedup_key),
                    "collapsed_idr_n": int(row.collapsed_idr_n),
                    "collapsed_idr_ids": clean_text(row.collapsed_idr_ids),
                    "collapsed_protein_ids": clean_text(row.collapsed_protein_ids),
                    "collapsed_coordinates": clean_text(row.collapsed_coordinates),
                    "stage6_assignment_path": str(stage6_path),
                }
            )

    out = pd.DataFrame(output_rows)
    audit = pd.DataFrame(audit_rows)
    metadata = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "communities_tsv": str(args.communities_tsv),
        "training_manifest_tsv": str(args.training_manifest_tsv),
        "pifc_mapping_tsv": str(args.pifc_mapping_tsv),
        "top_n_after_dedup": int(args.top_n),
        "gate_column": args.gate_column,
        "deduplication_key": "gene_key_used + exact IDR sequence SHA1; gene_key_used is gene_id when present, otherwise protein_id",
        "typicality_sort": "nearest_centroid_euclid ascending, then d_min descending, then stable IDs",
        "target_species_cluster_n": int(len(target_members)),
        "output_representative_idr_n": int(len(out)),
        "short_of_top_n_species_cluster_n": int(audit["short_of_top_n"].sum()) if not audit.empty else 0,
        "no_gate_pass_species_cluster_n": int(audit["no_gate_pass_idr"].sum()) if not audit.empty else 0,
    }
    return out, audit, target_members, metadata


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    representatives, audit, targets, metadata = build_tables(args)
    representatives.to_csv(args.output_dir / "pifc_representative_idrs_top10.tsv", sep="\t", index=False)
    audit.to_csv(args.output_dir / "pifc_representative_idrs_top10_audit.tsv", sep="\t", index=False)
    targets.to_csv(args.output_dir / "pifc_member_species_clusters.tsv", sep="\t", index=False)
    (args.output_dir / "run_metadata.json").write_text(json.dumps(metadata, ensure_ascii=False, indent=2) + "\n")


if __name__ == "__main__":
    main()
