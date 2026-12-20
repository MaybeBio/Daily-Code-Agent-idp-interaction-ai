"""Project native cluster centroids onto the study pIFC reference."""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

ROOT = Path(__file__).resolve().parents[2]

GO_KEGG_FILES = {
    "GO_BP": "go_bp_enrichment_all_clusters.tsv",
    "GO_MF": "go_mf_enrichment_all_clusters.tsv",
    "GO_CC": "go_cc_enrichment_all_clusters.tsv",
    "KEGG": "kegg_enrichment_all_clusters.tsv",
}
KEGG_SPECIES_SUFFIX_RE = re.compile(
    r"\s+-\s+[A-Z][A-Za-z]+(?:\s+[A-Za-z0-9_.-]+)+(?:\s+\([^)]*\))?\s*$"
)


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--native", type=Path, default=ROOT / "results/validation_labels")
    ap.add_argument("--manifest", type=Path, default=ROOT / "data/validation/native_sources.tsv")
    ap.add_argument("--reference-bundle", type=Path, default=ROOT / "data/reference")
    ap.add_argument("--out", dest="output_dir", type=Path, required=True, help="New output directory")
    ap.add_argument(
        "--sqdist-threshold-column",
        default="family_sqdist_q95",
        help="Frozen pIFC member-envelope distance column used for validation projection.",
    )
    ap.add_argument(
        "--cosine-threshold-column",
        default="family_cosine_q05",
        help="Frozen pIFC member-envelope cosine column used for validation projection.",
    )
    return ap.parse_args()


def require_file(path: Path) -> None:
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(str(path))


def cluster_label(value: int | str) -> str:
    return f"Cluster_{int(value):02d}"


def normalize_kegg_description(desc: object) -> str:
    raw = str(desc).strip()
    base = KEGG_SPECIES_SUFFIX_RE.sub("", raw).strip()
    return base or raw


def load_centroids(path: Path) -> tuple[pd.DataFrame, list[str]]:
    require_file(path)
    df = pd.read_csv(path, sep="\t")
    if "cluster" not in df.columns:
        raise ValueError(f"Missing cluster column: {path}")
    feature_cols = [c for c in df.columns if c != "cluster"]
    if len(feature_cols) != 90:
        raise ValueError(f"Expected 90 features in {path}, found {len(feature_cols)}")
    df["cluster"] = df["cluster"].astype(int)
    df["cluster_label"] = df["cluster"].map(cluster_label)
    return df[["cluster", "cluster_label", *feature_cols]].copy(), feature_cols


def load_stage6_summary(path: Path) -> pd.DataFrame:
    require_file(path)
    df = pd.read_csv(path, sep="\t")
    if "cluster_label" not in df.columns:
        df["cluster_label"] = df["assigned_cluster"].map(cluster_label)
    return df


def sort_enrichment(df: pd.DataFrame) -> pd.DataFrame:
    for col in ["p.adjust", "p_adj", "padj", "qvalue"]:
        if col in df.columns:
            return df.sort_values([col, "Description"], ascending=[True, True])
    return df.sort_values(["Description"])


def load_stage7_cluster_terms(stage7_dir: Path) -> dict[str, dict[str, object]]:
    out: dict[str, dict[str, object]] = {}
    for source, filename in GO_KEGG_FILES.items():
        path = stage7_dir / filename
        if not path.exists() or path.stat().st_size == 0:
            continue
        df = pd.read_csv(path, sep="\t")
        if df.empty or "cluster_label" not in df.columns:
            continue
        for label, subdf in df.groupby("cluster_label"):
            ordered = sort_enrichment(subdf.copy())
            top = ordered.iloc[0]
            desc = str(top.get("Description", "")).strip()
            if source == "KEGG":
                desc = normalize_kegg_description(desc)
            out.setdefault(str(label), {})[f"{source.lower()}_term_n"] = int(len(subdf))
            out.setdefault(str(label), {})[f"{source.lower()}_top_term"] = desc
    return out


def cosine_to_matrix(query: np.ndarray, ref: np.ndarray) -> np.ndarray:
    qnorm = np.linalg.norm(query, axis=1, keepdims=True)
    rnorm = np.linalg.norm(ref, axis=1, keepdims=True).T
    denom = np.clip(qnorm * rnorm, a_min=1e-12, a_max=None)
    return (query @ ref.T) / denom


def main() -> None:
    args = parse_args()
    if args.output_dir.exists():
        raise FileExistsError(args.output_dir)
    sources = pd.read_csv(args.manifest, sep="\t", dtype=str)
    if sources.empty or sources["species"].duplicated().any():
        raise ValueError("Expected one row per native proteome.")
    family_centroids_path = args.reference_bundle / "pifc_family_centroids.tsv"
    family_calib_path = args.reference_bundle / "pifc_family_calibration.tsv"
    require_file(family_centroids_path)
    require_file(family_calib_path)

    family_centroids = pd.read_csv(family_centroids_path, sep="\t")
    family_calib = pd.read_csv(family_calib_path, sep="\t")
    for col in [args.sqdist_threshold_column, args.cosine_threshold_column]:
        if col not in family_calib.columns:
            raise ValueError(f"Missing calibration column {col}: {family_calib_path}")

    meta_cols = {"pifc_id", "member_species_n", "member_clade_n", "reference_centroid_policy"}
    feature_cols = [c for c in family_centroids.columns if c not in meta_cols]
    if len(feature_cols) != 90:
        raise ValueError(f"Expected 90 pIFC reference features, found {len(feature_cols)}")

    ref_matrix = family_centroids[feature_cols].to_numpy(dtype=float)
    pifc_ids = family_centroids["pifc_id"].astype(str).tolist()
    calib_lookup = family_calib.set_index("pifc_id").to_dict(orient="index")

    candidate_rows: list[dict[str, object]] = []
    top_rows: list[dict[str, object]] = []

    for species in sources["species"]:
        stage6_dir = stage7_dir = args.native / species
        centroid_path = stage6_dir / "centroids.tsv"
        k = int(pd.read_csv(stage6_dir / "mapping_qc_summary.tsv", sep="\t")["cluster_count"].item())
        for filename in GO_KEGG_FILES.values():
            if not (stage7_dir / filename).is_file():
                raise FileNotFoundError(stage7_dir / filename)
        centroids, centroid_features = load_centroids(centroid_path)
        if sorted(centroids["cluster"]) != list(range(k)):
            raise ValueError(f"Missing or duplicated native clusters: {species}")
        if centroid_features != feature_cols:
            raise ValueError(f"Feature order mismatch for {species}: {centroid_path}")
        summary = load_stage6_summary(stage6_dir / "cluster_summary.tsv")
        summary_lookup = summary.set_index("cluster_label").to_dict(orient="index")
        term_lookup = load_stage7_cluster_terms(stage7_dir)

        query = centroids[feature_cols].to_numpy(dtype=float)
        sqdist = cdist(query, ref_matrix, metric="sqeuclidean")
        cosine = cosine_to_matrix(query, ref_matrix)

        for i, crow in centroids.iterrows():
            cluster = str(crow["cluster_label"])
            stage6_meta = summary_lookup.get(cluster, {})
            stage7_meta = term_lookup.get(cluster, {})
            per_cluster_rows = []
            for j, pifc_id in enumerate(pifc_ids):
                calib = calib_lookup[pifc_id]
                sq_thr = float(calib[args.sqdist_threshold_column])
                cos_thr = float(calib[args.cosine_threshold_column])
                row = {
                    "species": species,
                    "final_k": k,
                    "cluster_label": cluster,
                    "assigned_cluster": int(crow["cluster"]),
                    "pifc_id": pifc_id,
                    "sqdist_to_pifc_centroid": float(sqdist[i, j]),
                    "cosine_to_pifc_centroid": float(cosine[i, j]),
                    "sqdist_threshold_column": args.sqdist_threshold_column,
                    "sqdist_threshold": sq_thr,
                    "cosine_threshold_column": args.cosine_threshold_column,
                    "cosine_threshold": cos_thr,
                    "passes_frozen_pifc_envelope": bool(sqdist[i, j] <= sq_thr and cosine[i, j] >= cos_thr),
                    "mapped_idr_n": int(stage6_meta.get("idr_count", stage6_meta.get("mapped_idr_n", 0)) or 0),
                    "mapped_gene_n": int(stage6_meta.get("gene_count", stage6_meta.get("mapped_gene_n", 0)) or 0),
                    **stage7_meta,
                }
                per_cluster_rows.append(row)
                candidate_rows.append(row)
            ranked = sorted(
                per_cluster_rows,
                key=lambda r: (
                    not bool(r["passes_frozen_pifc_envelope"]),
                    float(r["sqdist_to_pifc_centroid"]),
                    -float(r["cosine_to_pifc_centroid"]),
                    str(r["pifc_id"]),
                ),
            )
            best = ranked[0].copy()
            best["projected_pifc_id"] = best["pifc_id"] if best["passes_frozen_pifc_envelope"] else "NA"
            best["projection_policy"] = (
                f"nearest_frozen_pifc_centroid_with_"
                f"{args.sqdist_threshold_column}_and_{args.cosine_threshold_column}_member_envelope"
            )
            top_rows.append(best)

    all_candidates = pd.DataFrame(candidate_rows)
    top_calls = pd.DataFrame(top_rows)

    args.output_dir.mkdir(parents=True)
    all_candidates.to_csv(args.output_dir / "projection_all_candidates.tsv", sep="\t", index=False)
    top_calls.to_csv(args.output_dir / "projection_top_calls.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
