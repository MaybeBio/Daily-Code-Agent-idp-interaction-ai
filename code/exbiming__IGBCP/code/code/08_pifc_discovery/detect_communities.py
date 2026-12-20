#!/usr/bin/env python3

from __future__ import annotations

import argparse
import json
import math
import random
import re
from collections import defaultdict
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score

try:
    import igraph as ig
except ImportError as exc:  # pragma: no cover
    raise SystemExit("python-igraph is required for stage08 graph-community v3") from exc

try:
    import leidenalg
except ImportError:
    leidenalg = None


GO_KEGG_FILES = {
    "GO_BP": "go_bp_enrichment_all_clusters.tsv",
    "GO_MF": "go_mf_enrichment_all_clusters.tsv",
    "GO_CC": "go_cc_enrichment_all_clusters.tsv",
    "KEGG": "kegg_enrichment_all_clusters.tsv",
}

GENERIC_TERMS = {"biological_process", "molecular_function", "cellular_component"}
DEFAULT_EXCLUDED = {"oind_asm465", "osat_mh63", "osat_ir64"}
DEFAULT_STAGE08_ROOT = Path("./Studu_line/stage_08_pan_plant_alignment_naming")
DEFAULT_CLADE_MAP = DEFAULT_STAGE08_ROOT / "panel17_tree_informed_clades_2026-04-21.tsv"
KEGG_SPECIES_SUFFIX_RE = re.compile(
    r"\s+-\s+[A-Z][A-Za-z]+(?:\s+[A-Za-z0-9_.-]+)+(?:\s+\([^)]*\))?\s*$"
)


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(
        description=(
            "Tree-informed pooled17 graph-community discovery for stage08. "
            "This v3 implementation uses species summaries and fine-clade leaveout checks."
        )
    )
    ap.add_argument("--manifest", required=True, type=Path, help="Canonical species manifest TSV")
    ap.add_argument("--clade-map", type=Path, default=DEFAULT_CLADE_MAP, help="Fixed panel17 broad/fine clade map TSV")
    ap.add_argument("--output-dir", required=True, type=Path, help="Output directory")
    ap.add_argument(
        "--excluded-species",
        default="oind_asm465,osat_mh63,osat_ir64",
        help="Comma-separated species excluded from pooled17 discovery",
    )
    ap.add_argument("--t-cos-list", default="0.86,0.88,0.90,0.92", help="Comma-separated cosine thresholds")
    ap.add_argument("--resolution-list", default="0.50,0.75,1.00,1.25,1.50", help="Comma-separated Leiden resolutions")
    ap.add_argument("--seed-runs", type=int, default=10)
    ap.add_argument("--bootstrap-n", type=int, default=30)
    ap.add_argument("--null-n", type=int, default=100)
    ap.add_argument("--screen-topn", type=int, default=2)
    ap.add_argument(
        "--n-jobs",
        type=int,
        default=1,
        help=(
            "Total process budget for independent parameter evaluations and "
            "independent bootstrap/null/leaveout repeats [default: 1]"
        ),
    )
    ap.add_argument("--allow-louvain-fallback", action="store_true")
    ap.add_argument("--random-seed", type=int, default=1)
    return ap.parse_args()


def parse_csv_arg(raw: str) -> list[str]:
    return [x.strip() for x in raw.split(",") if x.strip()]


def format_cluster_label(cluster: int | str) -> str:
    return f"Cluster_{int(cluster):02d}"


def normalize_kegg_description(desc: str) -> str:
    """Collapse species-suffixed KEGG pathway descriptions to cross-species base terms."""
    raw = str(desc).strip()
    base = KEGG_SPECIES_SUFFIX_RE.sub("", raw).strip()
    return base or raw


def term_support_key(source: str, term_id: str, desc: str) -> tuple[str, str]:
    if source == "KEGG":
        return "KEGG_BASE_DESCRIPTION", normalize_kegg_description(desc)
    return str(term_id), str(desc)


def cosine_matrix(x: np.ndarray) -> np.ndarray:
    norms = np.linalg.norm(x, axis=1, keepdims=True)
    norms[norms == 0.0] = 1.0
    x_norm = x / norms
    return np.clip(x_norm @ x_norm.T, -1.0, 1.0)


def pairwise_pearson(x: np.ndarray) -> np.ndarray:
    centered = x - x.mean(axis=1, keepdims=True)
    norms = np.linalg.norm(centered, axis=1, keepdims=True)
    norms[norms == 0.0] = 1.0
    return np.clip((centered / norms) @ (centered / norms).T, -1.0, 1.0)


def load_manifest(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    required = {
        "species",
        "scientific_name",
        "chinese_name",
        "source_cohort",
        "final_k",
        "centroid_path",
        "prior_path",
        "stage6_assignment_path",
        "stage6_cluster_summary_path",
        "stage7_dir",
    }
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing manifest columns: {sorted(missing)}")
    if "stage08_group" not in df.columns:
        df["stage08_group"] = "panel17"
    return df


def load_clade_map(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    required = {"panel_id", "scientific_name", "broad_clade", "fine_clade"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing clade map columns: {sorted(missing)}")
    return df


def prepare_training_manifest(manifest_df: pd.DataFrame, clade_df: pd.DataFrame, excluded_species: set[str]) -> pd.DataFrame:
    out = manifest_df.loc[~manifest_df["species"].isin(excluded_species)].copy()
    # A saved training manifest may already include notes from earlier clade joins.
    out = out.drop(columns=["broad_clade", "fine_clade", "tree_note",
                            "tree_note_x", "tree_note_y"], errors="ignore")
    out = out.merge(clade_df.rename(columns={"panel_id": "species"}), on=["species", "scientific_name"], how="left", validate="one_to_one")
    if out[["broad_clade", "fine_clade"]].isna().any().any():
        missing_species = out.loc[out["broad_clade"].isna(), "species"].tolist()
        raise ValueError(f"Missing clade assignments for: {missing_species}")
    return out.sort_values(["species"]).reset_index(drop=True)


def load_centroids(path: Path) -> tuple[pd.DataFrame, list[str]]:
    df = pd.read_csv(path, sep="\t")
    feature_cols = [c for c in df.columns if c != "cluster"]
    if len(feature_cols) != 90:
        raise ValueError(f"Expected 90 centroid features in {path}, found {len(feature_cols)}")
    df["cluster"] = df["cluster"].astype(int)
    df["cluster_label"] = df["cluster"].map(format_cluster_label)
    return df[["cluster", "cluster_label"] + feature_cols].copy(), feature_cols


def load_stage5_cluster_assignments(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    df["assigned_cluster"] = df["assigned_cluster"].astype(int)
    df["cluster_label"] = df["assigned_cluster"].map(format_cluster_label)
    return df


def load_stage6_cluster_summary(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    df["assigned_cluster"] = df["assigned_cluster"].astype(int)
    df["cluster_label"] = df["assigned_cluster"].map(format_cluster_label)
    return df


def load_stage7_terms(stage7_dir: Path) -> dict[tuple[str, str], list[tuple[str, str]]]:
    out: dict[tuple[str, str], list[tuple[str, str]]] = {}
    for source, filename in GO_KEGG_FILES.items():
        path = stage7_dir / filename
        if not path.exists() or path.stat().st_size == 0:
            continue
        df = pd.read_csv(path, sep="\t")
        if df.empty:
            continue
        for cluster_label, subdf in df.groupby("cluster_label"):
            out[(cluster_label, source)] = list(
                zip(subdf["ID"].astype(str).tolist(), subdf["Description"].astype(str).tolist())
            )
    return out


def derive_stage3_table_path(prior_path: Path) -> Path:
    return prior_path.parents[1] / "tables" / "all_idrs_w_zscores.tsv.gz"


def load_stage3_feature_table(path: Path, feature_cols: list[str]) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", compression="gzip", usecols=["idr_id"] + feature_cols)


def build_node_tables(
    manifest_df: pd.DataFrame,
) -> tuple[pd.DataFrame, list[str], dict[tuple[str, str], np.ndarray], dict[tuple[str, str], dict]]:
    node_rows: list[dict[str, object]] = []
    feature_cols: list[str] | None = None
    feature_map: dict[tuple[str, str], np.ndarray] = {}
    meta_map: dict[tuple[str, str], dict] = {}

    for _, row in manifest_df.iterrows():
        species = row["species"]
        centroid_df, feat_cols = load_centroids(Path(row["centroid_path"]))
        if feature_cols is None:
            feature_cols = feat_cols
        elif feature_cols != feat_cols:
            raise ValueError(f"Feature column mismatch for {species}")

        stage5_assign = load_stage5_cluster_assignments(Path(row["centroid_path"]).with_name("cluster_assignment.tsv"))
        train_counts = stage5_assign.groupby("cluster_label").size().to_dict()
        stage6_summary = load_stage6_cluster_summary(Path(row["stage6_cluster_summary_path"]))
        stage6_lookup = stage6_summary.set_index("cluster_label").to_dict(orient="index")
        term_lookup = load_stage7_terms(Path(row["stage7_dir"]))

        for _, crow in centroid_df.iterrows():
            cluster_label = crow["cluster_label"]
            feats = crow[feature_cols].to_numpy(dtype=float)
            node_id = f"{species}|{cluster_label}"
            meta = stage6_lookup.get(cluster_label, {})
            term_bp = term_lookup.get((cluster_label, "GO_BP"), [])
            term_mf = term_lookup.get((cluster_label, "GO_MF"), [])
            term_cc = term_lookup.get((cluster_label, "GO_CC"), [])
            term_kegg = term_lookup.get((cluster_label, "KEGG"), [])
            row_dict = {
                "node_id": node_id,
                "species": species,
                "scientific_name": row["scientific_name"],
                "chinese_name": row["chinese_name"],
                "source_cohort": row["source_cohort"],
                "stage08_group": row["stage08_group"],
                "broad_clade": row["broad_clade"],
                "fine_clade": row["fine_clade"],
                "final_k": int(row["final_k"]),
                "cluster": int(crow["cluster"]),
                "cluster_label": cluster_label,
                "training_idr_n": int(train_counts.get(cluster_label, 0)),
                "mapped_idr_n": int(meta.get("idr_count", 0)),
                "mapped_gene_n": int(meta.get("gene_count", 0)),
                "go_bp_term_n": len(term_bp),
                "go_mf_term_n": len(term_mf),
                "go_cc_term_n": len(term_cc),
                "kegg_term_n": len(term_kegg),
                "centroid_path": row["centroid_path"],
                "prior_path": row["prior_path"],
                "stage6_assignment_path": row["stage6_assignment_path"],
                "stage6_cluster_summary_path": row["stage6_cluster_summary_path"],
                "stage7_dir": row["stage7_dir"],
            }
            for fcol, fval in zip(feature_cols, feats):
                row_dict[fcol] = float(fval)
            node_rows.append(row_dict)
            feature_map[(species, cluster_label)] = feats
            meta_map[(species, cluster_label)] = {
                "broad_clade": row["broad_clade"],
                "fine_clade": row["fine_clade"],
                "terms": {"GO_BP": term_bp, "GO_MF": term_mf, "GO_CC": term_cc, "KEGG": term_kegg},
            }
    return pd.DataFrame(node_rows), feature_cols or [], feature_map, meta_map


def build_edge_table(node_df: pd.DataFrame, feature_cols: list[str]) -> pd.DataFrame:
    arr = node_df[feature_cols].to_numpy(dtype=float)
    cos = cosine_matrix(arr)
    pear = pairwise_pearson(arr)
    rows: list[dict[str, object]] = []
    node_ids = node_df["node_id"].tolist()
    species = node_df["species"].tolist()
    groups = node_df["stage08_group"].tolist()
    broad = node_df["broad_clade"].tolist()
    fine = node_df["fine_clade"].tolist()
    for i in range(len(node_df)):
        for j in range(i + 1, len(node_df)):
            if species[i] == species[j]:
                continue
            rows.append(
                {
                    "node_a": node_ids[i],
                    "node_b": node_ids[j],
                    "species_a": species[i],
                    "species_b": species[j],
                    "group_a": groups[i],
                    "group_b": groups[j],
                    "broad_clade_a": broad[i],
                    "broad_clade_b": broad[j],
                    "fine_clade_a": fine[i],
                    "fine_clade_b": fine[j],
                    "cosine_similarity": float(cos[i, j]),
                    "pearson_similarity": float(pear[i, j]),
                }
            )
    return pd.DataFrame(rows).sort_values(["species_a", "species_b", "node_a", "node_b"]).reset_index(drop=True)


def build_graph(node_df: pd.DataFrame, edge_df: pd.DataFrame, t_cos: float) -> tuple[ig.Graph, list[str]]:
    node_ids = node_df["node_id"].tolist()
    node_index = {node: idx for idx, node in enumerate(node_ids)}
    keep = edge_df.loc[edge_df["cosine_similarity"] >= t_cos].copy()
    graph = ig.Graph()
    graph.add_vertices(len(node_ids))
    graph.vs["name"] = node_ids
    if not keep.empty:
        edges = [(node_index[a], node_index[b]) for a, b in keep[["node_a", "node_b"]].itertuples(index=False)]
        graph.add_edges(edges)
        graph.es["weight"] = keep["cosine_similarity"].astype(float).tolist()
    return graph, node_ids


def run_partition(graph: ig.Graph, resolution: float, seed: int, allow_louvain_fallback: bool) -> tuple[list[int], str]:
    if graph.ecount() == 0:
        return list(range(graph.vcount())), "singleton"
    if leidenalg is not None:
        part = leidenalg.find_partition(
            graph,
            leidenalg.RBConfigurationVertexPartition,
            weights=graph.es["weight"],
            resolution_parameter=resolution,
            seed=seed,
        )
        return list(part.membership), "leiden"
    if allow_louvain_fallback:
        part = graph.community_multilevel(weights=graph.es["weight"], resolution=resolution)
        return list(part.membership), "louvain_fallback"
    raise RuntimeError("leidenalg unavailable and fallback not allowed")


def membership_to_communities(node_ids: list[str], membership: list[int]) -> list[list[str]]:
    groups: dict[int, list[str]] = defaultdict(list)
    for node_id, label in zip(node_ids, membership):
        groups[int(label)].append(node_id)
    return [sorted(v) for _, v in sorted(groups.items(), key=lambda kv: (len(kv[1]) * -1, kv[0]))]


def mean_pairwise_ari(memberships: list[list[int]]) -> tuple[float, int]:
    if len(memberships) < 2:
        return 1.0, 0
    vals = []
    for i in range(len(memberships)):
        for j in range(i + 1, len(memberships)):
            vals.append(adjusted_rand_score(memberships[i], memberships[j]))
    return float(np.mean(vals)), len(vals)


def choose_reference_run(memberships: list[list[int]]) -> int:
    if len(memberships) == 1:
        return 0
    mean_ari = []
    for i in range(len(memberships)):
        vals = []
        for j in range(len(memberships)):
            if i == j:
                continue
            vals.append(adjusted_rand_score(memberships[i], memberships[j]))
        mean_ari.append(float(np.mean(vals)) if vals else 1.0)
    return int(np.argmax(mean_ari))


def best_jaccard(target: set[str], candidates: Iterable[set[str]]) -> float:
    best = 0.0
    for cand in candidates:
        union = target | cand
        if union:
            best = max(best, len(target & cand) / len(union))
    return float(best)


def build_species_summaries(
    community_nodes: list[str],
    feature_map: dict[tuple[str, str], np.ndarray],
    meta_map: dict[tuple[str, str], dict],
) -> tuple[dict[str, list[str]], dict[str, np.ndarray], np.ndarray, np.ndarray]:
    by_species: dict[str, list[str]] = defaultdict(list)
    for node in community_nodes:
        species, _cluster = node.split("|", 1)
        by_species[species].append(node)
    species_vectors: dict[str, np.ndarray] = {}
    for species, members in sorted(by_species.items()):
        mats = [feature_map[(species, member.split("|", 1)[1])] for member in sorted(members)]
        species_vectors[species] = np.vstack(mats).mean(axis=0)
    species_balanced_centroid = np.vstack([species_vectors[s] for s in sorted(species_vectors)]).mean(axis=0)
    by_fine_clade: dict[str, list[np.ndarray]] = defaultdict(list)
    for species, vec in species_vectors.items():
        first_member = sorted(by_species[species])[0]
        fine_clade = meta_map[(species, first_member.split("|", 1)[1])]["fine_clade"]
        by_fine_clade[fine_clade].append(vec)
    fine_clade_vectors = [np.vstack(vs).mean(axis=0) for _clade, vs in sorted(by_fine_clade.items())]
    clade_balanced_centroid = np.vstack(fine_clade_vectors).mean(axis=0)
    return {k: sorted(v) for k, v in by_species.items()}, species_vectors, species_balanced_centroid, clade_balanced_centroid


def summarise_terms(species_members: dict[str, list[str]], meta_map: dict[tuple[str, str], dict]) -> dict[str, object]:
    support_by_source: dict[str, dict[tuple[str, str], set[str]]] = defaultdict(lambda: defaultdict(set))
    fine_support_by_source: dict[str, dict[tuple[str, str], set[str]]] = defaultdict(lambda: defaultdict(set))
    raw_desc_by_source: dict[str, dict[tuple[str, str], set[str]]] = defaultdict(lambda: defaultdict(set))
    raw_id_by_source: dict[str, dict[tuple[str, str], set[str]]] = defaultdict(lambda: defaultdict(set))
    for species, members in species_members.items():
        species_clades = set()
        for member in members:
            cluster_label = member.split("|", 1)[1]
            meta = meta_map[(species, cluster_label)]
            species_clades.add(meta["fine_clade"])
            for source, terms in meta["terms"].items():
                for term_id, desc in terms:
                    key = term_support_key(source, term_id, desc)
                    support_by_source[source][key].add(species)
                    raw_desc_by_source[source][key].add(str(desc))
                    raw_id_by_source[source][key].add(str(term_id))
        for member in members:
            cluster_label = member.split("|", 1)[1]
            meta = meta_map[(species, cluster_label)]
            for source, terms in meta["terms"].items():
                for term_id, desc in terms:
                    fine_support_by_source[source][term_support_key(source, term_id, desc)].update(species_clades)

    species_n = len(species_members)
    required_support = max(3, math.ceil(0.4 * species_n))
    top: dict[str, object] = {}
    namespace_convergent_n = 0
    for source in ["GO_BP", "GO_MF", "GO_CC", "KEGG"]:
        rows = []
        for (term_id, desc), species_hits in support_by_source[source].items():
            fine_hits = fine_support_by_source[source][(term_id, desc)]
            raw_desc_examples = "; ".join(sorted(raw_desc_by_source[source][(term_id, desc)])[:8])
            raw_term_ids = "; ".join(sorted(raw_id_by_source[source][(term_id, desc)])[:16])
            rows.append((len(species_hits), len(fine_hits), term_id, desc, raw_term_ids, raw_desc_examples))
        rows.sort(key=lambda x: (-x[0], -x[1], x[3]))
        if rows:
            support_n, fine_support_n, term_id, desc, raw_term_ids, raw_desc_examples = rows[0]
            if desc.strip().lower() in GENERIC_TERMS and len(rows) > 1:
                support_n, fine_support_n, term_id, desc, raw_term_ids, raw_desc_examples = rows[1]
            tied_descs = [
                row_desc
                for row_support_n, row_fine_support_n, _row_term_id, row_desc, _row_raw_ids, _row_raw_desc in rows
                if row_support_n == support_n and row_fine_support_n == fine_support_n
            ]
            top[f"top_{source.lower()}"] = desc
            top[f"{source.lower()}_species_support_n"] = int(support_n)
            top[f"{source.lower()}_fine_clade_support_n"] = int(fine_support_n)
            if source == "KEGG":
                top["top_kegg_source_term_ids"] = raw_term_ids
                top["top_kegg_raw_description_examples"] = raw_desc_examples
                top["top_kegg_tied_base_terms"] = "; ".join(sorted(tied_descs)[:12])
                top["top_kegg_tied_base_term_n"] = int(len(tied_descs))
            if source.startswith("GO_") and support_n >= required_support:
                namespace_convergent_n += 1
        else:
            top[f"top_{source.lower()}"] = ""
            top[f"{source.lower()}_species_support_n"] = 0
            top[f"{source.lower()}_fine_clade_support_n"] = 0
            if source == "KEGG":
                top["top_kegg_source_term_ids"] = ""
                top["top_kegg_raw_description_examples"] = ""
                top["top_kegg_tied_base_terms"] = ""
                top["top_kegg_tied_base_term_n"] = 0
    top["go_namespace_convergent_n"] = int(namespace_convergent_n)
    return top


def evaluate_partition(
    parameter_id: str,
    run_role: str,
    node_ids: list[str],
    memberships: list[list[int]],
    feature_map: dict[tuple[str, str], np.ndarray],
    meta_map: dict[tuple[str, str], dict],
) -> tuple[pd.DataFrame, dict[str, object], int]:
    ref_idx = choose_reference_run(memberships)
    ref_comms = membership_to_communities(node_ids, memberships[ref_idx])
    run_sets = [list(map(set, membership_to_communities(node_ids, m))) for m in memberships]

    community_rows: list[dict[str, object]] = []
    for i, comm_nodes in enumerate(ref_comms, start=1):
        comm_set = set(comm_nodes)
        jaccards = [best_jaccard(comm_set, cand_sets) for ridx, cand_sets in enumerate(run_sets) if ridx != ref_idx]
        seed_jaccard_mean = float(np.mean(jaccards)) if jaccards else 1.0
        species_members, _species_vectors, species_centroid, clade_centroid = build_species_summaries(comm_nodes, feature_map, meta_map)
        species_ids = sorted(species_members)
        broad_clades = sorted({meta_map[(species, members[0].split("|", 1)[1])]["broad_clade"] for species, members in species_members.items()})
        fine_clades = sorted({meta_map[(species, members[0].split("|", 1)[1])]["fine_clade"] for species, members in species_members.items()})
        species_multi_member_n = int(sum(len(members) > 1 for members in species_members.values()))
        duplicate_burden = 0.0 if not comm_nodes else (len(comm_nodes) - len(species_ids)) / len(comm_nodes)
        term_meta = summarise_terms(species_members, meta_map)
        community_rows.append(
            {
                "parameter_id": parameter_id,
                "run_role": run_role,
                "community_id": f"{parameter_id}_C{i:03d}",
                "member_n": len(comm_nodes),
                "member_ids": ",".join(comm_nodes),
                "species_n": len(species_ids),
                "species_ids": ",".join(species_ids),
                "species_multi_member_n": species_multi_member_n,
                "duplicate_burden": duplicate_burden,
                "seed_best_match_jaccard_mean": seed_jaccard_mean,
                "seed_stable": bool(seed_jaccard_mean >= 0.80),
                "broad_clade_n": len(broad_clades),
                "broad_clades": ",".join(broad_clades),
                "fine_clade_n": len(fine_clades),
                "fine_clades": ",".join(fine_clades),
                "candidate_community": bool(len(species_ids) >= 5 and len(broad_clades) >= 3),
                "species_balanced_centroid_json": json.dumps([round(float(x), 8) for x in species_centroid]),
                "clade_balanced_centroid_json": json.dumps([round(float(x), 8) for x in clade_centroid]),
                **term_meta,
            }
        )

    comm_df = pd.DataFrame(community_rows).sort_values(
        ["candidate_community", "species_n", "broad_clade_n", "fine_clade_n", "seed_best_match_jaccard_mean", "community_id"],
        ascending=[False, False, False, False, False, True],
    ).reset_index(drop=True)
    ari_mean, ari_pairs = mean_pairwise_ari(memberships)
    summary = {
        "parameter_id": parameter_id,
        "run_role": run_role,
        "community_n": int(len(comm_df)),
        "candidate_community_n": int(comm_df["candidate_community"].sum()) if not comm_df.empty else 0,
        "seed_stable_candidate_n": int(((comm_df["candidate_community"]) & (comm_df["seed_stable"]) & (comm_df["duplicate_burden"] <= 0.20)).sum()) if not comm_df.empty else 0,
        "mean_seed_stability": float(comm_df["seed_best_match_jaccard_mean"].mean()) if not comm_df.empty else 0.0,
        "mean_species_n": float(comm_df["species_n"].mean()) if not comm_df.empty else 0.0,
        "mean_broad_clade_n": float(comm_df["broad_clade_n"].mean()) if not comm_df.empty else 0.0,
        "mean_fine_clade_n": float(comm_df["fine_clade_n"].mean()) if not comm_df.empty else 0.0,
        "mean_duplicate_burden": float(comm_df["duplicate_burden"].mean()) if not comm_df.empty else 0.0,
        "pairwise_ari_mean": ari_mean,
        "pairwise_ari_n": int(ari_pairs),
        "reference_run_index": int(ref_idx),
    }
    return comm_df, summary, ref_idx


def load_cluster_member_matrices(manifest_df: pd.DataFrame, feature_cols: list[str]) -> dict[tuple[str, str], np.ndarray]:
    out: dict[tuple[str, str], np.ndarray] = {}
    for _, row in manifest_df.iterrows():
        species = row["species"]
        feat_df = load_stage3_feature_table(derive_stage3_table_path(Path(row["prior_path"])), feature_cols)
        assign_df = load_stage5_cluster_assignments(Path(row["centroid_path"]).with_name("cluster_assignment.tsv"))
        merged = assign_df.merge(feat_df, on="idr_id", how="left")
        for cluster_label, subdf in merged.groupby("cluster_label"):
            out[(species, cluster_label)] = subdf[feature_cols].to_numpy(dtype=float)
    return out


def bootstrap_node_df(
    node_df: pd.DataFrame,
    feature_cols: list[str],
    member_matrices: dict[tuple[str, str], np.ndarray],
    rng: np.random.Generator,
) -> pd.DataFrame:
    out = node_df.copy()
    feature_values = out[feature_cols].to_numpy(dtype=float, copy=True)
    for idx, row in out.iterrows():
        mat = member_matrices[(row["species"], row["cluster_label"])]
        sample_idx = rng.integers(0, mat.shape[0], size=mat.shape[0])
        feature_values[idx, :] = mat[sample_idx].mean(axis=0)
    out.loc[:, feature_cols] = feature_values
    return out


def precompute_bootstrap_feature_values(
    node_df: pd.DataFrame,
    feature_cols: list[str],
    member_matrices: dict[tuple[str, str], np.ndarray],
    bootstrap_n: int,
    random_seed: int,
) -> list[np.ndarray]:
    rng = np.random.default_rng(random_seed)
    row_keys = list(node_df[["species", "cluster_label"]].itertuples(index=False, name=None))
    out: list[np.ndarray] = []
    for _ in range(bootstrap_n):
        feature_values = np.empty((len(row_keys), len(feature_cols)), dtype=float)
        for idx, row_key in enumerate(row_keys):
            mat = member_matrices[row_key]
            sample_idx = rng.integers(0, mat.shape[0], size=mat.shape[0])
            feature_values[idx, :] = mat[sample_idx].mean(axis=0)
        out.append(feature_values)
    return out


def compute_bootstrap_support(
    main_comm_df: pd.DataFrame,
    resolution: float,
    t_cos: float,
    node_df: pd.DataFrame,
    feature_cols: list[str],
    member_matrices: dict[tuple[str, str], np.ndarray],
    allow_louvain_fallback: bool,
    bootstrap_n: int,
    random_seed: int,
    n_jobs: int,
) -> pd.DataFrame:
    targets = {row["community_id"]: set(row["member_ids"].split(",")) for _, row in main_comm_df.iterrows()}
    scores = defaultdict(list)
    bootstrap_feature_values = precompute_bootstrap_feature_values(
        node_df,
        feature_cols,
        member_matrices,
        bootstrap_n,
        random_seed,
    )

    def run_one(rep: int, feature_values: np.ndarray) -> dict[str, float]:
        rep_seed = random_seed + rep + 1
        boot_nodes = node_df.copy()
        boot_nodes.loc[:, feature_cols] = feature_values
        boot_edges = build_edge_table(boot_nodes, feature_cols)
        graph, node_ids = build_graph(boot_nodes, boot_edges, t_cos=t_cos)
        membership, _ = run_partition(graph, resolution=resolution, seed=rep_seed, allow_louvain_fallback=allow_louvain_fallback)
        boot_sets = list(map(set, membership_to_communities(node_ids, membership)))
        return {cid: best_jaccard(target, boot_sets) for cid, target in targets.items()}

    if n_jobs > 1 and bootstrap_n > 1:
        from joblib import Parallel, delayed

        rep_scores = Parallel(n_jobs=min(n_jobs, bootstrap_n), prefer="processes")(
            delayed(run_one)(rep, feature_values) for rep, feature_values in enumerate(bootstrap_feature_values)
        )
    else:
        rep_scores = [run_one(rep, feature_values) for rep, feature_values in enumerate(bootstrap_feature_values)]
    for rep_result in rep_scores:
        for cid, score in rep_result.items():
            scores[cid].append(score)
    rows = []
    for _, row in main_comm_df.iterrows():
        cid = row["community_id"]
        mean_score = float(np.mean(scores[cid])) if scores[cid] else 0.0
        rows.append({"community_id": cid, "bootstrap_best_match_jaccard_mean": mean_score, "bootstrap_stable": bool(mean_score >= 0.70)})
    return pd.DataFrame(rows)


def compute_leaveout_support(
    main_comm_df: pd.DataFrame,
    resolution: float,
    t_cos: float,
    node_df: pd.DataFrame,
    edge_df: pd.DataFrame,
    allow_louvain_fallback: bool,
    random_seed: int,
    n_jobs: int,
) -> pd.DataFrame:
    node_to_species = node_df.set_index("node_id")["species"].to_dict()
    node_to_fine = node_df.set_index("node_id")["fine_clade"].to_dict()
    all_species = sorted(node_df["species"].unique())
    all_fine_clades = sorted(node_df["fine_clade"].unique())

    def run_species_leaveout(species: str) -> tuple[str, list[set[str]]]:
        reduced_nodes = node_df.loc[node_df["species"] != species].copy().reset_index(drop=True)
        reduced_edges = edge_df.loc[(edge_df["species_a"] != species) & (edge_df["species_b"] != species)].copy()
        graph, node_ids = build_graph(reduced_nodes, reduced_edges, t_cos=t_cos)
        membership, _ = run_partition(graph, resolution=resolution, seed=random_seed, allow_louvain_fallback=allow_louvain_fallback)
        return species, list(map(set, membership_to_communities(node_ids, membership)))

    def run_fine_leaveout(fine_clade: str) -> tuple[str, list[set[str]]]:
        reduced_nodes = node_df.loc[node_df["fine_clade"] != fine_clade].copy().reset_index(drop=True)
        reduced_edges = edge_df.loc[(edge_df["fine_clade_a"] != fine_clade) & (edge_df["fine_clade_b"] != fine_clade)].copy()
        graph, node_ids = build_graph(reduced_nodes, reduced_edges, t_cos=t_cos)
        membership, _ = run_partition(graph, resolution=resolution, seed=random_seed, allow_louvain_fallback=allow_louvain_fallback)
        return fine_clade, list(map(set, membership_to_communities(node_ids, membership)))

    if n_jobs > 1:
        from joblib import Parallel, delayed

        species_items = Parallel(n_jobs=min(n_jobs, len(all_species)), prefer="processes")(
            delayed(run_species_leaveout)(species) for species in all_species
        )
        fine_items = Parallel(n_jobs=min(n_jobs, len(all_fine_clades)), prefer="processes")(
            delayed(run_fine_leaveout)(fine_clade) for fine_clade in all_fine_clades
        )
    else:
        species_items = [run_species_leaveout(species) for species in all_species]
        fine_items = [run_fine_leaveout(fine_clade) for fine_clade in all_fine_clades]
    species_reduced_sets = dict(species_items)
    fine_reduced_sets = dict(fine_items)

    rows = []
    for _, crow in main_comm_df.iterrows():
        member_nodes = crow["member_ids"].split(",") if crow["member_ids"] else []
        species_ids = crow["species_ids"].split(",") if crow["species_ids"] else []
        fine_clades = crow["fine_clades"].split(",") if crow["fine_clades"] else []
        species_scores = []
        for species in species_ids:
            target = {n for n in member_nodes if node_to_species[n] != species}
            species_scores.append(best_jaccard(target, species_reduced_sets.get(species, [])) if target else 0.0)
        fine_scores = []
        for fine_clade in fine_clades:
            target = {n for n in member_nodes if node_to_fine[n] != fine_clade}
            fine_scores.append(best_jaccard(target, fine_reduced_sets.get(fine_clade, [])) if target else 0.0)
        species_pass_fraction = float(np.mean([x >= 0.60 for x in species_scores])) if species_scores else 0.0
        fine_pass_fraction = float(np.mean([x >= 0.60 for x in fine_scores])) if fine_scores else 0.0
        rows.append(
            {
                "community_id": crow["community_id"],
                "species_leaveout_jaccard_mean": float(np.mean(species_scores)) if species_scores else 0.0,
                "species_leaveout_pass_fraction": species_pass_fraction,
                "species_leaveout_robust": bool(species_pass_fraction >= 0.80),
                "fine_clade_leaveout_jaccard_mean": float(np.mean(fine_scores)) if fine_scores else 0.0,
                "fine_clade_leaveout_pass_fraction": fine_pass_fraction,
                "fine_clade_leaveout_robust": bool(fine_pass_fraction >= 0.80),
            }
        )
    return pd.DataFrame(rows)


def apply_high_confidence_flags(comm_df: pd.DataFrame) -> pd.DataFrame:
    out = comm_df.copy()
    for col, default in [
        ("bootstrap_best_match_jaccard_mean", np.nan),
        ("species_leaveout_jaccard_mean", np.nan),
        ("species_leaveout_pass_fraction", np.nan),
        ("fine_clade_leaveout_jaccard_mean", np.nan),
        ("fine_clade_leaveout_pass_fraction", np.nan),
    ]:
        if col not in out.columns:
            out[col] = default
    for col in ["bootstrap_stable", "species_leaveout_robust", "fine_clade_leaveout_robust"]:
        if col not in out.columns:
            out[col] = False
    out["high_confidence_community"] = (
        out["candidate_community"]
        & out["seed_stable"]
        & out["bootstrap_stable"]
        & out["species_leaveout_robust"]
        & out["fine_clade_leaveout_robust"]
        & (out["duplicate_burden"] <= 0.20)
    )
    out["pifc_eligible"] = (
        out["high_confidence_community"]
        & (out["species_n"] >= 8)
        & (out["broad_clade_n"] >= 4)
        & (out["go_namespace_convergent_n"] >= 2)
    )
    return out


def summarize_parameter_comm_df(comm_df: pd.DataFrame, base_summary: dict[str, object], t_cos: float, resolution: float, algorithm_name: str) -> dict[str, object]:
    highconf = comm_df.loc[comm_df["high_confidence_community"]].copy()
    return {
        **base_summary,
        "t_cos": float(t_cos),
        "resolution": float(resolution),
        "algorithm": algorithm_name,
        "high_confidence_community_n": int(highconf.shape[0]),
        "functional_convergent_highconf_n": int((highconf["go_namespace_convergent_n"] >= 2).sum()) if not highconf.empty else 0,
        "species_leaveout_pass_fraction_mean": float(highconf["species_leaveout_pass_fraction"].mean()) if not highconf.empty else 0.0,
        "fine_clade_leaveout_pass_fraction_mean": float(highconf["fine_clade_leaveout_pass_fraction"].mean()) if not highconf.empty else 0.0,
        "mean_duplicate_burden_highconf": float(highconf["duplicate_burden"].mean()) if not highconf.empty else 0.0,
        "pifc_eligible_n": int(highconf["pifc_eligible"].sum()) if not highconf.empty else 0,
    }


def screen_sort_key(row: pd.Series) -> tuple:
    return (
        -int(row["seed_stable_candidate_n"]),
        -float(row["mean_seed_stability"]),
        -float(row["mean_broad_clade_n"]),
        -float(row["mean_fine_clade_n"]),
        float(row["mean_duplicate_burden"]),
        -float(row["t_cos"]),
        float(row["resolution"]),
    )


def fullcheck_sort_key(row: pd.Series) -> tuple:
    return (
        -int(row["pifc_eligible_n"]),
        -int(row["high_confidence_community_n"]),
        -int(row["functional_convergent_highconf_n"]),
        -float(row["fine_clade_leaveout_pass_fraction_mean"]),
        -float(row["mean_seed_stability"]),
        -float(row["t_cos"]),
        float(row["resolution"]),
    )


def run_parameter_setting(
    node_df: pd.DataFrame,
    edge_df: pd.DataFrame,
    feature_cols: list[str],
    feature_map: dict[tuple[str, str], np.ndarray],
    meta_map: dict[tuple[str, str], dict],
    t_cos: float,
    resolution: float,
    seed_runs: int,
    allow_louvain_fallback: bool,
    run_role: str,
    parameter_prefix: str,
    do_bootstrap: bool,
    bootstrap_n: int,
    member_matrices: dict[tuple[str, str], np.ndarray] | None,
    do_leaveout: bool,
    random_seed: int,
    resample_jobs: int,
) -> tuple[pd.DataFrame, dict[str, object]]:
    graph, node_ids = build_graph(node_df, edge_df, t_cos=t_cos)
    memberships = []
    algorithms = []
    for i in range(seed_runs):
        membership, alg = run_partition(graph, resolution=resolution, seed=random_seed + i, allow_louvain_fallback=allow_louvain_fallback)
        memberships.append(membership)
        algorithms.append(alg)
    parameter_id = f"{parameter_prefix}_cos{str(t_cos).replace('.', '')}_res{str(resolution).replace('.', '')}"
    comm_df, base_summary, _ = evaluate_partition(parameter_id, run_role, node_ids, memberships, feature_map, meta_map)
    if do_bootstrap and member_matrices is not None and not comm_df.empty:
        boot_df = compute_bootstrap_support(
            comm_df,
            resolution,
            t_cos,
            node_df,
            feature_cols,
            member_matrices,
            allow_louvain_fallback,
            bootstrap_n,
            random_seed + 10000,
            resample_jobs,
        )
        comm_df = comm_df.merge(boot_df, on="community_id", how="left")
    if do_leaveout and not comm_df.empty:
        loo_df = compute_leaveout_support(
            comm_df,
            resolution,
            t_cos,
            node_df,
            edge_df,
            allow_louvain_fallback,
            random_seed + 20000,
            resample_jobs,
        )
        comm_df = comm_df.merge(loo_df, on="community_id", how="left")
    comm_df = apply_high_confidence_flags(comm_df)
    summary = summarize_parameter_comm_df(comm_df, base_summary, t_cos, resolution, algorithms[0] if algorithms else "singleton")
    return comm_df, summary


def run_parameter_tasks(tasks: list[dict], n_jobs: int) -> list[tuple[pd.DataFrame, dict[str, object]]]:
    if n_jobs <= 1 or len(tasks) <= 1:
        return [run_parameter_setting(**task) for task in tasks]
    from joblib import Parallel, delayed

    return Parallel(n_jobs=n_jobs, prefer="processes")(
        delayed(run_parameter_setting)(**task) for task in tasks
    )


def build_null_summary(
    node_df: pd.DataFrame,
    edge_df: pd.DataFrame,
    feature_map: dict[tuple[str, str], np.ndarray],
    meta_map: dict[tuple[str, str], dict],
    t_cos: float,
    resolution: float,
    null_n: int,
    allow_louvain_fallback: bool,
    random_seed: int,
    n_jobs: int,
) -> pd.DataFrame:
    graph, node_ids = build_graph(node_df, edge_df, t_cos=t_cos)
    if graph.ecount() == 0:
        return pd.DataFrame(columns=["null_iter", "largest_species_n", "largest_broad_clade_n", "largest_fine_clade_n", "candidate_community_n"])
    weights = np.array(graph.es["weight"], dtype=float)

    def run_one(i: int) -> dict[str, object]:
        g = graph.copy()
        g.rewire(n=max(g.ecount() * 10, 1), allowed_edge_types="simple")
        perm = weights.copy()
        np.random.default_rng(random_seed + i).shuffle(perm)
        g.es["weight"] = perm.tolist()
        membership, _ = run_partition(g, resolution=resolution, seed=random_seed + i, allow_louvain_fallback=allow_louvain_fallback)
        comm_df, summary, _ = evaluate_partition("null", "null", node_ids, [membership], feature_map, meta_map)
        return {
            "null_iter": i + 1,
            "largest_species_n": int(comm_df["species_n"].max()) if not comm_df.empty else 0,
            "largest_broad_clade_n": int(comm_df["broad_clade_n"].max()) if not comm_df.empty else 0,
            "largest_fine_clade_n": int(comm_df["fine_clade_n"].max()) if not comm_df.empty else 0,
            "candidate_community_n": int(summary["candidate_community_n"]),
        }

    # Keep null rewiring serial so the igraph rewiring stream remains identical
    # to the legacy single-process implementation.
    rows = [run_one(i) for i in range(null_n)]
    return pd.DataFrame(rows)


def main() -> None:
    args = parse_args()
    args.n_jobs = max(1, int(args.n_jobs))
    random.seed(args.random_seed)
    np.random.seed(args.random_seed)

    outdir = args.output_dir
    outdir.mkdir(parents=True, exist_ok=True)
    manifest_df = load_manifest(args.manifest)
    clade_df = load_clade_map(args.clade_map)
    training_manifest = prepare_training_manifest(manifest_df, clade_df, set(parse_csv_arg(args.excluded_species)))
    training_manifest.to_csv(outdir / "training_manifest.tsv", sep="\t", index=False)

    node_df, feature_cols, feature_map, meta_map = build_node_tables(training_manifest)
    node_df.to_csv(outdir / "panel17_nodes.tsv", sep="\t", index=False)
    edge_df = build_edge_table(node_df, feature_cols)
    edge_df.to_csv(outdir / "panel17_edges.tsv", sep="\t", index=False)

    t_cos_list = [float(x) for x in parse_csv_arg(args.t_cos_list)]
    resolution_list = [float(x) for x in parse_csv_arg(args.resolution_list)]

    screen_dir = outdir / "panel17_screen_runs_v3"
    screen_dir.mkdir(parents=True, exist_ok=True)
    screen_tasks = []
    for t_cos in t_cos_list:
        for resolution in resolution_list:
            screen_tasks.append(
                dict(
                    node_df=node_df,
                    edge_df=edge_df,
                    feature_cols=feature_cols,
                    feature_map=feature_map,
                    meta_map=meta_map,
                    t_cos=t_cos,
                    resolution=resolution,
                    seed_runs=args.seed_runs,
                    allow_louvain_fallback=args.allow_louvain_fallback,
                    run_role="panel17_screen_v3",
                    parameter_prefix="P17",
                    do_bootstrap=False,
                    bootstrap_n=args.bootstrap_n,
                    member_matrices=None,
                    do_leaveout=False,
                    random_seed=args.random_seed,
                    resample_jobs=1,
                )
            )
    screen_rows = []
    for comm_df, summary in run_parameter_tasks(screen_tasks, args.n_jobs):
        comm_df.to_csv(screen_dir / f"{summary['parameter_id']}_communities.tsv", sep="\t", index=False)
        screen_rows.append(summary)
    screen_summary = pd.DataFrame(screen_rows)
    screen_summary["sort_key"] = screen_summary.apply(screen_sort_key, axis=1)
    screen_summary = screen_summary.sort_values("sort_key").drop(columns=["sort_key"]).reset_index(drop=True)
    screen_summary.to_csv(outdir / "panel17_parameter_screen.tsv", sep="\t", index=False)
    top2 = screen_summary.head(args.screen_topn).copy()
    top2.to_csv(outdir / "panel17_top2_parameters.tsv", sep="\t", index=False)

    member_matrices = load_cluster_member_matrices(training_manifest, feature_cols)
    fullcheck_dir = outdir / "panel17_fullcheck_runs_v3"
    fullcheck_dir.mkdir(parents=True, exist_ok=True)
    fullcheck_tasks = []
    fullcheck_outer_jobs = min(args.n_jobs, max(1, len(top2)))
    fullcheck_resample_jobs = max(1, args.n_jobs // fullcheck_outer_jobs)
    for _, prow in top2.iterrows():
        fullcheck_tasks.append(
            dict(
                node_df=node_df,
                edge_df=edge_df,
                feature_cols=feature_cols,
                feature_map=feature_map,
                meta_map=meta_map,
                t_cos=float(prow["t_cos"]),
                resolution=float(prow["resolution"]),
                seed_runs=args.seed_runs,
                allow_louvain_fallback=args.allow_louvain_fallback,
                run_role="panel17_fullcheck_v3",
                parameter_prefix="P17",
                do_bootstrap=True,
                bootstrap_n=args.bootstrap_n,
                member_matrices=member_matrices,
                do_leaveout=True,
                random_seed=args.random_seed,
                resample_jobs=fullcheck_resample_jobs,
            )
        )
    eval_rows = []
    for comm_df, summary in run_parameter_tasks(fullcheck_tasks, fullcheck_outer_jobs):
        comm_df.to_csv(fullcheck_dir / f"{summary['parameter_id']}_communities.tsv", sep="\t", index=False)
        eval_rows.append(summary)
    fullcheck_summary = pd.DataFrame(eval_rows)
    fullcheck_summary["sort_key"] = fullcheck_summary.apply(fullcheck_sort_key, axis=1)
    fullcheck_summary = fullcheck_summary.sort_values("sort_key").drop(columns=["sort_key"]).reset_index(drop=True)
    fullcheck_summary.to_csv(outdir / "panel17_parameter_selection.tsv", sep="\t", index=False)
    winner = fullcheck_summary.iloc[0].to_dict()
    pd.DataFrame([winner]).to_csv(outdir / "selected_parameter.tsv", sep="\t", index=False)

    final_comm_df, final_summary = run_parameter_setting(
        node_df=node_df,
        edge_df=edge_df,
        feature_cols=feature_cols,
        feature_map=feature_map,
        meta_map=meta_map,
        t_cos=float(winner["t_cos"]),
        resolution=float(winner["resolution"]),
        seed_runs=args.seed_runs,
        allow_louvain_fallback=args.allow_louvain_fallback,
        run_role="panel17_final_v3",
        parameter_prefix="P17",
        do_bootstrap=True,
        bootstrap_n=args.bootstrap_n,
        member_matrices=member_matrices,
        do_leaveout=True,
        random_seed=args.random_seed,
        resample_jobs=args.n_jobs,
    )
    final_comm_df.to_csv(outdir / "panel17_final_communities.tsv", sep="\t", index=False)
    pd.DataFrame([final_summary]).to_csv(outdir / "panel17_final_summary.tsv", sep="\t", index=False)

    null_df = build_null_summary(
        node_df=node_df,
        edge_df=edge_df,
        feature_map=feature_map,
        meta_map=meta_map,
        t_cos=float(winner["t_cos"]),
        resolution=float(winner["resolution"]),
        null_n=args.null_n,
        allow_louvain_fallback=args.allow_louvain_fallback,
        random_seed=args.random_seed,
        n_jobs=args.n_jobs,
    )
    null_df.to_csv(outdir / "panel17_final_null_summary.tsv", sep="\t", index=False)

    meta = {
        "implementation": "graph_community_v3",
        "discovery_panel_logic": "panel20_minus_excluded_species",
        "excluded_species": sorted(set(parse_csv_arg(args.excluded_species))),
        "clade_map": str(args.clade_map),
        "species_n": int(training_manifest.shape[0]),
        "node_n": int(node_df.shape[0]),
        "edge_n": int(edge_df.shape[0]),
        "t_cos_list": t_cos_list,
        "resolution_list": resolution_list,
        "seed_runs": int(args.seed_runs),
        "bootstrap_n": int(args.bootstrap_n),
        "null_n": int(args.null_n),
        "screen_topn": int(args.screen_topn),
        "n_jobs": int(args.n_jobs),
        "fullcheck_outer_jobs": int(fullcheck_outer_jobs),
        "fullcheck_resample_jobs": int(fullcheck_resample_jobs),
        "allow_louvain_fallback": bool(args.allow_louvain_fallback),
        "selected_t_cos": float(winner["t_cos"]),
        "selected_resolution": float(winner["resolution"]),
        "algorithm_preference": "leiden" if leidenalg is not None else "louvain_fallback",
        "go_term_support_policy": "native stage07 ID+Description exact support",
        "kegg_term_support_policy": "normalize KEGG Description by removing trailing species suffix before cross-species support counting",
        "kegg_species_suffix_regex": KEGG_SPECIES_SUFFIX_RE.pattern,
        "kegg_tied_top_base_terms_reported": True,
    }
    (outdir / "run_metadata.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2) + "\n")


if __name__ == "__main__":
    main()
