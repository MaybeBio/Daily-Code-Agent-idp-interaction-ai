"""Calculate uniform random concordance across the complete reference universe."""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

from methods import scoring as frozen

ROOT = Path(__file__).resolve().parents[2]
REFERENCE_CLUSTER_N = 477
REFERENCE_SPECIES_N = 17
ANNOTATED_CLUSTER_N = 391
BOOTSTRAP_REPLICATES = 2000
BOOTSTRAP_SEED = 20260907


def stable_seed(*tokens: object) -> int:
    payload = "|".join(str(token) for token in tokens).encode()
    offset = int.from_bytes(hashlib.sha256(payload).digest()[:4], "big")
    return (BOOTSTRAP_SEED + offset) % (2**32)


def grouped_bootstrap_intervals(
    frame: pd.DataFrame,
    value_columns: tuple[str, ...],
    *seed_tokens: object,
) -> dict[str, tuple[float, float]]:
    grouped = frame.groupby("protein_group_id", sort=False)
    group_sums = grouped[list(value_columns)].sum().to_numpy(dtype=float)
    group_counts = grouped.size().to_numpy(dtype=float)
    if len(group_counts) == 0:
        return {column: (float("nan"), float("nan")) for column in value_columns}

    rng = np.random.default_rng(stable_seed(*seed_tokens, "shared_bootstrap"))
    sampled = {
        column: np.empty(BOOTSTRAP_REPLICATES, dtype=float)
        for column in value_columns
    }
    batch_size = 100
    for start in range(0, BOOTSTRAP_REPLICATES, batch_size):
        stop = min(start + batch_size, BOOTSTRAP_REPLICATES)
        draw = rng.integers(0, len(group_counts), size=(stop - start, len(group_counts)))
        denominator = group_counts[draw].sum(axis=1)
        for column_index, column in enumerate(value_columns):
            sampled[column][start:stop] = (
                group_sums[:, column_index][draw].sum(axis=1) / denominator
            )
    return {
        column: (
            float(np.quantile(values, 0.025)),
            float(np.quantile(values, 0.975)),
        )
        for column, values in sampled.items()
    }


def load_universe(path: Path, lookup_path: Path):
    universe = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if len(universe) != REFERENCE_CLUSTER_N:
        raise RuntimeError(f"expected {REFERENCE_CLUSTER_N} clusters, found {len(universe)}")
    if universe.duplicated(["species", "cluster_label"]).any():
        raise RuntimeError("duplicate species/cluster labels in complete reference universe")

    lookup_frame = pd.read_csv(lookup_path, sep="\t", dtype=str, keep_default_na=False)
    if lookup_frame.duplicated(["species", "cluster_label"]).any():
        raise RuntimeError("duplicate species/cluster labels in function lookup")
    lookup_keys = set(zip(lookup_frame["species"], lookup_frame["cluster_label"]))
    universe_keys = set(zip(universe["species"], universe["cluster_label"]))
    unexpected = sorted(lookup_keys - universe_keys)
    if unexpected:
        raise RuntimeError(f"function lookup contains clusters absent from reference: {unexpected[:5]}")
    if len(lookup_frame) != ANNOTATED_CLUSTER_N:
        raise RuntimeError(
            f"expected {ANNOTATED_CLUSTER_N} annotated clusters, found {len(lookup_frame)}"
        )

    function_map: dict[tuple[str, str], dict[str, set[str]]] = {}
    for _, row in lookup_frame.iterrows():
        key = (str(row["species"]), str(row["cluster_label"]))
        function_map[key] = {
            namespace: frozen.predicted_terms(row, namespace)
            for namespace in frozen.NAMESPACES
        }

    terms_by_namespace: dict[str, list[set[str]]] = {
        namespace: [] for namespace in frozen.NAMESPACES
    }
    annotation_rows: list[dict[str, object]] = []
    for _, row in universe.iterrows():
        key = (str(row["species"]), str(row["cluster_label"]))
        term_sets = function_map.get(
            key,
            {namespace: set() for namespace in frozen.NAMESPACES},
        )
        for namespace in frozen.NAMESPACES:
            terms_by_namespace[namespace].append(term_sets[namespace])
        annotation_rows.append(
            {
                "species": key[0],
                "cluster_label": key[1],
                "has_any_significant_annotation": bool(term_sets["combined"]),
                "go_bp_term_n": len(term_sets["GO_BP"]),
                "go_mf_term_n": len(term_sets["GO_MF"]),
                "go_cc_term_n": len(term_sets["GO_CC"]),
                "kegg_term_n": len(term_sets["KEGG"]),
                "combined_term_n": len(term_sets["combined"]),
            }
        )

    universe_audit = pd.DataFrame(annotation_rows)
    annotated_n = int(universe_audit["has_any_significant_annotation"].sum())
    if annotated_n != ANNOTATED_CLUSTER_N:
        raise RuntimeError(f"annotated cluster count mismatch: {annotated_n}")

    return terms_by_namespace


def uniform_hit_probability(total: int, matching: int, topk: int) -> float:
    return 1.0 - frozen.probability_no_match_without_replacement(total, matching, topk)


def build_uniform_query_table(truth, scores, terms_by_namespace):
    random_rows = []
    mode = "cross_global"
    for _, truth_row in truth.iterrows():
        for namespace in frozen.NAMESPACES:
            query_terms = frozen.truth_terms(truth_row, namespace)
            evaluable = bool(query_terms)
            matching_n = (
                sum(bool(query_terms & terms) for terms in terms_by_namespace[namespace])
                if evaluable
                else 0
            )
            for topk in (1, 3):
                random_rows.append(
                    {
                        "query_id": str(truth_row["query_id"]),
                        "protein_group_id": str(truth_row["protein_group_id"]),
                        "species": str(truth_row["species"]),
                        "mode": mode,
                        "topk": topk,
                        "namespace": namespace,
                        "uniform_reference_cluster_n": REFERENCE_CLUSTER_N,
                        "uniform_matching_cluster_n": matching_n,
                        "uniform_all_cluster_random_probability": (
                            uniform_hit_probability(
                                REFERENCE_CLUSTER_N,
                                matching_n,
                                topk,
                            )
                            if evaluable
                            else float("nan")
                        ),
                    }
                )

    random_frame = pd.DataFrame(random_rows)
    frozen_query = pd.read_csv(scores, sep="\t", dtype=str, keep_default_na=False)
    if len(frozen_query) != len(random_frame) or not frozen_query["mode"].eq(mode).all():
        raise ValueError("Expected one global evaluation per query, namespace and rank cutoff.")
    frozen_query["topk"] = pd.to_numeric(frozen_query["topk"]).astype(int)
    frozen_query["hit"] = frozen_query["hit"].str.lower().eq("true")
    frozen_query["evaluable"] = frozen_query["evaluable"].str.lower().eq("true")
    for column in (
        "matched_random_probability",
        "annotation_presence_matched_random_probability",
    ):
        frozen_query[column] = pd.to_numeric(frozen_query[column], errors="coerce")

    merge_keys = ["query_id", "protein_group_id", "species", "mode", "topk", "namespace"]
    frozen_columns = merge_keys + [
        "evaluable",
        "hit",
        "matched_random_probability",
        "annotation_presence_matched_random_probability",
        "emitted_row_n",
        "emitted_reference_species",
        "emitted_clusters",
    ]
    merged = random_frame.merge(
        frozen_query[frozen_columns],
        on=merge_keys,
        how="left",
        validate="one_to_one",
    )
    if len(merged) != len(random_frame) or merged["hit"].isna().any():
        raise RuntimeError(
            f"uniform/frozen query merge failed: rows={len(merged)}, missing_hit={merged['hit'].isna().sum()}"
        )
    expected_evaluable = merged["uniform_all_cluster_random_probability"].notna()
    if not expected_evaluable.equals(merged["evaluable"]):
        raise RuntimeError("uniform and frozen evaluability flags differ")
    return merged


def metric_row(
    frame: pd.DataFrame,
    stratum_type: str,
    stratum: str,
    mode: str,
    topk: int,
    namespace: str,
) -> dict[str, object]:
    evaluable = frame[frame["evaluable"]].copy()
    if evaluable.empty:
        raise RuntimeError(f"empty evaluable metric stratum: {stratum_type}/{stratum}/{namespace}")
    evaluable["hit_numeric"] = evaluable["hit"].astype(float)
    evaluable["uniform_delta"] = (
        evaluable["hit_numeric"] - evaluable["uniform_all_cluster_random_probability"]
    )
    evaluable["strict_delta"] = (
        evaluable["hit_numeric"]
        - evaluable["annotation_presence_matched_random_probability"]
    )
    seed_tokens = (stratum_type, stratum, mode, topk, namespace)
    intervals = grouped_bootstrap_intervals(
        evaluable,
        (
            "hit_numeric",
            "uniform_all_cluster_random_probability",
            "uniform_delta",
            "strict_delta",
        ),
        *seed_tokens,
    )
    observed_ci = intervals["hit_numeric"]
    uniform_ci = intervals["uniform_all_cluster_random_probability"]
    uniform_delta_ci = intervals["uniform_delta"]
    strict_delta_ci = intervals["strict_delta"]
    observed = float(evaluable["hit_numeric"].mean())
    uniform = float(evaluable["uniform_all_cluster_random_probability"].mean())
    strict = float(evaluable["annotation_presence_matched_random_probability"].mean())
    species_slot = float(evaluable["matched_random_probability"].mean())
    return {
        "stratum_type": stratum_type,
        "stratum": stratum,
        "mode": mode,
        "topk": topk,
        "namespace": namespace,
        "evaluable_query_n": len(evaluable),
        "hit_n": int(evaluable["hit"].sum()),
        "observed_concordance": observed,
        "observed_bootstrap_95ci_low": observed_ci[0],
        "observed_bootstrap_95ci_high": observed_ci[1],
        "uniform_all_cluster_random_expected_concordance": uniform,
        "uniform_random_bootstrap_95ci_low": uniform_ci[0],
        "uniform_random_bootstrap_95ci_high": uniform_ci[1],
        "observed_minus_uniform_random": observed - uniform,
        "uniform_delta_bootstrap_95ci_low": uniform_delta_ci[0],
        "uniform_delta_bootstrap_95ci_high": uniform_delta_ci[1],
        "observed_to_uniform_random_ratio": observed / uniform if uniform else float("nan"),
        "annotation_presence_matched_random_expected_concordance": strict,
        "observed_minus_annotation_presence_random": observed - strict,
        "strict_delta_bootstrap_95ci_low": strict_delta_ci[0],
        "strict_delta_bootstrap_95ci_high": strict_delta_ci[1],
        "species_slot_random_expected_concordance": species_slot,
    }


def summarize_query_table(query_frame: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for (mode, topk, namespace), group in query_frame.groupby(
        ["mode", "topk", "namespace"], sort=True
    ):
        if not group["evaluable"].any():
            continue
        rows.append(metric_row(group, "panel", mode, mode, int(topk), namespace))
        for species, species_group in group.groupby("species", sort=True):
            if not species_group["evaluable"].any():
                continue
            rows.append(
                metric_row(
                    species_group,
                    "species",
                    str(species),
                    mode,
                    int(topk),
                    namespace,
                )
            )

    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--truth", type=Path, default=ROOT / "data/validation/cross_species_annotated_truth.tsv")
    parser.add_argument("--scores", type=Path,
                        default=ROOT / "results/functional_validation/cluster_function_query_level.tsv.gz")
    parser.add_argument("--lookup", type=Path, default=ROOT / "data/reference/reference_cluster_function_lookup.tsv")
    parser.add_argument("--universe", type=Path, default=ROOT / "data/reference/reference_cluster_universe.tsv")
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Choose a new output directory.")
    truth = pd.read_csv(args.truth, sep="\t", dtype=str, keep_default_na=False)
    terms = load_universe(args.universe, args.lookup)
    query = build_uniform_query_table(truth, args.scores, terms)
    metrics = summarize_query_table(query)
    args.out.mkdir(parents=True)
    query.to_csv(args.out / "uniform_all_cluster_random_query_level.tsv.gz", sep="\t", index=False)
    metrics.to_csv(args.out / "random_baseline_comparison.tsv", sep="\t", index=False)
    print(f"Evaluated {len(truth)} queries against {REFERENCE_CLUSTER_N} clusters.")


if __name__ == "__main__":
    main()
