"""Score top-1 and top-3 functional transfer from global cluster predictions."""
import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd
from joblib import Parallel, delayed, parallel_config

from methods import scoring

ROOT = Path(__file__).resolve().parents[2]
STUDY_TRUTH = ROOT / "data/validation/cross_species_annotated_truth.tsv"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--truth", type=Path, default=STUDY_TRUTH)
    parser.add_argument("--predictions", type=Path,
                        default=ROOT / "results/functional_validation/pifcmap_cluster_predictions.tsv")
    parser.add_argument("--lookup", type=Path,
                        default=ROOT / "data/reference/reference_cluster_function_lookup.tsv")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    args = parser.parse_args()
    if args.out.exists() or args.jobs < 1:
        parser.error("Choose a new output directory and a positive job count.")

    truth = pd.read_csv(args.truth, sep="\t", dtype=str, keep_default_na=False)
    predictions = pd.read_csv(args.predictions, sep="\t", dtype=str, keep_default_na=False)
    if truth.empty or truth.query_id.duplicated().any() or truth.query_id.eq("").any():
        parser.error("Expected unique, nonempty query IDs.")
    ranks = predictions.groupby("query_id").prediction_rank.agg(sorted)
    if set(ranks.index) != set(truth.query_id) or not all(r == ["1", "2", "3"] for r in ranks):
        parser.error("Expected global ranks 1, 2 and 3 once for every query.")

    states = None
    checkpoint = json.loads((ROOT / "data/validation/functional_bootstrap.json").read_text())
    if hashlib.sha256(args.truth.read_bytes()).hexdigest() == checkpoint["truth_sha256"]:
        if (checkpoint["seed"], checkpoint["replicates"]) != (scoring.BOOTSTRAP_SEED, scoring.BOOTSTRAP_REPLICATES):
            raise ValueError("Bootstrap configuration differs from the study.")
        states = checkpoint["states"]
    with parallel_config(backend="loky", inner_max_num_threads=1):
        parts = Parallel(n_jobs=min(args.jobs, (len(truth) + 499) // 500))(
            delayed(scoring.evaluate_cluster_mode)(truth.iloc[i:i+500], args.predictions,
                                                    args.lookup, "cross_global")
            for i in range(0, len(truth), 500)
        )
    queries = pd.concat(parts, ignore_index=True)
    metrics = scoring.summarize_cluster_metrics(queries, states)
    args.out.mkdir(parents=True)
    queries.to_csv(args.out / "cluster_function_query_level.tsv.gz", sep="\t", index=False)
    metrics.to_csv(args.out / "cluster_function_metrics.tsv", sep="\t", index=False)
    overall = metrics[(metrics.stratum_type == "all") & (metrics.namespace == "combined")]
    print(overall[["topk", "hit_n", "evaluable_query_n"]].to_string(index=False))


if __name__ == "__main__":
    main()
