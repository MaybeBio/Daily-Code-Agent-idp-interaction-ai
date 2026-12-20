"""Evaluate exact class calls and binary presence on matched IDR pairs."""
import argparse
from pathlib import Path

import pandas as pd

from methods import scoring

ROOT = Path(__file__).resolve().parents[2]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--truth", type=Path, default=ROOT / "data/validation/pifc_binary_balanced_truth.tsv")
    parser.add_argument("--predictions", type=Path, default=ROOT / "results/pifc_validation",
                        help="Directory containing the pIFCmap summary, calls and candidates")
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Choose a new output directory.")

    truth = pd.read_csv(args.truth, sep="\t", dtype=str, keep_default_na=False)
    ids = set(truth.query_id)
    if not ids or "" in ids or len(ids) != len(truth) or (truth.matched_pair_id == "").any():
        parser.error("Expected unique query IDs and nonempty pair IDs.")
    pairs = truth.assign(positive=truth.expected_pifc_id.ne("")).groupby("matched_pair_id")
    if not ((pairs.size() == 2) & (pairs.positive.sum() == 1) & (pairs.species.nunique() == 1)).all():
        parser.error("Each pair must have one positive and one negative from the same source.")
    for name in ["summary", "pifc_calls", "pifc_candidates"]:
        path = args.predictions / f"pifcmap_{name}.tsv"
        table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        if not set(table.query_id) <= ids or (name == "summary" and set(table.query_id) != ids):
            parser.error(f"{path}: query IDs do not match the evaluation set")
        if name != "pifc_candidates" and table.query_id.duplicated().any():
            parser.error(f"{path}: expected at most one row per query")
        if name == "summary":
            reported = table.set_index("query_id").pifc_call.to_dict()

    query = scoring.pifc_query_table(args.truth, args.predictions)
    if not query.called_pifc_id.eq(query.query_id.map(reported)).all():
        parser.error("The call table disagrees with the summary.")
    metrics, per_class, confusion = scoring.summarize_pifc(query)
    order = pd.read_csv(ROOT / "data/validation/native_sources.tsv", sep="\t").species
    sources = [s for s in order if s in set(truth.species)] + sorted(set(truth.species) - set(order))
    summary = scoring.pifc_intuitive_summary(query, sources)
    args.out.mkdir(parents=True)
    for name, frame in [("pifc_balanced_query_level", query), ("pifc_balanced_metrics", metrics),
                        ("pifc_balanced_per_class", per_class), ("pifc_balanced_confusion_matrix_long", confusion),
                        ("pifc_intuitive_metrics", summary)]:
        frame.to_csv(args.out / f"{name}.tsv", sep="\t", index=False)
    print(summary[["scope", "query_n", "exact_class_overall_accuracy"]].to_string(index=False))


if __name__ == "__main__":
    main()
