"""Rebuild native labels and paired samples; preserve the study's functional query IDs."""
import argparse
from pathlib import Path

from methods import native
from methods.matching import choose_balanced, filter_candidates

ROOT = Path(__file__).resolve().parents[2]
INPUTS = ROOT / "data/validation"


def eligible_rows(args):
    candidates = []
    for row in native.read_tsv(INPUTS / "native_sources.tsv"):
        folder = args.native / row["species"]
        for name in native.TERM_FILES.values():
            if not (folder / name).is_file():
                raise FileNotFoundError(folder / name)
        rows, _ = native.source_rows(dict(row, stage7_dir=folder,
            stage6_assignment=folder / "all_idr_cluster_assignment.tsv.gz",
            stage8_projection_table=args.projections))
        candidates.extend(rows)

    # Replay recorded exclusions without loading development proteomes.
    sequences = {r["sequence_sha256"]: r["sequence"] for r in candidates}
    development, reference = set(), set()
    for r in native.read_tsv(INPUTS / "sampling_exclusions.tsv.gz"):
        seq = sequences[r["sequence_sha256"]]
        if "used_in_stage09_or_stage10_development" in r["exclusion_reasons"]:
            development.add(seq)
        if "exact_match_to_plant17_reference" in r["exclusion_reasons"]:
            reference.add(seq)
    eligible, excluded, _ = filter_candidates(candidates, development, reference)
    if {r["sequence_sha256"] for r in excluded} != {
            r["sequence_sha256"] for r in native.read_tsv(INPUTS / "sampling_exclusions.tsv.gz")}:
        raise ValueError("Native eligibility differs from the sampling records.")
    reserved = {sequences[r["sequence_sha256"]] for r in native.read_tsv(INPUTS / "reserved_queries.tsv")}
    return eligible, reserved


def functional_sample(eligible):
    # The original functional set combined independent runs. Keep its order
    # and identifiers, retrieving sequences and all labels from native tables.
    lookup = {r["source_query_id"]: r for r in eligible}
    for entry in native.read_tsv(INPUTS / "cross_species_annotated_truth.tsv"):
        row = lookup[entry["source_query_id"]]
        if row["sequence_sha256"] != entry["sequence_sha256"]:
            raise ValueError(entry["query_id"])
        yield dict(row, query_id=entry["query_id"], pool=entry["pool"],
                   binary_truth="positive" if row["pifc_truth_positive"] else "negative")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=Path, default=ROOT / "results/validation_labels")
    parser.add_argument("--projections", type=Path, required=True, help="Projected top calls from project_native_clusters.py")
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Choose a new output directory.")
    eligible, reserved = eligible_rows(args)
    functional = list(functional_sample(eligible))
    selected, _, _ = choose_balanced(eligible, 1000, 20260907, set(reserved))
    # Keep the sample identifiers used in the published prediction files.
    for i, row in enumerate(selected, 1):
        row["pool"] = "extra3_pifc_1000"
        row["query_id"] = f"s31_extra3_pifc1000_{i:05d}"
        row["matched_pair_id"] = row["matched_pair_id"].replace("stage31_pair_", "stage31_extra3pifc1000_pair_", 1)
    args.out.mkdir(parents=True)
    for name, rows in [("cross_species_annotated", functional), ("pifc_binary_balanced", selected)]:
        native.write_tsv(args.out / (name + "_truth.tsv"), rows, native.TRUTH_FIELDS)
        native.write_fasta(args.out / (name + ".fasta"), rows)
        print(name, len(rows))


if __name__ == "__main__":
    main()
