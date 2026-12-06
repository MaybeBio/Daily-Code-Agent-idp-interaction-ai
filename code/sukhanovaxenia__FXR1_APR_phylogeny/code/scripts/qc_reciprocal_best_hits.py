#!/usr/bin/env python3
"""
QC Block — Reciprocal Best Hit Identification
==============================================
Identifies reciprocal best BLAST hits between query orthologs and
reference FXR1 sequences. Sequences that fail the RBH criterion
(i.e., their best hit in the reference is not the best hit back)
are flagged as potential paralogs or mis-annotations.
"""

import argparse
import sys
from collections import defaultdict

import pandas as pd
from Bio import SeqIO


BLAST_COLS = [
    "qseqid", "sseqid", "pident", "length",
    "qlen", "slen", "evalue", "bitscore", "qcovs",
]


def parse_blast(path: str) -> pd.DataFrame:
    """Parse BLAST -outfmt 6 output."""
    df = pd.read_csv(path, sep="\t", header=None, names=BLAST_COLS)
    return df


def get_best_hits(df: pd.DataFrame) -> dict[str, str]:
    """For each query, get the subject with highest bitscore."""
    best = {}
    for qid, group in df.groupby("qseqid"):
        top = group.sort_values("bitscore", ascending=False).iloc[0]
        best[qid] = top["sseqid"]
    return best


def find_rbh(fwd_best: dict, rev_best: dict) -> set[str]:
    """Identify reciprocal best hits: A→B and B→A."""
    rbh_queries = set()
    for q, s in fwd_best.items():
        if rev_best.get(s) == q:
            rbh_queries.add(q)
    return rbh_queries


def main():
    parser = argparse.ArgumentParser(description="Reciprocal Best Hit filter")
    parser.add_argument("--fwd", required=True, help="Forward BLAST results")
    parser.add_argument("--rev", required=True, help="Reverse BLAST results")
    parser.add_argument("--fasta", required=True, help="Query FASTA")
    parser.add_argument("--min-coverage", type=float, default=0.5)
    parser.add_argument("--output-hits", required=True)
    parser.add_argument("--output-fasta", required=True)
    args = parser.parse_args()

    # Parse BLAST results
    fwd_df = parse_blast(args.fwd)
    rev_df = parse_blast(args.rev)

    # Apply coverage filter on forward hits
    fwd_df = fwd_df[fwd_df["qcovs"] >= args.min_coverage * 100]

    # Get best hits
    fwd_best = get_best_hits(fwd_df)
    rev_best = get_best_hits(rev_df)

    # Find RBH
    rbh_set = find_rbh(fwd_best, rev_best)

    print(
        f"Forward hits: {len(fwd_best)}, Reverse hits: {len(rev_best)}, "
        f"RBH: {len(rbh_set)}",
        file=sys.stderr,
    )

    # Write RBH summary
    rbh_rows = []
    for qid in rbh_set:
        row = fwd_df[fwd_df["qseqid"] == qid].sort_values(
            "bitscore", ascending=False
        ).iloc[0]
        rbh_rows.append(row)
    if rbh_rows:
        rbh_df = pd.DataFrame(rbh_rows)
        rbh_df.to_csv(args.output_hits, sep="\t", index=False)
    else:
        pd.DataFrame(columns=BLAST_COLS).to_csv(
            args.output_hits, sep="\t", index=False
        )

    # Filter FASTA to keep only RBH-validated sequences
    kept = []
    for record in SeqIO.parse(args.fasta, "fasta"):
        if record.id in rbh_set:
            kept.append(record)

    SeqIO.write(kept, args.output_fasta, "fasta")
    print(f"Wrote {len(kept)} RBH-validated sequences", file=sys.stderr)


if __name__ == "__main__":
    main()
