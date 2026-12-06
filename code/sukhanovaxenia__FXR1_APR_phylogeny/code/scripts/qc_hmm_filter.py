#!/usr/bin/env python3
"""QC Block — HMM-based filter. Retains only sequences with significant
domain hits from the FXR1 family HMM profile."""

import argparse
import sys
from Bio import SeqIO


def parse_domtblout(path: str) -> set[str]:
    """Extract sequence IDs with significant HMM domain hits."""
    hit_ids = set()
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) >= 7:
                seq_id = parts[0]
                evalue = float(parts[6])
                if evalue < 1e-5:
                    hit_ids.add(seq_id)
    return hit_ids


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--domtbl", required=True)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    valid_ids = parse_domtblout(args.domtbl)
    kept = [r for r in SeqIO.parse(args.fasta, "fasta") if r.id in valid_ids]
    SeqIO.write(kept, args.output, "fasta")
    print(f"HMM filter: {len(kept)} sequences passed", file=sys.stderr)


if __name__ == "__main__":
    main()
