#!/usr/bin/env python3
"""MSA Block — Basic quality metric fallback when T-Coffee TCS fails."""

import argparse
import numpy as np
from Bio import AlignIO


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--alignment", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    aln = AlignIO.read(args.alignment, "fasta")
    n_seqs = len(aln)
    n_cols = aln.get_alignment_length()

    # Compute a pseudo-TCS: mean column identity scaled to 0-100
    col_identities = []
    for col_idx in range(n_cols):
        col = aln[:, col_idx].upper()
        non_gap = [c for c in col if c not in "-."]
        if non_gap:
            from collections import Counter
            most_common = Counter(non_gap).most_common(1)[0][1]
            col_identities.append(most_common / len(non_gap))

    pseudo_tcs = np.mean(col_identities) * 100 if col_identities else 0

    with open(args.output, "w") as f:
        f.write(f"{pseudo_tcs:.1f}\n")


if __name__ == "__main__":
    main()
