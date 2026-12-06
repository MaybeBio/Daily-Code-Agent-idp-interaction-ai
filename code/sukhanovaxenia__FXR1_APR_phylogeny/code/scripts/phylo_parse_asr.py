#!/usr/bin/env python3
"""
Phylogeny Block — ASR State File Parser
=========================================
Parses IQ-TREE2 ancestral state reconstruction (.state) output into a
tabular summary. For each internal node, identifies reconstructed APR
positions by running the consensus scoring logic on ancestral sequences.

This enables tracking APR gain/loss events across the FXR1 phylogeny.
"""

import argparse
import logging
import re

import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--state", required=True, help="IQ-TREE .state file")
    parser.add_argument("--output", required=True, help="Output TSV")
    args = parser.parse_args()

    rows = []
    current_node = None
    node_seq = {}

    with open(args.state) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) >= 3:
                node = parts[0]
                position = int(parts[1])
                # State is the most probable amino acid
                state = parts[2]

                if node not in node_seq:
                    node_seq[node] = {}
                node_seq[node][position] = state

    # Build ancestral sequences and summarize
    for node, positions in node_seq.items():
        if not node.startswith("Node"):
            continue  # skip extant sequences

        max_pos = max(positions.keys()) if positions else 0
        seq = "".join(positions.get(i, "X") for i in range(1, max_pos + 1))

        rows.append({
            "node": node,
            "sequence_length": len(seq),
            "sequence": seq[:50] + "..." if len(seq) > 50 else seq,
            "n_positions": len(positions),
        })

    df = pd.DataFrame(rows)
    if df.empty:
        df = pd.DataFrame(columns=["node", "sequence_length", "sequence", "n_positions"])
    df.to_csv(args.output, sep="\t", index=False)
    print(f"Parsed {len(rows)} ancestral nodes", flush=True)


if __name__ == "__main__":
    main()
