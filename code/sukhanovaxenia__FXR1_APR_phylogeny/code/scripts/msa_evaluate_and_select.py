#!/usr/bin/env python3
"""
MSA Block — Alignment Evaluation & Selection
=============================================
Computes quality metrics for each MSA tool's output and selects the best.

Metrics computed:
1. Total/mean gap fraction
2. Mean pairwise identity (sampled for large alignments)
3. Number of informative columns (non-gap, non-constant)
4. Sum-of-pairs score (SP)
5. TCS score if available
6. Column occupancy distribution

Selection: weighted composite rank across all metrics.
"""

import logging
import random
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import AlignIO

logging.basicConfig(
    filename=snakemake.log[0],
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)

# Standard amino acids for identity computation
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")


def gap_fraction(alignment) -> tuple[float, float]:
    """Compute total and per-column mean gap fraction."""
    n_seqs = len(alignment)
    n_cols = alignment.get_alignment_length()
    total_gaps = 0
    col_gap_fracs = []
    for col_idx in range(n_cols):
        col = alignment[:, col_idx]
        gaps = col.count("-") + col.count(".")
        total_gaps += gaps
        col_gap_fracs.append(gaps / n_seqs)
    total_frac = total_gaps / (n_seqs * n_cols) if n_seqs * n_cols > 0 else 1.0
    mean_col_gap = np.mean(col_gap_fracs) if col_gap_fracs else 1.0
    return total_frac, mean_col_gap


def pairwise_identity_sampled(
    alignment, n_pairs: int = 500
) -> float:
    """Estimate mean pairwise identity by sampling random pairs."""
    n_seqs = len(alignment)
    if n_seqs < 2:
        return 0.0

    aln_len = alignment.get_alignment_length()
    identities = []

    n_possible = n_seqs * (n_seqs - 1) // 2
    n_sample = min(n_pairs, n_possible)

    sampled = set()
    while len(sampled) < n_sample:
        i, j = sorted(random.sample(range(n_seqs), 2))
        sampled.add((i, j))

    for i, j in sampled:
        seq_i = str(alignment[i].seq)
        seq_j = str(alignment[j].seq)
        matches = 0
        compared = 0
        for a, b in zip(seq_i, seq_j):
            if a == "-" or b == "-":
                continue
            compared += 1
            if a == b:
                matches += 1
        if compared > 0:
            identities.append(matches / compared)

    return np.mean(identities) if identities else 0.0


def informative_columns(alignment) -> int:
    """Count columns with ≥2 different standard amino acids and <50% gaps."""
    n_seqs = len(alignment)
    n_informative = 0
    for col_idx in range(alignment.get_alignment_length()):
        col = alignment[:, col_idx].upper()
        gap_count = col.count("-") + col.count(".")
        if gap_count / n_seqs > 0.5:
            continue
        residues = set(c for c in col if c in STANDARD_AA)
        if len(residues) >= 2:
            n_informative += 1
    return n_informative


def column_occupancy_stats(alignment) -> dict:
    """Compute occupancy distribution statistics."""
    n_seqs = len(alignment)
    occupancies = []
    for col_idx in range(alignment.get_alignment_length()):
        col = alignment[:, col_idx]
        occ = sum(1 for c in col if c not in "-.")
        occupancies.append(occ / n_seqs)
    occ_arr = np.array(occupancies)
    return {
        "mean_occupancy": float(np.mean(occ_arr)),
        "median_occupancy": float(np.median(occ_arr)),
        "frac_high_occupancy": float(np.mean(occ_arr >= 0.8)),
    }


def parse_tcs_score(tcs_file: str) -> float:
    """Parse TCS score from T-Coffee output (0-100 scale)."""
    try:
        with open(tcs_file) as f:
            for line in f:
                line = line.strip()
                # TCS outputs score as a single number or in a specific format
                if line.replace(".", "").replace("-", "").isdigit():
                    return float(line)
                if "SCORE" in line.upper():
                    parts = line.split()
                    for p in parts:
                        try:
                            return float(p)
                        except ValueError:
                            continue
    except Exception:
        pass
    return -1.0  # unavailable


def main():
    alignments = snakemake.input.alignments
    tcs_files = snakemake.input.tcs_scores
    tools = snakemake.params.tools
    output_metrics = snakemake.output.metrics
    output_best = snakemake.output.best_tool

    results = []

    for tool, aln_path, tcs_path in zip(tools, alignments, tcs_files):
        logger.info(f"Evaluating {tool}: {aln_path}")
        alignment = AlignIO.read(aln_path, "fasta")

        total_gap, mean_gap = gap_fraction(alignment)
        pwid = pairwise_identity_sampled(alignment)
        n_info = informative_columns(alignment)
        occ = column_occupancy_stats(alignment)
        tcs = parse_tcs_score(tcs_path)

        row = {
            "tool": tool,
            "n_sequences": len(alignment),
            "alignment_length": alignment.get_alignment_length(),
            "total_gap_fraction": round(total_gap, 4),
            "mean_col_gap_fraction": round(mean_gap, 4),
            "mean_pairwise_identity": round(pwid, 4),
            "informative_columns": n_info,
            "mean_occupancy": round(occ["mean_occupancy"], 4),
            "median_occupancy": round(occ["median_occupancy"], 4),
            "frac_high_occupancy": round(occ["frac_high_occupancy"], 4),
            "tcs_score": round(tcs, 2) if tcs >= 0 else "N/A",
        }
        results.append(row)
        logger.info(f"  {tool}: gaps={total_gap:.3f}, pwid={pwid:.3f}, "
                     f"info_cols={n_info}, TCS={tcs}")

    df = pd.DataFrame(results)

    # Rank-based selection: lower gap is better, higher identity/info/occupancy is better
    df["rank_gap"] = df["total_gap_fraction"].rank(ascending=True)
    df["rank_pwid"] = df["mean_pairwise_identity"].rank(ascending=False)
    df["rank_info"] = df["informative_columns"].rank(ascending=False)
    df["rank_occ"] = df["frac_high_occupancy"].rank(ascending=False)

    # TCS rank (if available)
    tcs_numeric = pd.to_numeric(df["tcs_score"], errors="coerce")
    if tcs_numeric.notna().any():
        df["rank_tcs"] = tcs_numeric.rank(ascending=False, na_option="bottom")
    else:
        df["rank_tcs"] = 0

    # Composite rank (equal weights)
    rank_cols = ["rank_gap", "rank_pwid", "rank_info", "rank_occ", "rank_tcs"]
    df["composite_rank"] = df[rank_cols].sum(axis=1)

    best_tool = df.sort_values("composite_rank").iloc[0]["tool"]

    # Save outputs
    df.to_csv(output_metrics, sep="\t", index=False)
    with open(output_best, "w") as f:
        f.write(best_tool)

    logger.info(f"Best alignment tool: {best_tool}")


if __name__ == "__main__":
    main()
