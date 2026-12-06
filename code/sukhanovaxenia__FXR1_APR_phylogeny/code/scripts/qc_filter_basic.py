#!/usr/bin/env python3
"""
QC Block — Basic Filtering
===========================
Filters FASTA sequences by:
1. Minimum length (removes fragments)
2. Maximum ambiguous residue fraction (removes poor-quality entries)
3. Regex-based header exclusion (removes known paralogs: FMR1, FXR2, FMRP)

Outputs a filtered FASTA and a JSON statistics summary.
"""

import json
import re
import sys
import logging
from pathlib import Path

from Bio import SeqIO

logging.basicConfig(
    filename=snakemake.log[0],
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)


def count_ambiguous(seq_str: str) -> int:
    """Count non-standard amino acid characters (X, B, Z, J, *, .)."""
    return sum(1 for c in seq_str.upper() if c in "XBZJ*.")


def matches_exclusion(header: str, patterns: list[str]) -> bool:
    """Check if header matches any exclusion regex pattern."""
    for pat in patterns:
        if re.search(pat, header, re.IGNORECASE):
            return True
    return False


def main():
    # Parameters from Snakemake
    input_fasta = snakemake.input.fasta
    output_fasta = snakemake.output.fasta
    output_stats = snakemake.output.stats
    min_length = snakemake.params.min_length
    max_ambiguous = snakemake.params.max_ambiguous
    exclude_patterns = snakemake.params.exclude

    stats = {
        "input_count": 0,
        "passed_count": 0,
        "removed_short": 0,
        "removed_ambiguous": 0,
        "removed_paralog": 0,
        "length_distribution": {},
    }

    kept = []
    for record in SeqIO.parse(input_fasta, "fasta"):
        stats["input_count"] += 1
        seq_str = str(record.seq).replace("-", "").replace(".", "")
        seq_len = len(seq_str)

        # Length filter
        if seq_len < min_length:
            stats["removed_short"] += 1
            logger.info(f"REMOVED (short, {seq_len} aa): {record.id}")
            continue

        # Ambiguous residue filter
        ambig_frac = count_ambiguous(seq_str) / seq_len if seq_len > 0 else 1.0
        if ambig_frac > max_ambiguous:
            stats["removed_ambiguous"] += 1
            logger.info(
                f"REMOVED (ambiguous, {ambig_frac:.3f}): {record.id}"
            )
            continue

        # Paralog exclusion
        if matches_exclusion(record.description, exclude_patterns):
            stats["removed_paralog"] += 1
            logger.info(f"REMOVED (paralog match): {record.id} — {record.description}")
            continue

        kept.append(record)

    stats["passed_count"] = len(kept)

    # Length distribution summary (binned)
    lengths = [len(str(r.seq).replace("-", "")) for r in kept]
    if lengths:
        stats["length_distribution"] = {
            "min": min(lengths),
            "max": max(lengths),
            "mean": round(sum(lengths) / len(lengths), 1),
            "median": sorted(lengths)[len(lengths) // 2],
        }

    # Write outputs
    SeqIO.write(kept, output_fasta, "fasta")

    with open(output_stats, "w") as f:
        json.dump(stats, f, indent=2)

    logger.info(
        f"QC basic filter: {stats['input_count']} → {stats['passed_count']} sequences "
        f"(removed: {stats['removed_short']} short, "
        f"{stats['removed_ambiguous']} ambiguous, "
        f"{stats['removed_paralog']} paralog)"
    )


if __name__ == "__main__":
    main()
