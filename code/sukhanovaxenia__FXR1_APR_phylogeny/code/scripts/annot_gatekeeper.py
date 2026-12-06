#!/usr/bin/env python3
"""
Annotation Block — Gatekeeper Residue Analysis
================================================
Identifies and characterizes gatekeeper residues flanking APR boundaries.

Biological rationale:
Gatekeeper residues (R, K, D, E, P) positioned at APR boundaries are
hypothesized to modulate aggregation kinetics by introducing charge
repulsion or backbone rigidity (Rousseau et al., 2006). In the context
of FXR1 — an RNA-binding protein with LLPS capacity — gatekeeper
positioning may be critical for maintaining the boundary between
functional condensation and pathological aggregation.

Analysis outputs:
- Identification of gatekeeper residues within a configurable flanking window
- Conservation comparison: gatekeeper positions vs APR core positions
- Enrichment statistics: observed vs expected gatekeeper density
"""

import logging
from collections import Counter

import numpy as np
import pandas as pd
from Bio import AlignIO

logging.basicConfig(
    filename=snakemake.log[0],
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)


def identify_gatekeepers(
    sequence: str,
    apr_start: int,
    apr_end: int,
    gk_residues: list[str],
    flank_window: int,
) -> dict:
    """Identify gatekeeper residues flanking an APR.

    Args:
        sequence: full protein sequence (ungapped)
        apr_start: 1-indexed APR start
        apr_end: 1-indexed APR end (inclusive)
        gk_residues: residues considered gatekeepers
        flank_window: number of residues to examine on each side

    Returns:
        dict with N-terminal and C-terminal gatekeeper info
    """
    seq_len = len(sequence)
    start_0 = apr_start - 1  # 0-indexed
    end_0 = apr_end          # exclusive in 0-indexed

    # N-terminal flank
    n_flank_start = max(0, start_0 - flank_window)
    n_flank = sequence[n_flank_start:start_0]

    # C-terminal flank
    c_flank_end = min(seq_len, end_0 + flank_window)
    c_flank = sequence[end_0:c_flank_end]

    # APR core
    apr_core = sequence[start_0:end_0]

    # Count gatekeepers
    n_gk = [c for c in n_flank if c in gk_residues]
    c_gk = [c for c in c_flank if c in gk_residues]
    core_gk = [c for c in apr_core if c in gk_residues]

    # Gatekeeper density
    n_density = len(n_gk) / len(n_flank) if n_flank else 0.0
    c_density = len(c_gk) / len(c_flank) if c_flank else 0.0
    core_density = len(core_gk) / len(apr_core) if apr_core else 0.0

    return {
        "n_flank_seq": n_flank,
        "c_flank_seq": c_flank,
        "apr_core_seq": apr_core,
        "n_gatekeeper_count": len(n_gk),
        "c_gatekeeper_count": len(c_gk),
        "core_gatekeeper_count": len(core_gk),
        "n_gatekeeper_density": round(n_density, 4),
        "c_gatekeeper_density": round(c_density, 4),
        "core_gatekeeper_density": round(core_density, 4),
        "n_gatekeeper_residues": "".join(n_gk),
        "c_gatekeeper_residues": "".join(c_gk),
        "total_flank_gk": len(n_gk) + len(c_gk),
        "flank_vs_core_enrichment": round(
            ((n_density + c_density) / 2) / core_density
            if core_density > 0 else float("inf"),
            4
        ),
    }


def compute_alignment_conservation_at_positions(
    alignment, seq_id: str, positions: list[int]
) -> float:
    """Compute mean column conservation for specific ungapped positions.

    Maps ungapped positions of a sequence to alignment columns,
    then computes the column identity (fraction of most common residue).
    """
    # Find the sequence in alignment
    target_idx = None
    for i in range(len(alignment)):
        if alignment[i].id == seq_id:
            target_idx = i
            break
    if target_idx is None:
        return np.nan

    seq_str = str(alignment[target_idx].seq)

    # Map ungapped positions to alignment columns
    ungapped_to_col = {}
    pos = 0
    for col_idx, char in enumerate(seq_str):
        if char not in "-.":
            pos += 1
            ungapped_to_col[pos] = col_idx

    # Compute conservation at each column
    conservations = []
    n_seqs = len(alignment)
    for p in positions:
        if p not in ungapped_to_col:
            continue
        col_idx = ungapped_to_col[p]
        col = [str(alignment[i].seq)[col_idx].upper() for i in range(n_seqs)]
        non_gap = [c for c in col if c not in "-."]
        if not non_gap:
            continue
        most_common_frac = Counter(non_gap).most_common(1)[0][1] / len(non_gap)
        conservations.append(most_common_frac)

    return np.mean(conservations) if conservations else np.nan


def main():
    apr_df = pd.read_csv(snakemake.input.apr_regions, sep="\t")
    manifest = pd.read_csv(snakemake.input.manifest, sep="\t")
    alignment = AlignIO.read(snakemake.input.alignment, "fasta")

    gk_residues = snakemake.params.gk_residues
    flank_window = snakemake.params.flank_window

    # Build sequence lookup from manifest
    from Bio import SeqIO
    seq_lookup = {}
    for _, row in manifest.iterrows():
        try:
            for record in SeqIO.parse(row["file_path"], "fasta"):
                seq_lookup[row["seq_id"]] = str(record.seq).replace("-", "")
                break
        except Exception:
            continue

    results = []

    for _, apr in apr_df.iterrows():
        seq_id = apr["seq_id"]
        if seq_id not in seq_lookup:
            logger.warning(f"Sequence not found: {seq_id}")
            continue

        seq = seq_lookup[seq_id]
        gk_info = identify_gatekeepers(
            seq, int(apr["start"]), int(apr["end"]),
            gk_residues, flank_window
        )

        # Conservation at gatekeeper vs core positions
        core_positions = list(range(int(apr["start"]), int(apr["end"]) + 1))
        flank_positions = (
            list(range(max(1, int(apr["start"]) - flank_window), int(apr["start"])))
            + list(range(int(apr["end"]) + 1, min(len(seq), int(apr["end"]) + flank_window) + 1))
        )

        core_cons = compute_alignment_conservation_at_positions(
            alignment, seq_id, core_positions
        )
        flank_cons = compute_alignment_conservation_at_positions(
            alignment, seq_id, flank_positions
        )

        row = {
            "seq_id": seq_id,
            "apr_start": int(apr["start"]),
            "apr_end": int(apr["end"]),
            "apr_length": int(apr["length"]),
            **gk_info,
            "core_mean_conservation": round(float(core_cons), 4)
                if not np.isnan(core_cons) else np.nan,
            "flank_mean_conservation": round(float(flank_cons), 4)
                if not np.isnan(flank_cons) else np.nan,
        }
        results.append(row)

    result_df = pd.DataFrame(results)
    result_df.to_csv(snakemake.output.gatekeepers, sep="\t", index=False)

    if not result_df.empty:
        mean_flank_gk = result_df["total_flank_gk"].mean()
        mean_enrichment = result_df["flank_vs_core_enrichment"].replace(
            [np.inf, -np.inf], np.nan
        ).mean()
        logger.info(
            f"Gatekeeper analysis: {len(result_df)} APRs analyzed, "
            f"mean flank gatekeepers={mean_flank_gk:.1f}, "
            f"mean flank/core enrichment={mean_enrichment:.2f}"
        )


if __name__ == "__main__":
    main()
