#!/usr/bin/env python3
"""
Conservation Block — Positional Conservation Scores
=====================================================
Computes per-alignment-column composite conservation scores integrating:

1. Sequence conservation: Shannon entropy or Jensen-Shannon divergence (JSD)
   per column against a background distribution (BLOSUM62 or uniform).
2. Amyloid conservation: fraction of sequences predicted amyloidogenic at
   each aligned position, using the consensus scores from Block 2.
3. Phylogenetic weighting: Henikoff-style sequence weighting to correct
   for uneven taxonomic sampling (mammals overrepresented in Opisthokonta).

The composite score (phylo-corrected amyloid conservation) enables
identification of APRs under evolutionarily sustained selection pressure.
"""

import logging
from collections import Counter

import numpy as np
import pandas as pd
from Bio import AlignIO
from scipy.spatial.distance import jensenshannon

logging.basicConfig(
    filename=snakemake.log[0],
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)


STANDARD_AA = list("ACDEFGHIKLMNPQRSTVWY")
AA_INDEX = {aa: i for i, aa in enumerate(STANDARD_AA)}

# BLOSUM62 background frequencies (Robinson & Robinson, 1991)
BLOSUM62_BG = {
    "A": 0.0777, "R": 0.0531, "N": 0.0406, "D": 0.0543, "C": 0.0130,
    "Q": 0.0408, "E": 0.0674, "G": 0.0689, "H": 0.0227, "I": 0.0593,
    "L": 0.0966, "K": 0.0584, "M": 0.0238, "F": 0.0386, "P": 0.0470,
    "S": 0.0657, "T": 0.0534, "W": 0.0108, "Y": 0.0295, "V": 0.0687,
}


def henikoff_weights(alignment) -> np.ndarray:
    """Compute Henikoff & Henikoff (1994) sequence weights.

    For each column, each sequence gets 1/(r * n_r) where r = number of
    distinct residue types and n_r = number of sequences sharing that residue.
    The per-sequence weight is the mean across columns.
    """
    n_seqs = len(alignment)
    n_cols = alignment.get_alignment_length()
    weights = np.zeros(n_seqs)

    for col_idx in range(n_cols):
        col = [str(alignment[i].seq)[col_idx].upper() for i in range(n_seqs)]
        # Skip gap-dominated columns
        non_gap = [(i, c) for i, c in enumerate(col) if c in AA_INDEX]
        if len(non_gap) < 2:
            continue

        residue_counts = Counter(c for _, c in non_gap)
        r = len(residue_counts)  # number of distinct residue types

        for i, c in non_gap:
            weights[i] += 1.0 / (r * residue_counts[c])

    # Normalize
    total = weights.sum()
    if total > 0:
        weights /= total
    else:
        weights = np.ones(n_seqs) / n_seqs

    return weights


def shannon_entropy(col_freqs: np.ndarray) -> float:
    """Compute Shannon entropy H = -sum(p * log2(p)) for a frequency vector."""
    freqs = col_freqs[col_freqs > 0]
    return -np.sum(freqs * np.log2(freqs))


def jsd_score(col_freqs: np.ndarray, bg_freqs: np.ndarray) -> float:
    """Compute Jensen-Shannon divergence between column and background.

    Higher JSD = more conserved (divergent from background).
    Returns 1 - JSD to convert to a conservation score.
    """
    # Ensure both sum to 1 and have no zeros (add pseudocount)
    pseudo = 1e-10
    p = col_freqs + pseudo
    q = bg_freqs + pseudo
    p /= p.sum()
    q /= q.sum()
    return 1.0 - jensenshannon(p, q, base=2)


def compute_column_freqs(
    alignment, col_idx: int, weights: np.ndarray | None = None
) -> np.ndarray:
    """Compute (optionally weighted) amino acid frequencies for a column."""
    n_seqs = len(alignment)
    freqs = np.zeros(20)

    for i in range(n_seqs):
        residue = str(alignment[i].seq)[col_idx].upper()
        if residue in AA_INDEX:
            w = weights[i] if weights is not None else 1.0
            freqs[AA_INDEX[residue]] += w

    total = freqs.sum()
    if total > 0:
        freqs /= total
    return freqs


def map_consensus_to_alignment(
    alignment, consensus_df: pd.DataFrame
) -> dict[str, dict[int, float]]:
    """Map ungapped consensus scores onto alignment column positions.

    Returns dict: seq_id -> {alignment_column -> consensus_score}
    """
    mapped = {}
    for rec_idx in range(len(alignment)):
        seq_id = alignment[rec_idx].id
        seq_str = str(alignment[rec_idx].seq)

        seq_data = consensus_df[consensus_df["seq_id"] == seq_id]
        if seq_data.empty:
            continue

        score_lookup = dict(
            zip(seq_data["position"].values, seq_data["binary_fraction"].values)
        )

        col_to_score = {}
        ungapped_pos = 0
        for col_idx, char in enumerate(seq_str):
            if char not in "-." :
                ungapped_pos += 1
                if ungapped_pos in score_lookup:
                    col_to_score[col_idx] = score_lookup[ungapped_pos]

        mapped[seq_id] = col_to_score

    return mapped


def main():
    # Load inputs
    alignment = AlignIO.read(snakemake.input.alignment, "fasta")
    consensus_df = pd.read_csv(snakemake.input.consensus_scores, sep="\t")

    method = snakemake.params.method
    jsd_bg_type = snakemake.params.jsd_bg
    do_phylo_weight = snakemake.params.phylo_weight

    n_seqs = len(alignment)
    n_cols = alignment.get_alignment_length()

    logger.info(
        f"Computing positional conservation: {n_seqs} sequences, "
        f"{n_cols} columns, method={method}, phylo_weight={do_phylo_weight}"
    )

    # Compute phylogenetic weights
    if do_phylo_weight:
        weights = henikoff_weights(alignment)
        logger.info(f"Henikoff weights computed: range [{weights.min():.4f}, {weights.max():.4f}]")
    else:
        weights = np.ones(n_seqs) / n_seqs

    # Save weights
    weight_rows = [
        {"seq_id": alignment[i].id, "weight": round(float(weights[i]), 6)}
        for i in range(n_seqs)
    ]
    pd.DataFrame(weight_rows).to_csv(
        snakemake.output.weights, sep="\t", index=False
    )

    # Background frequencies for JSD
    bg_freqs = np.array([BLOSUM62_BG.get(aa, 0.05) for aa in STANDARD_AA])
    if jsd_bg_type == "uniform":
        bg_freqs = np.ones(20) / 20.0
    bg_freqs /= bg_freqs.sum()

    # Map consensus amyloidogenicity scores to alignment columns
    amyloid_map = map_consensus_to_alignment(alignment, consensus_df)

    # Compute per-column scores
    results = []
    for col_idx in range(n_cols):
        col_chars = [str(alignment[i].seq)[col_idx].upper() for i in range(n_seqs)]
        gap_frac = sum(1 for c in col_chars if c in "-.") / n_seqs

        # Weighted amino acid frequencies
        col_freqs = compute_column_freqs(alignment, col_idx, weights)

        # Conservation score
        if method == "jsd":
            cons_score = jsd_score(col_freqs, bg_freqs)
        else:
            max_entropy = np.log2(20)
            cons_score = 1.0 - (shannon_entropy(col_freqs) / max_entropy)

        # Amyloid fraction: weighted fraction of sequences with positive
        # amyloidogenicity prediction at this column
        amyloid_signals = []
        for i in range(n_seqs):
            seq_id = alignment[i].id
            if seq_id in amyloid_map and col_idx in amyloid_map[seq_id]:
                amyloid_signals.append(
                    (weights[i], amyloid_map[seq_id][col_idx])
                )

        if amyloid_signals:
            weight_sum = sum(w for w, _ in amyloid_signals)
            amyloid_frac = (
                sum(w * s for w, s in amyloid_signals) / weight_sum
                if weight_sum > 0 else 0.0
            )
        else:
            amyloid_frac = 0.0

        # Dominant residue
        dominant_idx = np.argmax(col_freqs)
        dominant_aa = STANDARD_AA[dominant_idx]
        dominant_frac = col_freqs[dominant_idx]

        results.append({
            "column": col_idx + 1,
            "conservation_score": round(float(cons_score), 4),
            "amyloid_fraction": round(float(amyloid_frac), 4),
            "gap_fraction": round(float(gap_frac), 4),
            "dominant_residue": dominant_aa,
            "dominant_fraction": round(float(dominant_frac), 4),
            "n_residue_types": int(np.sum(col_freqs > 0)),
            "composite_amyloid_conservation": round(
                float(cons_score * amyloid_frac), 4
            ),
        })

    df = pd.DataFrame(results)
    df.to_csv(snakemake.output.positional, sep="\t", index=False)

    logger.info(
        f"Positional conservation computed: {n_cols} columns, "
        f"mean conservation={df['conservation_score'].mean():.3f}, "
        f"mean amyloid fraction={df['amyloid_fraction'].mean():.3f}"
    )


if __name__ == "__main__":
    main()
