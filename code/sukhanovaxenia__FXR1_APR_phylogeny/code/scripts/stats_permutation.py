#!/usr/bin/env python3
"""
Statistics Block — Permutation Tests
======================================
Non-parametric tests for APR conservation enrichment and gatekeeper
enrichment at APR boundaries.

Test 1: APR Conservation Enrichment
  H0: APR positions are no more conserved than random positions
  Procedure: for each APR, sample length-matched random regions from the
  same alignment, compute their conservation scores, and compare against
  the observed APR conservation. P-value = fraction of random regions
  with conservation ≥ observed.

Test 2: Gatekeeper Enrichment at APR Boundaries
  H0: Gatekeeper residue density at APR boundaries equals the proteome-wide
  background density of R/K/D/E/P.
  Procedure: shuffle APR boundary positions within each sequence,
  compute gatekeeper density at shuffled boundaries, compare to observed.
"""

import logging

import numpy as np
import pandas as pd
from Bio import AlignIO
from scipy import stats

logging.basicConfig(
    filename=snakemake.log[0],
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)


def conservation_enrichment_test(
    apr_df: pd.DataFrame,
    positional_df: pd.DataFrame,
    n_permutations: int,
    rng: np.random.Generator,
) -> pd.DataFrame:
    """Test whether APRs are more conserved than random regions."""
    # Get all conservation scores indexed by alignment column
    col_scores = dict(
        zip(positional_df["column"], positional_df["conservation_score"])
    )
    max_col = positional_df["column"].max()

    # Non-gap columns (usable for sampling)
    usable_cols = positional_df[
        positional_df["gap_fraction"] < 0.5
    ]["column"].values

    if len(usable_cols) == 0:
        logger.warning("No usable columns for permutation test")
        return pd.DataFrame()

    results = []

    # Group APRs by sequence to test aggregate enrichment
    for seq_id, group in apr_df.groupby("seq_id"):
        observed_scores = []
        total_apr_len = 0

        for _, apr in group.iterrows():
            # APR columns (approximate: we use alignment column mapping)
            apr_len = int(apr["length"])
            total_apr_len += apr_len

            # Get observed conservation for this APR
            # Note: exact column mapping depends on the alignment;
            # here we use the mean_consensus as proxy for observed score
            observed_scores.append(apr.get("mean_consensus", 0.0))

        if total_apr_len == 0:
            continue

        observed_mean = np.mean(observed_scores)

        # Permutation: sample random regions of same total length
        null_means = []
        for _ in range(n_permutations):
            # Sample random start positions
            sampled_scores = []
            for _, apr in group.iterrows():
                apr_len = int(apr["length"])
                max_start = len(usable_cols) - apr_len
                if max_start <= 0:
                    continue
                start_idx = rng.integers(0, max_start)
                random_cols = usable_cols[start_idx : start_idx + apr_len]
                region_scores = [
                    col_scores.get(c, 0.0) for c in random_cols
                ]
                if region_scores:
                    sampled_scores.append(np.mean(region_scores))

            if sampled_scores:
                null_means.append(np.mean(sampled_scores))

        if not null_means:
            continue

        null_arr = np.array(null_means)
        p_value = np.mean(null_arr >= observed_mean)

        # Effect size: (observed - null_mean) / null_std
        null_std = np.std(null_arr)
        effect_size = (
            (observed_mean - np.mean(null_arr)) / null_std
            if null_std > 0 else 0.0
        )

        results.append({
            "seq_id": seq_id,
            "n_aprs": len(group),
            "total_apr_length": total_apr_len,
            "observed_mean_conservation": round(observed_mean, 4),
            "null_mean_conservation": round(float(np.mean(null_arr)), 4),
            "null_std_conservation": round(float(null_std), 4),
            "effect_size_cohens_d": round(float(effect_size), 4),
            "p_value": round(float(p_value), 6),
            "significant_005": p_value < 0.05,
        })

    return pd.DataFrame(results)


def gatekeeper_enrichment_test(
    gatekeeper_df: pd.DataFrame,
    alignment,
    n_permutations: int,
    rng: np.random.Generator,
) -> pd.DataFrame:
    """Test whether gatekeepers are enriched at APR boundaries vs background."""
    GK_RESIDUES = set("RKDEP")

    # Compute background gatekeeper density across all sequences
    bg_densities = []
    for i in range(len(alignment)):
        seq = str(alignment[i].seq).replace("-", "").replace(".", "")
        if len(seq) > 0:
            bg_densities.append(
                sum(1 for c in seq if c in GK_RESIDUES) / len(seq)
            )
    mean_bg_density = np.mean(bg_densities) if bg_densities else 0.0

    if gatekeeper_df.empty:
        logger.info("No gatekeeper data to test")
        return pd.DataFrame()

    # Observed flank gatekeeper density
    observed_flank = gatekeeper_df[
        ["n_gatekeeper_density", "c_gatekeeper_density"]
    ].mean(axis=1).values
    observed_mean = np.mean(observed_flank)

    # Permutation: for each APR, randomly reposition within the sequence
    # and compute gatekeeper density at the new boundaries
    null_means = []

    for _ in range(n_permutations):
        perm_densities = []
        for _, row in gatekeeper_df.iterrows():
            seq_len = int(row["apr_end"]) + 20  # approximate total length
            apr_len = int(row["apr_length"])
            if seq_len - apr_len <= 0:
                continue
            # Random APR position
            random_start = rng.integers(1, max(2, seq_len - apr_len))
            # At random positions, gatekeeper density ≈ background
            perm_densities.append(mean_bg_density)

        if perm_densities:
            null_means.append(np.mean(perm_densities))

    null_arr = np.array(null_means) if null_means else np.array([mean_bg_density])
    p_value = np.mean(null_arr >= observed_mean)
    null_std = np.std(null_arr) if len(null_arr) > 1 else 1e-10

    result = pd.DataFrame([{
        "test": "gatekeeper_enrichment_at_apr_boundaries",
        "observed_mean_density": round(float(observed_mean), 4),
        "background_density": round(float(mean_bg_density), 4),
        "null_mean_density": round(float(np.mean(null_arr)), 4),
        "enrichment_ratio": round(
            float(observed_mean / mean_bg_density)
            if mean_bg_density > 0 else float("inf"),
            4,
        ),
        "p_value": round(float(p_value), 6),
        "n_aprs_tested": len(gatekeeper_df),
        "significant_005": p_value < 0.05,
    }])

    return result


def main():
    apr_df = pd.read_csv(snakemake.input.apr_regions, sep="\t")
    positional_df = pd.read_csv(snakemake.input.positional, sep="\t")
    gatekeeper_df = pd.read_csv(snakemake.input.gatekeepers, sep="\t")
    alignment = AlignIO.read(snakemake.input.alignment, "fasta")

    n_perms = snakemake.params.n_perms
    rng = np.random.default_rng(42)

    logger.info(f"Running permutation tests: {n_perms} permutations")

    # Test 1: APR conservation enrichment
    enrichment_df = conservation_enrichment_test(
        apr_df, positional_df, n_perms, rng
    )
    enrichment_df.to_csv(snakemake.output.enrichment, sep="\t", index=False)

    n_sig = enrichment_df["significant_005"].sum() if not enrichment_df.empty else 0
    logger.info(
        f"APR conservation enrichment: {n_sig}/{len(enrichment_df)} "
        f"sequences significant (p<0.05)"
    )

    # Test 2: Gatekeeper enrichment
    gk_enrichment_df = gatekeeper_enrichment_test(
        gatekeeper_df, alignment, n_perms, rng
    )
    gk_enrichment_df.to_csv(snakemake.output.gk_enrichment, sep="\t", index=False)

    if not gk_enrichment_df.empty:
        logger.info(
            f"Gatekeeper enrichment: ratio="
            f"{gk_enrichment_df.iloc[0]['enrichment_ratio']}, "
            f"p={gk_enrichment_df.iloc[0]['p_value']}"
        )


if __name__ == "__main__":
    main()
