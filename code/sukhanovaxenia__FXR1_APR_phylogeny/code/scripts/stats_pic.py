#!/usr/bin/env python3
"""
Statistics Block — Phylogenetic Independent Contrasts (PIC)
============================================================
Computes Felsenstein's (1985) phylogenetic independent contrasts
to control for shared evolutionary ancestry when testing trait associations.

Without PIC, closely related species (e.g., multiple mammals) inflate
sample size and can produce spurious correlations. PIC transforms
species-level trait values into phylogenetically independent data points
by computing trait differences along each branch of the phylogeny,
weighted by branch length.

Key tests:
- APR count contrasts vs sequence length contrasts → size-independent APR enrichment
- Gatekeeper density contrasts vs APR consensus → functional constraint relationship
- Disorder score contrasts vs APR coverage → LLPS-aggregation boundary evolution
"""

import logging

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

logging.basicConfig(
    filename=snakemake.log[0], level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)


def compute_pic(tree, trait_values: dict) -> list[tuple[float, float]]:
    """Compute PIC for a single trait using a recursive post-order traversal.

    Args:
        tree: Bio.Phylo tree object
        trait_values: dict mapping tip names to trait values

    Returns:
        list of (contrast, variance) tuples
    """
    contrasts = []

    def _pic_recursive(clade):
        """Returns (weighted_mean, branch_length_sum) for the subtree."""
        if clade.is_terminal():
            name = clade.name
            if name in trait_values and not np.isnan(trait_values[name]):
                return trait_values[name], clade.branch_length or 0.001
            return None, None

        children = clade.clades
        if len(children) != 2:
            # Polytomies: process first two
            if len(children) < 2:
                return None, None

        left_val, left_bl = _pic_recursive(children[0])
        right_val, right_bl = _pic_recursive(children[1])

        if left_val is None or right_val is None:
            # Try to pass through the available child
            return left_val if left_val is not None else right_val, \
                   (left_bl if left_bl is not None else right_bl)

        # Compute contrast
        contrast = left_val - right_val
        variance = left_bl + right_bl
        if variance > 0:
            standardized = contrast / np.sqrt(variance)
            contrasts.append((standardized, variance))

        # Weighted mean for parent
        total_bl = left_bl + right_bl
        if total_bl > 0:
            weighted_mean = (left_val * right_bl + right_val * left_bl) / total_bl
        else:
            weighted_mean = (left_val + right_val) / 2

        new_bl = (clade.branch_length or 0.001) + (left_bl * right_bl) / total_bl if total_bl > 0 else 0.001

        return weighted_mean, new_bl

    _pic_recursive(tree.root)
    return contrasts


def main():
    from Bio import Phylo

    matrix = pd.read_csv(snakemake.input.matrix, sep="\t")
    tree = Phylo.read(snakemake.input.tree, "newick")

    # Numeric feature columns for PIC
    feature_cols = matrix.select_dtypes(include=[np.number]).columns.tolist()
    # Need at least 2 features for pairwise PIC
    if len(feature_cols) < 2:
        logger.warning("Too few features for PIC")
        pd.DataFrame().to_csv(snakemake.output.pic_results, sep="\t", index=False)
        fig, ax = plt.subplots()
        ax.text(0.5, 0.5, "Insufficient data", ha="center")
        fig.savefig(snakemake.output.pic_plots)
        plt.close()
        return

    # Build trait dictionaries
    tip_names = {t.name for t in tree.get_terminals()}
    trait_dicts = {}
    for col in feature_cols:
        trait_dicts[col] = {}
        for _, row in matrix.iterrows():
            seq_id = row["seq_id"]
            if seq_id in tip_names:
                trait_dicts[col][seq_id] = row[col]

    # Compute PIC for each feature
    pic_data = {}
    for col in feature_cols:
        contrasts = compute_pic(tree, trait_dicts[col])
        if contrasts:
            pic_data[col] = [c[0] for c in contrasts]  # standardized contrasts

    # Pairwise correlation of contrasts (through origin)
    results = []
    pairs_plotted = 0
    n_plots = min(6, len(feature_cols) * (len(feature_cols) - 1) // 2)
    fig, axes = plt.subplots(2, max(1, (n_plots + 1) // 2), figsize=(15, 10))
    axes = axes.flatten() if n_plots > 1 else [axes]

    for i, col_x in enumerate(feature_cols):
        for j, col_y in enumerate(feature_cols):
            if j <= i:
                continue
            if col_x not in pic_data or col_y not in pic_data:
                continue

            cx = np.array(pic_data[col_x])
            cy = np.array(pic_data[col_y])
            n = min(len(cx), len(cy))
            if n < 5:
                continue

            cx, cy = cx[:n], cy[:n]

            # Correlation through origin (Garland et al., 1992)
            r, p = stats.pearsonr(cx, cy)
            results.append({
                "feature_x": col_x,
                "feature_y": col_y,
                "n_contrasts": n,
                "pic_r": round(r, 4),
                "pic_p": round(p, 6),
                "significant_005": p < 0.05,
            })

            # Plot first few
            if pairs_plotted < len(axes):
                ax = axes[pairs_plotted]
                ax.scatter(cx, cy, alpha=0.6, s=20, c="#3498db")
                ax.axhline(0, color="gray", linewidth=0.5, linestyle="--")
                ax.axvline(0, color="gray", linewidth=0.5, linestyle="--")
                ax.set_xlabel(f"{col_x} contrasts")
                ax.set_ylabel(f"{col_y} contrasts")
                ax.set_title(f"r={r:.3f}, p={p:.4f}", fontsize=9)
                pairs_plotted += 1

    # Hide unused subplots
    for k in range(pairs_plotted, len(axes)):
        axes[k].set_visible(False)

    plt.suptitle("Phylogenetic Independent Contrasts", fontsize=14, fontweight="bold")
    plt.tight_layout()
    fig.savefig(snakemake.output.pic_plots, dpi=150, bbox_inches="tight")
    plt.close()

    result_df = pd.DataFrame(results)
    result_df.to_csv(snakemake.output.pic_results, sep="\t", index=False)

    n_sig = result_df["significant_005"].sum() if not result_df.empty else 0
    logger.info(f"PIC: {len(results)} pairwise tests, {n_sig} significant")


if __name__ == "__main__":
    main()
