#!/usr/bin/env python3
"""
Statistics Block — Correlation Analysis
=========================================
Computes pairwise Spearman rank correlations between all numeric features
in the feature matrix, applies FDR correction (Benjamini-Hochberg),
and generates a correlation heatmap.

Key hypotheses testable:
- APR count vs sequence length (trivial positive expected)
- APR conservation vs taxonomic breadth (functional APRs should be broad)
- Gatekeeper density vs APR consensus score (gatekeepers may modulate
  strong APRs more than weak ones)
- Disorder score vs APR count (LLPS-prone regions may overlap APRs)
"""

import logging

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

logging.basicConfig(
    filename=snakemake.log[0], level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)


def main():
    matrix = pd.read_csv(snakemake.input.matrix, sep="\t")
    method = snakemake.params.method
    fdr_method = snakemake.params.fdr

    # Select numeric columns only
    numeric_cols = matrix.select_dtypes(include=[np.number]).columns.tolist()
    # Exclude trivially correlated features
    exclude = {"seq_length"}  # keep, but flag in interpretation
    feature_cols = [c for c in numeric_cols if c not in exclude]

    if len(feature_cols) < 2:
        logger.warning("Too few numeric features for correlation analysis")
        pd.DataFrame().to_csv(snakemake.output.corr_matrix, sep="\t", index=False)
        pd.DataFrame().to_csv(snakemake.output.corr_pvalues, sep="\t", index=False)
        fig, ax = plt.subplots()
        ax.text(0.5, 0.5, "Insufficient data", ha="center", va="center")
        fig.savefig(snakemake.output.corr_plot)
        plt.close()
        return

    # Compute correlations
    n = len(feature_cols)
    corr_mat = np.zeros((n, n))
    pval_mat = np.zeros((n, n))

    for i in range(n):
        for j in range(n):
            if i == j:
                corr_mat[i, j] = 1.0
                pval_mat[i, j] = 0.0
            elif j > i:
                x = matrix[feature_cols[i]].dropna()
                y = matrix[feature_cols[j]].dropna()
                common = x.index.intersection(y.index)
                if len(common) >= 5:
                    if method == "spearman":
                        r, p = stats.spearmanr(x[common], y[common])
                    else:
                        r, p = stats.pearsonr(x[common], y[common])
                    corr_mat[i, j] = r
                    corr_mat[j, i] = r
                    pval_mat[i, j] = p
                    pval_mat[j, i] = p
                else:
                    corr_mat[i, j] = np.nan
                    corr_mat[j, i] = np.nan
                    pval_mat[i, j] = np.nan
                    pval_mat[j, i] = np.nan

    corr_df = pd.DataFrame(corr_mat, index=feature_cols, columns=feature_cols)
    pval_df = pd.DataFrame(pval_mat, index=feature_cols, columns=feature_cols)

    # FDR correction on upper triangle p-values
    upper_tri = []
    upper_indices = []
    for i in range(n):
        for j in range(i + 1, n):
            if not np.isnan(pval_mat[i, j]):
                upper_tri.append(pval_mat[i, j])
                upper_indices.append((i, j))

    if upper_tri:
        _, pvals_corrected, _, _ = multipletests(upper_tri, method=fdr_method)
        for idx, (i, j) in enumerate(upper_indices):
            pval_df.iloc[i, j] = pvals_corrected[idx]
            pval_df.iloc[j, i] = pvals_corrected[idx]

    # Save
    corr_df.to_csv(snakemake.output.corr_matrix, sep="\t")
    pval_df.to_csv(snakemake.output.corr_pvalues, sep="\t")

    # Heatmap
    fig, ax = plt.subplots(figsize=(max(8, n * 0.8), max(6, n * 0.7)))
    mask = np.triu(np.ones_like(corr_mat, dtype=bool))
    sns.heatmap(
        corr_df, mask=mask, cmap="RdBu_r", center=0,
        vmin=-1, vmax=1, annot=True, fmt=".2f",
        square=True, linewidths=0.5, ax=ax,
        cbar_kws={"label": f"{method.capitalize()} ρ"},
    )
    ax.set_title("Feature Correlation Matrix (FDR-corrected)")
    plt.tight_layout()
    fig.savefig(snakemake.output.corr_plot, dpi=150, bbox_inches="tight")
    plt.close()

    # Log significant correlations
    for idx, (i, j) in enumerate(upper_indices):
        if idx < len(pvals_corrected) and pvals_corrected[idx] < 0.05:
            logger.info(
                f"Significant: {feature_cols[i]} × {feature_cols[j]}: "
                f"ρ={corr_mat[i, j]:.3f}, p_adj={pvals_corrected[idx]:.4f}"
            )


if __name__ == "__main__":
    main()
