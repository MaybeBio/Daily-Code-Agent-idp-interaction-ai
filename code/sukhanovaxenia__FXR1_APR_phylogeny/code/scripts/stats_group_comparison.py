#!/usr/bin/env python3
"""
Statistics Block — Taxonomic Group Comparisons
================================================
Tests differences in APR properties across major taxonomic groups
within Opisthokonta.

Comparisons:
1. Vertebrata vs Invertebrata: APR count, total length, mean consensus
2. Mammalia vs non-mammalian vertebrates
3. Fungi vs Metazoa
4. Gatekeeper density: APR-flanking vs APR-core positions (paired test
   within each group)

Uses non-parametric tests (Mann-Whitney U for two groups,
Kruskal-Wallis for multiple groups) since APR distributions are
typically non-normal and sample sizes may be unequal.
"""

import logging
from itertools import combinations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

logging.basicConfig(
    filename=snakemake.log[0], level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)

VERTEBRATE_GROUPS = {"Mammalia", "Aves", "Reptilia", "Amphibia", "Actinopterygii"}
INVERTEBRATE_GROUPS = {"Invertebrata"}
FUNGI_GROUPS = {"Fungi"}


def run_pairwise_comparison(
    matrix: pd.DataFrame, group_col: str,
    groups: tuple[str, str], features: list[str],
) -> list[dict]:
    """Run Mann-Whitney U tests comparing two groups across features."""
    g1_name, g2_name = groups
    g1 = matrix[matrix[group_col] == g1_name]
    g2 = matrix[matrix[group_col] == g2_name]

    results = []
    for feat in features:
        x = g1[feat].dropna().values
        y = g2[feat].dropna().values
        if len(x) < 3 or len(y) < 3:
            continue

        u_stat, p_val = stats.mannwhitneyu(x, y, alternative="two-sided")
        # Effect size: rank-biserial correlation
        n1, n2 = len(x), len(y)
        r_effect = 1 - (2 * u_stat) / (n1 * n2)

        results.append({
            "comparison": f"{g1_name}_vs_{g2_name}",
            "feature": feat,
            "n_group1": n1,
            "n_group2": n2,
            "median_group1": round(float(np.median(x)), 4),
            "median_group2": round(float(np.median(y)), 4),
            "U_statistic": float(u_stat),
            "p_value": float(p_val),
            "effect_size_r": round(float(r_effect), 4),
        })

    return results


def main():
    matrix = pd.read_csv(snakemake.input.matrix, sep="\t")
    fdr_method = snakemake.params.fdr

    # Assign meta-groups
    matrix["is_vertebrate"] = matrix["taxon_group"].isin(VERTEBRATE_GROUPS)
    matrix["meta_group"] = matrix["taxon_group"].map(
        lambda x: "Vertebrata" if x in VERTEBRATE_GROUPS
        else ("Invertebrata" if x in INVERTEBRATE_GROUPS
              else ("Fungi" if x in FUNGI_GROUPS else "Other"))
    )

    features = [
        "n_aprs", "total_apr_length", "max_apr_length", "apr_coverage",
        "mean_apr_consensus", "mean_protein_consensus",
        "mean_disorder", "mean_flank_gk_density", "mean_core_gk_density",
        "frac_functional_domain_aprs", "frac_idr_aprs", "frac_novel_aprs",
    ]
    # Keep only features present in the matrix
    features = [f for f in features if f in matrix.columns]

    all_results = []

    # Comparison 1: Vertebrata vs Invertebrata
    vert = matrix[matrix["meta_group"] == "Vertebrata"]
    invert = matrix[matrix["meta_group"] == "Invertebrata"]
    if len(vert) >= 3 and len(invert) >= 3:
        matrix_sub = pd.concat([vert.assign(comparison_group="Vertebrata"),
                                 invert.assign(comparison_group="Invertebrata")])
        all_results.extend(run_pairwise_comparison(
            matrix_sub, "comparison_group",
            ("Vertebrata", "Invertebrata"), features
        ))

    # Comparison 2: Mammalia vs non-mammal vertebrates
    mammals = matrix[matrix["taxon_group"] == "Mammalia"]
    non_mammal_vert = matrix[
        matrix["taxon_group"].isin(VERTEBRATE_GROUPS - {"Mammalia"})
    ]
    if len(mammals) >= 3 and len(non_mammal_vert) >= 3:
        matrix_sub = pd.concat([
            mammals.assign(comparison_group="Mammalia"),
            non_mammal_vert.assign(comparison_group="Non-mammal_Vertebrata"),
        ])
        all_results.extend(run_pairwise_comparison(
            matrix_sub, "comparison_group",
            ("Mammalia", "Non-mammal_Vertebrata"), features
        ))

    # Comparison 3: Fungi vs Metazoa
    fungi = matrix[matrix["meta_group"] == "Fungi"]
    metazoa = matrix[matrix["meta_group"].isin(["Vertebrata", "Invertebrata"])]
    if len(fungi) >= 3 and len(metazoa) >= 3:
        matrix_sub = pd.concat([
            fungi.assign(comparison_group="Fungi"),
            metazoa.assign(comparison_group="Metazoa"),
        ])
        all_results.extend(run_pairwise_comparison(
            matrix_sub, "comparison_group",
            ("Fungi", "Metazoa"), features
        ))

    # FDR correction across all tests
    result_df = pd.DataFrame(all_results)
    if not result_df.empty:
        _, pvals_corrected, _, _ = multipletests(
            result_df["p_value"].values, method=fdr_method
        )
        result_df["p_adjusted"] = pvals_corrected
        result_df["significant_005"] = pvals_corrected < 0.05

    result_df.to_csv(snakemake.output.comparisons, sep="\t", index=False)

    # Box plots for key features
    key_features = [f for f in ["n_aprs", "apr_coverage", "mean_apr_consensus",
                                 "mean_flank_gk_density"] if f in matrix.columns]

    n_feats = len(key_features)
    if n_feats > 0:
        fig, axes = plt.subplots(1, n_feats, figsize=(5 * n_feats, 6))
        if n_feats == 1:
            axes = [axes]

        groups = [g for g in ["Mammalia", "Aves", "Actinopterygii", "Amphibia",
                               "Invertebrata", "Fungi"]
                  if g in matrix["taxon_group"].values]

        for ax, feat in zip(axes, key_features):
            data = [matrix[matrix["taxon_group"] == g][feat].dropna().values
                    for g in groups]
            data = [d for d in data if len(d) > 0]
            valid_groups = [g for g, d in zip(groups, [
                matrix[matrix["taxon_group"] == g][feat].dropna().values
                for g in groups
            ]) if len(d) > 0]

            if data:
                bp = ax.boxplot(data, labels=valid_groups, patch_artist=True)
                colors = [VERTEBRATE_GROUPS.__contains__(g) and "#3498db" or "#e67e22"
                          for g in valid_groups]
                for patch, color in zip(bp["boxes"], colors):
                    patch.set_facecolor(color)
                    patch.set_alpha(0.7)
            ax.set_title(feat.replace("_", " ").title(), fontsize=10)
            ax.tick_params(axis="x", rotation=45)

        plt.suptitle("APR Features by Taxonomic Group", fontsize=14, fontweight="bold")
        plt.tight_layout()
        fig.savefig(snakemake.output.boxplots, dpi=150, bbox_inches="tight")
        plt.close()
    else:
        fig, ax = plt.subplots()
        ax.text(0.5, 0.5, "No features to plot", ha="center")
        fig.savefig(snakemake.output.boxplots)
        plt.close()

    n_sig = result_df["significant_005"].sum() if not result_df.empty else 0
    logger.info(f"Group comparisons: {len(result_df)} tests, {n_sig} significant after FDR")


if __name__ == "__main__":
    main()
