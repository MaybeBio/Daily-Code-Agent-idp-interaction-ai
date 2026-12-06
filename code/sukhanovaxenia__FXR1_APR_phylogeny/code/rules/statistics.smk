# =============================================================================
# Block 6: Statistics & Final Reporting
# =============================================================================
# Hypothesis-driven statistical analyses:
# - Correlation between amyloidogenic potential and organismal complexity
# - Gatekeeper conservation vs APR core conservation comparison
# - Vertebrate vs invertebrate APR repertoire differences
# - Phylogenetic independent contrasts (PIC)
# - Permutation tests for APR enrichment
# =============================================================================



rule stats_feature_matrix:
    """Assemble per-sequence feature matrix for statistical analysis.

    Features per sequence:
    - Number and total length of APRs
    - Mean consensus amyloidogenicity score
    - Mean disorder score
    - Gatekeeper density around APRs
    - Taxonomic group assignment
    - Sequence length and composition metrics
    """
    input:
        apr_regions=f"{OUTDIR}/prediction/apr_regions.tsv",
        consensus=f"{OUTDIR}/prediction/consensus_scores.tsv",
        disorder=f"{OUTDIR}/prediction/disorder_scores.tsv",
        gatekeepers=f"{OUTDIR}/annotation/gatekeeper_analysis.tsv",
        annotated=f"{OUTDIR}/annotation/annotated_regions.tsv",
        manifest=f"{OUTDIR}/prediction/sequence_manifest.tsv",
    output:
        matrix=f"{OUTDIR}/statistics/feature_matrix.tsv",
    log:
        f"{OUTDIR}/logs/statistics/feature_matrix.log",
    conda:
        f"{workflow.basedir}/envs/analysis.yaml"
    script:
        f"{workflow.basedir}/scripts/stats_feature_matrix.py"


rule stats_correlations:
    """Compute pairwise correlations between all features.

    Uses Spearman rank correlation (robust to non-normality).
    Applies FDR correction for multiple testing.
    """
    input:
        matrix=f"{OUTDIR}/statistics/feature_matrix.tsv",
    output:
        corr_matrix=f"{OUTDIR}/statistics/correlation_matrix.tsv",
        corr_pvalues=f"{OUTDIR}/statistics/correlation_pvalues.tsv",
        corr_plot=f"{OUTDIR}/statistics/correlation_heatmap.pdf",
    params:
        method=config["statistics"]["correlation"],
        fdr=config["statistics"]["fdr_method"],
    log:
        f"{OUTDIR}/logs/statistics/correlations.log",
    conda:
        f"{workflow.basedir}/envs/analysis.yaml"
    script:
        f"{workflow.basedir}/scripts/stats_correlations.py"


rule stats_pic:
    """Phylogenetic Independent Contrasts.

    Controls for shared evolutionary ancestry when testing
    associations between traits (e.g., APR count vs organism complexity).
    Without PIC, closely related species inflate correlation estimates.
    """
    input:
        matrix=f"{OUTDIR}/statistics/feature_matrix.tsv",
        tree=f"{OUTDIR}/phylogeny/fxr1_rooted.treefile",
    output:
        pic_results=f"{OUTDIR}/statistics/pic_results.tsv",
        pic_plots=f"{OUTDIR}/statistics/pic_contrasts.pdf",
    log:
        f"{OUTDIR}/logs/statistics/pic.log",
    conda:
        f"{workflow.basedir}/envs/analysis.yaml"
    script:
        f"{workflow.basedir}/scripts/stats_pic.py"


rule stats_permutation_tests:
    """Permutation tests for APR enrichment.

    Tests whether observed APR positions are more conserved than expected
    by chance (relative to length-matched, shuffled sequence regions).
    Also tests gatekeeper enrichment at APR boundaries.
    """
    input:
        apr_regions=f"{OUTDIR}/prediction/apr_regions.tsv",
        positional=f"{OUTDIR}/conservation/positional_conservation.tsv",
        gatekeepers=f"{OUTDIR}/annotation/gatekeeper_analysis.tsv",
        alignment=f"{OUTDIR}/msa/best_alignment_trimmed.fasta",
    output:
        enrichment=f"{OUTDIR}/statistics/permutation_enrichment.tsv",
        gk_enrichment=f"{OUTDIR}/statistics/gatekeeper_enrichment.tsv",
    params:
        n_perms=config["statistics"]["n_permutations"],
    threads: config["resources"]["threads"]
    log:
        f"{OUTDIR}/logs/statistics/permutation.log",
    conda:
        f"{workflow.basedir}/envs/analysis.yaml"
    script:
        f"{workflow.basedir}/scripts/stats_permutation.py"


rule stats_group_comparison:
    """Compare APR properties between taxonomic groups.

    Tests (Mann-Whitney U / Kruskal-Wallis):
    - Vertebrates vs invertebrates: APR count, length, score
    - Mammals vs non-mammal vertebrates
    - Fungi vs Metazoa
    - Gatekeeper conservation: APR-flanking vs APR-core positions
    """
    input:
        matrix=f"{OUTDIR}/statistics/feature_matrix.tsv",
    output:
        comparisons=f"{OUTDIR}/statistics/group_comparisons.tsv",
        boxplots=f"{OUTDIR}/statistics/group_comparison_plots.pdf",
    params:
        fdr=config["statistics"]["fdr_method"],
    log:
        f"{OUTDIR}/logs/statistics/group_comparison.log",
    conda:
        f"{workflow.basedir}/envs/analysis.yaml"
    script:
        f"{workflow.basedir}/scripts/stats_group_comparison.py"


rule stats_final_report:
    """Generate comprehensive final report integrating all analyses."""
    input:
        corr_matrix=f"{OUTDIR}/statistics/correlation_matrix.tsv",
        pic_results=f"{OUTDIR}/statistics/pic_results.tsv",
        enrichment=f"{OUTDIR}/statistics/permutation_enrichment.tsv",
        gk_enrichment=f"{OUTDIR}/statistics/gatekeeper_enrichment.tsv",
        comparisons=f"{OUTDIR}/statistics/group_comparisons.tsv",
        apr_conservation=f"{OUTDIR}/conservation/apr_conservation_scores.tsv",
        annotated=f"{OUTDIR}/annotation/annotated_regions.tsv",
        tree_pdf=f"{OUTDIR}/phylogeny/tree_with_scores.pdf",
    output:
        report=f"{OUTDIR}/statistics/final_report.html",
    log:
        f"{OUTDIR}/logs/statistics/final_report.log",
    conda:
        f"{workflow.basedir}/envs/analysis.yaml"
    script:
        f"{workflow.basedir}/scripts/stats_final_report.py"
