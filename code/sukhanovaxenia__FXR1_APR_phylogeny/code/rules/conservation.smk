# =============================================================================
# Block 3: Conservation of Amyloidogenic Regions
# =============================================================================
# Computes per-position conservation scores (Shannon entropy / JSD),
# applies phylogenetic weighting, integrates with APR predictions,
# and runs site-specific selection analysis (Rate4Site, PAML).
# =============================================================================


rule cons_positional_scores:
    """Compute per-column conservation scores from the trimmed MSA.

    Produces a composite score integrating:
    - Shannon entropy or JSD per alignment column
    - Fraction of sequences predicted amyloidogenic at each position
    - Phylogenetic weighting to correct for taxonomic sampling bias
    """
    input:
        alignment=f"{OUTDIR}/msa/best_alignment_trimmed.fasta",
        consensus_scores=f"{OUTDIR}/prediction/consensus_scores.tsv",
        tree=f"{OUTDIR}/phylogeny/fxr1.treefile",
    output:
        positional=f"{OUTDIR}/conservation/positional_conservation.tsv",
        weights=f"{OUTDIR}/conservation/phylo_weights.tsv",
    params:
        method=config["conservation"]["method"],
        jsd_bg=config["conservation"]["jsd_background"],
        phylo_weight=config["conservation"]["phylo_weighting"],
    log:
        f"{OUTDIR}/logs/conservation/positional_scores.log",
    conda:
        f"{workflow.basedir}/envs/analysis.yaml"
    script:
        f"{workflow.basedir}/scripts/cons_positional_scores.py"


rule cons_apr_conservation:
    """Map conservation scores onto APR regions.

    For each identified APR, computes:
    - Mean/median conservation score across the region
    - Phylogeny-corrected amyloid conservation score
    - Cross-taxonomic group presence/absence pattern
    - Comparison with flanking (non-APR) conservation
    """
    input:
        positional=f"{OUTDIR}/conservation/positional_conservation.tsv",
        apr_regions=f"{OUTDIR}/prediction/apr_regions.tsv",
        alignment=f"{OUTDIR}/msa/best_alignment_trimmed.fasta",
        manifest=f"{OUTDIR}/prediction/sequence_manifest.tsv",
    output:
        apr_conservation=f"{OUTDIR}/conservation/apr_conservation_scores.tsv",
        cluster_presence=f"{OUTDIR}/conservation/apr_cluster_presence.tsv",
    log:
        f"{OUTDIR}/logs/conservation/apr_conservation.log",
    conda:
        f"{workflow.basedir}/envs/analysis.yaml"
    script:
        f"{workflow.basedir}/scripts/cons_apr_conservation.py"


rule cons_rate4site:
    """Run Rate4Site for per-site evolutionary rate estimation."""
    input:
        alignment=f"{OUTDIR}/msa/best_alignment_trimmed.fasta",
        tree=f"{OUTDIR}/phylogeny/fxr1.treefile",
    output:
        rates=f"{OUTDIR}/conservation/rate4site_rates.tsv",
    threads: config["resources"]["threads"]
    log:
        f"{OUTDIR}/logs/conservation/rate4site.log",
    conda:
        f"{workflow.basedir}/envs/analysis.yaml"
    shell:
        """
        set -euo pipefail
        exec &> {log}

        rate4site -s {input.alignment} -t {input.tree} \
            -o {output.rates} \
            -Mg         # Gamma model, ML method
        """


rule cons_codon_alignment:
    """Back-translate protein alignment to codon alignment for dN/dS analysis.

    Requires CDS nucleotide sequences mapped to protein IDs.
    This step produces the codon-aware alignment needed by PAML.
    """
    input:
        prot_aln=f"{OUTDIR}/msa/best_alignment_trimmed.fasta",
        cds_fasta=config.get("input", {}).get(
            "cds_fasta", "resources/fxr1_cds.fasta"
        ),
    output:
        codon_aln=f"{OUTDIR}/conservation/codon_alignment.fasta",
    log:
        f"{OUTDIR}/logs/conservation/codon_alignment.log",
    conda:
        f"{workflow.basedir}/envs/analysis.yaml"
    script:
        f"{workflow.basedir}/scripts/cons_codon_backtranslate.py"


rule cons_selection_paml:
    """Run PAML site models to detect positive/purifying selection on APRs.

    Tests M1a vs M2a (nearly neutral vs positive selection) and
    M7 vs M8 (beta vs beta+omega>1) on APR-containing regions.
    BEB posterior probabilities identify specific sites under selection.
    """
    input:
        codon_aln=f"{OUTDIR}/conservation/codon_alignment.fasta",
        tree=f"{OUTDIR}/phylogeny/fxr1.treefile",
        apr_regions=f"{OUTDIR}/prediction/apr_regions.tsv",
    output:
        results=f"{OUTDIR}/conservation/selection_results.tsv",
        site_scores=f"{OUTDIR}/conservation/paml_site_posteriors.tsv",
    params:
        models=config["conservation"]["selection"]["paml_models"],
    threads: config["resources"]["threads"]
    log:
        f"{OUTDIR}/logs/conservation/paml.log",
    conda:
        f"{workflow.basedir}/envs/analysis.yaml"
    script:
        f"{workflow.basedir}/scripts/cons_selection_paml.py"


rule cons_report:
    """Generate conservation analysis report."""
    input:
        positional=f"{OUTDIR}/conservation/positional_conservation.tsv",
        apr_conservation=f"{OUTDIR}/conservation/apr_conservation_scores.tsv",
        rates=f"{OUTDIR}/conservation/rate4site_rates.tsv",
        selection=f"{OUTDIR}/conservation/selection_results.tsv"
            if config["conservation"]["selection"]["run_paml"] else [],
    output:
        report=f"{OUTDIR}/conservation/conservation_report.html",
    log:
        f"{OUTDIR}/logs/conservation/report.log",
    conda:
        f"{workflow.basedir}/envs/analysis.yaml"
    script:
       f"{workflow.basedir}/scripts/cons_report.py"
