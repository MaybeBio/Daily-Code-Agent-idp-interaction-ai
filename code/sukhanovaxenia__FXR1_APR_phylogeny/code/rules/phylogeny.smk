# =============================================================================
# Block 5: Phylogenetic Analysis
# =============================================================================
# Infers FXR1 gene tree with IQ-TREE2 (ModelFinder + ultrafast bootstrap),
# performs ancestral sequence reconstruction, and maps amyloidogenicity /
# conservation scores onto the tree for evolutionary visualization.
# =============================================================================


rule phylo_tree_inference:
    """Infer maximum-likelihood phylogeny with IQ-TREE2.

    Uses ModelFinder (-m MFP) for automatic best-fit substitution model
    selection, ultrafast bootstrap (-bb), and SH-aLRT (-alrt) for
    branch support assessment.
    """
    input:
        alignment=f"{OUTDIR}/msa/best_alignment_trimmed.fasta",
    output:
        treefile=f"{OUTDIR}/phylogeny/fxr1.treefile",
        iqtree_log=f"{OUTDIR}/phylogeny/fxr1.iqtree",
        model=f"{OUTDIR}/phylogeny/fxr1.model.gz",
        contree=f"{OUTDIR}/phylogeny/fxr1.contree",
    params:
        prefix=f"{OUTDIR}/phylogeny/fxr1",
        extra=config["phylogeny"]["iqtree2"]["extra"],
    threads: config["resources"]["threads"]
    log:
        f"{OUTDIR}/logs/phylogeny/iqtree.log",
    conda:
        f"{workflow.basedir}/envs/phylogeny.yaml"
    shell:
        """
        set -euo pipefail
        exec &> {log}

        iqtree2 -s {input.alignment} \
            --prefix {params.prefix} \
            {params.extra} \
            -nt {threads} \
            --redo
        """


rule phylo_root:
    """Root the inferred tree (midpoint or outgroup)."""
    input:
        tree=f"{OUTDIR}/phylogeny/fxr1.treefile",
    output:
        rooted=f"{OUTDIR}/phylogeny/fxr1_rooted.treefile",
    params:
        method=config["phylogeny"]["rooting"],
        outgroup=config["phylogeny"]["outgroup"],
    log:
        f"{OUTDIR}/logs/phylogeny/rooting.log",
    conda:
        f"{workflow.basedir}/envs/phylogeny.yaml"
    script:
        f"{workflow.basedir}/scripts/phylo_root_tree.py"


rule phylo_asr:
    """Ancestral sequence reconstruction using IQ-TREE2.

    Reconstructs ancestral amino acid sequences at internal nodes,
    enabling inference of when APRs appeared or were lost during
    FXR1 evolution across Opisthokonta.
    """
    input:
        alignment=f"{OUTDIR}/msa/best_alignment_trimmed.fasta",
        tree=f"{OUTDIR}/phylogeny/fxr1_rooted.treefile",
    output:
        asr_seqs=f"{OUTDIR}/phylogeny/fxr1_asr.state",
        asr_tree=f"{OUTDIR}/phylogeny/fxr1_asr.treefile",
        results=f"{OUTDIR}/phylogeny/asr_results.tsv",
    params:
        prefix=f"{OUTDIR}/phylogeny/fxr1_asr",
    threads: config["resources"]["threads"]
    log:
        f"{OUTDIR}/logs/phylogeny/asr.log",
    conda:
        f"{workflow.basedir}/envs/phylogeny.yaml"
    shell:
        """
        set -euo pipefail
        exec &> {log}

        # IQ-TREE2 ancestral reconstruction
        iqtree2 -s {input.alignment} -te {input.tree} \
            --prefix {params.prefix} \
            -m MFP -asr -nt {threads} --redo

        # Parse ASR state file into a tabular summary
        python3 scripts/phylo_parse_asr.py \
            --state {output.asr_seqs} \
            --output {output.results}
        """


rule phylo_map_scores:
    """Map amyloidogenicity and conservation scores onto the phylogenetic tree.

    Produces an annotated tree visualization showing:
    - APR presence/absence per extant and ancestral sequence
    - Per-branch conservation scores
    - Taxonomic group coloring
    - Bootstrap support values
    """
    input:
        tree=f"{OUTDIR}/phylogeny/fxr1_rooted.treefile",
        apr_conservation=f"{OUTDIR}/conservation/apr_conservation_scores.tsv",
        annotated_regions=f"{OUTDIR}/annotation/annotated_regions.tsv",
        manifest=f"{OUTDIR}/prediction/sequence_manifest.tsv",
        asr_results=f"{OUTDIR}/phylogeny/asr_results.tsv"
            if config["phylogeny"]["run_asr"] else [],
    output:
        tree_pdf=f"{OUTDIR}/phylogeny/tree_with_scores.pdf",
        itol_annotations=directory(f"{OUTDIR}/phylogeny/itol_datasets/"),
    params:
        viz_tool=config["phylogeny"]["tree_viz"],
    log:
        f"{OUTDIR}/logs/phylogeny/map_scores.log",
    conda:
        f"{workflow.basedir}/envs/phylogeny.yaml"
    script:
        f"{workflow.basedir}/scripts/phylo_map_scores.py"
