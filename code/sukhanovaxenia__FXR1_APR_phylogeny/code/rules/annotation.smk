# =============================================================================
# Block 4: Functional & Structural Annotation
# =============================================================================
# Intersects identified APRs with InterPro/Pfam domains, MobiDB/DisProt
# disorder annotations, UniProt features, AlphaFold2 pLDDT scores.
# Classifies regions as functional, IDR, gatekeeper, beta-core, etc.
# =============================================================================


rule annot_interpro:
    """Query InterProScan for domain annotations per sequence."""
    input:
        fasta=f"{OUTDIR}/qc/orthologs_validated.fasta",
    output:
        tsv=f"{OUTDIR}/annotation/raw/interpro_results.tsv",
        gff=f"{OUTDIR}/annotation/raw/interpro_results.gff3",
    params:
        image=config["annotation"]["interproscan"]["image"],
        data=config["annotation"]["interproscan"]["data_dir"],
        applications=config["annotation"]["interproscan"]["applications"],
        extra=config["annotation"]["interproscan"]["extra"],
        mem=config["annotation"]["interproscan"].get("memory_limit", "32g"),
        cpus=config["annotation"]["interproscan"].get("cpus", 16),
        outdir=f"{OUTDIR}/annotation/raw",
        uid=config["params"]["docker"]["uid"],
        gid=config["params"]["docker"]["gid"],
    threads: config["resources"]["threads"]
    log:
        f"{OUTDIR}/logs/annotation/interpro.log",
    conda:
        f"{workflow.basedir}/envs/annotation.yaml"
    shell:
        r"""
        set -euo pipefail
        exec &> {log}

        mkdir -p {params.outdir}/tmp

        ABS_INPUT=$(realpath {input.fasta})
        ABS_OUTDIR=$(realpath {params.outdir})

        docker run --rm \
            --memory={params.mem} \
            --memory-swap={params.mem} \
            --memory-swappiness=0 \
            --user "{params.uid}:{params.gid}" \
            --cpus={params.cpus} \
            -v {params.data}:/opt/interproscan/data \
            -v "$ABS_INPUT":/input/orthologs_validated.fasta:ro\
            -v "$ABS_OUTDIR":/output \
            -v {params.outdir}/tmp:/temp \
            {params.image} \
                -i /input/proteins.faa \
                -f tsv,gff3 \
                -appl {params.applications} \
                {params.extra} \
                -cpu {params.cpus} \
                -dp \
                -b /output/interpro_results \
                -T /temp \
            2>&1 | tee {log}

        # Rename GFF output (InterProScan appends extensions)
        if [ -f {output.tsv}.gff3 ]; then
            mv {output.tsv}.gff3 {output.gff}
        elif [ ! -f {output.gff} ]; then
            touch {output.gff}
        fi
        """


rule annot_fetch_uniprot:
    """Fetch UniProt feature annotations for sequences with UniProt accessions."""
    input:
        manifest=f"{OUTDIR}/prediction/sequence_manifest.tsv",
    output:
        features=f"{OUTDIR}/annotation/raw/uniprot_features.tsv",
    log:
        f"{OUTDIR}/logs/annotation/uniprot.log",
    conda:
        f"{workflow.basedir}/envs/annotation.yaml"
    script:
        f"{workflow.basedir}/scripts/annot_fetch_uniprot.py"


rule annot_fetch_disorder_db:
    """Fetch curated disorder annotations from MobiDB and DisProt."""
    input:
        manifest=f"{OUTDIR}/prediction/sequence_manifest.tsv",
    output:
        disorder_db=f"{OUTDIR}/annotation/raw/disorder_db_annotations.tsv",
    log:
        f"{OUTDIR}/logs/annotation/disorder_db.log",
    conda:
        f"{workflow.basedir}/envs/annotation.yaml"
    script:
        f"{workflow.basedir}/scripts/annot_fetch_disorder_db.py"


rule annot_alphafold_plddt:
    """Fetch AlphaFold2 pLDDT scores as structural confidence proxy.

    Low pLDDT (<50) indicates predicted disorder; high pLDDT (>70)
    indicates confident structure. Mapping onto APRs distinguishes
    structured aggregation cores from disordered aggregation-prone regions.
    """
    input:
        manifest=f"{OUTDIR}/prediction/sequence_manifest.tsv",
    output:
        plddt=f"{OUTDIR}/annotation/raw/alphafold_plddt.tsv",
    log:
        f"{OUTDIR}/logs/annotation/alphafold.log",
    conda:
        f"{workflow.basedir}/envs/annotation.yaml"
    script:
        f"{workflow.basedir}/scripts/annot_fetch_alphafold.py"


rule annot_gatekeeper:
    """Identify gatekeeper residues flanking APR boundaries.

    Gatekeeper residues (R, K, D, E, P) adjacent to aggregation-prone
    stretches are thought to modulate aggregation kinetics. Their
    conservation pattern may indicate selection against runaway aggregation.
    """
    input:
        apr_regions=f"{OUTDIR}/prediction/apr_regions.tsv",
        alignment=f"{OUTDIR}/msa/best_alignment_trimmed.fasta",
        manifest=f"{OUTDIR}/prediction/sequence_manifest.tsv",
    output:
        gatekeepers=f"{OUTDIR}/annotation/gatekeeper_analysis.tsv",
    params:
        gk_residues=config["annotation"]["gatekeeper"]["residues"],
        flank_window=config["annotation"]["gatekeeper"]["flank_window"],
    log:
        f"{OUTDIR}/logs/annotation/gatekeeper.log",
    conda:
        f"{workflow.basedir}/envs/analysis.yaml"
    script:
        f"{workflow.basedir}/scripts/annot_gatekeeper.py"


rule annot_classify_regions:
    """Integrate all annotations and classify each APR.

    Classification hierarchy:
    1. Functional domain overlap (InterPro/Pfam)
    2. IDR annotation (MobiDB/DisProt/pLDDT<50)
    3. AA property classification:
       - beta-core: enriched in V, I, L, F, Y, W within APR
       - hydrophobic: high mean hydrophobicity (Kyte-Doolittle)
       - gatekeeper-flanked: charged/proline residues at boundaries
       - aliphatic: enriched in A, V, I, L
    4. Non-annotated amyloidogenic domain (novel APR)
    """
    input:
        apr_regions=f"{OUTDIR}/prediction/apr_regions.tsv",
        interpro=f"{OUTDIR}/annotation/raw/interpro_results.tsv",
        uniprot=f"{OUTDIR}/annotation/raw/uniprot_features.tsv",
        disorder_db=f"{OUTDIR}/annotation/raw/disorder_db_annotations.tsv",
        plddt=f"{OUTDIR}/annotation/raw/alphafold_plddt.tsv",
        gatekeepers=f"{OUTDIR}/annotation/gatekeeper_analysis.tsv",
        disorder_pred=f"{OUTDIR}/prediction/disorder_scores.tsv",
        manifest=f"{OUTDIR}/prediction/sequence_manifest.tsv",
    output:
        annotated=f"{OUTDIR}/annotation/annotated_regions.tsv",
    log:
        f"{OUTDIR}/logs/annotation/classify.log",
    conda:
        f"{workflow.basedir}/envs/analysis.yaml"
    script:
        f"{workflow.basedir}/scripts/annot_classify_regions.py"


rule annot_report:
    """Generate annotation summary report."""
    input:
        annotated=f"{OUTDIR}/annotation/annotated_regions.tsv",
        gatekeepers=f"{OUTDIR}/annotation/gatekeeper_analysis.tsv",
    output:
        report=f"{OUTDIR}/annotation/annotation_report.html",
    log:
        f"{OUTDIR}/logs/annotation/report.log",
    conda:
        f"{workflow.basedir}/envs/analysis.yaml"
    script:
        f"{workflow.basedir}/scripts/annot_report.py"
