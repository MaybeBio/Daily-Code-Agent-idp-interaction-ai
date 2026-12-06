# =============================================================================
# Block 0: Quality Control & Ortholog Validation
# =============================================================================
# Validates EggNOG orthologs via reciprocal BLAST, removes fragments,
# filters paralogs (FMR1, FXR2), and reduces redundancy with CD-HIT.
# =============================================================================



rule qc_filter_basic:
    """Remove short sequences, ambiguous-rich sequences, and known paralogs."""
    input:
        fasta=config["input"]["fasta"],
    output:
        fasta=f"{OUTDIR}/qc/filtered_basic.fasta",
        stats=f"{OUTDIR}/qc/basic_filter_stats.json",
    params:
        min_length=config["qc"]["min_length"],
        max_ambiguous=config["qc"]["max_ambiguous_frac"],
        exclude=config["qc"]["exclude_patterns"],
    log:
        f"{OUTDIR}/logs/qc/filter_basic.log",
    conda:
        f"{workflow.basedir}/envs/qc.yaml"
    script:
        f"{workflow.basedir}/scripts/qc_filter_basic.py"


rule qc_reciprocal_blast:
    """Reciprocal best-hit BLAST against reference FXR1 to confirm orthology."""
    input:
        query=rules.qc_filter_basic.output.fasta,
        reference=config["input"]["reference_fxr1"],
    output:
        hits=f"{OUTDIR}/qc/reciprocal_blast_hits.tsv",
        validated=f"{OUTDIR}/qc/orthologs_rbh_validated.fasta",
    params:
        evalue=config["qc"]["blast_evalue"],
        min_cov=config["qc"]["min_coverage"],
    threads: config["resources"]["threads"]
    log:
        f"{OUTDIR}/logs/qc/reciprocal_blast.log",
    conda:
        f"{workflow.basedir}/envs/qc.yaml"
    shell:
        """
        set -euo pipefail
        exec &> {log}

        # Build BLAST databases
        makeblastdb -in {input.query} -dbtype prot -out {output.hits}.query_db
        makeblastdb -in {input.reference} -dbtype prot -out {output.hits}.ref_db

        # Forward BLAST: query -> reference
        blastp -query {input.query} -db {output.hits}.ref_db \
            -evalue {params.evalue} -num_threads {threads} \
            -outfmt "6 qseqid sseqid pident length qlen slen evalue bitscore qcovs" \
            -max_target_seqs 1 \
            -out {output.hits}.fwd.tsv

        # Reverse BLAST: reference -> query
        blastp -query {input.reference} -db {output.hits}.query_db \
            -evalue {params.evalue} -num_threads {threads} \
            -outfmt "6 qseqid sseqid pident length qlen slen evalue bitscore qcovs" \
            -max_target_seqs 5 \
            -out {output.hits}.rev.tsv

        # Identify reciprocal best hits
        python3 scripts/qc_reciprocal_best_hits.py \
            --fwd {output.hits}.fwd.tsv \
            --rev {output.hits}.rev.tsv \
            --fasta {input.query} \
            --min-coverage {params.min_cov} \
            --output-hits {output.hits} \
            --output-fasta {output.validated}

        # Cleanup temp dbs
        rm -f {output.hits}.query_db.* {output.hits}.ref_db.* \
              {output.hits}.fwd.tsv {output.hits}.rev.tsv
        """


rule qc_hmm_validation:
    """Optional HMM-based validation using FXR1 family profile."""
    input:
        fasta=rules.qc_reciprocal_blast.output.validated,
        hmm=config["input"]["hmm_profile"],
    output:
        domtbl=f"{OUTDIR}/qc/hmmsearch_domtbl.tsv",
        validated=f"{OUTDIR}/qc/orthologs_hmm_validated.fasta",
    threads: config["resources"]["threads"]
    log:
        f"{OUTDIR}/logs/qc/hmm_validation.log",
    conda:
        f"{workflow.basedir}/envs/qc.yaml"
    shell:
        """
        set -euo pipefail
        exec &> {log}

        hmmsearch --cpu {threads} --domtblout {output.domtbl} \
            {input.hmm} {input.fasta} > /dev/null

        python3 scripts/qc_hmm_filter.py \
            --domtbl {output.domtbl} \
            --fasta {input.fasta} \
            --output {output.validated}
        """


rule qc_cdhit:
    """Remove redundancy with CD-HIT to reduce alignment bias."""
    input:
        fasta=rules.qc_hmm_validation.output.validated,
    output:
        fasta=f"{OUTDIR}/qc/orthologs_nr.fasta",
        clusters=f"{OUTDIR}/qc/orthologs_nr.fasta.clstr",
    params:
        identity=config["qc"]["cdhit_identity"],
    threads: config["resources"]["threads"]
    log:
        f"{OUTDIR}/logs/qc/cdhit.log",
    conda:
        f"{workflow.basedir}/envs/qc.yaml"
    shell:
        """
        cd-hit -i {input.fasta} -o {output.fasta} \
            -c {params.identity} -T {threads} -M 0 \
            -d 0 -g 1 &> {log}
        """


rule qc_final:
    """Compile final validated ortholog set with comprehensive QC report."""
    input:
        fasta=rules.qc_cdhit.output.fasta,
        clusters=rules.qc_cdhit.output.clusters,
        basic_stats=rules.qc_filter_basic.output.stats,
        blast_hits=rules.qc_reciprocal_blast.output.hits,
        hmm_domtbl=rules.qc_hmm_validation.output.domtbl,
    output:
        fasta=f"{OUTDIR}/qc/orthologs_validated.fasta",
        report=f"{OUTDIR}/qc/qc_report.html",
    log:
        f"{OUTDIR}/logs/qc/qc_final.log",
    conda:
        f"{workflow.basedir}/envs/qc.yaml"
    script:
        f"{workflow.basedir}/scripts/qc_report.py"
