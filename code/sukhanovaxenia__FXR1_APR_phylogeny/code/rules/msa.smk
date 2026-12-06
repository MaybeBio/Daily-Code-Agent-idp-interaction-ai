# =============================================================================
# Block 1: Multiple Sequence Alignment
# =============================================================================
# Runs MAFFT (L-INS-i), MUSCLE, and ClustalO in parallel, evaluates
# alignment quality via TCS, trims with trimAl, and selects the best.
# =============================================================================


rule msa_align:
    """Run MSA with a specified tool."""
    input:
        fasta=f"{OUTDIR}/qc/orthologs_validated.fasta",
    output:
        alignment=f"{OUTDIR}/msa/raw/{{tool}}_alignment.fasta",
    params:
        tool="{tool}",
        mafft_opts=config["msa"]["mafft"]["strategy"],
        muscle_opts=config["msa"]["muscle"]["extra"],
        clustalo_opts=config["msa"]["clustalo"]["extra"],
    threads: config["resources"]["threads"]
    log:
        f"{OUTDIR}/logs/msa/{{tool}}_align.log",
    conda:
        f"{workflow.basedir}/envs/msa.yaml"
    shell:
        """
        set -euo pipefail
        exec &> {log}

        case {params.tool} in
            mafft)
                mafft {params.mafft_opts} --thread {threads} \
                    {input.fasta} > {output.alignment}
                ;;
            muscle)
                muscle -align {input.fasta} -output {output.alignment} \
                    -threads {threads}
                ;;
            clustalo)
                clustalo -i {input.fasta} -o {output.alignment} \
                    {params.clustalo_opts} --threads={threads} --force
                ;;
            *)
                echo "Unknown MSA tool: {params.tool}" && exit 1
                ;;
        esac
        """


rule msa_evaluate_tcs:
    """Evaluate alignment quality using T-Coffee TCS score."""
    input:
        alignment=f"{OUTDIR}/msa/raw/{{tool}}_alignment.fasta",
    output:
        tcs_score=f"{OUTDIR}/msa/raw/{{tool}}_tcs_score.txt",
        tcs_aln=f"{OUTDIR}/msa/raw/{{tool}}_tcs_evaluated.fasta",
    log:
        f"{OUTDIR}/logs/msa/{{tool}}_tcs.log",
    conda:
        f"{workflow.basedir}/envs/msa.yaml"
    shell:
        """
        set -euo pipefail
        exec &> {log}

        t_coffee -infile {input.alignment} -evaluate \
            -output score_ascii fasta_aln \
            -outfile {output.tcs_aln} \
            -score {output.tcs_score} 2>&1 || true

        # Fallback: if T-Coffee fails, compute basic stats
        if [ ! -s {output.tcs_score} ]; then
            python3 scripts/msa_basic_quality.py \
                --alignment {input.alignment} \
                --output {output.tcs_score}
            cp {input.alignment} {output.tcs_aln}
        fi
        """


rule msa_compute_metrics:
    """Compute comprehensive alignment quality metrics for tool comparison."""
    input:
        alignments=expand(
            f"{OUTDIR}/msa/raw/{{tool}}_alignment.fasta",
            tool=MSA_TOOLS,
        ),
        tcs_scores=expand(
            f"{OUTDIR}/msa/raw/{{tool}}_tcs_score.txt",
            tool=MSA_TOOLS,
        ),
    output:
        metrics=f"{OUTDIR}/msa/alignment_metrics.tsv",
        best_tool=f"{OUTDIR}/msa/best_tool.txt",
    params:
        tools=MSA_TOOLS,
    log:
        f"{OUTDIR}/logs/msa/compute_metrics.log",
    conda:
        f"{workflow.basedir}/envs/msa.yaml"
    script:
        f"{workflow.basedir}/scripts/msa_evaluate_and_select.py"


rule msa_select_best:
    """Copy the best-scoring alignment as the canonical alignment."""
    input:
        best_tool=f"{OUTDIR}/msa/best_tool.txt",
        alignments=expand(
            f"{OUTDIR}/msa/raw/{{tool}}_alignment.fasta",
            tool=MSA_TOOLS,
        ),
    output:
        best=f"{OUTDIR}/msa/best_alignment.fasta",
    run:
        with open(input.best_tool) as f:
            best = f.read().strip()
        import shutil
        src = f"{OUTDIR}/msa/raw/{best}_alignment.fasta"
        shutil.copy2(src, output.best)


rule msa_trim:
    """Trim the best alignment with trimAl."""
    input:
        alignment=f"{OUTDIR}/msa/best_alignment.fasta",
    output:
        trimmed=f"{OUTDIR}/msa/best_alignment_trimmed.fasta",
        col_report=f"{OUTDIR}/msa/trimal_col_scores.txt",
    params:
        strategy=config["msa"]["trimming"]["strategy"],
        gap_thresh=config["msa"]["trimming"]["gap_threshold"],
    log:
        f"{OUTDIR}/logs/msa/trim.log",
    conda:
        f"{workflow.basedir}/envs/msa.yaml"
    shell:
        """
        set -euo pipefail
        exec &> {log}

        trimal -in {input.alignment} -out {output.trimmed} \
            {params.strategy} \
            -colnumbering > {output.col_report}

        # Log trimming stats
        N_ORIG=$(grep -c "^" {output.col_report} || echo 0)
        echo "Columns retained: $N_ORIG" >> {log}
        """


rule msa_quality_report:
    """Generate comprehensive MSA quality and comparison report."""
    input:
        metrics=f"{OUTDIR}/msa/alignment_metrics.tsv",
        trimmed=f"{OUTDIR}/msa/best_alignment_trimmed.fasta",
        untrimmed=f"{OUTDIR}/msa/best_alignment.fasta",
        col_report=f"{OUTDIR}/msa/trimal_col_scores.txt",
    output:
        report=f"{OUTDIR}/msa/msa_quality_report.html",
    log:
        f"{OUTDIR}/logs/msa/quality_report.log",
    conda:
        f"{workflow.basedir}/envs/msa.yaml"
    script:
        f"{workflow.basedir}/scripts/msa_quality_report.py"
