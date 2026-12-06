# =============================================================================
# Block 2: Amyloidogenicity & Disorder Prediction
# =============================================================================
# Runs local and remote amyloidogenicity predictors, disorder predictors,
# computes per-residue consensus scores with z-score normalization,
# and identifies APR (aggregation-prone region) boundaries.
# =============================================================================


# Build regex alternations from config tool lists to resolve ambiguity.
# Without these, Snakemake cannot determine whether e.g.
# "crossbeta_predictor_scores.tsv" should be produced by the local or
# remote rule — both have output pattern {tool}_scores.tsv with
# unconstrained {tool}.
_LOCAL_TOOL_RE = "|".join(re.escape(t) for t in LOCAL_PRED_TOOLS)
_REMOTE_TOOL_RE = "|".join(re.escape(t) for t in REMOTE_PRED_TOOLS)
_DISORDER_TOOL_RE = "|".join(re.escape(t) for t in DISORDER_TOOLS)


rule pred_extract_sequences:
    """Extract individual sequences from the validated set for per-protein prediction."""
    input:
        fasta=f"{OUTDIR}/qc/orthologs_validated.fasta",
    output:
        seq_dir=directory(f"{OUTDIR}/prediction/sequences/"),
        manifest=f"{OUTDIR}/prediction/sequence_manifest.tsv",
    log:
        f"{OUTDIR}/logs/prediction/extract_sequences.log",
    conda:
        f"{workflow.basedir}/envs/prediction.yaml"
    script:
        f"{workflow.basedir}/scripts/pred_extract_sequences.py"


rule pred_run_local_tool:
    """Run a local amyloidogenicity prediction tool on all sequences."""
    wildcard_constraints:
        tool=_LOCAL_TOOL_RE,
    input:
        seq_dir=f"{OUTDIR}/prediction/sequences/",
        manifest=f"{OUTDIR}/prediction/sequence_manifest.tsv",
    output:
        scores=f"{OUTDIR}/prediction/raw/{{tool}}_scores.tsv",
    params:
        tool="{tool}",
        archcandy_jar=config["prediction"]["archcandy_dir"],
        path_tool=config["prediction"]["path_dir"],
        crossbeta_path=config["prediction"]["crossbeta_dir"],
    threads: config["resources"]["threads"]
    log:
        f"{OUTDIR}/logs/prediction/{{tool}}.log",
    conda:
        f"{workflow.basedir}/envs/prediction.yaml"
    script:
        f"{workflow.basedir}/scripts/pred_run_local.py"


rule pred_run_remote_tool:
    """Run a remote/web-based amyloidogenicity prediction tool."""
    wildcard_constraints:
        tool=_REMOTE_TOOL_RE,
    input:
        seq_dir=f"{OUTDIR}/prediction/sequences/",
        manifest=f"{OUTDIR}/prediction/sequence_manifest.tsv",
    output:
        scores=f"{OUTDIR}/prediction/raw/{{tool}}_scores.tsv",
    params:
        tool="{tool}",
        retry_max=3,
        delay_sec=5,
    threads: 1    # sequential for web APIs
    log:
        f"{OUTDIR}/logs/prediction/{{tool}}.log",
    conda:
        f"{workflow.basedir}/envs/prediction.yaml"
    script:
        f"{workflow.basedir}/scripts/pred_run_remote.py"


rule pred_run_disorder:
    """Run disorder prediction tools (IUPred3 / flDPnn)."""
    wildcard_constraints:
        tool=_DISORDER_TOOL_RE,
    input:
        seq_dir=f"{OUTDIR}/prediction/sequences/",
        manifest=f"{OUTDIR}/prediction/sequence_manifest.tsv",
    output:
        scores=f"{OUTDIR}/prediction/raw/disorder_{{tool}}_scores.tsv",
    params:
        tool="{tool}",
    threads: config["resources"]["threads"]
    log:
        f"{OUTDIR}/logs/prediction/disorder_{{tool}}.log",
    conda:
        f"{workflow.basedir}/envs/prediction.yaml"
    script:
        f"{workflow.basedir}/scripts/pred_run_disorder.py"


rule pred_merge_disorder:
    """Merge disorder scores from all disorder tools."""
    input:
        scores=expand(
            f"{OUTDIR}/prediction/raw/disorder_{{tool}}_scores.tsv",
            tool=DISORDER_TOOLS,
        ),
    output:
        merged=f"{OUTDIR}/prediction/disorder_scores.tsv",
    params:
        tools=DISORDER_TOOLS,
    log:
        f"{OUTDIR}/logs/prediction/merge_disorder.log",
    conda:
        f"{workflow.basedir}/envs/prediction.yaml"
    script:
        f"{workflow.basedir}/scripts/pred_merge_scores.py"


rule pred_consensus:
    """Compute consensus amyloidogenicity scores across all tools.

    For each protein, per-residue scores from each tool are:
    1. Binarized using tool-specific thresholds
    2. Z-score normalized (optional, for cross-species comparison)
    3. Aggregated via weighted voting across tools
    4. Smoothed with a sliding window
    5. Thresholded to define APR boundaries
    """
    input:
        local_scores=expand(
            f"{OUTDIR}/prediction/raw/{{tool}}_scores.tsv",
            tool=LOCAL_PRED_TOOLS,
        ),
        remote_scores=expand(
            f"{OUTDIR}/prediction/raw/{{tool}}_scores.tsv",
            tool=REMOTE_PRED_TOOLS,
        ),
        manifest=f"{OUTDIR}/prediction/sequence_manifest.tsv",
    output:
        consensus=f"{OUTDIR}/prediction/consensus_scores.tsv",
        apr_regions=f"{OUTDIR}/prediction/apr_regions.tsv",
        per_tool_summary=f"{OUTDIR}/prediction/per_tool_summary.tsv",
    params:
        all_tools=ALL_PRED_TOOLS,
        min_agree=config["prediction"]["consensus"]["min_tools_agree"],
        window=config["prediction"]["consensus"]["window_size"],
        normalize=config["prediction"]["consensus"]["normalize_zscore"],
        min_apr_len=config["prediction"]["min_apr_length"],
    log:
        f"{OUTDIR}/logs/prediction/consensus.log",
    conda:
        f"{workflow.basedir}/envs/prediction.yaml"
    script:
        f"{workflow.basedir}/scripts/pred_consensus.py"


rule pred_report:
    """Generate prediction summary report with visualizations."""
    input:
        consensus=f"{OUTDIR}/prediction/consensus_scores.tsv",
        apr_regions=f"{OUTDIR}/prediction/apr_regions.tsv",
        disorder=f"{OUTDIR}/prediction/disorder_scores.tsv",
        per_tool=f"{OUTDIR}/prediction/per_tool_summary.tsv",
        manifest=f"{OUTDIR}/prediction/sequence_manifest.tsv",
    output:
        report=f"{OUTDIR}/prediction/prediction_report.html",
    log:
        f"{OUTDIR}/logs/prediction/report.log",
    conda:
        f"{workflow.basedir}/envs/prediction.yaml"
    script:
        f"{workflow.basedir}/scripts/pred_report.py"
