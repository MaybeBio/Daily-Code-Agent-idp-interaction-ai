#!/usr/bin/env python3
"""
Statistics Block — Final Integrated Report
=============================================
Generates a comprehensive HTML report summarizing all pipeline outputs.
Integrates QC, MSA, prediction, conservation, annotation, phylogenetic,
and statistical results into a coherent narrative.
"""

import logging
import base64
from pathlib import Path

import numpy as np
import pandas as pd

logging.basicConfig(
    filename=snakemake.log[0], level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)

TEMPLATE = """<!DOCTYPE html>
<html><head><meta charset="utf-8">
<title>FXR1 Conservation & Amyloidogenicity — Final Report</title>
<style>
body {{ font-family: 'Segoe UI', Tahoma, sans-serif; max-width: 1200px;
       margin: 2em auto; color: #2c3e50; line-height: 1.6; }}
h1 {{ color: #2c3e50; border-bottom: 3px solid #3498db; padding-bottom: 0.3em;
      font-size: 1.8em; }}
h2 {{ color: #2980b9; border-bottom: 1px solid #bdc3c7; padding-bottom: 0.2em;
      margin-top: 2em; }}
h3 {{ color: #34495e; }}
table {{ border-collapse: collapse; width: 100%; margin: 1em 0; font-size: 0.9em; }}
th, td {{ border: 1px solid #ddd; padding: 8px; text-align: left; }}
th {{ background: #3498db; color: white; }}
tr:nth-child(even) {{ background: #ecf0f1; }}
.stat {{ font-weight: bold; color: #e74c3c; }}
.pass {{ color: #27ae60; font-weight: bold; }}
.warn {{ color: #f39c12; font-weight: bold; }}
.section {{ background: #f8f9fa; border-left: 4px solid #3498db;
            padding: 1em 1.5em; margin: 1em 0; border-radius: 4px; }}
.conclusion {{ background: #eaf2f8; border: 2px solid #3498db;
               padding: 1.5em; border-radius: 8px; margin: 2em 0; }}
img.tree {{ max-width: 100%; height: auto; border: 1px solid #ddd;
            border-radius: 4px; margin: 1em 0; }}
</style></head><body>

<h1>FXR1 Opisthokonta Orthologs: Conservation & Amyloidogenicity Analysis</h1>

<div class="section">
<p><strong>Pipeline Version:</strong> 1.0.0</p>
<p><strong>Analysis Date:</strong> {date}</p>
<p><strong>Input:</strong> EggNOG Opisthokonta FXR1 orthologs</p>
</div>

<h2>1. Dataset Overview</h2>
<p>Orthologous FXR1 sequences spanning the Opisthokonta supergroup were
filtered, validated, and analyzed for amyloidogenic conservation patterns.</p>

<h2>2. APR Prediction Summary</h2>
{prediction_summary}

<h2>3. Conservation Analysis</h2>
{conservation_summary}

<h2>4. Annotation Summary</h2>
{annotation_summary}

<h2>5. Phylogenetic Tree</h2>
{tree_section}

<h2>6. Statistical Results</h2>

<h3>6.1 Feature Correlations</h3>
{correlation_summary}

<h3>6.2 Phylogenetic Independent Contrasts</h3>
{pic_summary}

<h3>6.3 Permutation Tests</h3>
{permutation_summary}

<h3>6.4 Taxonomic Group Comparisons</h3>
{group_summary}

<div class="conclusion">
<h2>7. Key Findings</h2>
{key_findings}
</div>

</body></html>"""


def embed_image(path: str) -> str:
    """Embed a PDF/image as base64 in HTML."""
    try:
        with open(path, "rb") as f:
            data = base64.b64encode(f.read()).decode()
        return f'<img class="tree" src="data:image/png;base64,{data}" alt="Tree visualization">'
    except Exception:
        return "<p>Tree visualization not available.</p>"


def summarize_df(df: pd.DataFrame, max_rows: int = 15) -> str:
    """Convert DataFrame head to HTML table."""
    if df.empty:
        return "<p>No data available.</p>"
    return df.head(max_rows).to_html(index=False, classes="summary")


def main():
    import datetime

    # Load all result files
    corr = pd.read_csv(snakemake.input.corr_matrix, sep="\t", index_col=0)
    pic = pd.read_csv(snakemake.input.pic_results, sep="\t")
    enrichment = pd.read_csv(snakemake.input.enrichment, sep="\t")
    gk_enrichment = pd.read_csv(snakemake.input.gk_enrichment, sep="\t")
    comparisons = pd.read_csv(snakemake.input.comparisons, sep="\t")
    apr_cons = pd.read_csv(snakemake.input.apr_conservation, sep="\t")
    annotated = pd.read_csv(snakemake.input.annotated, sep="\t")

    # Prediction summary
    if not annotated.empty:
        n_aprs = len(annotated)
        n_seqs = annotated["seq_id"].nunique()
        mean_len = annotated["apr_length"].mean()
        prediction_summary = f"""
        <p>Total APRs identified: <span class="stat">{n_aprs}</span>
        across {n_seqs} sequences</p>
        <p>Mean APR length: <span class="stat">{mean_len:.1f}</span> residues</p>
        <h3>Classification Distribution</h3>
        {annotated['primary_class'].value_counts().reset_index().to_html(index=False)}
        """
    else:
        prediction_summary = "<p>No APRs identified.</p>"

    # Conservation summary
    if not apr_cons.empty:
        mean_cons = apr_cons["mean_conservation"].mean()
        n_clusters = apr_cons.get("cluster_id", pd.Series()).nunique()
        conservation_summary = f"""
        <p>Mean APR conservation score: <span class="stat">{mean_cons:.3f}</span></p>
        <p>Cross-species APR clusters: <span class="stat">{n_clusters}</span></p>
        {summarize_df(apr_cons.nlargest(10, 'mean_conservation'))}
        """
    else:
        conservation_summary = "<p>No conservation data available.</p>"

    # Annotation summary
    if not annotated.empty:
        n_gk = annotated["is_gatekeeper_flanked"].sum()
        annotation_summary = f"""
        <p>Gatekeeper-flanked APRs: <span class="stat">{n_gk}</span> / {len(annotated)}</p>
        {summarize_df(annotated.nlargest(10, 'mean_consensus')[
            ['seq_id', 'apr_start', 'apr_end', 'primary_class', 'secondary_classes', 'mean_consensus']
        ])}
        """
    else:
        annotation_summary = "<p>No annotation data.</p>"

    # Tree section
    tree_section = "<p>See tree_with_scores.pdf and iTOL datasets for interactive exploration.</p>"

    # Correlation summary
    if not corr.empty:
        correlation_summary = f"""
        <p>Feature correlation matrix computed ({corr.shape[0]} features).</p>
        <p>See correlation_heatmap.pdf for visualization.</p>
        """
    else:
        correlation_summary = "<p>Insufficient data for correlations.</p>"

    # PIC summary
    if not pic.empty:
        n_sig_pic = pic["significant_005"].sum()
        pic_summary = f"""
        <p>PIC tests performed: {len(pic)}, significant: <span class="stat">{n_sig_pic}</span></p>
        {summarize_df(pic[pic['significant_005'] == True]) if n_sig_pic > 0 else '<p>No significant PIC correlations after phylogenetic correction.</p>'}
        """
    else:
        pic_summary = "<p>PIC analysis not performed.</p>"

    # Permutation summary
    perm_parts = []
    if not enrichment.empty:
        n_sig = enrichment["significant_005"].sum()
        perm_parts.append(
            f"<p>APR conservation enrichment: {n_sig}/{len(enrichment)} sequences significant (p<0.05)</p>"
        )
    if not gk_enrichment.empty:
        row = gk_enrichment.iloc[0]
        perm_parts.append(
            f"<p>Gatekeeper boundary enrichment: ratio={row.get('enrichment_ratio', 'N/A')}, "
            f"p={row.get('p_value', 'N/A')}</p>"
        )
    permutation_summary = "\n".join(perm_parts) if perm_parts else "<p>No permutation tests performed.</p>"

    # Group comparison summary
    if not comparisons.empty:
        sig_comp = comparisons[comparisons.get("significant_005", pd.Series(dtype=bool)) == True]
        group_summary = f"""
        <p>Total tests: {len(comparisons)}, significant after FDR: <span class="stat">{len(sig_comp)}</span></p>
        {summarize_df(sig_comp) if not sig_comp.empty else '<p>No significant group differences after FDR correction.</p>'}
        """
    else:
        group_summary = "<p>Insufficient data for group comparisons.</p>"

    # Key findings
    findings = ["<ul>"]
    if not annotated.empty:
        findings.append(f"<li>{len(annotated)} APRs identified across {annotated['seq_id'].nunique()} FXR1 orthologs</li>")
        if not apr_cons.empty:
            mean_c = apr_cons["mean_conservation"].mean()
            findings.append(f"<li>Mean APR conservation: {mean_c:.3f} (higher = more conserved)</li>")
        class_dist = annotated["primary_class"].value_counts()
        dominant = class_dist.index[0] if not class_dist.empty else "N/A"
        findings.append(f"<li>Dominant APR classification: {dominant}</li>")
    if not gk_enrichment.empty:
        ratio = gk_enrichment.iloc[0].get("enrichment_ratio", "N/A")
        findings.append(f"<li>Gatekeeper boundary enrichment ratio: {ratio}</li>")
    findings.append("</ul>")
    key_findings = "\n".join(findings)

    html = TEMPLATE.format(
        date=datetime.datetime.now().strftime("%Y-%m-%d"),
        prediction_summary=prediction_summary,
        conservation_summary=conservation_summary,
        annotation_summary=annotation_summary,
        tree_section=tree_section,
        correlation_summary=correlation_summary,
        pic_summary=pic_summary,
        permutation_summary=permutation_summary,
        group_summary=group_summary,
        key_findings=key_findings,
    )

    with open(snakemake.output.report, "w") as f:
        f.write(html)

    logger.info("Final report generated")


if __name__ == "__main__":
    main()
