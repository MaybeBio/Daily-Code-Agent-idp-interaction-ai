#!/usr/bin/env python3
"""Prediction Block — Generate HTML report with per-tool and consensus summaries."""

import logging
import pandas as pd
import numpy as np

logging.basicConfig(
    filename=snakemake.log[0], level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)

TEMPLATE = """<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>Amyloidogenicity Prediction Report</title>
<style>
body {{ font-family: 'Segoe UI', sans-serif; max-width: 1100px; margin: 2em auto; color: #333; }}
h1 {{ color: #2c3e50; border-bottom: 2px solid #e74c3c; padding-bottom: 0.3em; }}
h2 {{ color: #c0392b; }}
table {{ border-collapse: collapse; width: 100%; margin: 1em 0; }}
th, td {{ border: 1px solid #ddd; padding: 8px; text-align: left; }}
th {{ background: #e74c3c; color: white; }}
tr:nth-child(even) {{ background: #fdf2f2; }}
.stat {{ font-weight: bold; color: #e74c3c; }}
</style></head><body>
<h1>Amyloidogenicity Prediction Report</h1>

<h2>Summary</h2>
<p>Sequences analyzed: <span class="stat">{n_seqs}</span></p>
<p>Total APRs identified: <span class="stat">{n_aprs}</span></p>
<p>Mean APR length: <span class="stat">{mean_apr_len:.1f}</span> residues</p>
<p>Mean tool agreement: <span class="stat">{mean_agreement:.2f}</span></p>

<h2>Per-Tool Statistics</h2>
{tool_table}

<h2>APR Length Distribution</h2>
{apr_table}

<h2>Sequences with Most APRs</h2>
{top_seqs_table}
</body></html>"""


def main():
    consensus = pd.read_csv(snakemake.input.consensus, sep="\t")
    apr_df = pd.read_csv(snakemake.input.apr_regions, sep="\t")
    per_tool = pd.read_csv(snakemake.input.per_tool, sep="\t")
    manifest = pd.read_csv(snakemake.input.manifest, sep="\t")

    n_seqs = manifest["seq_id"].nunique()
    n_aprs = len(apr_df)
    mean_apr_len = apr_df["length"].mean() if n_aprs > 0 else 0
    mean_agreement = apr_df["tool_agreement"].mean() if n_aprs > 0 else 0

    # Per-tool summary
    if not per_tool.empty:
        tool_summary = per_tool.groupby("tool").agg(
            mean_frac_positive=("frac_positive", "mean"),
            seqs_with_hits=("n_positive", lambda x: (x > 0).sum()),
        ).reset_index()
        tool_table = tool_summary.to_html(index=False)
    else:
        tool_table = "<p>No per-tool data available.</p>"

    # APR length distribution
    if n_aprs > 0:
        bins = [5, 10, 15, 20, 30, 50, 100, 1000]
        apr_df["length_bin"] = pd.cut(apr_df["length"], bins=bins, right=False)
        apr_dist = apr_df["length_bin"].value_counts().sort_index().reset_index()
        apr_dist.columns = ["Length Range", "Count"]
        apr_table = apr_dist.to_html(index=False)
    else:
        apr_table = "<p>No APRs identified.</p>"

    # Top sequences
    if n_aprs > 0:
        top = apr_df.groupby("seq_id").agg(
            n_aprs=("length", "count"),
            total_apr_len=("length", "sum"),
            max_score=("mean_consensus", "max"),
        ).sort_values("n_aprs", ascending=False).head(10).reset_index()
        top_seqs_table = top.to_html(index=False)
    else:
        top_seqs_table = "<p>No data.</p>"

    html = TEMPLATE.format(
        n_seqs=n_seqs, n_aprs=n_aprs,
        mean_apr_len=mean_apr_len, mean_agreement=mean_agreement,
        tool_table=tool_table, apr_table=apr_table,
        top_seqs_table=top_seqs_table,
    )

    with open(snakemake.output.report, "w") as f:
        f.write(html)


if __name__ == "__main__":
    main()
