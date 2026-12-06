#!/usr/bin/env python3
"""MSA Block — Generate HTML quality comparison report across aligners."""

import logging
import pandas as pd
from Bio import AlignIO

logging.basicConfig(
    filename=snakemake.log[0], level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)

TEMPLATE = """<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>MSA Quality Report</title>
<style>
body {{ font-family: 'Segoe UI', sans-serif; max-width: 1000px; margin: 2em auto; color: #333; }}
h1 {{ color: #2c3e50; border-bottom: 2px solid #2ecc71; padding-bottom: 0.3em; }}
h2 {{ color: #27ae60; }}
table {{ border-collapse: collapse; width: 100%; margin: 1em 0; }}
th, td {{ border: 1px solid #ddd; padding: 8px; text-align: right; }}
th {{ background: #27ae60; color: white; text-align: left; }}
tr:nth-child(even) {{ background: #f9f9f9; }}
.best {{ background: #d5f5e3 !important; font-weight: bold; }}
</style></head><body>
<h1>MSA Quality Comparison</h1>
<h2>Tool Metrics</h2>
{metrics_table}
<h2>Trimming Summary</h2>
<p>Original alignment: {orig_len} columns, {n_seqs} sequences</p>
<p>Trimmed alignment: {trim_len} columns ({trim_pct}% retained)</p>
</body></html>"""


def main():
    metrics = pd.read_csv(snakemake.input.metrics, sep="\t")
    trimmed = AlignIO.read(snakemake.input.trimmed, "fasta")
    untrimmed = AlignIO.read(snakemake.input.untrimmed, "fasta")

    orig_len = untrimmed.get_alignment_length()
    trim_len = trimmed.get_alignment_length()
    n_seqs = len(trimmed)

    metrics_html = metrics.to_html(index=False, classes="metrics")

    html = TEMPLATE.format(
        metrics_table=metrics_html,
        orig_len=orig_len,
        trim_len=trim_len,
        n_seqs=n_seqs,
        trim_pct=round(100 * trim_len / orig_len, 1) if orig_len > 0 else 0,
    )

    with open(snakemake.output.report, "w") as f:
        f.write(html)


if __name__ == "__main__":
    main()
