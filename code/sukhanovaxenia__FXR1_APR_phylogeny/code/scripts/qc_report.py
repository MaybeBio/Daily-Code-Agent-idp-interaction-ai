#!/usr/bin/env python3
"""QC Block — Generate HTML QC report summarizing all filtering steps."""

import json
import logging
import shutil
from pathlib import Path

import pandas as pd
from Bio import SeqIO

logging.basicConfig(
    filename=snakemake.log[0], level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)

REPORT_TEMPLATE = """<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>FXR1 QC Report</title>
<style>
body {{ font-family: 'Segoe UI', sans-serif; max-width: 900px; margin: 2em auto; color: #333; }}
h1 {{ color: #2c3e50; border-bottom: 2px solid #3498db; padding-bottom: 0.3em; }}
h2 {{ color: #2980b9; }}
table {{ border-collapse: collapse; width: 100%; margin: 1em 0; }}
th, td {{ border: 1px solid #ddd; padding: 8px; text-align: left; }}
th {{ background: #3498db; color: white; }}
tr:nth-child(even) {{ background: #f2f2f2; }}
.stat {{ font-size: 1.2em; font-weight: bold; color: #e74c3c; }}
.pass {{ color: #27ae60; }}
</style></head><body>
<h1>FXR1 Ortholog QC Report</h1>

<h2>Filtering Summary</h2>
<table>
<tr><th>Step</th><th>Input</th><th>Passed</th><th>Removed</th></tr>
{filter_table}
</table>

<h2>Final Dataset</h2>
<p>Validated orthologs: <span class="stat pass">{n_final}</span></p>
<p>Length range: {len_min}–{len_max} aa (mean: {len_mean})</p>

<h2>Reciprocal BLAST Summary</h2>
<p>RBH pairs identified: {n_rbh}</p>

<h2>CD-HIT Redundancy</h2>
<p>Clusters at {cdhit_thresh} identity: {n_clusters}</p>

</body></html>"""


def main():
    # Copy final FASTA
    shutil.copy2(snakemake.input.fasta, snakemake.output.fasta)

    # Load stats
    with open(snakemake.input.basic_stats) as f:
        basic = json.load(f)

    # Count final sequences
    final_seqs = list(SeqIO.parse(snakemake.input.fasta, "fasta"))
    lengths = [len(str(r.seq).replace("-", "")) for r in final_seqs]

    # Count RBH hits
    try:
        rbh = pd.read_csv(snakemake.input.blast_hits, sep="\t")
        n_rbh = len(rbh)
    except Exception:
        n_rbh = "N/A"

    # Count clusters
    n_clusters = 0
    try:
        with open(snakemake.input.clusters) as f:
            n_clusters = sum(1 for line in f if line.startswith(">"))
    except Exception:
        pass

    filter_table = (
        f"<tr><td>Basic filter (length/ambiguity/paralog)</td>"
        f"<td>{basic['input_count']}</td>"
        f"<td>{basic['passed_count']}</td>"
        f"<td>{basic['removed_short'] + basic['removed_ambiguous'] + basic['removed_paralog']}</td></tr>"
        f"<tr><td>Reciprocal BLAST</td><td>{basic['passed_count']}</td>"
        f"<td>{n_rbh}</td><td>{basic['passed_count'] - n_rbh if isinstance(n_rbh, int) else 'N/A'}</td></tr>"
        f"<tr><td>CD-HIT ({0.98})</td><td>—</td><td>{len(final_seqs)}</td><td>—</td></tr>"
    )

    html = REPORT_TEMPLATE.format(
        filter_table=filter_table,
        n_final=len(final_seqs),
        len_min=min(lengths) if lengths else 0,
        len_max=max(lengths) if lengths else 0,
        len_mean=round(sum(lengths) / len(lengths)) if lengths else 0,
        n_rbh=n_rbh,
        cdhit_thresh=0.98,
        n_clusters=n_clusters,
    )

    with open(snakemake.output.report, "w") as f:
        f.write(html)


if __name__ == "__main__":
    main()
