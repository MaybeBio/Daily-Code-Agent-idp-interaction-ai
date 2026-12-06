#!/usr/bin/env python3
"""Conservation Block — Generate HTML conservation analysis report."""

import logging
import numpy as np
import pandas as pd

logging.basicConfig(
    filename=snakemake.log[0], level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)

TEMPLATE = """<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>Conservation Report</title>
<style>
body {{ font-family: 'Segoe UI', sans-serif; max-width: 1000px; margin: 2em auto; }}
h1 {{ color: #2c3e50; border-bottom: 2px solid #8e44ad; padding-bottom: 0.3em; }}
h2 {{ color: #8e44ad; }}
table {{ border-collapse: collapse; width: 100%; margin: 1em 0; }}
th, td {{ border: 1px solid #ddd; padding: 8px; }}
th {{ background: #8e44ad; color: white; }}
tr:nth-child(even) {{ background: #f5f0f7; }}
.stat {{ font-weight: bold; color: #8e44ad; }}
</style></head><body>
<h1>FXR1 Conservation Analysis Report</h1>

<h2>Positional Conservation Summary</h2>
<p>Alignment columns analyzed: <span class="stat">{n_cols}</span></p>
<p>Mean conservation score: <span class="stat">{mean_cons:.3f}</span></p>
<p>Mean amyloid fraction: <span class="stat">{mean_amyl:.3f}</span></p>
<p>Columns with high conservation (>0.8): <span class="stat">{n_high_cons}</span></p>

<h2>APR Conservation</h2>
{apr_cons_table}

<h2>Rate4Site Summary</h2>
{rate4site_table}

{selection_section}
</body></html>"""


def main():
    pos_df = pd.read_csv(snakemake.input.positional, sep="\t")
    apr_df = pd.read_csv(snakemake.input.apr_conservation, sep="\t")
    rates_df = pd.read_csv(snakemake.input.rates, sep="\t", comment="#")

    selection_section = ""
    selection_input = snakemake.input.get("selection", "")
    if selection_input:
        try:
            sel_df = pd.read_csv(selection_input, sep="\t")
            if not sel_df.empty:
                selection_section = (
                    "<h2>Selection Analysis (PAML)</h2>"
                    + sel_df.to_html(index=False)
                )
        except Exception:
            pass

    n_cols = len(pos_df)
    mean_cons = pos_df["conservation_score"].mean()
    mean_amyl = pos_df["amyloid_fraction"].mean()
    n_high = (pos_df["conservation_score"] > 0.8).sum()

    apr_summary = ""
    if not apr_df.empty:
        summary = apr_df.describe().round(3)
        apr_summary = summary.to_html()
    else:
        apr_summary = "<p>No APR conservation data.</p>"

    rate_summary = "<p>Rate4Site data loaded.</p>"
    if not rates_df.empty:
        rate_summary = f"<p>Sites analyzed: {len(rates_df)}</p>"

    html = TEMPLATE.format(
        n_cols=n_cols, mean_cons=mean_cons, mean_amyl=mean_amyl,
        n_high_cons=n_high, apr_cons_table=apr_summary,
        rate4site_table=rate_summary, selection_section=selection_section,
    )

    with open(snakemake.output.report, "w") as f:
        f.write(html)


if __name__ == "__main__":
    main()
