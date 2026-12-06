#!/usr/bin/env python3
"""Annotation Block — Generate HTML annotation summary report."""

import logging
import pandas as pd

logging.basicConfig(
    filename=snakemake.log[0], level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)

TEMPLATE = """<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>Annotation Report</title>
<style>
body {{ font-family: 'Segoe UI', sans-serif; max-width: 1000px; margin: 2em auto; }}
h1 {{ color: #2c3e50; border-bottom: 2px solid #e67e22; padding-bottom: 0.3em; }}
h2 {{ color: #e67e22; }}
table {{ border-collapse: collapse; width: 100%; margin: 1em 0; }}
th, td {{ border: 1px solid #ddd; padding: 8px; }}
th {{ background: #e67e22; color: white; }}
tr:nth-child(even) {{ background: #fdf5ee; }}
.stat {{ font-weight: bold; color: #d35400; }}
</style></head><body>
<h1>FXR1 APR Annotation Report</h1>

<h2>Region Classification Summary</h2>
{class_table}

<h2>Gatekeeper Analysis</h2>
<p>APRs with gatekeeper flanking: <span class="stat">{n_gk_flanked}</span> / {n_total}</p>
<p>Mean flank gatekeeper density: <span class="stat">{mean_flank_gk:.3f}</span></p>
<p>Mean core gatekeeper density: <span class="stat">{mean_core_gk:.3f}</span></p>

<h2>Top Annotated APRs</h2>
{top_table}
</body></html>"""


def main():
    annotated = pd.read_csv(snakemake.input.annotated, sep="\t")
    gk_df = pd.read_csv(snakemake.input.gatekeepers, sep="\t")

    n_total = len(annotated)

    # Classification counts
    if not annotated.empty:
        class_counts = annotated["primary_class"].value_counts().reset_index()
        class_counts.columns = ["Classification", "Count"]
        class_table = class_counts.to_html(index=False)
    else:
        class_table = "<p>No annotated regions.</p>"

    n_gk_flanked = annotated["is_gatekeeper_flanked"].sum() if not annotated.empty else 0
    mean_flank_gk = gk_df[["n_gatekeeper_density", "c_gatekeeper_density"]].mean().mean() if not gk_df.empty else 0
    mean_core_gk = gk_df["core_gatekeeper_density"].mean() if not gk_df.empty else 0

    # Top APRs by consensus score
    if not annotated.empty:
        top = annotated.nlargest(15, "mean_consensus")[
            ["seq_id", "apr_start", "apr_end", "primary_class",
             "secondary_classes", "mean_consensus"]
        ]
        top_table = top.to_html(index=False)
    else:
        top_table = "<p>No data.</p>"

    html = TEMPLATE.format(
        class_table=class_table, n_gk_flanked=n_gk_flanked,
        n_total=n_total, mean_flank_gk=mean_flank_gk,
        mean_core_gk=mean_core_gk, top_table=top_table,
    )

    with open(snakemake.output.report, "w") as f:
        f.write(html)


if __name__ == "__main__":
    main()
