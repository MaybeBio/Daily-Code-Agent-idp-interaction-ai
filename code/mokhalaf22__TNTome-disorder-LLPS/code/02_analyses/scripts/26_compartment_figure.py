#!/usr/bin/env python3
"""Draws the compartment figure (Figure 15 of the paper): the 219 predicted LLPS drivers of the highly disordered class
against the other 958 TNTome proteins. The comparison group leaves out the drivers; the whole TNTome would contain them.

  python3 scripts/26_compartment_figure.py

Input:  results/compartment_contingency_tables.tsv (written by 13_compartments_enrichment.py)
Output: figures/compartments_300dpi.png and _600dpi.png
Style and colors follow 01_protein_table/19_generate_figures.py.
"""
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from common import RES, PART2

C_GREY, C_HIGH = '#9E9E9E', '#CC2A2A'
ORDER = ['Nuclear', 'Membrane', 'Cytoskeletal', 'Exosome', 'Ribosomal', 'Mitochondrial']
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'], 'font.size': 10, 'axes.titlesize': 12,
                     'axes.labelsize': 11, 'savefig.bbox': 'tight', 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})

c = pd.read_csv(RES / 'compartment_contingency_tables.tsv', sep='\t')
c = c[c.comparison == 'Predicted drivers (219) vs all other TNTome proteins (958)'].set_index('compartment').loc[ORDER]
n_drv, n_rest = int((c.group_in + c.group_out).iloc[0]), int((c.rest_in + c.rest_out).iloc[0])
assert (n_drv, n_rest) == (219, 958) and ((c.group_in + c.group_out) == n_drv).all() and ((c.rest_in + c.rest_out) == n_rest).all()
assert np.allclose(c.group_pct, c.group_in / n_drv * 100) and np.allclose(c.rest_pct, c.rest_in / n_rest * 100)

fig, ax = plt.subplots(figsize=(9, 5)); x = np.arange(len(ORDER)); w = 0.38
ax.bar(x - w / 2, c.rest_pct, w, color=C_GREY, edgecolor='white', label=f'Other TNTome proteins (n = {n_rest:,})')
ax.bar(x + w / 2, c.group_pct, w, color=C_HIGH, edgecolor='white', label=f'LLPS drivers (n = {n_drv})')
for i, comp in enumerate(ORDER):
    p = c.loc[comp, 'fisher_p']
    s = '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else 'n.s.'
    ax.text(i, max(c.loc[comp, 'rest_pct'], c.loc[comp, 'group_pct']) + 2, s, ha='center', fontsize=9, fontweight='bold')
ax.set_xticks(x); ax.set_xticklabels(ORDER, rotation=25, ha='right')
ax.set_ylabel('Proportion of Proteins (%)')
ax.set_ylim(0, max(c.rest_pct.max(), c.group_pct.max()) * 1.25); ax.legend(loc='upper right')
plt.tight_layout()
(PART2 / 'figures').mkdir(exist_ok=True)
for dpi in (300, 600):
    out = PART2 / 'figures' / f'compartments_{dpi}dpi.png'
    fig.savefig(out, dpi=dpi); print('wrote', out)
plt.close(fig)
print(c[['rest_pct', 'group_pct', 'fisher_p', 'fdr']].round(4).to_string())
