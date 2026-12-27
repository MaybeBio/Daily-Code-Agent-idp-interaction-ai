#!/usr/bin/env python3
"""Draws Figure S2 of the paper (pLLPS against sequence length for the scored highly disordered proteins), annotated with the
rank correlation (Spearman), the same coefficient as for the correlation of pLLPS with disorder in that section.

  python3 scripts/27_figure_S2.py

Input:  results/S1_protein_table.tsv
Output: figures/pLLPS_vs_length_300dpi.png and _600dpi.png
Style follows 01_protein_table/19_generate_figures.py.
"""
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import stats
from common import RES, PART2

C_PARTIAL = '#8E5FBF'
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'], 'font.size': 10, 'axes.titlesize': 12,
                     'axes.labelsize': 11, 'savefig.bbox': 'tight', 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
t = pd.read_csv(RES / 'S1_protein_table.tsv', sep='\t', low_memory=False)
v = t[(t.Disorder_Classification == 'Highly Disordered') & t.pLLPS.notna()]
rho, p = stats.spearmanr(v.Length, v.pLLPS); r, pr = stats.pearsonr(v.Length, v.pLLPS)
print(f'n = {len(v)}; Spearman rho = {rho:.3f}, p = {p:.2e}; Pearson r = {r:.3f}, p = {pr:.2e}')
assert len(v) == 258 and round(rho, 2) == 0.64 and round(r, 2) == 0.29

fig, ax = plt.subplots(figsize=(7, 5))
ax.scatter(v.Length, v.pLLPS, c=C_PARTIAL, s=20, alpha=0.6, edgecolors='none', rasterized=True)
ax.axhline(0.60, color='black', ls='--', lw=0.8, alpha=0.5)
ax.text(0.95, 0.06, f'Spearman ρ = {rho:.2f}', transform=ax.transAxes, ha='right', fontsize=9, bbox=dict(boxstyle='round,pad=0.4', fc='white', alpha=0.9, ec='#ccc'))
ax.set_xlabel('Sequence Length (residues)'); ax.set_ylabel('pLLPS Score')
ax.grid(True, alpha=0.12)
plt.tight_layout()
for dpi in (300, 600):
    out = PART2 / 'figures' / f'pLLPS_vs_length_{dpi}dpi.png'
    fig.savefig(out, dpi=dpi); print('wrote', out)
plt.close(fig)
