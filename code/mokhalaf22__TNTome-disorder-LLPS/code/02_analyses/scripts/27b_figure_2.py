#!/usr/bin/env python3
"""Draws Figure 2 of the paper: the TNTome, the whole human proteome and the membrane reference set classified with
the PONDR VSL2 scheme of Mohammed & Uversky 2022 (panel A; PPIDR and mean VSL2 score together, see
01_protein_table/membrane_control/step6_vsl2_paper_scheme.py), and the TNTome and the membrane reference set by the
four PPIDR groups of the consensus of the six predictors (panel B).

  python3 scripts/27b_figure_2.py

Input:  ../01_protein_table/membrane_control_comparison.tsv (written by membrane_control/step5_final.py)
        ../01_protein_table/vsl2_paper_scheme_comparison.tsv (written by membrane_control/step6_vsl2_paper_scheme.py)
Output: figures/membrane_reference_set_300dpi.png and _600dpi.png
The whole-proteome values are those of Figure 8A of Mohammed & Uversky, Biology 2022, 11, 1704 (20,317 proteins, PONDR VSL2).
Style follows 01_protein_table/19_generate_figures.py.
"""
import re
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from common import PART1, PART2

COLORS = ['#3465A4', '#8E5FBF', '#E091C4', '#CC2929']
LABELS = ['Mostly ordered', 'Partially disordered', 'Moderately disordered', 'Highly disordered']
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'], 'font.size': 11,
                     'savefig.bbox': 'tight', 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
c = pd.read_csv(PART1 / 'membrane_control_comparison.tsv', sep='\t').set_index('Disorder_class')
pct = lambda col: np.array([float(re.search(r'\(([\d.]+)%\)', c.loc[k, col]).group(1)) for k in c.index[:4]])
n = lambda col: int(c.loc['N', col])
v = pd.read_csv(PART1 / 'vsl2_paper_scheme_comparison.tsv', sep='\t')
prot = [k for k in v.columns if k.startswith('WholeProteome')][0]
A = [('TNTome', v['TNTome_pct'].values), ('Whole proteome', v[prot].values), ('Membrane\nreference set', v['Membrane_pct'].values)]
B = [('TNTome', pct('TNTome_MDP (published)')), ('Membrane\nreference set', pct('Membrane_full_MDP'))]
for name, x in A + B:
    print(name.replace('\n', ' '), list(x), round(sum(x), 1))
assert v['TNTome_n'].sum() == 1176 and v['Membrane_n'].sum() == 2789 and n('Membrane_full_MDP') == 2789
COLORS_A = ['#3465A4', '#C2408F', '#F2B8DA', '#CC2929']
LABELS_A = ['Ordered', 'Moderately disordered\n(both criteria)', 'Moderately disordered\n(one criterion)', 'Highly disordered']

fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.3), gridspec_kw={'width_ratios': [3, 2], 'wspace': 0.22})
for ax, groups, title, cols, labs in ((axes[0], A, 'A   PONDR VSL2', COLORS_A, LABELS_A),
                                      (axes[1], B, 'B   Consensus of the six predictors', COLORS, LABELS)):
    w = 0.19
    for g, (name, vals) in enumerate(groups):
        for k in range(4):
            x = g + (k - 1.5) * w
            ax.bar(x, vals[k], w, color=cols[k], edgecolor='white', linewidth=0.6, zorder=3)
            ax.text(x, vals[k] + 0.7, f'{vals[k]:.0f}', ha='center', va='bottom', fontsize=8.5, color='#333333')
    ax.set_xticks(range(len(groups))); ax.set_xticklabels([gr[0] for gr in groups], fontsize=11)
    ax.set_ylim(0, 47); ax.set_ylabel('Proportion of proteins (%)')
    ax.yaxis.grid(True, color='#EEEEEE', lw=0.8, zorder=0); ax.set_axisbelow(True)
    ax.set_title(title, loc='left', fontweight='bold', fontsize=12.5, pad=8)
    ax.legend(handles=[Patch(color=col, label=lab) for col, lab in zip(cols, labs)], loc='lower left', ncol=2 if ax is axes[1] else 4,
              frameon=False, bbox_to_anchor=(0, 1.07), fontsize=9.5, handlelength=1.2, columnspacing=1.0)
for dpi in (300, 600):
    out = PART2 / 'figures' / f'membrane_reference_set_{dpi}dpi.png'
    fig.savefig(out, dpi=dpi); print('wrote', out)
plt.close(fig)
