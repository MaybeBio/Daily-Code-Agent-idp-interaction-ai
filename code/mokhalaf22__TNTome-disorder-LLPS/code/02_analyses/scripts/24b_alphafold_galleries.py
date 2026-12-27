#!/usr/bin/env python3
"""Draws Figures S4 and S5 of the paper: the AlphaFold Database models of all proteins of the two lists of Table 4
(the most disordered and the most ordered proteins), as C-alpha traces colored by the per-residue confidence (pLDDT).

  python3 scripts/24b_alphafold_galleries.py

Input:  ../01_protein_table/extremes_annotated.csv, ../01_protein_table/alphafold_structures/, ../01_protein_table/alphafold_ordered/
Output: figures/alphafold_gallery_disordered.png, figures/alphafold_gallery_ordered.png (600 dpi), results/alphafold_gallery_models.tsv
Each model is turned onto its principal axes and drawn at its own scale. The mean pLDDT is the mean over residues.
"""
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Rectangle
from common import PART1, PART2, RES

plt.rcParams['font.family'] = 'Arial'
BANDS = [(90, '#0053D6', 'Very high (pLDDT ≥ 90)'), (70, '#65CBF3', 'High (70–90)'), (50, '#FFDB13', 'Low (50–70)'), (-1, '#FF7D45', 'Very low (< 50)')]
ex = pd.read_csv(PART1 / 'extremes_annotated.csv')
SETS = [('Most_Disordered', PART1 / 'alphafold_structures', '{}_alphafold.pdb', 'alphafold_gallery_disordered.png', 4),
        ('Most_Ordered', PART1 / 'alphafold_ordered', '{}_ordered_alphafold.pdb', 'alphafold_gallery_ordered.png', 6)]


def trace(path):
    ca = [l for l in open(path) if l.startswith('ATOM') and l[12:16].strip() == 'CA']
    xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in ca])
    plddt = np.array([float(l[60:66]) for l in ca])
    _, _, vt = np.linalg.svd(xyz - xyz.mean(0), full_matrices=False)
    return (xyz - xyz.mean(0)) @ vt[:2].T, plddt


rows = []
for cat, folder, pattern, out, ncol in SETS:
    d = ex[ex.Category == cat].reset_index(drop=True)
    nrow = int(np.ceil(len(d) / ncol))
    fs = 8.5 * max(1.0, ncol / 4)            # labels print at the same size in both figures at the same page width
    fig, axes = plt.subplots(nrow, ncol, figsize=(1.75 * ncol, 2.0 * nrow + 0.45))
    for ax in axes.ravel():
        ax.set_axis_off()
    for ax, (_, r) in zip(axes.ravel(), d.iterrows()):
        p, plddt = trace(folder / pattern.format(r.UniProt_ID))
        seg = np.stack([p[:-1], p[1:]], axis=1)
        col = [next(c for lo, c, _ in BANDS if v >= lo) for v in (plddt[:-1] + plddt[1:]) / 2]
        ax.add_collection(LineCollection(seg, colors=col, linewidths=1.1, capstyle='round'))
        half = np.abs(p).max() * 1.08
        ax.set_xlim(-half, half); ax.set_ylim(-half, half); ax.set_aspect('equal')
        ax.set_title(f'{r.Gene_Name}\nmean pLDDT {plddt.mean():.0f}', fontsize=fs, y=-0.22 * fs / 8.5)
        rows.append((cat, r.Gene_Name, r.UniProt_ID, len(plddt), round(float(plddt.mean()), 2), round(float((plddt < 50).mean() * 100), 1), round(float((plddt >= 70).mean() * 100), 1)))
    fig.subplots_adjust(left=0.02, right=0.98, top=0.99, bottom=0.13 if fs == 8.5 else 0.17, hspace=0.42 * fs / 8.5, wspace=0.08)
    kx = fig.add_axes([0, 0, 1, 0.05]); kx.set_axis_off(); kx.set_xlim(0, 1); kx.set_ylim(0, 1)
    x = 0.5 - 0.36
    for (_, color, label), wd in zip(BANDS, [0.24, 0.16, 0.155, 0.17]):
        kx.add_patch(Rectangle((x, 0.3), 0.018, 0.5, facecolor=color, edgecolor='none'))
        kx.text(x + 0.026, 0.55, label, ha='left', va='center', fontsize=8 * max(1.0, ncol / 4))
        x += wd
    fig.savefig(PART2 / 'figures' / out, dpi=600, facecolor='white'); plt.close(fig)
    print('wrote', PART2 / 'figures' / out, f'({len(d)} models)')
g = pd.DataFrame(rows, columns=['list', 'gene', 'UniProt_ID', 'residues', 'mean_pLDDT', 'pct_residues_pLDDT_below_50', 'pct_residues_pLDDT_70_or_more'])
g.to_csv(RES / 'alphafold_gallery_models.tsv', sep='\t', index=False)
for cat, d in g.groupby('list', sort=False):
    print(f'{cat}: mean of the mean pLDDT {d.mean_pLDDT.mean():.1f} (range {d.mean_pLDDT.min():.1f}-{d.mean_pLDDT.max():.1f})')
print(g.to_string(index=False))
