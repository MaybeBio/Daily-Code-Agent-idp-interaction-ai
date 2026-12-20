"""Supplementary Figure S6: the STRING network of the whole TNTome, colored by community, with the hubs of the
driver network and the tetraspanins marked.

Communities and degrees are those written by 12_network.py (STRING v12.0, combined score >= 0.4); nothing is
recomputed here. Layout: the six communities are placed around a circle, each as a disc whose area is
proportional to its number of proteins; inside a disc the proteins are ordered by decreasing degree from the
center outward (sunflower arrangement), so position carries community and degree rank and nothing else.
Needs 02_build_protein_table.py, 11_string_api.py and 12_network.py.
Outputs: figures/tntome_network.png (600 dpi), figures/tntome_network_300dpi.png,
         results/network_figure_layout.tsv
"""
import numpy as np, pandas as pd, networkx as nx
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.collections import LineCollection
from common import PART2, RES, protein_table

FIG = PART2 / 'figures'
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42})
# categorical colors in fixed order (one per community); every community is also named in the plot
COLORS = {'F1': '#257de0', 'F2': '#f47230', 'F3': '#00b894', 'F4': '#f2a600', 'F5': '#ee7fac', 'F6': '#008a17'}
NAMES = {'F1': 'F1  membrane, adhesion, actin', 'F2': 'F2  mitochondria, metabolism', 'F3': 'F3  RNA binding, splicing', 'F4': 'F4  ribosome, translation',
         'F5': 'F5  proteasome, chaperones', 'F6': 'F6  chromatin'}
TETRASPANINS = ['CD9', 'CD81', 'CD63', 'CD151']
HUB_LABELS = ['HNRNPA1', 'FUS', 'G3BP1', 'YBX1', 'NCL', 'NPM1']
ORDER = ['F3', 'F4', 'F5', 'F2', 'F1', 'F6']             # clockwise, starting top left
TITLE = {'F3': 'above', 'F4': 'above', 'F5': 'right', 'F2': 'below', 'F1': 'below', 'F6': 'left'}
INK, MUTED = '#1a1a1a', '#6b6b6b'

n = pd.read_csv(RES / 'network_full_degree_v12_0.tsv', sep='\t')
e = pd.read_csv(RES / 'string_edges_full_tntome_v12_0.tsv', sep='\t')
t = protein_table()
n = n.merge(t[['UniProt_ID', 'STRING_Is_Hub', 'Disorder_Classification', 'LLPS_driver']], on='UniProt_ID', how='left')
n['hub'] = n.STRING_Is_Hub == True
n['driver'] = (n.Disorder_Classification == 'Highly Disordered') & (n.LLPS_driver == True)
n = n[n.Community_full_network.isin(COLORS)].set_index('stringId')
assert len(n) == 1160 and int(n.hub.sum()) == 21 and set(TETRASPANINS) <= set(n.Gene)
e = e[e.stringId_A.isin(n.index) & e.stringId_B.isin(n.index)]
assert len(e) == 43731

# ---- layout: communities on a circle, proteins of a community on a sunflower ordered by degree
size_c = n.groupby('Community_full_network').size()
rad = 0.052 * np.sqrt(size_c)
span = rad[ORDER] / rad.sum() * 2 * np.pi
mid = np.deg2rad(120) + span.iloc[0] / 2 - (span.cumsum() - span / 2)
gap = 0.25
ring = max((rad[a] + rad[b] + gap) / (2 * np.sin(abs(mid[a] - mid[b]) % (2 * np.pi) / 2)) for a, b in zip(ORDER, ORDER[1:] + ORDER[:1]))
cen = {c: np.array([ring * np.cos(mid[c]), ring * np.sin(mid[c])]) for c in ORDER}
golden = np.pi * (3 - np.sqrt(5))
n['x'] = 0.0; n['y'] = 0.0
for c in ORDER:
    d = n[n.Community_full_network == c].sort_values(['Degree_full_network', 'Gene'], ascending=[False, True])
    i = np.arange(len(d))
    r = rad[c] * np.sqrt((i + 0.5) / len(d)) * 0.96
    n.loc[d.index, 'x'] = cen[c][0] + r * np.cos(i * golden)
    n.loc[d.index, 'y'] = cen[c][1] + r * np.sin(i * golden)
n.reset_index()[['stringId', 'UniProt_ID', 'Gene', 'Community_full_network', 'Degree_full_network', 'hub', 'x', 'y']].to_csv(RES / 'network_figure_layout.tsv', sep='\t', index=False)

# ---- tetraspanins and the predicted drivers they are directly linked to
sid = n.reset_index().drop_duplicates('Gene').set_index('Gene').stringId
tet = [sid[g] for g in TETRASPANINS]
te = e[(e.stringId_A.isin(tet) & e.stringId_B.map(n.driver)) | (e.stringId_B.isin(tet) & e.stringId_A.map(n.driver))]
partners = sorted(set(te.stringId_A) | set(te.stringId_B) - set(tet), key=lambda s_: n.Gene[s_])
partners = [p_ for p_ in partners if p_ not in tet]
print('tetraspanin - driver edges:', len(te), '| partners:', ', '.join(n.Gene[partners]))

xl = (-3.75, 4.35); yl = (-3.05, 2.75)
W = 7.2
fig, ax = plt.subplots(figsize=(W, W * (yl[1] - yl[0]) / (xl[1] - xl[0])))
strong = e[e.score >= 0.7]
between = strong[n.Community_full_network[strong.stringId_A].values != n.Community_full_network[strong.stringId_B].values]
seg = np.stack([n.loc[between.stringId_A, ['x', 'y']].values, n.loc[between.stringId_B, ['x', 'y']].values], axis=1)
ax.add_collection(LineCollection(seg, colors='#8a8a8a', linewidths=0.18, alpha=0.10, zorder=1))
size = 5 + 17 * np.sqrt(n.Degree_full_network / n.Degree_full_network.max())
for c, col in COLORS.items():
    m = n.Community_full_network == c
    ax.scatter(n.x[m], n.y[m], s=size[m], c=col, edgecolors='white', linewidths=0.3, zorder=2)
seg2 = np.stack([n.loc[te.stringId_A, ['x', 'y']].values, n.loc[te.stringId_B, ['x', 'y']].values], axis=1)
ax.add_collection(LineCollection(seg2, colors=INK, linewidths=0.7, alpha=0.9, zorder=3))
h = n[n.hub]
ax.scatter(h.x, h.y, s=size[n.hub] + 16, facecolors='none', edgecolors=INK, linewidths=0.8, zorder=4)
pn = n.loc[[p_ for p_ in partners if not n.hub[p_]]]
ax.scatter(pn.x, pn.y, s=26, marker='s', facecolors='white', edgecolors=INK, linewidths=0.9, zorder=5)
ts = n.loc[tet]
ax.scatter(ts.x, ts.y, s=34, marker='D', c=INK, edgecolors='white', linewidths=0.6, zorder=6)

# ---- protein labels: one column beside each community, with leader lines
labelled = TETRASPANINS + [g for g in n.Gene[partners]] + HUB_LABELS
labelled = list(dict.fromkeys(labelled))
STEP = 0.175
COL = {'F1': (-1, 0.0), 'F3': (-1, 0.10), 'F6': (-1, 0.42)}      # side of the column, vertical offset of its center
for c in ORDER:
    d = n[(n.Community_full_network == c) & n.Gene.isin(labelled)].sort_values('y', ascending=False)
    if d.empty:
        continue
    side, dy = COL[c]
    x0 = cen[c][0] + side * (rad[c] + 0.14)
    ys = cen[c][1] + dy + (np.arange(len(d))[::-1] - (len(d) - 1) / 2) * STEP
    for (_, r), y0 in zip(d.iterrows(), ys):
        ax.plot([r.x, x0], [r.y, y0], color=MUTED, linewidth=0.35, zorder=5.5)
        ax.text(x0 + side * 0.04, y0, r.Gene, ha='right' if side < 0 else 'left', va='center', fontsize=6.5, color=INK,
                fontweight='bold' if r.Gene in TETRASPANINS else 'normal', zorder=7)

# ---- each community is named beside its disc, so that identity does not depend on color alone
for c in ORDER:
    name = NAMES[c].replace('  ', ' · ', 1) + f'\n{size_c[c]} proteins'
    cx, cy = cen[c]
    pos, kw = {'above': ((cx, cy + rad[c] + 0.10), dict(ha='center', va='bottom')), 'below': ((cx, cy - rad[c] - 0.10), dict(ha='center', va='top')),
               'right': ((cx + rad[c] + 0.12, cy), dict(ha='left', va='center')), 'left': ((cx - rad[c] - 0.12, cy - 0.06), dict(ha='right', va='center'))}[TITLE[c]]
    ax.text(*pos, name, fontsize=7.5, color=INK, linespacing=1.25, zorder=7, **kw)
handles = [Line2D([], [], marker='o', linestyle='', markersize=6.5, markerfacecolor='none', markeredgecolor=INK, markeredgewidth=0.8, label='hub of the driver network (21)'),
           Line2D([], [], marker='D', linestyle='', markersize=5.2, markerfacecolor=INK, markeredgecolor='white', label='tetraspanin'),
           Line2D([], [], marker='s', linestyle='', markersize=5.0, markerfacecolor='white', markeredgecolor=INK, markeredgewidth=0.9, label='predicted LLPS driver linked to a tetraspanin'),
           Line2D([], [], color=INK, linewidth=0.7, label='tetraspanin–driver edge'),
           Line2D([], [], color='#8a8a8a', linewidth=0.5, alpha=0.6, label='edge between communities (score ≥ 0.7)')]
ax.legend(handles=handles, loc='lower right', frameon=False, fontsize=6.5, handletextpad=0.5, labelspacing=0.5, borderaxespad=0.1, labelcolor=INK)
ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_aspect('equal'); ax.axis('off')
fig.subplots_adjust(left=0.005, right=0.995, bottom=0.005, top=0.995)
fig.savefig(FIG / 'tntome_network.png', dpi=600, facecolor='white')
fig.savefig(FIG / 'tntome_network_300dpi.png', dpi=300, facecolor='white')
print('nodes', len(n), '| edges', len(e), '| edges between communities drawn (score >= 0.7)', len(between), 'of', len(strong), 'with score >= 0.7 | hubs', int(n.hub.sum()), '| ring radius', round(float(ring), 2))
print('figure size (in):', fig.get_size_inches().round(2), '| x', (round(n.x.min(), 2), round(n.x.max(), 2)), '| y', (round(n.y.min(), 2), round(n.y.max(), 2)))
