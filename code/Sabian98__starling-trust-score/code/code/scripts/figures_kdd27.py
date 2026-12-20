"""
Main figures for the KDD 2027 trust-score paper, built only from report files under results/ on the NAS.
Arial and upright everywhere (no mathtext italics), light ALBATROSS/IDRome palette, a capital first letter on every
in-panel label (enforced at save time), panel letters lowercase.

  fig1  Overview: pipeline, one region's raw and capped responses, distribution of the crossing margin
  fig2  Validation: ROC curves, calibration, gap against error, AUC against sample count
  fig3  Proteome: label shares, by proline content, by training overlap, example proteins

Writes <results_root>/figures/kdd27/fig{1,2,3}.{png,pdf} and copies the PDFs to manuscript/kdd27/figs/.

    python scripts/figures_kdd27.py            (openmpipi env: matplotlib, pandas, numpy, scipy)
"""
from __future__ import annotations

import json
import os
import re
import shutil
import sys

import numpy as np
import pandas as pd
import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'scripts'))

import tempfile  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch, Rectangle  # noqa: E402
from matplotlib.ticker import FixedFormatter, FixedLocator, NullLocator  # noqa: E402

from trust_cap import auc  # noqa: E402

# light palette (fills with darker outlines)
MD, MD_L = '#7DB9E2', '#3F7FB0'          # simulations (sky blue)
ST, ST_L = '#E7A479', '#C0703C'          # STARLING as generated (orange)
FIX, FIX_L = '#6BB6AC', '#3C8A80'        # capped, trusted (teal)
DEC, DEC_L = '#ABA3D9', '#6E64B0'        # relaxation, relaxation score (lavender)
BAD, BAD_L = '#E58A7E', '#B8524A'        # wrong, distrusted (coral)
UNC, UNC_L = '#EBD58E', '#B9993A'        # uncertain (soft gold, no grey accents)
REF = '#9CC3DD'                          # reference lines (light sky blue)
INK, INK2, GRID = '#0b0b0b', '#52514e', '#e3ebf1'
LAB = {'Trusted': (FIX, FIX_L), 'Uncertain': (UNC, UNC_L), 'Distrusted': (BAD, BAD_L)}
from matplotlib.colors import LinearSegmentedColormap, to_rgba  # noqa: E402
CM_MD = LinearSegmentedColormap.from_list('md_seq', ['#F4F9FC', '#CFE5F3', '#A5CDE8', '#7DB9E2', '#5FA3D3'])
CM_DEC = LinearSegmentedColormap.from_list('dec_seq', ['#F7F6FC', '#DDD9F2', '#ABA3D9', '#8E84CB', '#6E64B0'])
CM_BAD = LinearSegmentedColormap.from_list('bad_seq', ['#FDF4F2', '#F8D8D2', '#F0A89E', '#E58A7E', '#D9756A'])
W = 7.0

plt.rcParams.update({
    'font.family': 'Arial', 'font.size': 7, 'font.style': 'normal',
    'mathtext.fontset': 'custom', 'mathtext.rm': 'Arial', 'mathtext.it': 'Arial', 'mathtext.bf': 'Arial:bold',
    'mathtext.default': 'regular', 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'axes.linewidth': 0.6,
    'xtick.color': INK2, 'ytick.color': INK2, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.titlesize': 7, 'axes.titleweight': 'bold',
    'axes.titlelocation': 'left', 'legend.frameon': False, 'legend.fontsize': 6.3, 'pdf.fonttype': 42})

P = yaml.safe_load(open(os.path.join(ROOT, 'configs', 'paths.yaml')))
R = P['results_root']
K = os.path.join(R, 'kdd27')
OUT = os.path.join(R, 'figures', 'kdd27')
PAPER = os.path.join(P['project_root'], 'manuscript', 'kdd27', 'figs')
os.makedirs(OUT, exist_ok=True)
os.makedirs(PAPER, exist_ok=True)
KT = 8.314462618e-3 * 300.0


def grid(ax, axis='y'):
    ax.grid(axis=axis, color=GRID, lw=0.5)
    ax.set_axisbelow(True)


def letter(ax, ch, dx=-0.16, dy=1.04):
    ax.text(dx, dy, ch, transform=ax.transAxes, fontsize=9, fontweight='bold', color=INK, va='bottom')


def capitalize(fig):
    """Capital first letter on every in-panel text (panel letters, numbers, Greek and symbols exempt)."""
    def fix(t):
        s = t.get_text()
        m = re.search(r'[A-Za-z]', s)
        if len(s) <= 1 or not m or s[:m.start()].strip(' ([') != '' and not s[:m.start()].isspace() and \
                not re.fullmatch(r'[\s(\[]*', s[:m.start()]):
            return
        if s[m.start()].islower():
            t.set_text(s[:m.start()] + s[m.start()].upper() + s[m.start() + 1:])
    for ax in fig.axes:
        for t in ax.texts + [ax.title, ax.xaxis.label, ax.yaxis.label] + ax.get_xticklabels() + ax.get_yticklabels():
            fix(t)
        leg = ax.get_legend()
        if leg:
            for t in leg.get_texts():
                fix(t)


def save(fig, name):
    fig.canvas.draw()
    capitalize(fig)
    for ext in ('png', 'pdf'):
        fig.savefig(os.path.join(OUT, f'{name}.{ext}'), dpi=300, facecolor='white', bbox_inches='tight')
    shutil.copy(os.path.join(OUT, f'{name}.pdf'), os.path.join(PAPER, f'{name}.pdf'))
    plt.close(fig)


def score_key():
    """Legend for shares by label (color) and score (line and marker), keys drawn in the colors used in the panel."""
    from matplotlib.legend_handler import HandlerTuple
    from matplotlib.lines import Line2D
    cols = (LAB['Distrusted'][1], LAB['Trusted'][1])
    pair = lambda ls, mk: tuple(Line2D([0], [0], color=k, lw=1.1, ls=ls, marker=mk, mfc='white', ms=3.6) for k in cols)  # noqa: E731
    return dict(handles=[pair('-', 'o'), pair('--', 's')], labels=['Cap score', 'Relaxation score'], handlelength=4.6,
                handler_map={tuple: HandlerTuple(ndivide=None, pad=0.5)})


def margin_hist(ax, held, human, lo=-14, hi=16):
    """Share of held-out (filled) and human (outlined) regions per unit of the crossing margin, over the label bands."""
    bins = np.arange(lo, hi + 0.1, 1.0)
    for a, b, k, al in ((lo, -2, FIX, 0.18), (-2, 2, UNC, 0.30), (2, hi, BAD, 0.14)):
        ax.axvspan(a, b, color=k, alpha=al, lw=0)
    for v, nm, kw in ((held, 'Held-out', dict(histtype='stepfilled', fc=to_rgba(MD, 0.65), ec='none', lw=0)),
                      (human, 'Human', dict(histtype='step', ec=MD_L, lw=1.4))):
        v = np.asarray(v, dtype=float)
        v = np.clip(v[np.isfinite(v)], lo, hi - 1e-6)
        ax.hist(v, bins=bins, weights=np.full(len(v), 100 / len(v)), label=nm, **kw)
    ax.set_xlim(lo, hi)
    ax.set_ylabel('Regions (%)')


def composition_cells():
    """Human regions on the Proline x aromatic grid, share distrusted (cells of 30 or more regions) and counts."""
    F = pd.read_csv(os.path.join(K, 'trust_features', 'features.csv'))
    pb = np.array([0, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.15, 0.20, 1.0])
    ab = np.array([0, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.15, 1.0])
    pi = np.clip(np.digitize(F.frac_pro, pb[1:-1], right=True), 0, len(pb) - 2)
    ai = np.clip(np.digitize(F.frac_aromatic, ab[1:-1], right=True), 0, len(ab) - 2)
    share = np.full((len(ab) - 1, len(pb) - 1), np.nan)
    cnt = np.zeros_like(share)
    for i in range(len(ab) - 1):
        for j in range(len(pb) - 1):
            m = (ai == i) & (pi == j)
            cnt[i, j] = m.sum()
            if m.sum() >= 30:
                share[i, j] = 100 * (F.margin[m] > 2).mean()
    xl = ['0-2', '2-4', '4-6', '6-8', '8-10', '10-12', '12-15', '15-20', '>20']
    yl = ['0-2', '2-4', '4-6', '6-8', '8-10', '10-12', '12-15', '>15']
    return share, cnt, xl, yl


def cell_map(ax, M, show, Z, cmap, vmin, vmax, fmt, xl, yl, fs=5.6):
    ax.pcolormesh(np.arange(M.shape[1] + 1) - 0.5, np.arange(M.shape[0] + 1) - 0.5, np.ma.masked_invalid(Z), cmap=cmap,
                  vmin=vmin, vmax=vmax, edgecolors='white', linewidth=1.0)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if show[i, j]:
                ax.text(j, i, fmt.format(M[i, j]), ha='center', va='center', fontsize=fs, color=INK)
    ax.set_xticks(range(len(xl)))
    ax.set_xticklabels([t.replace('-', '\u2013') for t in xl], rotation=40, ha='right')
    ax.set_yticks(range(len(yl)))
    ax.set_yticklabels([t.replace('-', '\u2013') for t in yl])
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xlabel('Proline content (%)')
    ax.set_ylabel('Aromatic content (%)')


def pair_energy(aa='P'):
    """Mpipi-GG Wang-Frenkel energy (kT) of one aa-aa pair against distance (nm), from the same code as the score."""
    from sresp.forcefield.mpipi_gg import MpipiGG
    from sresp.mpipi_system import write_system
    from sresp.trust import wf_pairs
    with tempfile.TemporaryDirectory() as d:
        write_system(aa * 6, d, 'pair')
        ff = MpipiGG.from_run(d)
    r = np.linspace(0.30, 1.1, 1601)
    return r, wf_pairs(ff, r[:, None], np.array([0]))[:, 0] / KT


def lab3(m):
    return np.where(m < -2, 'Trusted', np.where(m > 2, 'Distrusted', 'Uncertain'))


def wilson(k, n, z=1.96):
    if n == 0:
        return np.nan, np.nan
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def roc(y, s):
    o = np.argsort(-s, kind='mergesort')
    y = y[o].astype(float)
    return np.r_[0, np.cumsum(1 - y) / (1 - y).sum()], np.r_[0, np.cumsum(y) / y.sum()]


def load():
    c = pd.read_csv(os.path.join(K, 'trust_cap', 'per_region.csv'))
    rel = pd.read_csv(os.path.join(K, 'trust_relax', 'per_region_v2_merged.csv'))
    prot = pd.read_csv(os.path.join(K, 'trust_gaivi', 'proteome_regions.csv'))
    reg = pd.read_csv(os.path.join(K, 'regions', 'regions.tsv'), sep='\t', keep_default_na=False)
    sc = json.load(open(os.path.join(K, 'trust_cap', 'summary.json')))
    return c, rel, prot, reg, sc


# ------------------------------------------------------------------------------------------------------------ fig 1
def box(ax, x, y, w, h, text, fc, ec, fs=6.4):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.25,rounding_size=1.2', fc='white', ec=ec, lw=1.3))
    ax.text(x + w / 2, y + h / 2, text, ha='center', va='center', fontsize=fs, color=INK, linespacing=1.25)


def arrow(ax, p, q, rad=0.0):
    ax.annotate('', xy=q, xytext=p, arrowprops=dict(arrowstyle='-|>', color=MD_L, lw=0.8, mutation_scale=7,
                                                    connectionstyle=f'arc3,rad={rad}', shrinkA=0, shrinkB=0))


def fig1(c, rel, prot, reg, sc):
    fig = plt.figure(figsize=(W, 3.6))
    gs = fig.add_gridspec(2, 1, height_ratios=[0.92, 1.5], hspace=0.42, left=0.065, right=0.99, top=0.97, bottom=0.125)
    gb = gs[1].subgridspec(1, 5, width_ratios=[0.82, 0.24, 1.0, 1.0, 1.3], wspace=0.14)
    gm = gb[0, 4].subgridspec(1, 2, width_ratios=[0.24, 1.0], wspace=0)
    ax = fig.add_subplot(gs[0])
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 24)
    ax.axis('off')
    letter(ax, 'a', dx=-0.045, dy=0.9)
    box(ax, 0.5, 7.5, 16, 9, 'Generated ensemble\n400 samples per region', ST, ST_L)
    box(ax, 21, 7.5, 17, 9, 'Energy of each sample\none Mpipi-GG evaluation', '#D6E8F5', MD_L)
    box(ax, 43.5, 14, 21, 8.5, 'Response as generated\nχ from Cov(Rg, H)', '#F6D3BD', ST_L)
    box(ax, 43.5, 1.5, 21, 8.5, 'Response, steric repulsion\ncapped at 1 kT', '#BFE0DB', FIX_L)
    box(ax, 70, 7.5, 15, 9, 'Crossing margin m\nand sign flip', '#D9D5F0', DEC_L)
    for i, (nm, y) in enumerate((('Trusted', 15.5), ('Uncertain', 9.5), ('Distrusted', 3.5))):
        box(ax, 89, y, 10, 5, nm, LAB[nm][0], LAB[nm][1], fs=6.2)
        arrow(ax, (85.4, 12), (88.4, y + 2.5))
    arrow(ax, (17.1, 12), (20.4, 12))
    arrow(ax, (38.6, 12), (42.9, 18.2), rad=0.0)
    arrow(ax, (38.6, 12), (42.9, 5.8), rad=0.0)
    arrow(ax, (65.1, 18.2), (69.4, 14))
    arrow(ax, (65.1, 5.8), (69.4, 10))

    # the cap on one pair: Mpipi-GG energy of two Prolines, and what the cap removes
    ax = fig.add_subplot(gb[0, 0])
    r, u = pair_energy('P')
    uc = np.minimum(u, 1.0)
    ax.fill_between(r, uc, np.minimum(u, 20), where=u > 1, color=ST, alpha=0.30, lw=0)
    ax.plot(r, u, color=ST_L, lw=1.4)
    ax.plot(r, uc, color=FIX_L, lw=1.4)
    r1 = r[np.argmin(np.abs(np.where(r < 0.8, u, np.inf) - 1.0))]
    r5 = r[np.argmin(np.abs(np.where(r < 0.8, u, np.inf) - 5.0))]
    ax.set_xlim(r1 - 0.16, r1 + 0.26)
    ax.set_ylim(-0.9, 8)
    ax.set_yticks([0, 2, 4, 6, 8])
    ax.text(r5 + 0.02, 5.6, 'As\ngenerated', fontsize=6.2, color=ST_L, va='center', ha='left', linespacing=1.15)
    ax.text(r1 + 0.02, 1.25, 'Capped at 1 kT', fontsize=6.2, color=FIX_L, va='bottom', ha='left')
    ax.set_xlabel('Distance between\ntwo Prolines (nm)')
    ax.set_ylabel('Pair energy (kT)')
    ax.set_title('The cap', color=INK)
    letter(ax, 'b', dx=-0.3, dy=1.13)
    grid(ax, 'both')

    # example region: wrong raw sign, capping reverses the response
    pid = 'Q6RVW0'
    a = np.load(os.path.join(K, 'trust_cap', 'cache', f'{pid}.npz'))
    row = c[c.UniProt_ID == pid].iloc[0]
    rg = a['rg']
    for k, (col, key, ttl, fc, ec, resp) in enumerate((
            (0, 'H', 'As generated', ST, ST_L, row.raw), (1, 'Hcap1', 'Steric repulsion capped', FIX, FIX_L, row.cap))):
        ax = fig.add_subplot(gb[0, 2 + col])
        x = (a[key] - a[key].mean()) / KT
        ax.scatter(x, rg, s=5, color=fc, edgecolor='none', alpha=0.55, rasterized=True)
        q = np.quantile(x, np.linspace(0, 1, 11))
        idx = np.clip(np.digitize(x, q[1:-1]), 0, 9)
        mx = [np.median(x[idx == i]) for i in range(10)]
        my = [np.median(rg[idx == i]) for i in range(10)]
        ax.plot(mx, my, '-o', color=ec, lw=1.2, ms=2.6, mfc='white', mew=0.8)
        if key == 'H':
            ax.set_xscale('symlog', linthresh=10)
            ax.set_xticks([-10, 0, 10, 100, 1000])
            ax.set_xticklabels(['\u221210', '0', '10', '100', '1000'], fontsize=6.2)
        ax.set_ylim(rg.min() - 0.1, rg.max() + 0.12)
        ax.set_xlabel('Sample energy relative\nto its mean (kT)')
        ax.set_title(ttl, color=INK)
        ax.text(0.97 if col == 0 else 0.03, 0.95, f'Response {resp:+.2f}% per K'.replace('-', '\u2212'),
                transform=ax.transAxes, ha='right' if col == 0 else 'left', va='top', fontsize=6.4, color=ec,
                fontweight='bold')
        ax.text(0.97 if col == 0 else 0.03, 0.86, 'Simulations +0.21% per K', transform=ax.transAxes,
                ha='right' if col == 0 else 'left', va='top', fontsize=6.2, color=MD_L,
                bbox=dict(fc='white', ec='none', pad=0.6, alpha=0.85))
        if col == 0:
            ax.set_ylabel('Radius of gyration (nm)')
            letter(ax, 'c', dx=-0.28, dy=1.13)
        else:
            ax.set_yticklabels([])
            letter(ax, 'd', dx=-0.03, dy=1.13)
        grid(ax, 'both')
    # crossing margin distribution
    ax = fig.add_subplot(gm[0, 1])
    L = c[c.md_sig]
    right = np.sign(L.raw) == np.sign(L.chi_md)
    bins = np.arange(-14, 16.1, 1.0)
    ax.axvspan(-14, -2, color=FIX, alpha=0.18, lw=0)
    ax.axvspan(-2, 2, color=UNC, alpha=0.30, lw=0)
    ax.axvspan(2, 16, color=BAD, alpha=0.14, lw=0)
    ax.hist(L.margin[~right], bins=bins, color=BAD, edgecolor=BAD_L, lw=0.5, label='Wrong')
    ax.hist(L.margin[right], bins=bins, color=FIX, edgecolor=FIX_L, lw=0.5, label='Right')
    ax.set_xlim(-14, 16)
    ymax = ax.get_ylim()[1]
    ax.set_ylim(0, ymax * 1.32)
    for xm, nm in ((-8, 'Trusted'), (0, 'Uncertain'), (9, 'Distrusted')):
        ax.text(xm, ymax * 1.27, nm, ha='center', va='top', fontsize=5.6, color=LAB[nm][1], fontweight='bold')
    ax.set_xlabel('Crossing margin m\n(standard errors)')
    ax.set_ylabel('Labeled regions')
    ax.legend(title='STARLING sign', loc='upper left', bbox_to_anchor=(0.0, 0.86), handlelength=1.0, fontsize=6.0,
              title_fontsize=6.0, alignment='left', borderaxespad=0.2)
    letter(ax, 'e', dx=-0.26, dy=1.13)
    grid(ax)
    save(fig, 'fig1')


# ------------------------------------------------------------------------------------------------------------ fig 2
def fig2(c, rel, prot, reg, sc):
    fig, axs = plt.subplots(2, 2, figsize=(W, 4.25))
    fig.subplots_adjust(left=0.075, right=0.99, top=0.96, bottom=0.095, hspace=0.46, wspace=0.28)
    L = c[c.md_sig].reset_index(drop=True)
    y = (np.sign(L.raw) != np.sign(L.chi_md)).to_numpy()
    r2 = rel[['name', 'margin_relax']].rename(columns={'name': 'UniProt_ID'})
    Lr = L.merge(r2, on='UniProt_ID', how='left')
    ax = axs[0, 0]
    # the relaxation score is scored on the resampled GAIVI_TRUST samples, with its own raw-sign labels (as in Table 1)
    Rl = rel[rel.set == 'heldout'].merge(c[['UniProt_ID', 'chi_md', 'md_sig']], left_on='name', right_on='UniProt_ID')
    Rl = Rl[Rl.md_sig]
    y_rel = (np.sign(Rl.raw) != np.sign(Rl.chi_md)).to_numpy()
    curves = (('Crossing margin, cap score', y, L.margin.to_numpy(), FIX_L, 1.6),
              ('Crossing margin, relaxation score', y_rel, Rl.margin_relax.to_numpy(), DEC_L, 1.3),
              ('Proline fraction', y, L.pro_frac.to_numpy(), ST_L, 1.2),
              ('Mean steric energy', y, L.clash_sum_kT.to_numpy(), MD_L, 1.2))
    for nm, yy, s, col, lw in curves:
        fpr, tpr = roc(yy, s)
        ax.plot(fpr, tpr, color=col, lw=lw, label=f'{nm} ({auc(yy, s):.3f})')
    ax.plot([0, 1], [0, 1], color=REF, lw=0.8, ls=':')
    ax.set_xlabel('False positive rate')
    ax.set_ylabel('True positive rate (wrong sign found)')
    ax.legend(loc='lower right', bbox_to_anchor=(1.0, 0.02), handlelength=1.4)
    ax.set_xlim(-0.01, 1.0)
    ax.set_ylim(0, 1.02)
    letter(ax, 'a', dx=-0.2)
    grid(ax, 'both')

    ax = axs[0, 1]
    q = pd.qcut(L.margin, 10, duplicates='drop')
    xs, ps, lo, hi, cs = [], [], [], [], []
    for _, g in L.groupby(q, observed=True):
        k = int((np.sign(g.raw) == np.sign(g.chi_md)).sum())
        l_, h_ = wilson(k, len(g))
        xs.append(g.margin.median())
        ps.append(100 * k / len(g))
        lo.append(100 * l_)
        hi.append(100 * h_)
    ax.axvspan(-14, -2, color=FIX, alpha=0.18, lw=0)
    ax.axvspan(-2, 2, color=UNC, alpha=0.30, lw=0)
    ax.axvspan(2, 16, color=BAD, alpha=0.14, lw=0)
    ax.errorbar(xs, ps, yerr=[np.clip(np.array(ps) - np.array(lo), 0, None), np.clip(np.array(hi) - np.array(ps), 0, None)], fmt='-o', color=FIX_L, lw=0.9,
                ms=3.5, mfc=FIX, mec=FIX_L, ecolor=FIX_L, capsize=1.5, elinewidth=0.7)
    ax.set_xlim(-14, 16)
    ax.set_ylim(-4, 122)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    for xm, nm in ((-8, 'Trusted'), (0, 'Uncertain'), (9, 'Distrusted')):
        ax.text(xm, 119, nm, ha='center', va='top', fontsize=6.2, color=LAB[nm][1], fontweight='bold')
    ax.set_xlabel('Crossing margin m (deciles of labeled regions)')
    ax.set_ylabel('STARLING sign right (%)')
    letter(ax, 'b', dx=-0.2)
    grid(ax)

    ax = axs[1, 0]
    e = sc['error_estimate']['all']
    err = (c.raw - c.chi_md).to_numpy()
    gap = c.gap.to_numpy()
    lb = lab3(c.margin.to_numpy())
    for nm in ('Trusted', 'Uncertain', 'Distrusted'):
        m = lb == nm
        ax.scatter(gap[m], err[m], s=6, color=LAB[nm][0], edgecolor=LAB[nm][1], lw=0.3, alpha=0.8, label=nm,
                   rasterized=True)
    lim = (min(gap.min(), err.min()) - 0.3, max(gap.max(), err.max()) + 0.3)
    lim = (-10, 12)
    ax.plot(lim, lim, color=REF, lw=0.9, ls='--', zorder=0)
    for f_, g_ in ((ax.set_xscale, ax.xaxis), (ax.set_yscale, ax.yaxis)):
        f_('symlog', linthresh=0.1, linscale=0.6)
        g_.set_major_locator(FixedLocator([-10, -1, -0.1, 0, 0.1, 1, 10]))
        g_.set_major_formatter(FixedFormatter(['\u221210', '\u22121', '\u22120.1', '0', '0.1', '1', '10']))
        g_.set_minor_locator(NullLocator())
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel('Raw minus capped response (% per K)')
    ax.set_ylabel('Raw minus simulated response (% per K)')
    ax.text(0.04, 0.95, f'Pearson {e["pearson"]:.3f}, slope {e["theil_sen_slope"]:.2f}', transform=ax.transAxes, va='top',
            fontsize=6.5, color=INK)
    ax.legend(loc='lower right', handletextpad=0.2, markerscale=1.4)
    letter(ax, 'c', dx=-0.2)
    grid(ax, 'both')

    ax = axs[1, 1]
    cnt = sc['sample_count']
    n = [int(k) for k in cnt]
    ax.errorbar(n, [cnt[str(k)]['auc_margin_mean'] for k in n], fmt='-o', color=FIX_L, ms=3.5, mfc=FIX, lw=1.4,
                label='Crossing margin')
    ax.errorbar(n, [cnt[str(k)]['auc_flip_mean'] for k in n], yerr=[cnt[str(k)]['auc_flip_sd'] for k in n], fmt='-s',
               color=ST_L, ms=3.3, mfc=ST, lw=1.2, capsize=1.5, label='Sign flip')
    ax.axhline(sc['auc']['proline fraction'][0], color=ST_L, lw=0.9, ls='--')
    ax.text(395, sc['auc']['proline fraction'][0] - 0.0035, 'Proline fraction', ha='right', va='top', fontsize=6.2,
            color=ST_L)
    ax.set_xscale('log')
    ax.set_xticks(n)
    ax.set_xticklabels([str(k) for k in n])
    ax.minorticks_off()
    ax.set_ylim(0.86, 1.005)
    ax.set_xlabel('Samples per region')
    ax.set_ylabel('AUC for a wrong sign')
    ax.legend(loc='center right', bbox_to_anchor=(1.0, 0.45), handlelength=1.4)
    letter(ax, 'd', dx=-0.2)
    grid(ax)
    save(fig, 'fig2')


# ------------------------------------------------------------------------------------------------------------ fig 3
def fig3(c, rel, prot, reg, sc):
    """Lighter design: outline-only segments (white fills), lines and open markers instead of large solid bars."""
    from matplotlib.lines import Line2D
    plt.rcParams['hatch.linewidth'] = 0.45
    fig = plt.figure(figsize=(W, 4.25))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.0, 1.2], width_ratios=[1.1, 1.5, 1.1], hspace=0.62, wspace=0.42,
                          left=0.1, right=0.985, top=0.965, bottom=0.075)
    p = prot.merge(rel[rel.set == 'proteome'][['name', 'label_relax']], on='name', how='left')
    p['lab_free'] = lab3(p.margin.to_numpy())
    p['lab_exact'] = p.label_relax.str.capitalize()
    share = lambda s_: {k: 100 * v for k, v in s_.value_counts(normalize=True).items()}  # noqa: E731
    held = pd.Series(lab3(c.margin.to_numpy()))

    # a: one outlined bar per group, segments Distrusted | Uncertain | Trusted
    ax = fig.add_subplot(gs[0, 0])
    rows = (('Held-out\ncap score', share(held)), ('Human\ncap score', share(p.lab_free)),
            ('Human\nrelaxation score', share(p.lab_exact)))
    for i, (nm, v) in enumerate(rows):
        y0, left = 2 - i, 0.0
        for lbl in ('Distrusted', 'Uncertain', 'Trusted'):
            w = v.get(lbl, 0.0)
            ax.add_patch(Rectangle((left, y0 - 0.3), w, 0.6, fc='white', ec=LAB[lbl][1], lw=1.2))
            if lbl == 'Distrusted':
                ax.text(left + w / 2, y0, f'{w:.0f}%', ha='center', va='center', fontsize=6.2, color=LAB[lbl][1])
            left += w
        t = v.get('Trusted', 0.0)
        ax.text(100.8, y0, f'{t:.1f}%', ha='left', va='center', fontsize=6.0, color=LAB['Trusted'][1])
    ax.set_xlim(0, 100)
    ax.set_ylim(-0.6, 2.6)
    ax.set_yticks([2, 1, 0])
    ax.set_yticklabels([r[0] for r in rows])
    ax.set_xlabel('Regions (%)')
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y', length=0)
    hs = [Line2D([0], [0], marker='s', color='none', mfc='white', mec=LAB[k][1], mew=1.2, ms=5, label=k)
          for k in ('Distrusted', 'Uncertain', 'Trusted')]
    ax.legend(handles=hs, loc='lower left', bbox_to_anchor=(0.0, 1.0), ncol=3, handletextpad=0.1, columnspacing=0.8,
              fontsize=5.8)
    letter(ax, 'a', dx=-0.36, dy=1.2)

    # b: share by proline content, cap score solid with circles, relaxation score dashed with squares
    ax = fig.add_subplot(gs[0, 1])
    bins = [-1e-9, 0, 0.02, 0.04, 0.08, 1.0]
    names = ['None', '0\u20132%', '2\u20134%', '4\u20138%', '>8%']
    cut = pd.cut(p.pro_frac, bins, labels=names)
    x = np.arange(5)
    for lbl in ('Distrusted', 'Trusted'):
        for col, ls, mk in (('lab_free', '-', 'o'), ('lab_exact', '--', 's')):
            y = [100 * (p[cut == nm][col] == lbl).mean() for nm in names]
            ax.plot(x, y, ls=ls, marker=mk, color=LAB[lbl][1], mfc='white', mec=LAB[lbl][1], mew=1.1, ms=4.2, lw=1.1)
    ax.set_xticks(x)
    ax.set_xticklabels([f'{nm}\n{(cut == nm).sum():,}' for nm in names])
    ax.set_xlabel('Proline content (number of regions below)')
    ax.set_ylabel('Regions (%)')
    ax.set_ylim(-3, 100)
    ax.set_xlim(-0.35, 4.35)
    ax.text(2.0, 91, 'Distrusted', color=LAB['Distrusted'][1], fontsize=6.4, ha='center', va='bottom')
    ax.text(1.25, 31, 'Trusted', color=LAB['Trusted'][1], fontsize=6.4, ha='left', va='bottom')
    ax.legend(**score_key(), loc='center right', bbox_to_anchor=(1.0, 0.5), fontsize=6.0)
    letter(ax, 'b', dx=-0.14, dy=1.04)
    grid(ax)

    # c: distribution of the cap-score margin, held-out against human regions
    ax = fig.add_subplot(gs[0, 2])
    margin_hist(ax, c.margin, p.margin)
    ax.set_ylim(0, 20)
    ax.set_xticks([-10, 0, 10])
    ax.set_xlabel('Crossing margin, cap score\n(standard errors)')
    ax.legend(loc='upper left', handlelength=1.1, fontsize=5.8, borderaxespad=0.2)
    letter(ax, 'c', dx=-0.3, dy=1.04)
    grid(ax)

    # d: example proteins, outlined segments, upper half cap score, lower hatched half relaxation score
    ax = fig.add_subplot(gs[1, :])
    ex = [('TP53', 'P04637'), ('FUS', 'P35637'), ('HNRNPA1', 'P09651'), ('SRSF1', 'Q07955'), ('CDKN1B', 'P46527'),
          ('SNCA', 'P37840'), ('EIF4EBP1', 'Q13541'), ('CREBBP', 'Q92793')]
    info = reg.drop_duplicates('name').set_index('name')
    pl = p.set_index('name')
    for r, (gene, acc) in enumerate(ex):
        y0 = len(ex) - 1 - r
        rr = reg[(reg.accession == acc) & (reg.duplicate_of == '')]
        L_ = int(rr.protein_length.iloc[0])
        ax.add_patch(Rectangle((0, y0 + 0.47), 1, 0.06, fc='#D6E8F5', ec='none'))
        for nm in rr.name:
            if nm not in pl.index:
                continue
            s_, e_ = int(info.loc[nm, 'start']), int(info.loc[nm, 'end'])
            fr, ex_ = pl.loc[nm, 'lab_free'], pl.loc[nm, 'lab_exact']
            x0, w = (s_ - 1) / L_, (e_ - s_ + 1) / L_
            ax.add_patch(Rectangle((x0, y0 + 0.5), w, 0.32, fc='white', ec=LAB[fr][1], lw=1.1))
            ax.add_patch(Rectangle((x0, y0 + 0.18), w, 0.32, fc='white', ec=to_rgba(LAB[ex_][1], 0.45), lw=0,
                                   hatch='//////'))
            ax.add_patch(Rectangle((x0, y0 + 0.18), w, 0.32, fc='none', ec=LAB[ex_][1], lw=1.1))
        ax.text(-0.012, y0 + 0.5, gene, ha='right', va='center', fontsize=6.6, color=INK)
        ax.text(1.012, y0 + 0.5, f'{L_:,} residues', ha='left', va='center', fontsize=6.2, color=INK2)
    ax.set_xlim(-0.01, 1.0)
    ax.set_ylim(-0.1, len(ex))
    ax.axis('off')
    hs = [Line2D([0], [0], marker='s', color='none', mfc='white', mec=LAB[k][1], mew=1.2, ms=5.5, label=k)
          for k in ('Trusted', 'Uncertain', 'Distrusted')]
    hs += [Line2D([0], [0], color='none', label='Upper half is the cap score, lower hatched half the relaxation score')]
    ax.legend(handles=hs, loc='upper center', bbox_to_anchor=(0.5, -0.0), ncol=4, handlelength=1.0, columnspacing=1.5)
    ax.text(-0.115, len(ex) - 0.02, 'd', fontsize=9, fontweight='bold', color=INK, va='bottom')
    save(fig, 'fig3')


# ------------------------------------------------------------------------------------------------------------ fig 4
def fig4(c, rel, prot, reg, sc):
    """What predicts distrust: group importance, partial dependence on proline and aromatic content, sequence-only models."""
    F = os.path.join(K, 'trust_features')
    imp = pd.read_csv(os.path.join(F, 'importance.csv'), index_col=0).sort_values('spearman_drop_mean')
    sm = json.load(open(os.path.join(F, 'summary.json')))
    rs = json.load(open(os.path.join(K, 'trust_relax', 'summary.json')))
    fig = plt.figure(figsize=(W, 2.6))
    axa, axb, axc = (fig.add_axes([l_, 0.2, w_, 0.68]) for l_, w_ in ((0.155, 0.15), (0.395, 0.30), (0.87, 0.12)))
    ax = axa
    y = np.arange(len(imp))
    ax.errorbar(imp.spearman_drop_mean, y, xerr=imp.spearman_drop_sd, fmt='o', mfc='white', mec=MD_L, color=REF, ms=4.5,
                mew=1.1, elinewidth=0.8, capsize=1.5)
    ax.set_yticks(y)
    ax.set_yticklabels([('Remaining composition' if t == 'Other composition' else t) for t in imp.index])
    ax.set_xlabel('Loss of rank correlation\nwhen the group is shuffled')
    ax.set_xlim(-0.01, 0.23)
    letter(ax, 'a', dx=-1.0)
    grid(ax, 'x')
    ax = axb
    share, cnt, xl, yl = composition_cells()
    cell_map(ax, share, cnt >= 30, share, CM_BAD, 20, 125, '{:.0f}', xl, yl)
    ax.set_title('Distrusted human regions (%)')
    letter(ax, 'b', dx=-0.2)
    ax = axc
    tr = sm['transfer']
    rows = (('Proline fraction', sc['auc']['proline fraction'][0], ST_L),
            ('Sequence model,\ntrained on human regions', tr['auc_sequence_model_trained_on_proteome | All features'], ST_L),
            ('Sequence model,\ntrained on simulations', tr['auc_logistic_cv_on_simulation_labels | All features'], ST_L),
            ('Relaxation score', rs['heldout']['auc']['relaxation margin'][0], DEC_L),
            ('Cap score', sc['auc']['crossing margin (cap score, continuous)'][0] if 'crossing margin (cap score, continuous)' in sc['auc']
             else sc['auc']['cap score: crossing margin'][0], FIX_L))
    for i, (nm, v, col) in enumerate(rows):
        ax.plot([v], [i], 'o', mfc='white', mec=col, mew=1.3, ms=5.5, clip_on=False, zorder=5)
        ax.text(v - 0.016, i, f'{v:.3f}', ha='right', va='center', fontsize=5.8, color=col)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r[0] for r in rows], fontsize=6.0)
    ax.set_xlim(0.8, 1.0)
    ax.set_xlabel('AUC for a wrong sign\n(772 labeled regions)')
    letter(ax, 'c', dx=-1.2)
    grid(ax, 'x')
    save(fig, 'fig4')


# ------------------------------------------------------------------------------------------------------ SI figures
def hexb(ax, x, y, lim, gridsize=34):
    hb = ax.hexbin(x, y, gridsize=gridsize, extent=(lim[0], lim[1], lim[0], lim[1]), cmap=CM_MD, bins='log', mincnt=1,
                   linewidths=0.2, edgecolors='white')
    return hb


def bands(ax, lo, hi):
    ax.axhline(2, color=BAD_L, lw=0.7, ls=':')
    ax.axhline(-2, color=FIX_L, lw=0.7, ls=':')
    ax.axvline(2, color=BAD_L, lw=0.7, ls=':')
    ax.axvline(-2, color=FIX_L, lw=0.7, ls=':')


def figS1(c, rel, prot, reg, sc):
    """Choice of the cap level: pilot set curves and held-out AUC at three cap levels."""
    d = json.load(open(os.path.join(R, 'depth_cap', 'pilot', 'summary.json')))
    caps = ['8', '4', '2', '1', '0.5', '0.25', '0']
    fig = plt.figure(figsize=(W, 2.35))
    axs = [fig.add_axes([0.075, 0.2, 0.28, 0.68]), fig.add_axes([0.46, 0.2, 0.2, 0.68]), fig.add_axes([0.85, 0.2, 0.14, 0.68])]
    ax = axs[0]
    x = np.arange(len(caps) + 1)
    for nm, key, col in (('All pairs', 'all', FIX_L), ('Long-range pairs only', 'longrange', MD_L),
                         ('Proline pairs only', 'pro', ST_L)):
        y = [100 * d['uncapped']['sign_starling']] + [100 * d['curves'][key][k]['sign_starling'] for k in caps]
        ax.plot(x, y, '-o', color=col, mfc='white', mec=col, mew=1.1, ms=4, lw=1.2, label=nm)
    ax.axvline(4, color=REF, lw=0.8, ls=':')
    ax.set_xticks(x)
    ax.set_xticklabels(['None'] + caps)
    ax.set_xlabel('Cap on each pair (kT)')
    ax.set_ylabel('STARLING sign right (%)')
    ax.set_ylim(0, 105)
    ax.legend(loc='lower right', handlelength=1.4, fontsize=5.8)
    letter(ax, 'a', dx=-0.22)
    grid(ax)
    ax = axs[1]
    ax.plot(np.arange(len(caps)), [d['curves']['all'][k]['md_capped_ratio_median'] for k in caps], '-o', color=MD_L, mfc='white',
            mew=1.1, ms=4, lw=1.2)
    ax.axhline(1, color=REF, lw=0.8, ls=':')
    ax.axvline(3, color=REF, lw=0.8, ls=':')
    ax.set_xticks(np.arange(len(caps)))
    ax.set_xticklabels(caps)
    ax.set_xlabel('Cap on each pair (kT)')
    ax.set_ylabel('Simulated response,\ncapped over uncapped (median)')
    letter(ax, 'b', dx=-0.3)
    grid(ax)
    ax = axs[2]
    A = sc['auc']
    rows = (('Sign flip, cap 0.5 kT', A['sign flip, cap 0.5 kT'][0], FIX_L), ('Sign flip, cap 1 kT', A['cap score: sign flip (binary)'][0], FIX_L),
            ('Sign flip, cap 2 kT', A['sign flip, cap 2 kT'][0], FIX_L), ('Crossing margin, cap 1 kT', A['cap score: crossing margin'][0], FIX_L))
    for i, (nm, v, col) in enumerate(rows):
        ax.plot([v], [i], 'o', mfc='white', mec=col, mew=1.3, ms=5.5, clip_on=False, zorder=5)
        if v < 0.9:
            ax.text(v + 0.012, i, f'{v:.3f}', ha='left', va='center', fontsize=5.8, color=col)
        else:
            ax.text(v - 0.012, i, f'{v:.3f}', ha='right', va='center', fontsize=5.8, color=col)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r[0] for r in rows], fontsize=6.0)
    ax.set_xlim(0.78, 1.0)
    ax.set_xlabel('AUC for a wrong sign\n(772 labeled regions)')
    letter(ax, 'c', dx=-1.15)
    grid(ax, 'x')
    save(fig, 'figS1')


def figS2(c, rel, prot, reg, sc):
    """Raw, capped and relaxed responses against the simulated response of the 772 labeled regions."""
    r1 = pd.read_csv(os.path.join(K, 'trust_relax', 'per_region_v2.csv'))[['name', 'relax']].rename(columns={'name': 'UniProt_ID'})
    L = c[c.md_sig].merge(r1, on='UniProt_ID')
    from scipy import stats as st
    fig, axs = plt.subplots(1, 3, figsize=(W, 2.5), sharex=True)
    fig.subplots_adjust(left=0.075, right=0.99, top=0.88, bottom=0.2, wspace=0.34)
    lim = (-1.3, 1.1)
    for ax, (ttl, col, fc, ec) in zip(axs, (('As generated', 'raw', ST, ST_L), ('Steric repulsion capped', 'cap', FIX, FIX_L),
                                            ('Relaxed in Mpipi-GG', 'relax', DEC, DEC_L))):
        v = L[col].to_numpy()
        ax.scatter(L.chi_md, np.clip(v, lim[0], lim[1]), s=7, facecolor='white', edgecolor=ec, lw=0.6, alpha=0.8, rasterized=True)
        ax.plot(lim, lim, color=REF, lw=0.9, ls='--')
        ax.axhline(0, color=REF, lw=0.6)
        ax.axvline(0, color=REF, lw=0.6)
        slope = st.theilslopes(v, L.chi_md)[0]
        out = int(((v < lim[0]) | (v > lim[1])).sum())
        ax.text(0.04, 0.95, f'Slope {slope:.2f}\nPearson {np.corrcoef(L.chi_md, v)[0, 1]:.2f}'.replace('-', '\u2212'),
                transform=ax.transAxes, va='top', fontsize=6.3, color=ec, fontweight='bold')
        if out:
            ax.text(0.97, 0.95, f'{out} region{"s" if out != 1 else ""}\nbeyond the axis', transform=ax.transAxes, ha='right',
                    va='top', fontsize=5.6, color=INK2)
        ax.set_xlim(-0.35, 0.8)
        ax.set_ylim(lim)
        ax.set_title(ttl)
        ax.set_xlabel('Simulated response (% per K)')
        grid(ax, 'both')
    axs[0].set_ylabel('STARLING response (% per K)')
    for a_, ch in zip(axs, 'abc'):
        letter(a_, ch, dx=-0.2)
    save(fig, 'figS2')


def figS3(c, rel, prot, reg, sc):
    """Cap against relaxation score, and two relaxation runs against each other."""
    from scipy import stats as st
    m = rel[['name', 'set', 'margin', 'margin_relax']].dropna()
    v1 = pd.read_csv(os.path.join(K, 'trust_relax', 'per_region_v1.csv'))[['name', 'relax']]
    v2 = pd.read_csv(os.path.join(K, 'trust_relax', 'per_region_v2.csv'))[['name', 'relax']]
    vv = v1.merge(v2, on='name', suffixes=('_1', '_2'))
    fig, axs = plt.subplots(1, 3, figsize=(W, 2.6))
    fig.subplots_adjust(left=0.07, right=0.985, top=0.88, bottom=0.2, wspace=0.36)
    lim = (-14, 16)
    ax = axs[0]
    h = m[m.set == 'heldout']
    ax.scatter(np.clip(h.margin, *lim), np.clip(h.margin_relax, *lim), s=6, facecolor='white', edgecolor=DEC_L, lw=0.5,
               alpha=0.8, rasterized=True)
    ax.plot(lim, lim, color=REF, lw=0.9, ls='--')
    bands(ax, *lim)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_title('Labeled held-out regions')
    ax.set_xlabel('Crossing margin, cap score')
    ax.set_ylabel('Crossing margin, relaxation score')
    letter(ax, 'a', dx=-0.22)
    grid(ax, 'both')
    ax = axs[1]
    p = m[m.set == 'proteome']
    hexb(ax, np.clip(p.margin, *lim), np.clip(p.margin_relax, *lim), lim)
    ax.plot(lim, lim, color=REF, lw=0.9, ls='--')
    bands(ax, *lim)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_title('Human regions')
    ax.set_xlabel('Crossing margin, cap score')
    letter(ax, 'b', dx=-0.2)
    ax = axs[2]
    l2 = (-0.2, 0.9)
    hexb(ax, np.clip(vv.relax_1, *l2), np.clip(vv.relax_2, *l2), l2, gridsize=36)
    ax.plot(l2, l2, color=REF, lw=0.9, ls='--')
    ax.text(0.04, 0.95, f'Pearson {np.corrcoef(vv.relax_1, vv.relax_2)[0, 1]:.2f}\nSlope {st.theilslopes(vv.relax_2, vv.relax_1)[0]:.2f}',
            transform=ax.transAxes, va='top', fontsize=6.3, color=INK)
    ax.set_xlim(l2)
    ax.set_ylim(l2)
    ax.set_title('Two relaxation runs')
    ax.set_xlabel('Relaxed response, first run (% per K)')
    ax.set_ylabel('Relaxed response, second run (% per K)')
    letter(ax, 'c', dx=-0.28)
    save(fig, 'figS3')


def figS4(c, rel, prot, reg, sc):
    """End-to-end distance and asphericity: ROC curves on the labeled regions and agreement with Rg margins."""
    O = os.path.join(K, 'trust_observables')
    h = pd.read_csv(os.path.join(O, 'heldout.csv'))
    pf = pd.read_csv(os.path.join(R, 'E1', 'profile_confirmatory', 'per_chain.csv'))
    h = h.merge(pf, left_on='name', right_on='UniProt_ID')
    pr = pd.read_csv(os.path.join(O, 'proteome.csv'))
    fig, axs = plt.subplots(1, 4, figsize=(W, 2.3))
    fig.subplots_adjust(left=0.07, right=0.99, top=0.88, bottom=0.2, wspace=0.55)
    for ax, k, nm, ch in ((axs[0], 'ree', 'End-to-end distance', 'a'), (axs[1], 'delta', 'Asphericity', 'b')):
        md, se = h[f'{k}_H_md'], h[f'{k}_H_md_se']
        L = h[md.abs() > 2 * se]
        y = (np.sign(L[f'{k}_raw']) != np.sign(L[f'{k}_H_md'])).to_numpy()
        for lab_, col, c_, yy, sc_ in (('Cap score', FIX_L, FIX_L, y, L[f'{k}_margin'].to_numpy()),):
            fpr, tpr = roc(yy, sc_)
            ax.plot(fpr, tpr, color=col, lw=1.5, label=f'{lab_} ({auc(yy, sc_):.3f})')
        Lr = L[np.isfinite(L[f'{k}_margin_relax'])]
        yr = (np.sign(Lr[f'{k}_raw']) != np.sign(Lr[f'{k}_H_md'])).to_numpy()
        fpr, tpr = roc(yr, Lr[f'{k}_margin_relax'].to_numpy())
        ax.plot(fpr, tpr, color=DEC_L, lw=1.3, label=f'Relaxation score ({auc(yr, Lr[f"{k}_margin_relax"].to_numpy()):.3f})')
        ax.plot([0, 1], [0, 1], color=REF, lw=0.8, ls=':')
        ax.set_title(nm)
        ax.set_xlabel('False positive rate')
        ax.legend(loc='lower right', handlelength=1.3, fontsize=5.8)
        if k == 'ree':
            ax.set_ylabel('True positive rate')
        letter(ax, ch, dx=-0.3 if k == 'ree' else -0.22)
        grid(ax, 'both')
    lim = (-14, 16)
    for ax, k, nm, ch in ((axs[2], 'ree', 'End-to-end distance', 'c'), (axs[3], 'delta', 'Asphericity', 'd')):
        hexb(ax, np.clip(pr.rg_margin, *lim), np.clip(pr[f'{k}_margin'], *lim), lim)
        ax.plot(lim, lim, color=REF, lw=0.9, ls='--')
        bands(ax, *lim)
        ax.set_xlim(lim)
        ax.set_ylim(lim)
        ax.set_title(nm)
        ax.set_xlabel('Margin, radius of gyration')
        ax.set_ylabel(f'Margin, {nm.lower()}')
        letter(ax, ch, dx=-0.3)
    save(fig, 'figS4')


def figS5(c, rel, prot, reg, sc):
    """Distribution of the crossing margin and label shares by region length."""
    p = prot.merge(rel[rel.set == 'proteome'][['name', 'label_relax']], on='name', how='left')
    p['lab_free'] = lab3(p.margin.to_numpy())
    p['lab_exact'] = p.label_relax.str.capitalize()
    fig, axs = plt.subplots(1, 2, figsize=(W, 2.45), gridspec_kw={'width_ratios': [1.1, 1]})
    fig.subplots_adjust(left=0.075, right=0.99, top=0.88, bottom=0.2, wspace=0.28)
    ax = axs[0]
    margin_hist(ax, rel[rel.set == 'heldout'].margin_relax, rel[rel.set == 'proteome'].margin_relax)
    ax.set_ylim(0, 22)
    ax.set_xlabel('Crossing margin, relaxation score (standard errors)')
    ax.legend(loc='upper left', handlelength=1.1)
    letter(ax, 'a', dx=-0.15)
    grid(ax)
    ax = axs[1]
    lb = [29, 50, 100, 200, 380]
    nm = ['30 to 50', '51 to 100', '101 to 200', '201 to 380']
    cut = pd.cut(p.n_residues, lb, labels=nm)
    x = np.arange(4)
    for lbl in ('Distrusted', 'Trusted'):
        for col, ls, mk in (('lab_free', '-', 'o'), ('lab_exact', '--', 's')):
            y = [100 * (p[cut == n_][col] == lbl).mean() for n_ in nm]
            ax.plot(x, y, ls=ls, marker=mk, color=LAB[lbl][1], mfc='white', mec=LAB[lbl][1], mew=1.1, ms=4.2, lw=1.1)
    ax.set_xticks(x)
    ax.set_xticklabels([f'{n_}\n{(cut == n_).sum():,}' for n_ in nm])
    ax.set_xlabel('Region length in residues (number of regions below)')
    ax.set_ylabel('Regions (%)')
    ax.set_ylim(-3, 100)
    ax.text(1.5, 74, 'Distrusted', color=LAB['Distrusted'][1], fontsize=6.4, ha='center', va='center')
    ax.text(1.5, 13, 'Trusted', color=LAB['Trusted'][1], fontsize=6.4, ha='center', va='center')
    ax.legend(**score_key(), loc='center right', bbox_to_anchor=(1.0, 0.48), fontsize=6.0)
    letter(ax, 'b', dx=-0.15)
    grid(ax)
    save(fig, 'figS5')


def figS6(c, rel, prot, reg, sc):
    """Residue-level effects on the crossing margin (ridge regression on the residue fractions and length)."""
    from sklearn.linear_model import Ridge
    from sklearn.preprocessing import StandardScaler
    F = pd.read_csv(os.path.join(K, 'trust_features', 'features.csv'))
    ex = rel[rel.set == 'proteome'][['name', 'margin_relax']]
    F = F.merge(ex, on='name', how='inner')
    cols = list('ACDEFGHIKLMNPQRSTVWY') + ['length']
    X = StandardScaler().fit_transform(F[cols])
    cf = Ridge(alpha=10.0).fit(X, F.margin).coef_
    ce = Ridge(alpha=10.0).fit(X, F.margin_relax).coef_
    order = np.argsort(cf)
    names = ['Length' if cols[i] == 'length' else cols[i] for i in order]
    fig, ax = plt.subplots(figsize=(W / 2 + 0.3, 3.6))
    fig.subplots_adjust(left=0.2, right=0.97, top=0.97, bottom=0.14)
    y = np.arange(len(order))
    ax.plot(cf[order], y, 'o', mfc='white', mec=FIX_L, mew=1.3, ms=5, label='Cap score')
    ax.plot(ce[order], y, 's', mfc='white', mec=DEC_L, mew=1.3, ms=4.6, label='Relaxation score')
    ax.axvline(0, color=REF, lw=0.9)
    ax.set_yticks(y)
    ax.set_yticklabels(names)
    ax.set_xlabel('Change of the crossing margin per standard\ndeviation of the residue fraction')
    ax.legend(loc='upper left', handlelength=1.0)
    grid(ax, 'x')
    save(fig, 'figS6')


def figS7(c, rel, prot, reg, sc):
    """Partial dependence of the predicted margin on Proline and aromatic content, and the cell counts of Figure 4b."""
    pdp = json.load(open(os.path.join(K, 'trust_features', 'partial_dependence.json')))
    fig = plt.figure(figsize=(W, 2.6))
    axs = [fig.add_axes(b_) for b_ in ([0.065, 0.2, 0.2, 0.68], [0.315, 0.2, 0.2, 0.68], [0.625, 0.2, 0.365, 0.68])]
    for k, (key, col, xl) in enumerate((('proline', ST_L, 'Proline content (%)'), ('aromatic', DEC_L, 'Aromatic content (%)'))):
        ax = axs[k]
        ax.axhspan(-2, 2, color=UNC, alpha=0.30, lw=0)
        ax.axhspan(2, 7.5, color=BAD, alpha=0.14, lw=0)
        ax.axhspan(-3.2, -2, color=FIX, alpha=0.18, lw=0)
        ax.plot(np.array(pdp[key]['x']) * 100, pdp[key]['margin'], color=col, lw=1.6)
        ax.set_xlabel(xl)
        ax.set_ylim(-3.2, 7.5)
        if k == 0:
            ax.set_ylabel('Predicted crossing margin')
            for y_, nm in ((6.9, 'Distrusted'), (0, 'Uncertain'), (-2.6, 'Trusted')):
                ax.text(0.96, y_, nm, transform=ax.get_yaxis_transform(), ha='right', va='center', fontsize=5.8, color=LAB[nm][1])
        else:
            ax.set_yticklabels([])
        letter(ax, 'ab'[k], dx=-0.28 if k == 0 else -0.12)
        grid(ax, 'both')
    share, cnt, xl, yl = composition_cells()
    cell_map(axs[2], cnt, cnt > 0, np.log10(np.maximum(cnt, 1)), CM_MD, 0, 3.6, '{:,.0f}', xl, yl)
    axs[2].set_title('Number of human regions')
    letter(axs[2], 'c', dx=-0.16)
    save(fig, 'figS7')


def figS8(c, rel, prot, reg, sc):
    """Relaxation diagnostics: chain dimensions kept, clashes removed, cost, and the first run's losses by length."""
    v1 = pd.read_csv(os.path.join(K, 'trust_relax', 'per_region_v1.csv'))
    v2 = pd.read_csv(os.path.join(K, 'trust_relax', 'per_region_v2.csv'))
    allr = pd.read_csv(os.path.join(P['project_root'], 'gaivi', 'GAIVI_TRUST', 'regions.tsv'), sep='\t', keep_default_na=False)
    g = prot[['name', 'clash_max_kT']].merge(v2[['name', 'relax_clash_max_kT', 'rg_ratio', 'rg_corr', 'seconds_lammps']], on='name')
    L = allr[['name', 'n_residues']].merge(v2[['name', 'seconds_lammps']], on='name')
    fig, axs = plt.subplots(1, 4, figsize=(W, 2.35))
    fig.subplots_adjust(left=0.07, right=0.99, top=0.88, bottom=0.22, wspace=0.52)
    ax = axs[0]
    bins = np.linspace(0.7, 1.1, 41)
    ax.hist(v1.rg_ratio.clip(0.7, 1.1), bins=bins, histtype='step', color=BAD_L, lw=1.3, label='First run')
    ax.hist(v2.rg_ratio.clip(0.7, 1.1), bins=bins, histtype='step', color=DEC_L, lw=1.3, label='Second run')
    ax.axvline(1, color=REF, lw=0.8, ls=':')
    ax.legend(loc='upper left', handlelength=1.2, fontsize=5.8)
    ax.set_xlabel('Radius of gyration, relaxed\nover raw (per region)')
    ax.set_ylabel('Regions')
    letter(ax, 'a', dx=-0.3)
    grid(ax)
    ax = axs[1]
    lim, ly = (0.05, 2000), (0.5, 30)
    hb = ax.hexbin(g.clash_max_kT.clip(*lim), g.relax_clash_max_kT.clip(*ly), gridsize=(26, 16), xscale='log', yscale='log',
                   extent=(np.log10(lim[0]), np.log10(lim[1]), np.log10(ly[0]), np.log10(ly[1])), cmap=CM_DEC, bins='log',
                   mincnt=1, linewidths=0.2, edgecolors='white')
    ax.plot(lim, lim, color=REF, lw=0.9, ls='--')
    ax.set_xlim(lim)
    ax.set_ylim(ly)
    ax.set_xlabel('Deepest clash, raw (kT)')
    ax.set_ylabel('Deepest clash, relaxed (kT)')
    letter(ax, 'b', dx=-0.3)
    ax = axs[2]
    lb = [29, 50, 100, 150, 200, 300, 380]
    nm = ['30-50', '51-100', '101-150', '151-200', '201-300', '301-380']
    cut = pd.cut(allr.n_residues, lb, labels=nm)
    got1 = allr.name.isin(v1.name)
    got2 = allr.name.isin(v2.name)
    ax.plot(range(len(nm)), [100 * (~got1[cut == n_]).mean() for n_ in nm], '-o', color=BAD_L, mfc='white', mew=1.1, ms=4.2, lw=1.1,
            label='First run')
    ax.plot(range(len(nm)), [100 * (~got2[cut == n_]).mean() for n_ in nm], '--s', color=DEC_L, mfc='white', mew=1.1, ms=4.2, lw=1.1,
            label='Second run')
    ax.set_xticks(range(len(nm)))
    ax.set_xticklabels(nm, rotation=40, ha='right')
    ax.set_xlabel('Region length (residues)')
    ax.set_ylabel('Regions lost (%)')
    ax.set_ylim(-3, 103)
    ax.legend(loc='upper left', handlelength=1.6, fontsize=5.8, borderaxespad=0.1)
    letter(ax, 'c', dx=-0.3)
    grid(ax)
    ax = axs[3]
    hb = ax.hexbin(L.n_residues, L.seconds_lammps.clip(1, 1000), gridsize=30, yscale='log', cmap=CM_DEC, bins='log', mincnt=1,
                   linewidths=0.2, edgecolors='white')
    ax.set_xlabel('Region length (residues)')
    ax.set_ylabel('Relaxation time per region (s)')
    letter(ax, 'd', dx=-0.3)
    save(fig, 'figS8')


def figS9(c, rel, prot, reg, sc):
    """Calibration of the relaxation score and label shares by degree of overlap with the ALBATROSS library."""
    h = rel[rel.set == 'heldout'].merge(c[['UniProt_ID', 'chi_md', 'md_sig']], left_on='name', right_on='UniProt_ID')
    h = h[h.md_sig].reset_index(drop=True)
    right = (np.sign(h.raw) == np.sign(h.chi_md)).to_numpy()
    fig, axs = plt.subplots(1, 2, figsize=(W, 2.6))
    fig.subplots_adjust(left=0.075, right=0.985, top=0.9, bottom=0.24, wspace=0.3)
    ax = axs[0]
    q = pd.qcut(h.margin_relax, 10, duplicates='drop')
    xs, ps, lo, hi = [], [], [], []
    for _, gq in h.groupby(q, observed=True):
        k = int((np.sign(gq.raw) == np.sign(gq.chi_md)).sum())
        l_, h_ = wilson(k, len(gq))
        xs.append(gq.margin_relax.median())
        ps.append(100 * k / len(gq))
        lo.append(100 * l_)
        hi.append(100 * h_)
    ax.axvspan(-14, -2, color=FIX, alpha=0.18, lw=0)
    ax.axvspan(-2, 2, color=UNC, alpha=0.30, lw=0)
    ax.axvspan(2, 16, color=BAD, alpha=0.14, lw=0)
    ax.errorbar(xs, ps, yerr=[np.clip(np.array(ps) - np.array(lo), 0, None), np.clip(np.array(hi) - np.array(ps), 0, None)],
                fmt='-o', color=DEC_L, lw=0.9, ms=3.5, mfc=DEC, mec=DEC_L, ecolor=DEC_L, capsize=1.5, elinewidth=0.7)
    ax.set_xlim(-14, 16)
    ax.set_ylim(-4, 122)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    for xm, nm in ((-8, 'Trusted'), (0, 'Uncertain'), (9, 'Distrusted')):
        ax.text(xm, 119, nm, ha='center', va='top', fontsize=6.2, color=LAB[nm][1], fontweight='bold')
    ax.set_xlabel('Crossing margin, relaxation score (deciles of labeled regions)')
    ax.set_ylabel('STARLING sign right (%)')
    letter(ax, 'a', dx=-0.16)
    grid(ax)
    ax = axs[1]
    levels = [('', 'None'), ('near_identity', 'Near identity'), ('contained', 'Contained'), ('exact', 'Exact')]
    r = reg[reg.duplicate_of == ''][['name', 'albatross']].merge(prot[['name', 'margin']], on='name')
    x = np.arange(len(levels))
    for lbl, col in (('Distrusted', 'D'), ('Trusted', 'T')):
        ys = []
        for key, _ in levels:
            gq = r[r.albatross == key]
            ys.append(100 * ((gq.margin > 2).mean() if col == 'D' else (gq.margin < -2).mean()))
        ax.plot(x, ys, 'o', color=LAB[lbl][1], mfc='white', mec=LAB[lbl][1], mew=1.3, ms=5.5)
        for xi, yv in zip(x, ys):
            ax.text(xi, yv + 5, f'{yv:.0f}%', ha='center', va='bottom', fontsize=5.8, color=LAB[lbl][1])
    ax.set_xticks(x)
    ax.set_xticklabels([f'{nm}\n{(r.albatross == key).sum():,}' for key, nm in levels])
    ax.set_xlabel('Overlap with the ALBATROSS library (number of regions below)')
    ax.set_ylabel('Regions (%)')
    ax.set_ylim(-3, 100)
    ax.set_xlim(-0.5, len(levels) - 0.5)
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([0], [0], marker='o', color='none', mfc='white', mec=LAB[k][1], mew=1.3, ms=5, label=k)
                       for k in ('Distrusted', 'Trusted')], loc='center right', handletextpad=0.1)
    letter(ax, 'b', dx=-0.16)
    grid(ax)
    save(fig, 'figS9')


def main():
    d = load()
    for f in (fig1, fig2, fig3, fig4, figS1, figS2, figS3, figS4, figS5, figS6, figS7, figS8, figS9):
        if len(sys.argv) == 1 or f.__name__ in sys.argv[1:]:
            f(*d)
            print(f.__name__, os.path.join(OUT, f'{f.__name__}.png'), flush=True)


if __name__ == '__main__':
    main()
