"""
fig_ismb.py — figures for the ISMB/ECCB 2027 paper (Bioinformatics two-column layout, full width 7.0 in).
  Fig. 1  ResponseNet and its output: schematic; predicted size curves for a charge-rich and an elastin-like chain;
          decomposition of the 300 K response into the fixed-solvent and solvation terms
  Fig. 2  Comparison with measured temperature series of held-out proteins: measured slope against the ``calibrated''
          and ``plain'' simulations, ResponseNet and the plain-label ResponseNet, split by readout
  Fig. 3  Accuracy and data-scarce regimes: predicted against simulated response (held-out kingdom); R^2 of all models
          with noise ceilings; transfer to a scarce force field; temperature extrapolation and few-shot calibration
  Fig. 4  Interpretation: attribution per residue type; fixed-solvent against solvation term per chain
Colours are the project's original hex codes; figfont recolours them to the state-light palette at save time.
    python fig_ismb.py [fig1 fig2 fig3 fig4]
Output: manuscript_ml/ISMB2027/latex/figures/fig{1..4}.{pdf,png}
"""
import os
import sys

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch  # noqa: E402

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.realpath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import figfont  # noqa: E402

BM = os.environ['BENDER_MT_ROOT']
D2 = f'{BM}/analysis/ml_stage2'
OUT = f'{BM}/manuscript_ml/ISMB2027/latex/figures'
CAL, RCH, GG, GG_LINE, RED = '#2E6FA3', '#6B4FA0', '#A9502A', '#A9502A', '#B5473A'
GREY, GREY2, DARK = '#9AA3AE', '#8A8F98', '#333333'
FF_COL = {'C': CAL, 'R': RCH, 'G': GG}
FF_NAME = {'C': 'CALVADOS-2', 'R': 'Mpipi-Recharged', 'G': 'Mpipi-GG'}
W = 7.0

plt.rcParams.update({'font.size': 7, 'axes.labelsize': 7, 'axes.titlesize': 7.5, 'xtick.labelsize': 6.5,
                     'ytick.labelsize': 6.5, 'legend.fontsize': 6.5, 'axes.linewidth': 0.6, 'xtick.major.width': 0.6,
                     'ytick.major.width': 0.6, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
                     'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
                     'savefig.dpi': 400, 'figure.dpi': 150})
figfont.apply()
# Arial draws chi like a Latin X, so chi comes from STIX upright through \mathcal (as nu uses STIX via \mathtt)
plt.rcParams['mathtext.cal'] = 'STIXGeneral'


def letter(ax, s, dx=-0.16, dy=1.04):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9, fontweight='bold', va='bottom', ha='left')


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    for ext in ('pdf', 'png'):
        fig.savefig(f'{OUT}/{name}.{ext}', bbox_inches='tight')
    plt.close(fig)
    print(f'{name} written')


def r2(y, p):
    y, p = np.asarray(y), np.asarray(p)
    return 1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2)


# ------------------------------------------------------------------ Fig. 1
def fig1():
    F1 = pd.read_csv(f'{D2}/fig1_data.csv')
    par = pd.read_csv(f'{BM}/analysis/heldout_temperature/capped_forcing/capped_model_params.csv').set_index('name')
    g_t, g_h = float(par.loc['calvados', 'gamma_tea']), float(par.loc['calvados', 'gamma_h'])
    examples = {'retro': 'Retro-nuclease (charge-rich)', 'mini4': 'Minielastin 4 (elastin-like)'}
    pred = {}
    for k in examples:
        f = F1[F1.set == k].sort_values('T')
        pred[k] = dict(lnRg=f.lnRg.values, chi=f.chi.values, hyd=f.hyd.iloc[0], tea=f.tea.iloc[0], T=f['T'].values)
    fig = plt.figure(figsize=(W, 5.0))
    gtop = fig.add_gridspec(2, 1, height_ratios=[0.78, 1.0], hspace=0.30)
    g1 = gtop[1].subgridspec(1, 3, width_ratios=[1.25, 1.0, 1.0], wspace=0.42)
    CLS = {**{a: '#CA534F' for a in 'DE'}, **{a: '#3E6FA4' for a in 'KR'}, **{a: '#E3A35B' for a in 'FWY'}}
    # a: from sequence to physically defined outputs
    ax = fig.add_subplot(gtop[0])
    ax.set_xlim(0, 30)
    ax.set_ylim(-0.6, 10)
    ax.axis('off')
    letter(ax, 'a', dx=-0.02, dy=0.98)

    def arrow(x0, y0, x1, y1, lw=0.8, rad=0.0):
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle='-|>', mutation_scale=7, lw=lw, color=DARK,
                                     connectionstyle=f'arc3,rad={rad}'))
    # sequence tiles (first residues of retro-nuclease)
    seq = 'QGSDANDESWINLKEKKAQAESKR'
    ax.text(3.35, 9.3, 'Sequence', ha='center', fontsize=7)
    for i, aa in enumerate(seq):
        r, c = divmod(i, 6)
        x, y = 0.7 + c * 1.1, 7.6 - r * 1.25
        fc = CLS.get(aa, '#E4E7EC')
        ax.add_patch(FancyBboxPatch((x, y), 0.9, 0.95, boxstyle='round,pad=0.02,rounding_size=0.18', fc=fc, ec='white', lw=0.6))
        ax.text(x + 0.45, y + 0.47, aa, ha='center', va='center', fontsize=5.6,
                color='white' if aa in CLS else DARK, fontweight='bold')
    ax.text(3.35, 2.15, '…', ha='center', fontsize=9, color=GREY2)
    # network: five stacked convolution blocks; the stretch of sequence one output reads widens toward the input
    nx0, nx1, xc = 8.7, 16.7, 12.7
    ys = [1.55 + k * 1.42 for k in range(5)]
    reach = [7.4, 3.9, 2.1, 1.15, 0.6]
    shades = ['#D6E4F2', '#B9D1EA', '#93B8DD', '#6A9BCC', '#3F7AB5']
    for k, (y, wv) in enumerate(zip(ys, reach)):
        ax.add_patch(FancyBboxPatch((nx0, y), nx1 - nx0, 0.9, boxstyle='round,pad=0.02,rounding_size=0.3',
                                    fc='#EEF2F6', ec='#D5DCE4', lw=0.5, zorder=2))
        ax.add_patch(FancyBboxPatch((xc - wv / 2, y + 0.12), wv, 0.66, boxstyle='round,pad=0.02,rounding_size=0.25',
                                    fc=shades[k], ec='none', zorder=3))
    ax.add_patch(plt.Polygon([(xc, ys[-1] + 1.25), (xc - reach[0] / 2, ys[0] + 0.45), (xc + reach[0] / 2, ys[0] + 0.45)],
                             closed=True, fc='#3F7AB5', ec='none', alpha=0.08, zorder=1))
    ax.add_patch(plt.Circle((xc, ys[-1] + 1.25), 0.2, fc='#3F7AB5', ec='white', lw=0.5, zorder=4))
    ax.text(xc, 9.3, 'ResponseNet', ha='center', fontsize=7)
    arrow(7.4, 4.6, 8.5, 2.3, rad=0.2)
    # pooled representation and force-field embedding
    vx = 18.6
    cols = ['#2E6FA4', '#6FA3D2', '#A8CBE8', '#E3A35B', '#C8792A', '#6FA3D2', '#2E6FA4', '#A8CBE8']
    for k, c in enumerate(cols):
        ax.add_patch(plt.Rectangle((vx, 3.0 + k * 0.62), 0.62, 0.55, fc=c, ec='white', lw=0.5))
    ax.text(vx + 0.31, 9.3, 'Pooled\nfeatures', ha='center', fontsize=6.3, va='center')
    arrow(xc + 0.35, ys[-1] + 1.25, vx - 0.15, 7.4, rad=-0.2)
    for k, (lab, c) in enumerate((('CALVADOS-2', CAL), ('Mpipi-Recharged', RCH), ('Mpipi-GG', GG))):
        ax.add_patch(FancyBboxPatch((17.75, 0.0 + k * 0.82), 3.3, 0.62, boxstyle='round,pad=0.02,rounding_size=0.25',
                                    fc=c, ec='white', lw=0.5, alpha=0.9))
        ax.text(19.4, 0.31 + k * 0.82, lab, ha='center', va='center', fontsize=4.9, color='white' if k < 2 else DARK)
    ax.text(19.4, -0.55, 'Force field', ha='center', fontsize=5.6)
    arrow(vx + 0.31, 2.4, vx + 0.31, 2.9)
    # outputs: size curve with its tangent, then three physical terms that sum to the response
    ins = ax.inset_axes([21.1, 4.6, 3.05, 4.1], transform=ax.transData)
    p = pred['retro']
    Tf = np.linspace(278, 320, 60)
    tau = (Tf - 300) / 20
    tt = (p['T'] - 300) / 20
    cfit = np.polyfit(tt, p['lnRg'], 2)
    yv = 100 * (np.polyval(cfit, tau) - np.polyval(cfit, 0))
    ins.plot(Tf, yv, color=CAL, lw=1.6)
    sl = 5 * cfit[1]
    ins.plot([288, 312], [sl * (288 - 300), sl * (312 - 300)], color='#B5473A', lw=1.0, ls='--')
    ins.scatter([300], [0], s=10, color='#B5473A', zorder=3)
    ins.text(300.5, -0.5, '$\\mathcal{\\chi}$ = slope', fontsize=5.6, color='#B5473A', va='top')
    ins.set_xticks([280, 320])
    ins.set_xticklabels(['280 K', '320 K'])
    ins.set_yticks([])
    ins.tick_params(labelsize=5.2, length=1.5, pad=1)
    ins.set_ylabel('Size', fontsize=5.4, labelpad=1)
    ins.set_title('Size curve', fontsize=6.3, pad=2)
    for sp in ('top', 'right'):
        ins.spines[sp].set_visible(False)
    arrow(vx + 0.75, 6.8, 20.55, 6.8)
    px0, pw = 25.3, 4.65
    pills = [('$\\mathcal{\\chi}$', 'Fixed solvent', '#DCE8F4', '#3F7AB5', 7.45),
             ('C$_\\mathrm{hyd}$', 'Charged groups', '#F6DEDB', '#CA534F', 5.95),
             ('C$_\\mathrm{TEA}$', 'Transfer free energy', '#FBEBD5', '#D9963F', 4.45)]
    for sym, lab, fc, ec, y in pills:
        ax.add_patch(FancyBboxPatch((px0, y), pw, 1.0, boxstyle='round,pad=0.03,rounding_size=0.45',
                                    fc=fc, ec=ec, lw=0.7, zorder=3))
        ax.text(px0 + 0.3, y + 0.5, sym, ha='left', va='center', fontsize=7.6 if 'chi' in sym else 6.4, color=DARK, zorder=4)
        ax.text(px0 + 1.4, y + 0.5, lab, ha='left', va='center', fontsize=4.5, color=DARK, zorder=4)
    ax.text(px0 + pw / 2, 9.3, 'Physical terms', ha='center', fontsize=6.3)
    arrow(24.25, 7.95, px0 - 0.1, 7.95)
    ax.plot([vx + 0.75, 24.75, 24.75], [3.3, 3.3, 6.45], color=DARK, lw=0.8, solid_joinstyle='round')
    arrow(24.75, 4.95, px0 - 0.1, 4.95)
    arrow(24.75, 6.45, px0 - 0.1, 6.45)
    # response banner
    ax.add_patch(FancyBboxPatch((21.3, 0.15), 8.55, 1.6, boxstyle='round,pad=0.05,rounding_size=0.5', fc='#F7F4EE', ec='#C8C2B4', lw=0.6))
    ax.text(25.58, 0.95, 'Response  s = $\\mathcal{\\chi}$ + γ$_\\mathrm{TEA}$C$_\\mathrm{TEA}$ + γ$_\\mathrm{h}$C$_\\mathrm{hyd}$', ha='center', va='center', fontsize=6.3)
    arrow(px0 + pw / 2, 4.3, px0 + pw / 2, 1.85)
    # b: typical conformers of the calibrated ensembles (ChimeraX renders, one scale for all)
    import json
    from matplotlib.colors import LinearSegmentedColormap
    rdir = f'{OUT}/renders'
    meta = json.load(open(f'{rdir}/meta.json'))
    gb = g1[0].subgridspec(2, 2, hspace=0.18, wspace=0.0)
    cells = [('retro', 278, 0, 0), ('retro', 338, 0, 1), ('mini4', 288, 1, 0), ('mini4', 313, 1, 1)]
    for key, T, r, c in cells:
        axr = fig.add_subplot(gb[r, c])
        im = plt.imread(f'{rdir}/{key}_{T}K_0.png')
        axr.imshow(im)
        axr.axis('off')
        rg = meta[f'{key}_{T}K']['rg_calibrated_mean_nm']
        axr.text(0.5, -0.02, f'{T} K, Rg {rg:.1f} nm', transform=axr.transAxes, ha='center', va='top', fontsize=5.6)
        if c == 0:
            axr.text(-0.03, 0.5, 'Retro-nuclease' if key == 'retro' else 'Minielastin 4', transform=axr.transAxes,
                     rotation=90, ha='right', va='center', fontsize=6.0)
        if r == 0 and c == 0:
            letter(axr, 'b', dx=-0.3, dy=1.24)
            axr.text(-0.12, 1.26, 'Typical conformers', transform=axr.transAxes, fontsize=7.5, va='bottom')
            # temperature gradient bar over the two columns
            gax = axr.inset_axes([0.1, 1.04, 1.8, 0.07])
            gax.imshow(np.linspace(0, 1, 256)[None, :], aspect='auto',
                       cmap=LinearSegmentedColormap.from_list('t', ['#3E6FA4', '#F2F2F2', '#CA534F']))
            gax.set_xticks([])
            gax.set_yticks([])
            for sp in gax.spines.values():
                sp.set_visible(False)
            gax.text(-0.02, 0.5, 'Cold', transform=gax.transAxes, ha='right', va='center', fontsize=5.4, color='#3E6FA4')
            gax.text(1.02, 0.5, 'Hot', transform=gax.transAxes, ha='left', va='center', fontsize=5.4, color='#CA534F')
    from matplotlib.lines import Line2D
    keyh = [Line2D([], [], marker='o', ls='', ms=3.6, mfc=col, mec=DARK, mew=0.3, label=lab)
            for lab, col in (('Acidic', '#CA534F'), ('Basic', '#3E6FA4'), ('Aromatic', '#E3A35B'), ('Other', '#8E97A4'))]
    fig.legend(handles=keyh, loc='lower left', bbox_to_anchor=(0.075, -0.005), ncol=4, fontsize=5.6, handletextpad=0.15, columnspacing=0.6)
    # c: size curves, fixed solvent and with solvation added at its 300 K slope
    ax = fig.add_subplot(g1[1])
    letter(ax, 'c')
    T5 = pred['retro']['T']
    for k, col, mk in (('retro', CAL, 'o'), ('mini4', GREY2, 's')):
        p = pred[k]
        plain = 100 * (p['lnRg'] - p['lnRg'][2])
        solv = g_h * p['hyd'] + g_t * p['tea']
        ax.plot(T5, plain, ls='--', lw=0.9, color=col, alpha=0.8)
        ax.plot(T5, plain + solv * (T5 - 300), marker=mk, ms=3.0, lw=1.4, color=col, label=examples[k].split(' (')[0])
    ax.axhline(0, color=GREY, lw=0.5, ls=':')
    ax.set_xlabel('Temperature (K)')
    ax.set_ylabel('Change in size from 300 K (%)')
    ax.legend(loc='lower left', handlelength=1.5)
    ax.text(0.97, 0.97, 'Dashed: fixed solvent\nSolid: with solvation', transform=ax.transAxes, ha='right', va='top', fontsize=5.6)
    ax.set_title('Predicted size curves', loc='left')
    # d: decomposition bars
    ax = fig.add_subplot(g1[2])
    letter(ax, 'd')
    labels = ['Fixed solvent', 'Charged groups', 'TEA', 'Total']
    xs = np.arange(4)
    wbar = 0.36
    for j, (k, col, hatch) in enumerate((('retro', CAL, None), ('mini4', GREY2, None))):
        p = pred[k]
        v = [p['chi'][2], g_h * p['hyd'], g_t * p['tea'], p['chi'][2] + g_h * p['hyd'] + g_t * p['tea']]
        ax.bar(xs + (j - 0.5) * wbar, v, width=wbar * 0.92, color=col, edgecolor=DARK, lw=0.4, hatch=hatch,
               label=examples[k].split(' (')[0])
    ax.axhline(0, color=DARK, lw=0.5)
    ax.set_xticks(xs)
    ax.set_xticklabels(labels, fontsize=5.8, rotation=35, ha='right')
    ax.set_ylabel('Contribution at 300 K (% per K)')
    ax.set_title('Decomposition at 300 K', loc='left')
    save(fig, 'fig1')


# ------------------------------------------------------------------ Fig. 2
def fig2():
    E = pd.read_csv(f'{D2}/benchmarks/experiment_table.csv')
    E = E[E.ff == 'C'].copy()

    def kind(s):
        s = s.lower()
        return 'size' if ('smfret' in s or 'saxs' in s or '(rg)' in s) else 'hydro'
    E['readout'] = E.series.map(kind)
    nice = {'p53GLY (Rh)': 'p53 Gly-rich', 'p53MET (Rh)': 'p53 Met-rich', 'p53ILE (Rh)': 'p53 Ile-rich',
            'hst5SAXS (Rg)': 'Histatin 5', 'hst5NMR (Rh)': 'Histatin 5', 'tau (Rg)': 'Tau', 'hef (Rg)': 'Hef IDR',
            'cytr (Rh)': 'CytR', 'retro (DLS Rh 5-65 C)': 'Retro-nuclease', 'retro (SV AUC Rh 4-37 C)': 'Retro-nuclease, 4-37 °C',
            'elp (SV AUC f/f0 5-35 C)': 'ELP', 'yfh1a (smFRET segment Rg 1-59 C)': 'Yfh1 16/120',
            'yfh1a (smFRET segment Rg 1-47 C)': 'Yfh1 16/120, 1-47 °C', 'yfh1b (smFRET segment Rg 1-59 C)': 'Yfh1 47/120',
            'yfh1b (smFRET segment Rg 1-47 C)': 'Yfh1 47/120, 1-47 °C', 'ctl9 (SAXS DSE Rg 5-60 C)': 'CTL9 unfolded state',
            'mini4 (PFG NMR Rh 15-40 C)': 'Minielastin 4', 'mini1 (PFG NMR Rh 15-40 C)': 'Minielastin 1',
            'mini3 (PFG NMR Rh 15-40 C)': 'Minielastin 3', 'mod24 (PFG NMR Rh 15-40 C)': "Module 24'"}
    E = E[~E.series.str.contains('1-47 C')]          # keep one window per Yfh1 construct in the figure
    E['label'] = E.series.map(nice)
    fig, axes = plt.subplots(1, 2, figsize=(W, 2.9), gridspec_kw={'width_ratios': [8, 12], 'wspace': 0.08}, sharey=True)
    for ax, (rd, title) in zip(axes, (('size', 'Direct size (SAXS Rg, smFRET)'), ('hydro', 'Hydrodynamic radius (DLS, PFG NMR, AUC)'))):
        e = E[E.readout == rd].assign(_el=lambda d: d['class'] == 'elastin-like').sort_values(['_el', 'measured']).reset_index(drop=True)
        x = np.arange(len(e))
        ax.axhline(0, color=DARK, lw=0.5)
        ax.axhline(-0.35, color=GREY, lw=0.6, ls='--')
        ax.errorbar(x, e.measured, yerr=2 * e.measured_se.fillna(0), fmt='o', ms=4.2, color=DARK, mfc='white', mew=0.9,
                    elinewidth=0.7, capsize=1.5, label='Measured (± 2 SE)', zorder=5)
        ax.scatter(x - 0.18, e['calibrated simulations'], marker='D', s=13, color=CAL, edgecolor=DARK, lw=0.3,
                   label='Calibrated simulations', zorder=4)
        ax.scatter(x + 0.18, e['ResponseNet'], marker='^', s=15, color='#8F5E14', edgecolor=DARK, lw=0.3,
                   label='ResponseNet', zorder=4)
        ax.scatter(x, e['plain simulations'], marker='x', s=13, color=RED, lw=0.9, label='Plain simulations', zorder=3)
        ax.scatter(x, e['plain ResponseNet'], marker='+', s=16, color=RED, lw=0.9, label='Plain-label ResponseNet', zorder=3)
        ax.set_xticks(x)
        ax.set_xticklabels(e.label, rotation=55, ha='right', fontsize=6)
        ax.set_title(title, loc='left')
        for i, c in enumerate(e['class']):
            if c == 'elastin-like':
                ax.axvspan(i - 0.45, i + 0.45, color='#F7F4EE', zorder=0)
    axes[0].set_ylabel('Temperature response (% per K)')
    axes[0].text(0.02, 0.03, 'Constant −0.35', transform=axes[0].transAxes, fontsize=5.8, color=GREY2)
    axes[1].text(0.995, 0.03, 'Shaded: elastin-like chains', transform=axes[1].transAxes, fontsize=5.8, ha='right', color=GREY2)
    h, lab = axes[0].get_legend_handles_labels()
    order = [lab.index(x) for x in ('Measured (± 2 SE)', 'Calibrated simulations', 'ResponseNet', 'Plain simulations', 'Plain-label ResponseNet')]
    h, lab = [h[i] for i in order], [lab[i] for i in order]
    fig.legend(h, lab, loc='upper center', ncol=5, bbox_to_anchor=(0.5, 1.05), handletextpad=0.3, columnspacing=1.2)
    letter(axes[0], 'a', dx=-0.2)
    letter(axes[1], 'b', dx=-0.05)
    save(fig, 'fig2')


# ------------------------------------------------------------------ Fig. 3
def fig3():
    S = pd.read_csv(f'{D2}/gaivi_summary/settings.csv')
    Lg = pd.read_csv(f'{D2}/gaivi_summary/long.csv')
    s1 = pd.read_csv(f'{BM}/analysis/ml_stage1/cv_metrics.csv')
    esm = pd.read_csv(f'{D2}/esm/esm_scores.csv')
    bh = pd.read_csv(f'{D2}/benchmarks/viral_holdout.csv')

    def sv(setting, ff, target='total'):
        r = S[(S.setting == setting) & (S.ff == ff) & (S.target == target)].iloc[0]
        return r['mean'], r['sem']
    fig = plt.figure(figsize=(W, 4.3))
    gs = fig.add_gridspec(2, 3, hspace=0.62, wspace=0.42)
    # a: predicted vs simulated, viral holdout, CALVADOS-2 (mean of 5 seeds)
    ax = fig.add_subplot(gs[0, 0])
    letter(ax, 'a')
    P = []
    for s in range(5):
        q = pd.read_csv(f'{D2}/runs_gaivi/core_tie_s{s}/preds_fold_0.csv')
        P.append(q[q.ff == 'C'].set_index('id')[['total_true', 'total_pred']])
    Pm = pd.concat(P).groupby(level=0).mean()
    ax.scatter(Pm.total_true, Pm.total_pred, s=3, color=CAL, alpha=0.45, lw=0, rasterized=True)
    lim = [min(Pm.total_true.min(), Pm.total_pred.min()) - 0.05, max(Pm.total_true.max(), Pm.total_pred.max()) + 0.05]
    ax.plot(lim, lim, color=DARK, lw=0.6, ls=':')
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel('Simulated response (% per K)')
    ax.set_ylabel('Predicted response (% per K)')
    ax.set_title('Viral IDRs, CALVADOS-2', loc='left')
    ax.text(0.04, 0.84, f'Mean of 5 models\nR² = {r2(Pm.total_true, Pm.total_pred):.2f}, n = {len(Pm)}', transform=ax.transAxes, fontsize=6.0)
    # b: R2 by model
    ax = fig.add_subplot(gs[0, 1:])
    letter(ax, 'b', dx=-0.07)
    models = ['ResponseNet', 'Boosted trees', 'Quadratic ridge', 'IDP-ESM2-150M', 'Charge and length rule']
    vals = {}
    for ff, lab in (('C', 'CALVADOS-2'), ('R', 'Mpipi-Recharged')):
        vals[('ResponseNet', ff, 'cv')] = sv('cv_core_tie', ff)[0]
        vals[('ResponseNet', ff, 'viral')] = sv('core_tie', ff)[0]
        for lname, mname in (('gbt', 'Boosted trees'), ('ridge', 'Quadratic ridge')):
            q = s1[(s1.model == lab) & (s1.learner == lname) & (s1.target == 'total')]
            vals[(mname, ff, 'cv')] = q[q.route == 'direct'].R2.iloc[0]
            vals[(mname, ff, 'viral')] = q[q.route == 'direct, viral holdout'].R2.iloc[0]
        e = esm[(esm.embedding == 'IDP-ESM2-150M') & (esm.ff == ff) & (esm.learner == 'gbt') & (esm.route == 'direct')]
        vals[('IDP-ESM2-150M', ff, 'cv')] = e[e.split == 'homology CV'].R2_total.iloc[0]
        vals[('IDP-ESM2-150M', ff, 'viral')] = e[e.split == 'viral holdout'].R2_total.iloc[0]
        vals[('Charge and length rule', ff, 'viral')] = bh[(bh.model == 'charge and length rule') & (bh.ff == lab)].R2.iloc[0]
    ceil = {('C', 'cv'): 0.964, ('C', 'viral'): 0.940, ('R', 'cv'): 0.942, ('R', 'viral'): 0.901}
    groups = [('C', 'cv'), ('C', 'viral'), ('R', 'cv'), ('R', 'viral')]
    gname = ['CALVADOS-2\nhomology CV', 'CALVADOS-2\nviral holdout', 'Mpipi-Recharged\nhomology CV', 'Mpipi-Recharged\nviral holdout']
    cols = [CAL, GREY2, '#C8C2B4', '#C9A86A', '#E2DCCF']
    bw = 0.16
    for gi, (ff, sp) in enumerate(groups):
        for mi, m in enumerate(models):
            v = vals.get((m, ff, sp))
            if v is None:
                continue
            x = gi + (mi - 2) * bw
            ax.bar(x, v, width=bw * 0.9, color=cols[mi], edgecolor=DARK, lw=0.35, label=m if gi == 1 else None)
        ax.plot([gi - 0.45, gi + 0.45], [ceil[(ff, sp)]] * 2, color=DARK, lw=0.8, ls='--',
                label='Noise ceiling' if gi == 0 else None)
    ax.set_xticks(range(4))
    ax.set_xticklabels(gname, fontsize=6)
    ax.set_ylim(0, 1.0)
    ax.set_ylabel('R² of total response')
    ax.legend(ncol=3, loc='lower center', bbox_to_anchor=(0.5, 1.0), handlelength=1.2, columnspacing=1.0)
    # c: transfer to a scarce force field
    ax = fig.add_subplot(gs[1, 0])
    letter(ax, 'c')
    fr = [0.1, 0.2, 1.0]
    joint = [sv('transfer_R0.1_joint', 'R')[0], sv('transfer_R0.2_joint', 'R')[0], sv('core_tie', 'R')[0]]
    solo = [sv('transfer_R0.1_solo', 'R')[0], sv('transfer_R0.2_solo', 'R')[0], None]
    joint_e = [sv('transfer_R0.1_joint', 'R')[1], sv('transfer_R0.2_joint', 'R')[1], sv('core_tie', 'R')[1]]
    solo_e = [sv('transfer_R0.1_solo', 'R')[1], sv('transfer_R0.2_solo', 'R')[1], None]
    ax.errorbar(fr, joint, yerr=joint_e, marker='o', ms=3.5, lw=1.3, color=RCH, capsize=1.5, label='Joint with C2 and GG')
    ax.errorbar(fr[:2], solo[:2], yerr=solo_e[:2], marker='s', ms=3.5, lw=1.3, color=GREY2, ls='--', capsize=1.5,
                label='Mpipi-Recharged alone')
    ax.set_xscale('log')
    ax.set_xticks(fr)
    ax.set_xticklabels(['10%', '20%', '100%'])
    ax.set_xlabel('Mpipi-Recharged training clusters')
    ax.set_ylabel('R² of total response')
    ax.set_title('Transfer to a scarce force field', loc='left')
    ax.legend(loc='lower right', handlelength=1.6)
    # d: temperature extrapolation and scarce-data chi (paired seeds)
    ax = fig.add_subplot(gs[1, 1])
    letter(ax, 'd')
    items = [('ht_extrap', 'C', 'chi278', 'C2, 278 K'), ('ht_extrap', 'C', 'chi320', 'C2, 320 K'),
             ('ht_extrap', 'G', 'chi320', 'GG, 320 K'), ('budget0.03', 'G', 'chi288', 'GG 3%, 288 K'),
             ('budget0.1', 'G', 'chi310', 'GG 10%, 310 K')]
    W_ = Lg.pivot_table(index=['setting', 'ff', 'target'], columns='seed', values='R2')
    for i, (st, ff, t, lab) in enumerate(items):
        d = W_.loc[(f'{st}_tie', ff, t)] - W_.loc[(f'{st}_free', ff, t)]
        ax.scatter(np.full(len(d), i) + np.linspace(-0.12, 0.12, len(d)), d, s=8, color=FF_COL[ff], edgecolor=DARK, lw=0.3)
        ax.plot([i - 0.25, i + 0.25], [d.mean()] * 2, color=DARK, lw=1.0)
    ax.axhline(0, color=GREY, lw=0.6, ls=':')
    ax.set_xticks(range(len(items)))
    ax.set_xticklabels([it[3] for it in items], rotation=40, ha='right', fontsize=6)
    ax.set_ylabel('R² of $\\mathcal{\\chi}$, tied minus free')
    ax.set_title('Missing temperature labels', loc='left')
    # e: few-shot calibration of an unseen force field
    ax = fig.add_subplot(gs[1, 2])
    letter(ax, 'e')
    rng = np.random.default_rng(0)
    ks = [5, 10, 20, 50, 100]
    res = {k: [] for k in ks}
    for s in range(5):
        p = pd.read_csv(f'{D2}/runs_gaivi/gg_out_strict_s{s}/preds_fold_0.csv')
        p = p[(p.ff == 'G') & p.total_true.notna()].reset_index(drop=True)
        X = np.c_[np.ones(len(p)), p.chi300_pred, p.hyd_pred, p.tea_pred]
        y = p.total_true.values
        for k in ks:
            for _ in range(50):
                idx = rng.choice(len(p), k, replace=False)
                rest = np.setdiff1d(np.arange(len(p)), idx)
                lamI = 1e-2 * np.eye(4)
                lamI[0, 0] = 0
                b = np.linalg.solve(X[idx].T @ X[idx] + lamI * k, X[idx].T @ y[idx])
                res[k].append(r2(y[rest], X[rest] @ b))
    med = [np.median(res[k]) for k in ks]
    q1 = [np.percentile(res[k], 25) for k in ks]
    q3 = [np.percentile(res[k], 75) for k in ks]
    ax.fill_between(ks, q1, q3, color='#E2F0E1', lw=0)
    ax.plot(ks, med, marker='o', ms=3.2, lw=1.3, color=GG_LINE)
    ax.axhline(sv('gg_v2_core', 'G')[0], color=DARK, lw=0.7, ls='--')
    ax.text(5.5, sv('gg_v2_core', 'G')[0] + 0.03, 'Trained on all GG chains', fontsize=5.8)
    ax.set_xscale('log')
    ax.set_xticks(ks)
    ax.set_xticklabels([str(k) for k in ks])
    ax.set_ylim(0, 1.0)
    ax.set_xlabel('Labeled Mpipi-GG chains')
    ax.set_ylabel('R² of Mpipi-GG total')
    ax.set_title('Few-shot calibration', loc='left')
    save(fig, 'fig3')


# ------------------------------------------------------------------ Fig. 4
def fig4():
    R = pd.read_csv(f'{D2}/interpret/residue_attr.csv')
    Dc = pd.read_csv(f'{D2}/interpret/decomposition.csv')
    X = pd.read_csv(f'{D2}/descriptors.csv').set_index('id')
    order = list('DERKHNQSTGPAVILMCFYW')
    fig = plt.figure(figsize=(W, 4.4))
    gall = fig.add_gridspec(2, 1, height_ratios=[1.0, 0.62], hspace=0.62)
    gs = gall[0].subgridspec(1, 2, width_ratios=[1.0, 1.1], wspace=0.42)
    ax = fig.add_subplot(gs[0])
    letter(ax, 'a', dx=-0.12)
    cols = [('C', 'chi'), ('C', 'hyd'), ('R', 'chi'), ('R', 'hyd')]
    M_ = np.array([[R[(R.ff == ff) & (R['head'] == h) & (R.aa == a)].mean_per_residue.iloc[0] * 1000 for (ff, h) in cols]
                   for a in order])
    Mn = M_ / np.abs(M_).max(axis=0, keepdims=True)          # each term scaled to its own largest attribution
    im = ax.imshow(Mn.T, cmap='RdBu_r', vmin=-1, vmax=1, aspect='auto')
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, fontsize=6.3)
    ax.set_yticks(range(4))
    ax.set_yticklabels(['C2 fixed-solvent', 'C2 solvation', 'MR fixed-solvent', 'MR solvation'], fontsize=6.3)
    for sp in ax.spines.values():
        sp.set_visible(False)
    cb = fig.colorbar(im, ax=ax, orientation='horizontal', fraction=0.06, pad=0.14, aspect=35)
    cb.set_label('Attribution per residue, scaled to the largest in each term (compaction ← → expansion)', fontsize=5.8)
    cb.ax.tick_params(labelsize=5.8)
    ax.set_title('Which residues drive each term (held-out chains)', loc='left')
    ax = fig.add_subplot(gs[1])
    letter(ax, 'b', dx=-0.12)
    d = Dc[Dc.ff == 'C'].join(X[['FCR']], on='id')
    sc = ax.scatter(d.chain_true, d.solv_true, c=d.FCR, cmap='Blues', s=3, lw=0, vmin=0, vmax=0.5, rasterized=True)
    ex = d[d.class_true == 'chain-driven']
    ax.scatter(ex.chain_true, ex.solv_true, s=9, facecolor='none', edgecolor='#8F5E14', lw=0.6, label=f'Expanding chains (n = {len(ex)})')
    lim = max(d.chain_true.abs().max(), d.solv_true.abs().max())
    xx = np.linspace(0, d.chain_true.max(), 10)
    ax.plot(xx, -xx, color=DARK, lw=0.6, ls='--')
    ax.text(0.98, 0.95, 'Total = 0', transform=ax.transAxes, fontsize=5.8, ha='right', va='top')
    ax.axhline(0, color=GREY, lw=0.4)
    ax.axvline(0, color=GREY, lw=0.4)
    ax.set_xlabel('Fixed-solvent term $\\mathcal{\\chi}$ (% per K)')
    ax.set_ylabel('Solvation terms (% per K)')
    ax.legend(loc='lower left', handletextpad=0.3, bbox_to_anchor=(0.0, 0.0), fontsize=6)
    cb = fig.colorbar(sc, ax=ax, fraction=0.04, pad=0.02)
    cb.set_label('Fraction of charged residues', fontsize=6)
    cb.ax.tick_params(labelsize=5.8)
    ax.set_title('CALVADOS-2, all chains', loc='left')
    # c: attributions on a typical retro-nuclease conformer (ChimeraX), fixed-solvent and solvation terms
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.cm import ScalarMappable
    rdir = f'{OUT}/renders'
    gc = gall[1].subgridspec(1, 2, wspace=0.0)
    for i, (term, lab) in enumerate((('fixed', 'Fixed-solvent term'), ('solv', 'Solvation terms'))):
        axr = fig.add_subplot(gc[i])
        im = plt.imread(f'{rdir}/retro_attr_{term}.png')
        ys, xs = np.where(im[..., 3] > 0.02)              # crop to the chain, with a small margin
        pad = 12
        axr.imshow(im[max(0, ys.min() - pad):ys.max() + pad, max(0, xs.min() - pad):xs.max() + pad])
        axr.axis('off')
        axr.text(0.5, 1.0, lab, transform=axr.transAxes, ha='center', va='bottom', fontsize=6.8)
        if i == 0:
            letter(axr, 'c', dx=-0.02, dy=1.0)
            axr.text(0.06, 1.13, 'Attributions on a typical retro-nuclease conformer', transform=axr.transAxes,
                     ha='left', va='bottom', fontsize=7.5)
    cm = LinearSegmentedColormap.from_list('attr', ['#2E6FA4', '#FFFFFF', '#CA534F'])
    cax = fig.add_axes([0.40, 0.035, 0.22, 0.011])
    cb = fig.colorbar(ScalarMappable(cmap=cm), cax=cax, orientation='horizontal', ticks=[0, 0.5, 1])
    cb.ax.set_xticklabels(['Compaction', '0', 'Expansion'], fontsize=6)
    cb.outline.set_linewidth(0.4)
    save(fig, 'fig4')


if __name__ == '__main__':
    todo = sys.argv[1:] or ['fig1', 'fig2', 'fig3', 'fig4']
    for f in todo:
        globals()[f]()
