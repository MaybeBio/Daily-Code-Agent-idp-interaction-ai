#!/usr/bin/env python3
"""19_generate_figures.py — figures drawn from the result tables of this folder
=============================================================================
Draws eleven figures of the paper in one style. The four disorder classes are colored
Mostly Ordered = blue #3465A4, Partially = violet #8E5FBF, Moderately = pink #E28FC4, Highly = red #CC2A2A.

  function                  file in figures/           figure of the paper
  fig_disorder_overview     disorder_overview.png      Figure 1
  fig_disorder_histogram    disorder_histogram.png     Figure 3
  fig_ch_cdf_plot           CH_CDF_plot.png            Figure 4
  fig_ridao_vs_d2p2         RIDAO_vs_D2P2.png          Figure 5
  fig_disorder_extremes     disorder_extremes.png      Figure 6
  fig_pllps_distribution    pLLPS_distribution.png     Figure 11
  fig_pllps_vs_disorder     pLLPS_vs_disorder.png      Figure 12
  fig_network_degree        network_degree.png         Figure 13
  fig_enrichment_dotplot    enrichment_dotplot.png     Figure 14
  fig_disorder_vs_ibaq      disorder_vs_iBAQ.png       Figure S1
  fig_quadrant_llps         quadrant_LLPS.png          Figure S3

FuzDrop scores: PTMA (0.995) and MARCKSL1 (0.997) were scored after one glycine was appended; TMSB4X and TMSB10
have no score. This gives 258 scored highly disordered proteins: 220 predicted drivers and 38 non-drivers.

Run from inside 01_protein_table/:   python3 19_generate_figures.py
Inputs:
  tables_results/master_integration_table.tsv
  extremes_annotated.csv
  string_results/string_enrichment_significant.tsv
Output:  figures/ at 300 dpi. 02_analyses/scripts/28_export_figures.py writes the same figures at 600 dpi under the
         figure numbers of the paper.

Drawn elsewhere: Figure 10 (AFflecto ensembles) by 18_analyze_afflecto.py; Figures 7 and 8 (AlphaFold models), Figure 15,
Figure S2 and Figure S6 by scripts 24 to 27 of 02_analyses/scripts/.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy import stats
import warnings
warnings.filterwarnings('ignore')

# ---------------------------------------------------------------- paths / config
MASTER   = 'tables_results/master_integration_table.tsv'
EXTREMES = 'extremes_annotated.csv'
ENRICH   = 'string_results/string_enrichment_significant.tsv'
OUT      = 'figures'
FMT, DPI = 'png', 300
os.makedirs(OUT, exist_ok=True)

# GLOBAL 4-class palette
C_MOSTLY   = '#3465A4'   # blue
C_PARTIAL  = '#8E5FBF'   # violet
C_MODERATE = '#E28FC4'   # pink
C_HIGH     = '#CC2A2A'   # red
C_GREY     = '#9E9E9E'
FONT       = 'Avenir Next'   # font of the protein names and numbers in the disorder-extremes figure
CLASS_ORDER  = ['Mostly Ordered', 'Partially Disordered', 'Moderately Disordered', 'Highly Disordered']
CLASS_COLORS = {'Mostly Ordered': C_MOSTLY, 'Partially Disordered': C_PARTIAL,
                'Moderately Disordered': C_MODERATE, 'Highly Disordered': C_HIGH}

# FuzDrop rescue: the 2 rescued pLLPS values are stored IN THE DATA
# (fuzdrop_drivers.csv + master_integration_table.tsv), so figures read them directly
# (258 scored / 220 drivers). RESCUED_IDS is used only by the exclude_rescued option of
# _pllps_scored(), which no figure in this script sets.
RESCUED_IDS = {'P06454', 'P49006'}   # only PTMA & MARCKSL1 rescued (+G); TMSB4X/TMSB10 stay timeouts

plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 10, 'axes.titlesize': 12, 'axes.labelsize': 11,
    'figure.dpi': DPI, 'savefig.dpi': DPI, 'savefig.bbox': 'tight',
    'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42,
})

def save(fig, name):
    p = os.path.join(OUT, f'{name}.{FMT}')
    fig.savefig(p, dpi=DPI); plt.close(fig)
    print(f'  saved {p}')

master = pd.read_csv(MASTER, sep='\t', low_memory=False)


# =====================================================================
# Disorder extremes (bilateral), numbered 1-33   [extremes_annotated.csv]   -> Figure 6 of the paper
# =====================================================================
def fig_disorder_extremes():
    ext = pd.read_csv(EXTREMES)
    ext['Label'] = ext['Gene_Name'].where(~ext['Gene_Name'].isin(['CHECK_MANUALLY', '', None]),
                                           ext['UniProt_ID'])
    # both lists in the order of Table 4 (Rank): the most extreme protein of each list first
    dis = ext[ext['Category'] == 'Most_Disordered'].sort_values('Rank').reset_index(drop=True)
    ordd = ext[ext['Category'] == 'Most_Ordered'].sort_values('Rank').reset_index(drop=True)
    dis['Num'], ordd['Num'] = dis['Rank'], ordd['Rank']
    assert list(dis['Num']) + list(ordd['Num']) == list(range(1, len(ext) + 1))
    allp = pd.concat([dis, ordd], ignore_index=True)
    nd = len(dis)
    lab_dis, lab_ord = f'1–{nd} most disordered', f'{nd + 1}–{len(allp)} most ordered'
    allp['Color'] = np.where(allp['Num'] <= nd, C_HIGH, C_MOSTLY)

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(14.5, 9.8),
                                   gridspec_kw={'width_ratios': [1.15, 1.0]})
    fig.subplots_adjust(left=0.15, right=0.98, wspace=0.26, top=0.9, bottom=0.09)

    # ---- Panel A: numbered horizontal bars (1 at top) ----
    n = len(allp)
    y = np.arange(n)[::-1]                        # Num=1 on top
    axA.set_axisbelow(True)
    axA.xaxis.grid(True, color='#E8E8E8', lw=0.7, zorder=0)
    axA.barh(y, allp['Percent_Disordered'], color=allp['Color'], edgecolor='white',
             linewidth=0.5, height=0.74, zorder=3)
    axA.set_xlim(0, 116); axA.set_ylim(-0.9, n + 1.5)

    # 30% threshold — line across bars, label lifted ABOVE the top bar (no interference)
    axA.axvline(30, color='#555555', ls='--', lw=1.0, alpha=0.85, zorder=4)
    axA.text(30, n + 0.8, '30%', fontsize=8, color='#555555',
             ha='center', va='bottom', style='italic', zorder=5)

    # % value beside each bar
    for yi, (_, r) in zip(y, allp.iterrows()):
        val = r['Percent_Disordered']
        txt = f"{val:.0f}%" if abs(val - round(val)) < 0.05 else f"{val:.1f}%"
        axA.text(val + 1.6, yi, txt, va='center', ha='left', fontsize=7.8,
                 color='#333333', fontfamily=FONT, zorder=5)

    # faint divider between the most disordered and the most ordered proteins
    axA.axhline(n - nd - 0.5, color='#CCCCCC', lw=0.8, zorder=1)

    # left-aligned gene-name label column
    axA.set_yticks(y)
    axA.set_yticklabels([f"{int(nm)}. {lab}" for nm, lab in zip(allp['Num'], allp['Label'])],
                        fontsize=8.6)
    axA.tick_params(axis='y', length=0, pad=78)
    for t in axA.get_yticklabels():
        num = int(t.get_text().split('.')[0])
        t.set_horizontalalignment('left')
        t.set_color(C_HIGH if num <= nd else C_MOSTLY)   # most disordered red, most ordered blue
        t.set_fontfamily(FONT); t.set_fontweight('bold'); t.set_fontsize(9.2)
    axA.set_xlabel('Disordered Residues (%)', fontsize=10.5)
    axA.spines['left'].set_visible(False)
    axA.set_title('A', fontweight='bold', loc='left', fontsize=15, pad=8)
    axA.legend(handles=[Line2D([0],[0], marker='s', color='w', markerfacecolor=C_HIGH, markersize=10,
                               label=lab_dis),
                        Line2D([0],[0], marker='s', color='w', markerfacecolor=C_MOSTLY, markersize=10,
                               label=lab_ord)],
               loc='lower right', bbox_to_anchor=(0.99, 0.06), fontsize=8.5,
               framealpha=0.95, edgecolor='#DDDDDD')

    # ---- Panel B: dCDF (x) vs dCH (y), plotted as numbers ----
    v = allp.dropna(subset=['dCH', 'dCDF'])
    axB.set_axisbelow(True); axB.grid(True, color='#EEEEEE', lw=0.7, zorder=0)
    axB.axhline(0, color='#333333', lw=0.9, zorder=1); axB.axvline(0, color='#333333', lw=0.9, zorder=1)
    # extra head/foot room so the guide labels clear the numbers
    axB.set_xlim(v['dCDF'].min()-0.06, v['dCDF'].max()+0.06)
    axB.set_ylim(v['dCH'].min()-0.16, v['dCH'].max()+0.16)
    # numbers that would overlap are pushed apart (in screen units); a moved number gets a dot at the true position
    # and a thin leader line to it
    fig.canvas.draw()
    pts = axB.transData.transform(v[['dCDF', 'dCH']].to_numpy(float))
    lab = pts.copy(); gap = 13.0 * fig.dpi / 72          # minimum distance between label centres (13 pt)
    for _ in range(400):
        moved = False
        for i in range(len(lab)):
            for j in range(i + 1, len(lab)):
                d = lab[j] - lab[i]; dist = np.hypot(*d)
                if dist < gap:
                    u = d / dist if dist > 1e-9 else np.array([0.0, 1.0])
                    lab[i] -= u * (gap - dist) / 2; lab[j] += u * (gap - dist) / 2; moved = True
        if not moved:
            break
    labd = axB.transData.inverted().transform(lab)
    for (_, r), (x0, y0), (x1, y1), q0, q1 in zip(v.iterrows(), v[['dCDF', 'dCH']].to_numpy(float), labd, pts, lab):
        if np.hypot(*(q1 - q0)) > 1.0:
            axB.plot([x0], [y0], 'o', ms=2.2, color=r['Color'], zorder=3)
            axB.plot([x0, x1], [y0, y1], '-', lw=0.5, color=r['Color'], alpha=0.8, zorder=3)
        axB.text(x1, y1, str(int(r['Num'])), color=r['Color'],
                 fontsize=9.2, fontweight='bold', fontfamily=FONT,   # match Panel A names
                 ha='center', va='center', zorder=4,
                 bbox=dict(boxstyle='circle,pad=0.08', fc='white', ec='none', alpha=0.85))
    axB.text(0.02, 0.99, 'more disordered', transform=axB.transAxes, fontsize=8.5,
             color=C_HIGH, ha='left', va='top', style='italic', fontfamily=FONT, alpha=0.9)
    axB.text(0.98, 0.01, 'more ordered', transform=axB.transAxes, fontsize=8.5,
             color=C_MOSTLY, ha='right', va='bottom', style='italic', fontfamily=FONT, alpha=0.9)
    axB.set_xlabel('dCDF (CDF distance)', fontsize=10.5)
    axB.set_ylabel('dCH (charge–hydropathy distance)', fontsize=10.5)
    axB.set_title('B', fontweight='bold', loc='left', fontsize=15, pad=8)
    axB.legend(handles=[Line2D([0],[0], marker='o', color='w', markerfacecolor=C_HIGH, markersize=9,
                               label=lab_dis),
                        Line2D([0],[0], marker='o', color='w', markerfacecolor=C_MOSTLY, markersize=9,
                               label=lab_ord)],
               loc='upper right', fontsize=8.5, framealpha=0.95, edgecolor='#DDDDDD')

    save(fig, 'disorder_extremes')


# =====================================================================
# Disorder overview (bar + pie)   -> Figure 1
# =====================================================================
def fig_disorder_overview():
    counts = master['Disorder_Classification'].value_counts().reindex(CLASS_ORDER)
    pcts = counts / counts.sum() * 100
    colors = [CLASS_COLORS[c] for c in CLASS_ORDER]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), gridspec_kw={'width_ratios': [1.3, 1]})
    a = ax[0]
    a.barh(range(len(CLASS_ORDER)), counts.values, color=colors, edgecolor='white', height=0.65)
    a.set_yticks(range(len(CLASS_ORDER))); a.set_yticklabels(CLASS_ORDER)
    a.set_xlabel('Number of Proteins'); a.set_title('A', fontweight='bold', loc='left', fontsize=14)
    for i, (c, p) in enumerate(zip(counts.values, pcts.values)):
        a.text(c + 8, i, f'{c} ({p:.1f}%)', va='center', fontsize=9)
    a.set_xlim(0, max(counts.values) * 1.25); a.invert_yaxis()
    b = ax[1]
    w, t, at = b.pie(counts.values, labels=CLASS_ORDER, colors=colors, autopct='%1.1f%%',
                     startangle=90, pctdistance=0.75, wedgeprops={'edgecolor': 'white', 'linewidth': 1.5})
    for x in at: x.set_fontsize(9); x.set_fontweight('bold')
    for x in t: x.set_fontsize(8)
    b.set_title('B', fontweight='bold', loc='left', fontsize=14)
    plt.tight_layout(); save(fig, 'disorder_overview')


# =====================================================================
# Disorder histogram (5% bins, class-band colored)   -> Figure 3
# =====================================================================
def fig_disorder_histogram():
    dis = master['Percent_Disordered'].dropna()
    fig, ax = plt.subplots(figsize=(8, 4.6))
    bins = np.arange(0, 105, 5)
    counts, edges, patches = ax.hist(dis, bins=bins, edgecolor='white', linewidth=0.4)
    for patch, left in zip(patches, edges[:-1]):
        patch.set_facecolor(C_HIGH if left >= 50 else C_MODERATE if left >= 30
                            else C_PARTIAL if left >= 10 else C_MOSTLY)
    yt = ax.get_ylim()[1]
    # class-boundary dashed lines
    for thr in (10, 30, 50):
        ax.axvline(thr, color='#222222', ls='--', lw=1.1, alpha=0.85, zorder=4)
        ax.text(thr + 1, yt * 0.985, f'{thr}%', fontsize=8, color='#222222',
                ha='left', va='top', zorder=5)
    ax.set_xlabel('Percent Disordered Residues (%)'); ax.set_ylabel('Number of Proteins')
    ax.set_xlim(-2, 102)
    ax.legend(handles=[Line2D([0],[0], marker='s', color='w', markerfacecolor=CLASS_COLORS[c],
                              markersize=10, label=c) for c in CLASS_ORDER], fontsize=8, loc='upper right')
    plt.tight_layout(); save(fig, 'disorder_histogram')


# =====================================================================
# CH-CDF phase plot, colored by 4 classes   -> Figure 4
# =====================================================================
def fig_ch_cdf_plot():
    v = master.dropna(subset=['dCDF', 'dCH']).copy()
    colors = v['Disorder_Classification'].map(CLASS_COLORS).fillna(C_GREY)
    fig, ax = plt.subplots(figsize=(7.2, 6.2))
    ax.scatter(v['dCDF'], v['dCH'], c=colors, s=16, alpha=0.65, edgecolors='none', rasterized=True)
    ax.axhline(0, color='black', lw=0.8); ax.axvline(0, color='black', lw=0.8)
    n = len(v)
    qc = v['CH_CDF_Quadrant'].value_counts()
    def lab(q): return f"{qc.get(q,0)} ({qc.get(q,0)/n*100:.1f}%)"
    bb = dict(boxstyle='round,pad=0.3', fc='white', alpha=0.8, ec='#999999')
    ax.text(-0.35, 0.45, f"Q3 Disordered\n{lab('Q3_Disordered')}", ha='center', fontsize=8.5, fontweight='bold', color=C_HIGH, bbox=bb)
    ax.text(-0.35,-0.42, f"Q2 Mixed\n{lab('Q2_Mixed')}", ha='center', fontsize=8.5, fontweight='bold', color=C_PARTIAL, bbox=bb)
    ax.text( 0.30,-0.42, f"Q1 Ordered\n{lab('Q1_Ordered')}", ha='center', fontsize=8.5, fontweight='bold', color=C_MOSTLY, bbox=bb)
    ax.text( 0.30, 0.45, f"Q4 Unusual\n{lab('Q4_Unusual')}", ha='center', fontsize=8.5, fontweight='bold', color='#6A1B9A', bbox=bb)
    ax.set_xlabel('dCDF (distance from CDF boundary)'); ax.set_ylabel('dCH (distance from CH boundary)')
    ax.legend(handles=[Line2D([0],[0], marker='o', color='w', markerfacecolor=CLASS_COLORS[c],
                              markersize=8, label=c) for c in CLASS_ORDER], loc='upper right', fontsize=8)
    ax.grid(True, alpha=0.12); plt.tight_layout(); save(fig, 'CH_CDF_plot')


# =====================================================================
# RIDAO vs D2P2 concordance   -> Figure 5
# =====================================================================
def fig_ridao_vs_d2p2():
    v = master.dropna(subset=['Percent_Disordered', 'D2P2_Disorder_Pct'])
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.scatter(v['Percent_Disordered'], v['D2P2_Disorder_Pct'], c=C_GREY, s=22, alpha=0.55,
               edgecolors='none', rasterized=True)
    sl, ic, r, p, _ = stats.linregress(v['Percent_Disordered'], v['D2P2_Disorder_Pct'])
    xs = np.linspace(0, 100, 100)
    ax.plot(xs, sl*xs+ic, color=C_HIGH, lw=2, label='Linear fit')
    ax.plot([0,100],[0,100], color='#777777', ls=':', lw=1, label='x = y')
    ax.text(0.05, 0.95, f'Pearson r = {r:.2f}\nn = {len(v)}', transform=ax.transAxes, va='top',
            fontsize=9, bbox=dict(boxstyle='round,pad=0.4', fc='white', alpha=0.9, ec='#ccc'))
    ax.set_xlabel('RIDAO MDP Disorder (%)'); ax.set_ylabel('D2P2 Consensus Disorder (%)')
    ax.set_xlim(-2,102); ax.set_ylim(-2,102)
    ax.set_aspect('equal'); ax.legend(loc='lower right'); ax.grid(True, alpha=0.12)
    plt.tight_layout(); save(fig, 'RIDAO_vs_D2P2')


def _pllps_scored(exclude_rescued=False):
    """pLLPS-scored proteins read directly from the master table.
    exclude_rescued=True drops the FuzDrop-rescued proteins (RESCUED_IDS)."""
    fv = master[master['pLLPS_Score'].notna()][['UniProt_ID', 'pLLPS_Score', 'Percent_Disordered', 'Seq_Length']].copy()
    if exclude_rescued:
        fv = fv[~fv['UniProt_ID'].isin(RESCUED_IDS)]
    fv['is_driver'] = fv['pLLPS_Score'] >= 0.60
    return fv


# =====================================================================
# pLLPS distribution (258 scored / 220 drivers / 38 non-drivers)   -> Figure 11
# =====================================================================
def fig_pllps_distribution():
    fv = _pllps_scored()
    drv = fv[fv['is_driver']]['pLLPS_Score']; nd = fv[~fv['is_driver']]['pLLPS_Score']
    fig, ax = plt.subplots(figsize=(8, 4.6))
    bins = np.linspace(0, 1, 41)
    ax.hist([nd, drv], bins=bins, stacked=True, color=[C_MOSTLY, C_HIGH],
            edgecolor='white', linewidth=0.3,
            label=[f'Non-drivers (n = {len(nd)})', f'Drivers (n = {len(drv)})'])
    ax.axvline(0.60, color='black', ls='--', lw=1.2)
    ax.text(0.61, ax.get_ylim()[1]*0.85, 'pLLPS = 0.60', fontsize=8, fontweight='bold')
    ax.set_xlabel('pLLPS Score'); ax.set_ylabel('Number of Proteins')
    ax.legend(loc='upper left'); ax.set_xlim(-0.02, 1.05)
    plt.tight_layout(); save(fig, 'pLLPS_distribution')


# =====================================================================
# pLLPS vs disorder, with the Spearman correlation   -> Figure 12
# =====================================================================
def fig_pllps_vs_disorder():
    fv = _pllps_scored().dropna(subset=['Percent_Disordered'])
    drv = fv[fv['is_driver']]; nd = fv[~fv['is_driver']]
    fig, ax = plt.subplots(figsize=(7, 5.5))
    ax.scatter(drv['Percent_Disordered'], drv['pLLPS_Score'], c=C_HIGH, s=26, alpha=0.6,
               edgecolors='none', label=f'Drivers (n = {len(drv)})', rasterized=True)
    ax.scatter(nd['Percent_Disordered'], nd['pLLPS_Score'], c=C_MOSTLY, s=30, alpha=0.75,
               marker='D', edgecolors='none', label=f'Non-drivers (n = {len(nd)})', rasterized=True)
    ax.axhline(0.60, color='black', ls='--', lw=0.8, alpha=0.6)
    rho, pv = stats.spearmanr(fv['pLLPS_Score'], fv['Percent_Disordered'])
    _e = int(np.floor(np.log10(pv))); _m = pv / 10**_e     # proper superscript sci-notation
    ptxt = rf'$p = {_m:.1f}\times10^{{{_e}}}$'
    ax.text(0.05, 0.06, f'Spearman ρ = {rho:.3f}\n' + ptxt, transform=ax.transAxes,
            fontsize=9, bbox=dict(boxstyle='round,pad=0.4', fc='white', alpha=0.9, ec='#ccc'))
    ax.set_xlabel('Percent Disordered (%)'); ax.set_ylabel('pLLPS Score')
    ax.set_ylim(-0.02, 1.05)
    ax.legend(loc='lower right'); ax.grid(True, alpha=0.12)
    plt.tight_layout(); save(fig, 'pLLPS_vs_disorder')


# =====================================================================
# Network degree (hubs >=56 red; top hubs labeled)   -> Figure 13
# =====================================================================
def fig_network_degree():
    sv = master[master['STRING_Degree'].notna()].copy().sort_values('STRING_Degree', ascending=False).reset_index(drop=True)
    sv['rank'] = range(1, len(sv)+1)
    thr = int(master.loc[master['STRING_Is_Hub'] == True, 'STRING_Degree'].min())  # data-driven hub threshold
    hub = sv[sv['STRING_Degree'] >= thr]; non = sv[sv['STRING_Degree'] < thr]
    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.bar(non['rank'], non['STRING_Degree'], color=C_GREY, width=1.0, label='Non-hub')
    ax.bar(hub['rank'], hub['STRING_Degree'], color=C_HIGH, width=1.0, label=f'Hub (degree ≥ {thr})')
    ax.axhline(thr, color='black', ls=':', lw=0.9, alpha=0.6)
    ax.text(len(sv)*0.8, thr+2, f'hub threshold = {thr}', fontsize=8, color='#555')
    # readable hub labels: horizontal text in the empty upper-right area with thin leader lines
    top = hub.head(9)
    lx = len(sv) * 0.17
    ys = np.linspace(top['STRING_Degree'].max(), thr + 5, len(top))
    for (_, r), yt in zip(top.iterrows(), ys):
        g = r.get('Gene_Name_Primary') or r['UniProt_ID']
        ax.annotate(f"{g} ({int(r['STRING_Degree'])})",
                    xy=(r['rank'], r['STRING_Degree']), xytext=(lx, yt),
                    fontsize=8.5, ha='left', va='center', color='#222222',
                    arrowprops=dict(arrowstyle='-', color='#BBBBBB', lw=0.6))
    ax.set_xlabel('Protein Rank (by degree)'); ax.set_ylabel('Network Degree')
    ax.legend(loc='right'); plt.tight_layout(); save(fig, 'network_degree')


# =====================================================================
# Functional enrichment dot plot   -> Figure 14
# =====================================================================
def fig_enrichment_dotplot():
    enr = pd.read_csv(ENRICH, sep='\t')
    cats = ['Process', 'Function', 'Component', 'KEGG']
    cat_colors = {'Process': '#1565C0', 'Function': '#2E7D32', 'Component': '#E65100', 'KEGG': '#7B1FA2'}
    rows = []
    N_PER_CAT = 8   # restored to the ORIGINAL figure's depth (was reduced to 5 in v2)
    for c in cats:
        sub = enr[enr['category'] == c].nsmallest(N_PER_CAT, 'fdr')
        for _, r in sub.iterrows():
            rows.append({'term': str(r['description']), 'category': c,     # full term name on y-axis
                         'n': r['number_of_genes'], 'nlfdr': -np.log10(r['fdr']) if r['fdr']>0 else 50})
    d = pd.DataFrame(rows)
    if d.empty:
        print('  Fig 9 skipped (no enrichment rows)'); return
    d['crank'] = d['category'].map({c:i for i,c in enumerate(cats)})
    d = d.sort_values(['crank', 'nlfdr'], ascending=[True, True]).reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(10, max(8, len(d) * 0.30)))
    ax.scatter(d['nlfdr'], range(len(d)), s=d['n']*3, c=[cat_colors[c] for c in d['category']],
               alpha=0.78, edgecolors='white', linewidth=0.5)
    ax.set_yticks(range(len(d))); ax.set_yticklabels(d['term'], fontsize=7.5)
    ax.set_ylim(-1, len(d)); ax.margins(y=0)
    ax.set_xlabel(r'$-\log_{10}(\mathrm{FDR})$')          # readable label
    leg1 = [Line2D([0],[0], marker='o', color='w', markerfacecolor=cat_colors[c], markersize=10, label=c)
            for c in cats if c in d['category'].values]
    leg2 = [Line2D([0],[0], marker='o', color='w', markerfacecolor='#AAAAAA',
                   markersize=np.sqrt(s*3), label=f'n = {s}') for s in [10, 50, 100]]
    ax.legend(handles=leg1+leg2, loc='lower right', fontsize=8, ncol=2)
    ax.grid(True, axis='x', alpha=0.12); plt.tight_layout(); save(fig, 'enrichment_dotplot')


# =====================================================================
# Supplementary Figures S1 and S3
# =====================================================================
def fig_disorder_vs_ibaq():
    v = master.dropna(subset=['Percent_Disordered', 'Log10_iBAQ'])
    colors = v['Disorder_Classification'].map(CLASS_COLORS).fillna(C_GREY)
    fig, ax = plt.subplots(figsize=(6.5, 5))
    ax.scatter(v['Percent_Disordered'], v['Log10_iBAQ'], c=colors, s=15, alpha=0.5, edgecolors='none', rasterized=True)
    rho, p = stats.spearmanr(v['Percent_Disordered'], v['Log10_iBAQ'])
    ax.text(0.05, 0.95, f'Spearman ρ = {rho:.3f}\np = {p:.2f}', transform=ax.transAxes, va='top', fontsize=9,
            bbox=dict(boxstyle='round,pad=0.4', fc='white', alpha=0.9, ec='#ccc'))
    ax.set_xlabel('Percent Disordered (%)'); ax.set_ylabel('log10(Mean iBAQ)')
    ax.legend(handles=[Line2D([0],[0], marker='o', color='w', markerfacecolor=CLASS_COLORS[c],
                              markersize=8, label=c) for c in CLASS_ORDER], fontsize=8, loc='upper right')
    ax.grid(True, alpha=0.12); plt.tight_layout(); save(fig, 'disorder_vs_iBAQ')


def fig_quadrant_llps():
    v = master.dropna(subset=['dCDF', 'dCH']).copy()
    drv = v['is_LLPS_driver'] == True
    fig, ax = plt.subplots(figsize=(7, 6))
    ax.scatter(v.loc[~drv, 'dCDF'], v.loc[~drv, 'dCH'], c=C_GREY, s=14, alpha=0.45, edgecolors='none', label='Other', rasterized=True)
    ax.scatter(v.loc[drv, 'dCDF'], v.loc[drv, 'dCH'], c=C_HIGH, s=22, alpha=0.8, edgecolors='none', label='LLPS driver', rasterized=True)
    ax.axhline(0, color='black', lw=0.8); ax.axvline(0, color='black', lw=0.8)
    ax.set_xlabel('dCDF'); ax.set_ylabel('dCH')
    ax.legend(loc='upper right'); ax.grid(True, alpha=0.12)
    plt.tight_layout(); save(fig, 'quadrant_LLPS')


if __name__ == '__main__':
    print('Generating figures ->', OUT)
    for fn in [fig_disorder_extremes, fig_disorder_overview, fig_disorder_histogram, fig_ch_cdf_plot, fig_ridao_vs_d2p2,
               fig_pllps_distribution, fig_pllps_vs_disorder, fig_network_degree, fig_enrichment_dotplot,
               fig_disorder_vs_ibaq, fig_quadrant_llps]:
        try:
            fn()
        except Exception as e:
            print(f'  ERROR in {fn.__name__}: {e}')
    print('Done.')
