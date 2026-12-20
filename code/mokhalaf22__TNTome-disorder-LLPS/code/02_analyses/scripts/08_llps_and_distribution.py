#!/usr/bin/env python3
"""LLPS propensity across all disorder classes, sensitivity analyses, correlations, and the
shape of the disorder distribution (Sections 3.1 and 3.4 of the paper).
Uses every FuzDrop score: the run on the highly disordered proteins (253), the run of January 2026 (152) and the
run of December 2026 on the remaining proteins (769; labelled "revision run" in the column pLLPS_source).
Outputs: results/llps_*.tsv, results/distribution_report.txt
"""
import numpy as np, pandas as pd
from scipy import stats
from common import RES, CLASS_ORDER, protein_table

t = protein_table()
L = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    L.append(s)


# ---------------------------------------------------------------- pLLPS by disorder class
say('=== pLLPS by disorder class (all TNTome proteins) ===')
rows = []
for c in CLASS_ORDER:
    d = t[t.Disorder_Classification == c]
    s = d[d.pLLPS.notna()]
    k, n = int((s.pLLPS >= 0.6).sum()), len(s)
    ci = stats.binomtest(k, n).proportion_ci(method='wilson')
    rows.append(dict(disorder_class=c, n=len(d), n_scored=n, coverage_pct=n / len(d) * 100,
                     median_pLLPS=s.pLLPS.median(), mean_pLLPS=s.pLLPS.mean(), q25_pLLPS=s.pLLPS.quantile(.25), q75_pLLPS=s.pLLPS.quantile(.75),
                     n_drivers=k, pct_drivers_of_scored=k / n * 100, ci95_low=ci.low * 100, ci95_high=ci.high * 100))
s = t[t.pLLPS.notna()]
k, n = int((s.pLLPS >= 0.6).sum()), len(s)
ci = stats.binomtest(k, n).proportion_ci(method='wilson')
rows.append(dict(disorder_class='All classes', n=len(t), n_scored=n, coverage_pct=n / len(t) * 100, median_pLLPS=s.pLLPS.median(), mean_pLLPS=s.pLLPS.mean(),
                 q25_pLLPS=s.pLLPS.quantile(.25), q75_pLLPS=s.pLLPS.quantile(.75), n_drivers=k, pct_drivers_of_scored=k / n * 100, ci95_low=ci.low * 100, ci95_high=ci.high * 100))
A = pd.DataFrame(rows)
A.to_csv(RES / 'llps_by_disorder_class.tsv', sep='\t', index=False)
say(A.round(3).to_string(index=False))
say('scores by source:', t.pLLPS_source.value_counts().to_dict(), '| not scored:', t[t.pLLPS.isna()][['Gene', 'Length']].values.tolist())
sc = s[s.Disorder_Classification.notna()]
say(f'Kruskal-Wallis across classes p = {stats.kruskal(*[sc[sc.Disorder_Classification == c].pLLPS for c in CLASS_ORDER]).pvalue:.2e}; '
    f'chi-square on driver counts across classes p = {stats.chi2_contingency([[r["n_drivers"], r["n_scored"] - r["n_drivers"]] for r in rows[:4]])[1]:.2e}')
r = stats.spearmanr(sc.PPIDR_MDP, sc.pLLPS)
say(f'pLLPS vs PPIDR over all scored proteins: Spearman rho = {r[0]:.3f}, p = {r[1]:.2e} (n = {len(sc)})')
drv = sc[sc.pLLPS >= 0.6]
say(f'predicted drivers in the whole TNTome: {len(drv)} of {len(sc)} ({len(drv) / len(sc) * 100:.1f}%); inside the highly disordered class {int((drv.Disorder_Classification == "Highly Disordered").sum())} '
    f'({(drv.Disorder_Classification == "Highly Disordered").mean() * 100:.1f}% of all drivers); outside it {int((drv.Disorder_Classification != "Highly Disordered").sum())}')
say('   share of all drivers by class: ' + ', '.join(f'{c} {int((drv.Disorder_Classification == c).sum())}' for c in CLASS_ORDER))
lo = sc[sc.PPIDR_MDP < 30]
say(f'proteins below 30% disorder: {len(lo)} scored; drivers {int((lo.pLLPS >= 0.6).sum())} ({(lo.pLLPS >= 0.6).mean() * 100:.1f}%)')
say('   the two mostly ordered drivers: ' + '; '.join(f'{g} ({a}, PPIDR {x:.1f}%, pLLPS {y:.3f}, longest IDR {int(i)})' for g, a, x, y, i in
                                               sc[(sc.PPIDR_MDP < 10) & (sc.pLLPS >= 0.6)][['Gene', 'UniProt_ID', 'PPIDR_MDP', 'pLLPS', 'Longest_IDR_Length']].values))
# does the January subset agree with the December run (label "revision run") in the classes they share?
for c in CLASS_ORDER[:3]:
    a_ = sc[(sc.Disorder_Classification == c) & (sc.pLLPS_source == 'January 2026 run')].pLLPS
    b_ = sc[(sc.Disorder_Classification == c) & (sc.pLLPS_source == 'revision run')].pLLPS
    if len(a_) and len(b_):
        say(f'   {c}: January run n = {len(a_)}, drivers {(a_ >= 0.6).mean() * 100:.1f}%, median {a_.median():.3f}; revision run n = {len(b_)}, drivers {(b_ >= 0.6).mean() * 100:.1f}%, median {b_.median():.3f}')
# threshold sensitivity of the driver call
say('driver fraction by class at other pLLPS cut-offs: ' + '; '.join(
    f'>= {thr}: ' + '/'.join(f'{(sc[sc.Disorder_Classification == c].pLLPS >= thr).mean() * 100:.1f}' for c in CLASS_ORDER) + f' (all {(sc.pLLPS >= thr).mean() * 100:.1f})' for thr in (0.5, 0.6, 0.7, 0.8)))
# fine gradient: driver fraction by PPIDR decile bins
bins = [0, 10, 20, 30, 40, 50, 60, 70, 80, 101]
g = sc.groupby(pd.cut(sc.PPIDR_MDP, bins, right=False), observed=True).agg(n=('pLLPS', 'size'), drivers=('pLLPS', lambda v: int((v >= 0.6).sum())), median_pLLPS=('pLLPS', 'median'))
g['pct_drivers'] = g.drivers / g.n * 100
g.to_csv(RES / 'llps_by_ppidr_bin.tsv', sep='\t')
say('driver fraction by PPIDR bin:'); say(g.round(3).to_string())

# ---------------------------------------------------------------- local disordered regions outside the highly disordered class
say('\n=== Local disordered regions: do less disordered proteins reach the driver threshold through a long IDR? ===')
rows = []
for c in CLASS_ORDER:
    d = sc[sc.Disorder_Classification == c]
    w, wo = d[d.Longest_IDR_Length >= 50], d[d.Longest_IDR_Length < 50]
    rows.append(dict(disorder_class=c, n=len(d), median_longest_IDR=d.Longest_IDR_Length.median(), pct_with_IDR_30_or_longer=(d.Longest_IDR_Length >= 30).mean() * 100,
                     pct_with_IDR_50_or_longer=(d.Longest_IDR_Length >= 50).mean() * 100, pct_with_IDR_100_or_longer=(d.Longest_IDR_Length >= 100).mean() * 100,
                     n_with_IDR_50=len(w), drivers_with_IDR_50=int((w.pLLPS >= 0.6).sum()), pct_drivers_with_IDR_50=(w.pLLPS >= 0.6).mean() * 100 if len(w) else np.nan,
                     n_without_IDR_50=len(wo), drivers_without_IDR_50=int((wo.pLLPS >= 0.6).sum()), pct_drivers_without_IDR_50=(wo.pLLPS >= 0.6).mean() * 100 if len(wo) else np.nan))
I = pd.DataFrame(rows)
I.to_csv(RES / 'llps_long_idrs_by_class.tsv', sep='\t', index=False)
say(I.round(1).to_string(index=False))
nh = sc[sc.Disorder_Classification != 'Highly Disordered']
r = stats.spearmanr(nh.Longest_IDR_Length, nh.pLLPS)
fe = stats.fisher_exact([[int(((nh.Longest_IDR_Length >= 50) & (nh.pLLPS >= 0.6)).sum()), int(((nh.Longest_IDR_Length >= 50) & (nh.pLLPS < 0.6)).sum())],
                         [int(((nh.Longest_IDR_Length < 50) & (nh.pLLPS >= 0.6)).sum()), int(((nh.Longest_IDR_Length < 50) & (nh.pLLPS < 0.6)).sum())]])
say(f'outside the highly disordered class (n = {len(nh)}): pLLPS vs longest IDR length, Spearman rho = {r[0]:.3f}, p = {r[1]:.1e}; '
    f'median longest IDR of the {int((nh.pLLPS >= 0.6).sum())} drivers = {nh[nh.pLLPS >= 0.6].Longest_IDR_Length.median():.0f} residues vs {nh[nh.pLLPS < 0.6].Longest_IDR_Length.median():.0f} for non-drivers')
say(f'   with an IDR of 50 residues or more: {int(((nh.Longest_IDR_Length >= 50) & (nh.pLLPS >= 0.6)).sum())} drivers of {int((nh.Longest_IDR_Length >= 50).sum())} '
    f'({((nh[nh.Longest_IDR_Length >= 50].pLLPS >= 0.6).mean() * 100):.1f}%); without: {int(((nh.Longest_IDR_Length < 50) & (nh.pLLPS >= 0.6)).sum())} of {int((nh.Longest_IDR_Length < 50).sum())} '
    f'({((nh[nh.Longest_IDR_Length < 50].pLLPS >= 0.6).mean() * 100):.1f}%); odds ratio {fe[0]:.1f}, p = {fe[1]:.1e}')
g = nh.groupby(pd.cut(nh.Longest_IDR_Length, [0, 20, 30, 50, 75, 100, 150, 10000], right=False), observed=True).agg(n=('pLLPS', 'size'), drivers=('pLLPS', lambda v: int((v >= 0.6).sum())), median_pLLPS=('pLLPS', 'median'))
g['pct_drivers'] = g.drivers / g.n * 100
g.to_csv(RES / 'llps_non_hd_by_longest_idr.tsv', sep='\t')
say('   driver fraction outside the highly disordered class by longest IDR (residues):'); say(g.round(3).to_string())
nd = nh[nh.pLLPS >= 0.6].sort_values('pLLPS', ascending=False)
nd[['UniProt_ID', 'Gene', 'Protein_Name', 'Length', 'PPIDR_MDP', 'Disorder_Classification', 'Longest_IDR_Length', 'pLLPS', 'pLLPS_source', 'Localization_primary', 'CH_CDF_Quadrant', 'iBAQ_percentile']].to_csv(
    RES / 'llps_drivers_outside_highly_disordered.tsv', sep='\t', index=False)
say(f'   the {len(nd)} drivers outside the highly disordered class, by curated location: {nd.Localization_primary.value_counts().to_dict()}')
say('   highest scoring: ' + ', '.join(f'{g_} ({p_:.2f}; {x:.0f}%)' for g_, p_, x in nd[['Gene', 'pLLPS', 'PPIDR_MDP']].head(25).values))

# ---------------------------------------------------------------- sensitivity
say('\n=== Sensitivity of the driver fraction in the highly disordered set ===')
h = t[(t.Disorder_Classification == 'Highly Disordered') & t.pLLPS.notna()]
gly = ['PTMA', 'MARCKSL1']
tpm = h[h.Gene.isin(['TPM1', 'TPM2'])].UniProt_ID.tolist()
rows = []
for lab, d in [('All scored highly disordered proteins', h),
               ('Without PTMA and MARCKSL1 (glycine-extended input)', h[~h.Gene.isin(gly)]),
               ('Without the tropomyosins', h[~h.Gene.isin(['TPM1', 'TPM2'])]),
               ('Without both pairs', h[~h.Gene.isin(gly + ['TPM1', 'TPM2'])]),
               ('Without all tropomyosin-family entries', h[~h.Gene.str.startswith('TPM', na=False)]),
               ('Reviewed (Swiss-Prot) entries only', h[~h.Is_TrEMBL_entry])]:
    k, n = int((d.pLLPS >= 0.6).sum()), len(d)
    ci = stats.binomtest(k, n).proportion_ci(method='wilson')
    rows.append(dict(set=lab, n=n, drivers=k, pct=k / n * 100, ci95_low=ci.low * 100, ci95_high=ci.high * 100))
S = pd.DataFrame(rows)
S.to_csv(RES / 'llps_sensitivity.tsv', sep='\t', index=False)
say(S.round(2).to_string(index=False))
say('glycine-extended and tropomyosin rows:')
say(h[h.Gene.isin(gly) | h.Gene.str.startswith('TPM', na=False)][['UniProt_ID', 'Gene', 'Length', 'PPIDR_MDP', 'PPIDR_VSL2B', 'PPIDR_IUPred_L', 'pLLPS', 'Is_TrEMBL_entry']].round(3).to_string(index=False))

# ---------------------------------------------------------------- correlations inside the highly disordered set
say('\n=== What tracks pLLPS inside the highly disordered set (n = %d) ===' % len(h))
rows = []
for lab, x in [('PPIDR (MDP)', h.PPIDR_MDP), ('Sequence length', h.Length), ('log10 length', np.log10(h.Length)), ('log10 iBAQ', h.Log10_iBAQ)]:
    sp, pe = stats.spearmanr(x, h.pLLPS), stats.pearsonr(x, h.pLLPS)
    rows.append(dict(variable=lab, spearman_rho=sp[0], spearman_p=sp[1], pearson_r=pe[0], pearson_p=pe[1]))
C = pd.DataFrame(rows)
C.to_csv(RES / 'llps_correlations.tsv', sep='\t', index=False)
say(C.to_string(index=False, float_format=lambda v: f'{v:.3g}'))


def partial_spearman(x, y, z):
    rx, ry, rz = (stats.rankdata(v) for v in (x, y, z))
    ex = rx - np.polyval(np.polyfit(rz, rx, 1), rz)
    ey = ry - np.polyval(np.polyfit(rz, ry, 1), rz)
    r = stats.pearsonr(ex, ey)[0]
    n = len(x)
    tval = r * np.sqrt((n - 3) / (1 - r ** 2))
    return r, 2 * stats.t.sf(abs(tval), n - 3)


r1 = partial_spearman(h.PPIDR_MDP.values, h.pLLPS.values, h.Length.values)
r2 = partial_spearman(h.Length.values, h.pLLPS.values, h.PPIDR_MDP.values)
say(f'partial Spearman: pLLPS~PPIDR given length = {r1[0]:.3f} (p = {r1[1]:.1e}); pLLPS~length given PPIDR = {r2[0]:.3f} (p = {r2[1]:.1e})')
nd = h[h.pLLPS < 0.6]
dr = h[h.pLLPS >= 0.6]
say(f'non-drivers ({len(nd)}): median length {nd.Length.median():.0f}, ribosomal {int(nd.loc_ribosome_any.sum())}; drivers ({len(dr)}): median length {dr.Length.median():.0f}; Mann-Whitney p = {stats.mannwhitneyu(nd.Length, dr.Length).pvalue:.1e}')

# ---------------------------------------------------------------- shape of the PPIDR distribution
say('\n=== Is the disorder distribution bimodal? ===')
x = t.PPIDR_MDP.dropna().values
n = len(x)
sk, ku = stats.skew(x), stats.kurtosis(x)
bc = (sk ** 2 + 1) / (ku + 3 * (n - 1) ** 2 / ((n - 2) * (n - 3)))
say(f'n = {n}; skewness = {sk:.2f}; excess kurtosis = {ku:.2f}; bimodality coefficient = {bc:.3f} (0.555 = uniform; the coefficient is inflated by skew)')
grid = np.linspace(0, 100, 1001)


def modes(data, hband):
    d = stats.norm.pdf((grid[:, None] - data[None, :]) / hband).sum(axis=1)
    return int(((d[1:-1] > d[:-2]) & (d[1:-1] > d[2:])).sum()) + int(d[0] > d[1]) + int(d[-1] > d[-2])


def h_crit(data, k=1):
    lo, hi = 0.05, 60.0
    for _ in range(40):
        mid = (lo + hi) / 2
        if modes(data, mid) <= k:
            hi = mid
        else:
            lo = mid
    return hi


h_silv = 0.9 * min(x.std(ddof=1), stats.iqr(x) / 1.34) * n ** -0.2
say(f'kernel density at the rule-of-thumb bandwidth ({h_silv:.2f}): {modes(x, h_silv)} mode(s)')
hc = h_crit(x, 1)
rng = np.random.default_rng(1)
B, cnt = 500, 0
for _ in range(B):
    xb = rng.choice(x, n) + hc * rng.standard_normal(n)
    xb = x.mean() + (xb - xb.mean()) / np.sqrt(1 + hc ** 2 / x.var())
    cnt += modes(xb, hc) > 1
say(f"Silverman's test of one mode against more: critical bandwidth = {hc:.2f}, bootstrap p = {cnt / B:.3f} (B = {B}); a large p means unimodality is not rejected")
say(f'share of proteins by decile of PPIDR: {np.round(np.histogram(x, bins=np.arange(0, 101, 10))[0] / n * 100, 1).tolist()}')
(RES / 'distribution_report.txt').write_text('\n'.join(L) + '\n')
