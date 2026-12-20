#!/usr/bin/env python3
"""TNTome versus the rest of the U2OS proteome (Table 2 of the paper).

Control: proteins quantified in U2OS by Beck et al. 2011 (copies per cell) that are absent from the
TNTome, scored with RIDAO in MDP mode exactly like the TNTome (results/u2os_control_ridao.tsv,
written by 04_parse_ridao_jobs.py).

The TNT fraction is dominated by the most abundant proteins of the cell, and abundant proteins are
more ordered. Every comparison is therefore made twice: unmatched, and after matching on whole-cell
copy number (strata = deciles of the copy numbers of the TNTome proteins; Cochran-Mantel-Haenszel
test, van Elteren stratified rank test, and 5,000 resamples of the control drawn with the TNTome's
abundance profile). A second matched analysis adds protein length.

Outputs: results/u2os_control_comparisons.tsv, u2os_control_by_abundance_stratum.tsv,
         u2os_control_by_predictor.tsv, u2os_control_quadrants.tsv, u2os_control_report.txt
"""
import numpy as np, pandas as pd
from scipy import stats
from common import RES, CLASS_ORDER, classify, protein_table

PRED = ['MDP', 'VSL2B', 'VLXT', 'VL3', 'IUPred_S', 'IUPred_L', 'PONDR_FIT']
t = protein_table()
b = pd.read_csv(RES / 'beck2011_copies_per_cell.tsv', sep='\t')
c = pd.read_csv(RES / 'u2os_control_ridao.tsv', sep='\t')
L = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    L.append(s)


keep = ['acc', 'Length', 'dCDF', 'dCH', 'CH_CDF_Quadrant', 'Longest_IDR_Length'] + [f'PPIDR_{p}' for p in PRED]
tn = t.rename(columns={'UniProt_ID': 'acc'})[keep].dropna(subset=['PPIDR_MDP']).assign(set='TNTome')
ct = c[keep].assign(set='control')
cp = dict(zip(b.acc, b.copies_per_cell))
tn['copies'] = tn.acc.map(cp)
ct['copies'] = ct.acc.map(cp)
say(f'TNTome proteins with RIDAO scores: {len(tn)}; of these quantified in whole U2OS cells by Beck et al.: {int(tn.copies.notna().sum())}')
say(f'control (U2OS proteins not in the TNTome) with RIDAO scores: {len(ct)} of {int((~b.in_TNTome).sum())} in the copy-number table')
say(f'median length: TNTome {tn.Length.median():.0f}, control {ct.Length.median():.0f}; median copies per cell: TNTome {tn.copies.median():,.0f}, control {ct.copies.median():,.0f}')


def dist(v):
    k = v.map(classify).value_counts()
    return np.array([int(k.get(x, 0)) for x in CLASS_ORDER])


def compare(a, d, label, rows, col='PPIDR_MDP'):
    da, dc = dist(a[col]), dist(d[col])
    chi = stats.chi2_contingency([da, dc])
    fe = stats.fisher_exact([[da[3], da.sum() - da[3]], [dc[3], dc.sum() - dc[3]]])
    fo = stats.fisher_exact([[da[0], da.sum() - da[0]], [dc[0], dc.sum() - dc[0]]])
    rows.append(dict(comparison=label, predictor=col.replace('PPIDR_', ''), n_TNTome=len(a), n_control=len(d),
                     median_TNTome=a[col].median(), median_control=d[col].median(), mean_TNTome=a[col].mean(), mean_control=d[col].mean(),
                     **{f'TNTome_pct_{k}': x for k, x in zip(CLASS_ORDER, da / da.sum() * 100)},
                     **{f'control_pct_{k}': x for k, x in zip(CLASS_ORDER, dc / dc.sum() * 100)},
                     chi2=chi[0], chi2_p=chi[1], HD_odds_ratio=fe[0], HD_fisher_p=fe[1], MO_odds_ratio=fo[0], MO_fisher_p=fo[1],
                     mannwhitney_p=stats.mannwhitneyu(a[col], d[col]).pvalue))


rows = []
compare(tn, ct, 'All TNTome vs U2OS proteins outside the TNTome (unmatched)', rows)
tb = tn.dropna(subset=['copies'])
compare(tb, ct, 'TNTome proteins quantified in whole cells vs U2OS proteins outside the TNTome (unmatched)', rows)
whole = pd.concat([tb, ct])
compare(tn, whole, 'All TNTome vs whole quantified U2OS proteome (TNTome members included)', rows)

# ---- abundance strata ---------------------------------------------------------
allp = pd.concat([tb, ct]).reset_index(drop=True)
edges = np.quantile(tb.copies, np.linspace(0, 1, 11))
edges[0], edges[-1] = -np.inf, np.inf
allp['stratum'] = np.searchsorted(edges, allp.copies, side='right').clip(1, 10)
allp['len_bin'] = pd.qcut(allp.Length, 3, labels=False)
allp[['acc', 'set', 'copies', 'stratum', 'Length', 'PPIDR_MDP']].to_csv(RES / 'u2os_control_strata_membership.tsv', sep='\t', index=False)


def cmh(d, flag, strat):
    num = den = e = v = a_sum = 0.0
    for _, g in d.groupby(strat):
        a = ((g.set == 'TNTome') & g[flag]).sum(); bb = ((g.set == 'TNTome') & ~g[flag]).sum()
        cc = ((g.set == 'control') & g[flag]).sum(); dd = ((g.set == 'control') & ~g[flag]).sum()
        n = a + bb + cc + dd
        if min(a + bb, cc + dd) == 0 or n < 2:
            continue
        num += a * dd / n; den += bb * cc / n
        a_sum += a; e += (a + bb) * (a + cc) / n
        v += (a + bb) * (cc + dd) * (a + cc) * (bb + dd) / (n ** 2 * (n - 1))
    x2 = (abs(a_sum - e) - 0.5) ** 2 / v
    return num / den, x2, stats.chi2.sf(x2, 1)


def van_elteren(d, col, strat):
    """Stratified Wilcoxon rank-sum test (weights 1/(n+1)), with tie correction."""
    num = var = 0.0
    for _, g in d.groupby(strat):
        m = (g.set == 'TNTome').sum(); n = len(g)
        if m == 0 or m == n:
            continue
        r = stats.rankdata(g[col])
        w = 1.0 / (n + 1)
        ties = np.unique(g[col], return_counts=True)[1]
        tc = (ties ** 3 - ties).sum() / (n * (n - 1)) if n > 1 else 0
        num += w * (r[(g.set == 'TNTome').values].sum() - m * (n + 1) / 2)
        var += w ** 2 * m * (n - m) / 12 * ((n + 1) - tc)
    z = num / np.sqrt(var)
    return z, 2 * stats.norm.sf(abs(z))


def matched(d, col, strat, n_sim=5000, seed=5):
    rng = np.random.default_rng(seed)
    pool = {s: g[col].values for s, g in d[d.set == 'control'].groupby(strat)}
    need = d[d.set == 'TNTome'].groupby(strat).size()
    need = {s: k for s, k in need.items() if s in pool}
    obs = d[(d.set == 'TNTome') & d[strat].map(lambda s: s in pool) if not isinstance(strat, list) else (d.set == 'TNTome')][col]
    sim = np.empty((n_sim, 4))
    for i in range(n_sim):
        v = np.concatenate([rng.choice(pool[s], k, replace=True) for s, k in need.items()])
        sim[i] = ((v >= 50).mean() * 100, (v < 10).mean() * 100, v.mean(), np.median(v))
    return obs, sim


st = allp.assign(HD=allp.PPIDR_MDP >= 50, MO=allp.PPIDR_MDP < 10).groupby(['stratum', 'set']).agg(
    n=('HD', 'size'), HD=('HD', 'sum'), MO=('MO', 'sum'), median_ppidr=('PPIDR_MDP', 'median'), median_copies=('copies', 'median'), median_length=('Length', 'median')).unstack()
st.columns = [f'{a}_{b_}' for a, b_ in st.columns]
for s in ('TNTome', 'control'):
    st[f'pct_HD_{s}'] = st[f'HD_{s}'] / st[f'n_{s}'] * 100
    st[f'pct_MO_{s}'] = st[f'MO_{s}'] / st[f'n_{s}'] * 100
st.to_csv(RES / 'u2os_control_by_abundance_stratum.tsv', sep='\t')
say('\nabundance strata = deciles of whole-cell copy number among TNTome proteins (1 = least abundant):')
say(st[['n_TNTome', 'n_control', 'median_copies_TNTome', 'median_copies_control', 'pct_HD_TNTome', 'pct_HD_control', 'pct_MO_TNTome', 'pct_MO_control', 'median_ppidr_TNTome', 'median_ppidr_control']].round(1).to_string())

pr = []
for p in PRED:
    col = f'PPIDR_{p}'
    d = allp.assign(HD=allp[col] >= 50, MO=allp[col] < 10)
    r0 = []
    compare(tn, ct, 'unmatched', r0, col)
    orh, x2h, ph = cmh(d, 'HD', 'stratum')
    oro, x2o, po = cmh(d, 'MO', 'stratum')
    z, pz = van_elteren(d, col, 'stratum')
    obs, sim = matched(d, col, 'stratum')
    d['cell'] = d.stratum.astype(str) + '_' + d.len_bin.astype(str)
    orh2, _, ph2 = cmh(d, 'HD', 'cell')
    oro2, _, po2 = cmh(d, 'MO', 'cell')
    z2, pz2 = van_elteren(d, col, 'cell')
    pr.append(dict(predictor=p, unmatched_pct_HD_TNTome=r0[0]['TNTome_pct_Highly Disordered'], unmatched_pct_HD_control=r0[0]['control_pct_Highly Disordered'],
                   unmatched_HD_odds_ratio=r0[0]['HD_odds_ratio'], unmatched_HD_p=r0[0]['HD_fisher_p'], unmatched_median_TNTome=r0[0]['median_TNTome'],
                   unmatched_median_control=r0[0]['median_control'], unmatched_mannwhitney_p=r0[0]['mannwhitney_p'],
                   matched_pct_HD_TNTome=(obs >= 50).mean() * 100, matched_pct_HD_control=sim[:, 0].mean(), matched_pct_HD_control_lo=np.percentile(sim[:, 0], 2.5),
                   matched_pct_HD_control_hi=np.percentile(sim[:, 0], 97.5), matched_pct_MO_TNTome=(obs < 10).mean() * 100, matched_pct_MO_control=sim[:, 1].mean(),
                   matched_median_TNTome=obs.median(), matched_median_control=sim[:, 3].mean(), matched_mean_TNTome=obs.mean(), matched_mean_control=sim[:, 2].mean(),
                   CMH_HD_odds_ratio=orh, CMH_HD_p=ph, CMH_MO_odds_ratio=oro, CMH_MO_p=po, van_Elteren_z=z, van_Elteren_p=pz,
                   CMH_HD_odds_ratio_abundance_and_length=orh2, CMH_HD_p_abundance_and_length=ph2, CMH_MO_odds_ratio_abundance_and_length=oro2,
                   CMH_MO_p_abundance_and_length=po2, van_Elteren_z_abundance_and_length=z2, van_Elteren_p_abundance_and_length=pz2))
    if p == 'MDP':
        say(f'\nMDP consensus, matched on whole-cell abundance ({len(obs)} TNTome proteins; control resampled 5,000 times with the same abundance profile):')
        say(f'   highly disordered: TNTome {(obs >= 50).mean() * 100:.1f}% vs matched control {sim[:, 0].mean():.1f}% (95% interval {np.percentile(sim[:, 0], 2.5):.1f}-{np.percentile(sim[:, 0], 97.5):.1f}); '
            f'share of resamples at or above the TNTome value {(sim[:, 0] >= (obs >= 50).mean() * 100).mean():.4f}')
        say(f'   mostly ordered:    TNTome {(obs < 10).mean() * 100:.1f}% vs {sim[:, 1].mean():.1f}% ({np.percentile(sim[:, 1], 2.5):.1f}-{np.percentile(sim[:, 1], 97.5):.1f})')
        say(f'   mean PPIDR:        TNTome {obs.mean():.1f} vs {sim[:, 2].mean():.1f} ({np.percentile(sim[:, 2], 2.5):.1f}-{np.percentile(sim[:, 2], 97.5):.1f}); median {obs.median():.1f} vs {sim[:, 3].mean():.1f} ({np.percentile(sim[:, 3], 2.5):.1f}-{np.percentile(sim[:, 3], 97.5):.1f})')
        say(f'   Cochran-Mantel-Haenszel across abundance strata: highly disordered odds ratio {orh:.2f} (chi-square {x2h:.1f}, p = {ph:.2e}); mostly ordered odds ratio {oro:.2f} (p = {po:.2e})')
        say(f'   van Elteren stratified rank test on PPIDR: z = {z:.2f}, p = {pz:.2e} (positive z = TNTome more disordered)')
        say(f'   matched on abundance and length tertile: highly disordered odds ratio {orh2:.2f} (p = {ph2:.2e}); mostly ordered odds ratio {oro2:.2f} (p = {po2:.2e}); van Elteren z = {z2:.2f}, p = {pz2:.2e}')
        rows.append(dict(comparison='TNTome vs abundance-matched control (resampled)', predictor='MDP', n_TNTome=len(obs), n_control=int((allp.set == 'control').sum()),
                         median_TNTome=obs.median(), median_control=sim[:, 3].mean(), mean_TNTome=obs.mean(), mean_control=sim[:, 2].mean(),
                         **{'TNTome_pct_Highly Disordered': (obs >= 50).mean() * 100, 'control_pct_Highly Disordered': sim[:, 0].mean(),
                            'TNTome_pct_Mostly Ordered': (obs < 10).mean() * 100, 'control_pct_Mostly Ordered': sim[:, 1].mean()},
                         HD_odds_ratio=orh, HD_fisher_p=ph, MO_odds_ratio=oro, MO_fisher_p=po, mannwhitney_p=pz))
P = pd.DataFrame(pr)
P.to_csv(RES / 'u2os_control_by_predictor.tsv', sep='\t', index=False)
say('\nby predictor (percent highly disordered; CMH = abundance-stratified odds ratio for being highly disordered):')
say(P[['predictor', 'unmatched_pct_HD_TNTome', 'unmatched_pct_HD_control', 'unmatched_HD_odds_ratio', 'unmatched_HD_p', 'matched_pct_HD_TNTome', 'matched_pct_HD_control',
       'CMH_HD_odds_ratio', 'CMH_HD_p', 'CMH_MO_odds_ratio', 'CMH_MO_p', 'van_Elteren_z', 'van_Elteren_p']].round(4).to_string(index=False))

# ---- sensitivity of the matched result (MDP) -------------------------------------
say('\nsensitivity of the abundance-matched result (MDP consensus, highly disordered):')
sens = []
d0 = allp.assign(HD=allp.PPIDR_MDP >= 50, MO=allp.PPIDR_MDP < 10)
# (a) only strata where the control pool is large enough to resample
big = st.index[st.n_control >= 20]
d = d0[d0.stratum.isin(big)]
o, x2, p_ = cmh(d, 'HD', 'stratum')
obs, sim = matched(d, 'PPIDR_MDP', 'stratum')
sens.append(dict(analysis=f'strata with at least 20 control proteins (strata {big.min()}-{big.max()})', n_TNTome=int((d.set == 'TNTome').sum()), n_control=int((d.set == 'control').sum()),
                 pct_HD_TNTome=(obs >= 50).mean() * 100, pct_HD_control=sim[:, 0].mean(), lo=np.percentile(sim[:, 0], 2.5), hi=np.percentile(sim[:, 0], 97.5), odds_ratio=o, p=p_))
# (b) common support: drop control proteins less abundant than the least abundant TNTome protein, 20 finer strata
lo_ = tb.copies.min()
d = d0[d0.copies >= lo_].copy()
e20 = np.quantile(d[d.set == 'TNTome'].copies, np.linspace(0, 1, 21)); e20[0], e20[-1] = -np.inf, np.inf
d['s20'] = np.searchsorted(e20, d.copies, side='right').clip(1, 20)
o, x2, p_ = cmh(d, 'HD', 's20')
sens.append(dict(analysis=f'common abundance range only (>= {lo_:,.0f} copies), 20 strata', n_TNTome=int((d.set == 'TNTome').sum()), n_control=int((d.set == 'control').sum()),
                 pct_HD_TNTome=d[d.set == 'TNTome'].HD.mean() * 100, pct_HD_control=np.nan, odds_ratio=o, p=p_))
# (c) caliper matching: each TNTome protein paired with a random control within 0.1 log10 copies
rng = np.random.default_rng(11)
cl = np.log10(d0[d0.set == 'control'].copies.values); ch = d0[d0.set == 'control'].HD.values; cm = d0[d0.set == 'control'].PPIDR_MDP.values
order = np.argsort(cl); cl, ch, cm = cl[order], ch[order], cm[order]
tl = np.log10(d0[d0.set == 'TNTome'].copies.values); th = d0[d0.set == 'TNTome'].HD.values
lo_i, hi_i = np.searchsorted(cl, tl - 0.1), np.searchsorted(cl, tl + 0.1)
ok = hi_i > lo_i
simc = np.array([ch[rng.integers(lo_i[ok], hi_i[ok])].mean() * 100 for _ in range(5000)])
sens.append(dict(analysis='caliper matching, control within 0.1 log10 copies of each TNTome protein', n_TNTome=int(ok.sum()), n_control=int(len(np.unique(np.concatenate([np.arange(a, b_) for a, b_ in zip(lo_i[ok], hi_i[ok])])))),
                 pct_HD_TNTome=th[ok].mean() * 100, pct_HD_control=simc.mean(), lo=np.percentile(simc, 2.5), hi=np.percentile(simc, 97.5), odds_ratio=np.nan, p=(simc >= th[ok].mean() * 100).mean()))
# (d) without the ribosomal and mitochondrial proteins of the TNTome, and (e) one entry per gene / reviewed entries
tt = t.rename(columns={'UniProt_ID': 'acc'}).set_index('acc')
for lab, drop in [('TNTome without ribosomal and mitochondrial proteins', set(tt.index[tt.Is_Ribosomal.astype(bool) | tt.Is_Mitochondrial.astype(bool)])),
                  ('TNTome without unreviewed (TrEMBL) entries', set(tt.index[tt.Is_TrEMBL_entry.astype(bool)])),
                  ('TNTome proteins detected in all 12 preparations only', set(tt.index[tt.N_preps_detected < 12]))]:
    d = d0[~((d0.set == 'TNTome') & d0.acc.isin(drop))]
    o, x2, p_ = cmh(d, 'HD', 'stratum')
    sens.append(dict(analysis=lab, n_TNTome=int((d.set == 'TNTome').sum()), n_control=int((d.set == 'control').sum()), pct_HD_TNTome=d[d.set == 'TNTome'].HD.mean() * 100, pct_HD_control=np.nan, odds_ratio=o, p=p_))
# (f) thresholds other than 50 %
for thr in (30, 40, 60, 70):
    d = d0.assign(F=d0.PPIDR_MDP >= thr)
    o, x2, p_ = cmh(d, 'F', 'stratum')
    sens.append(dict(analysis=f'PPIDR >= {thr}% instead of 50%', n_TNTome=int((d.set == 'TNTome').sum()), n_control=int((d.set == 'control').sum()), pct_HD_TNTome=d[d.set == 'TNTome'].F.mean() * 100,
                     pct_HD_control=d[d.set == 'control'].F.mean() * 100, odds_ratio=o, p=p_))
S = pd.DataFrame(sens)
S.to_csv(RES / 'u2os_control_sensitivity.tsv', sep='\t', index=False)
say(S.round(4).to_string(index=False))
say('   (pct_HD_control is the matched estimate where a resampling was done, the unmatched share for the threshold rows, empty otherwise; odds_ratio and p are Cochran-Mantel-Haenszel, or the resampling p for the caliper row)')

# ---- CH-CDF quadrants and long disordered regions --------------------------------
both = pd.concat([tn, ct]).reset_index(drop=True)
q = pd.crosstab(both.CH_CDF_Quadrant, both.set)
qp = (q / q.sum() * 100).round(1)
chi = stats.chi2_contingency(q.values)
say(f'\nCH-CDF quadrants (unmatched), chi-square = {chi[0]:.1f}, p = {chi[1]:.2e}:')
say(pd.concat([q, qp.add_suffix('_pct')], axis=1).to_string())
d = allp.assign(Q1=allp.CH_CDF_Quadrant == 'Q1_Disordered', Q3=allp.CH_CDF_Quadrant == 'Q3_Ordered', IDR30=allp.Longest_IDR_Length >= 30, IDR50=allp.Longest_IDR_Length >= 50)
qrows = []
for f, lab in [('Q1', 'CH-CDF disordered quadrant'), ('Q3', 'CH-CDF ordered quadrant'), ('IDR30', 'disordered region of 30 residues or more'), ('IDR50', 'disordered region of 50 residues or more')]:
    o, x2, p = cmh(d, f, 'stratum')
    a_, c_ = d[d.set == 'TNTome'][f].mean() * 100, d[d.set == 'control'][f].mean() * 100
    qrows.append(dict(feature=lab, pct_TNTome=a_, pct_control_unmatched=c_, abundance_stratified_odds_ratio=o, CMH_p=p))
Q = pd.DataFrame(qrows)
Q.to_csv(RES / 'u2os_control_quadrants.tsv', sep='\t', index=False)
say(Q.round(4).to_string(index=False))

# ---- disorder against abundance over the whole proteome ---------------------------
r = stats.spearmanr(allp.copies, allp.PPIDR_MDP)
dec = pd.qcut(allp.copies.rank(method='first'), 10, labels=False)
say(f'\ndisorder vs whole-cell abundance over all {len(allp)} quantified U2OS proteins: Spearman rho = {r[0]:.3f}, p = {r[1]:.1e}')
say('   highly disordered share by abundance decile of the whole proteome (low to high): ' + ', '.join(f'{x:.1f}' for x in (allp.PPIDR_MDP >= 50).groupby(dec).mean() * 100))
say('   TNTome share of each decile: ' + ', '.join(f'{x:.1f}' for x in (allp.set == 'TNTome').groupby(dec).mean() * 100))

R = pd.DataFrame(rows)
R.to_csv(RES / 'u2os_control_comparisons.tsv', sep='\t', index=False)
say('\nsummary (MDP consensus):')
say(R[['comparison', 'n_TNTome', 'n_control', 'median_TNTome', 'median_control', 'TNTome_pct_Highly Disordered', 'control_pct_Highly Disordered',
       'TNTome_pct_Mostly Ordered', 'control_pct_Mostly Ordered', 'chi2_p', 'HD_odds_ratio', 'HD_fisher_p', 'mannwhitney_p']].round(4).to_string(index=False))
(RES / 'u2os_control_report.txt').write_text('\n'.join(L) + '\n')
