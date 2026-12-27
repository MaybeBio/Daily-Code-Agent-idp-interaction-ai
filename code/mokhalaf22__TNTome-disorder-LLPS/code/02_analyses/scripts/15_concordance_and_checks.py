#!/usr/bin/env python3
"""Concordance between classification schemes, predictor dependence, entry redundancy, and
abundance in the whole cell (Table 3 of the paper and several statements of the Results).
Outputs: results/concordance_*.tsv, results/checks_report.txt
"""
import numpy as np, pandas as pd
from scipy import stats
from common import PART1, EXTERNAL, RES, CLASS_ORDER, classify, protein_table

t = protein_table()
t['HD'] = t.Disorder_Classification == 'Highly Disordered'
t['DRV'] = t.HD & (t.LLPS_driver == True)
L = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    L.append(s)


say('=== Disorder class versus CH-CDF quadrant ===')
ct = pd.crosstab(t.Disorder_Classification, t.CH_CDF_Quadrant).reindex(CLASS_ORDER)
ct.to_csv(RES / 'concordance_class_by_quadrant.tsv', sep='\t')
say(ct.to_string())
chi = stats.chi2_contingency(ct)
say(f'chi-square = {chi[0]:.1f}, df = {chi[2]}, p = {chi[1]:.1e}; Cramer V = {np.sqrt(chi[0] / (ct.values.sum() * (min(ct.shape) - 1))):.2f}')
say('row percentages:')
say((ct.div(ct.sum(axis=1), axis=0) * 100).round(1).to_string())
say('quadrant definitions in the data: ' + '; '.join(f'{q}: dCDF {"<" if d.dCDF.max() < 0 else ">="} 0, dCH {"<" if d.dCH.max() < 0 else ">="} 0, n = {len(d)}' for q, d in t.dropna(subset=['dCDF']).groupby('CH_CDF_Quadrant')))
d = t[t.Disorder_Classification == 'Mostly Ordered']
say(f'mostly ordered proteins predicted compact and ordered by both CH and CDF: {int(((d.dCDF >= 0) & (d.dCH < 0)).sum())} of {len(d)}; highly disordered proteins with dCDF < 0: {int((t[t.HD].dCDF < 0).sum())} of {int(t.HD.sum())}')
say(f'PPIDR vs dCDF: Spearman rho = {stats.spearmanr(t.PPIDR_MDP, t.dCDF, nan_policy="omit")[0]:.3f}; PPIDR vs dCH: rho = {stats.spearmanr(t.PPIDR_MDP, t.dCH, nan_policy="omit")[0]:.3f}')


def kappa(x, y):
    """share of proteins on which two binary classifications agree, and Cohen's kappa"""
    x, y = np.asarray(x, bool), np.asarray(y, bool)
    po = (x == y).mean()
    pe = x.mean() * y.mean() + (1 - x.mean()) * (1 - y.mean())
    return po, (po - pe) / (1 - pe)


c = t[t.PPIDR_MDP.notna() & t.dCDF.notna()]
cdf_dis, q = c.dCDF < 0, c.CH_CDF_Quadrant
assert (cdf_dis == q.isin(['Q3_Disordered', 'Q2_Mixed'])).all() and len(c) == ct.values.sum()
say('agreement of binary divisions (share of proteins classified alike, Cohen kappa):')
for lab, x, y in [('disordered by CDF (Q2 or Q3) versus PPIDR >= 30%', cdf_dis, c.PPIDR_MDP >= 30), ('disordered by CDF (Q2 or Q3) versus PPIDR >= 50%', cdf_dis, c.PPIDR_MDP >= 50),
                  ('disordered by CDF (Q2 or Q3) versus PPIDR >= 10%', cdf_dis, c.PPIDR_MDP >= 10), ('Q3 versus highly disordered', q == 'Q3_Disordered', c.PPIDR_MDP >= 50),
                  ('Q1 versus PPIDR < 30%', q == 'Q1_Ordered', c.PPIDR_MDP < 30)]:
    po, k = kappa(x, y)
    say(f'   {lab}: n = {int(np.sum(x))} and {int(np.sum(y))}; agreement {po * 100:.1f}%, kappa = {k:.2f}')
say(f'highly disordered proteins in Q2 or Q3: {int((cdf_dis & (c.PPIDR_MDP >= 50)).sum())} of {int((c.PPIDR_MDP >= 50).sum())}; Q1 proteins with PPIDR < 30%: {int(((q == "Q1_Ordered") & (c.PPIDR_MDP < 30)).sum())} of {int((q == "Q1_Ordered").sum())}')
say('median PPIDR by quadrant: ' + str(c.groupby('CH_CDF_Quadrant').PPIDR_MDP.median().round(1).to_dict()) + f'; Kruskal-Wallis p = {stats.kruskal(*[g.PPIDR_MDP for _, g in c.groupby("CH_CDF_Quadrant")]).pvalue:.1e}')
sp1, sp2 = stats.spearmanr(c.PPIDR_MDP, c.dCDF), stats.spearmanr(c.PPIDR_MDP, c.dCH)
say(f'PPIDR vs dCDF: rho = {sp1[0]:.2f}, p = {sp1[1]:.1e}; PPIDR vs dCH: rho = {sp2[0]:.2f}, p = {sp2[1]:.1e}')
# the cross-tabulation with totals and row percentages, for the manuscript table and Supplementary Data 1
QN = {'Q1_Ordered': 'Q1_ordered_by_both', 'Q2_Mixed': 'Q2_mixed', 'Q3_Disordered': 'Q3_disordered_by_both', 'Q4_Unusual': 'Q4_unusual'}
x = ct[list(QN)].rename(columns=QN).copy()
x.loc['All proteins'] = x.sum()
x['Total'] = x.sum(axis=1)
for col in QN.values():
    x['pct_' + col] = x[col] / x.Total * 100
x.index.name = 'Disorder_class'
x.reset_index().to_csv(RES / 'concordance_class_by_quadrant_table.tsv', sep='\t', index=False)

say('\n=== Class distribution by predictor ===')
rows = []
for p in ['MDP', 'VSL2B', 'VLXT', 'VL3', 'IUPred_S', 'IUPred_L', 'PONDR_FIT']:
    v = t[f'PPIDR_{p}'].dropna()
    c = v.map(classify).value_counts()
    rows.append(dict(predictor=p, n=len(v), mean_PPIDR=v.mean(), median_PPIDR=v.median(), **{k: int(c.get(k, 0)) for k in CLASS_ORDER},
                     pct_highly_disordered=c.get('Highly Disordered', 0) / len(v) * 100, pct_mostly_ordered=c.get('Mostly Ordered', 0) / len(v) * 100,
                     spearman_with_MDP=stats.spearmanr(v, t.loc[v.index, 'PPIDR_MDP'])[0]))
P = pd.DataFrame(rows)
P.to_csv(RES / 'concordance_predictors.tsv', sep='\t', index=False)
say(P.round(2).to_string(index=False))
strict = t[[f'PPIDR_{p}' for p in ['VSL2B', 'VLXT', 'VL3', 'IUPred_S', 'IUPred_L', 'PONDR_FIT']]].ge(50).sum(axis=1)
say(f'proteins called highly disordered by all six individual predictors: {int((strict == 6).sum())}; by at least four: {int((strict >= 4).sum())}; by none: {int((strict == 0).sum())}')

say('\n=== RIDAO consensus versus D2P2 over the whole TNTome ===')
d2 = pd.read_csv(EXTERNAL / 'd2p2_full_tntome_2026-03' / 'd2p2_recoverd' / 'd2p2_summary_updated.tsv', sep='\t')
d2 = d2[d2.Found_in_D2P2 == True].drop_duplicates('UniProt_ID')
x = t.merge(d2, on='UniProt_ID').dropna(subset=['PPIDR_MDP', 'Consensus_Disorder_Pct'])
say(f'proteins found in D2P2: {len(d2)} of {len(t)}; compared: {len(x)}; Pearson r = {stats.pearsonr(x.PPIDR_MDP, x.Consensus_Disorder_Pct)[0]:.3f}; Spearman rho = {stats.spearmanr(x.PPIDR_MDP, x.Consensus_Disorder_Pct)[0]:.3f}; '
    f'mean absolute difference = {(x.PPIDR_MDP - x.Consensus_Disorder_Pct).abs().mean():.2f} points; same class: {(x.PPIDR_MDP.map(classify) == x.Consensus_Disorder_Pct.map(classify)).mean() * 100:.1f}%')
h = x[x.HD]
say(f'restricted to the highly disordered set (as in the manuscript): n = {len(h)}, Pearson r = {stats.pearsonr(h.PPIDR_MDP, h.Consensus_Disorder_Pct)[0]:.3f}')
x[['UniProt_ID', 'Gene', 'PPIDR_MDP', 'Consensus_Disorder_Pct']].rename(columns={'Consensus_Disorder_Pct': 'D2P2_consensus_pct'}).to_csv(RES / 'concordance_d2p2_full.tsv', sep='\t', index=False)

say('\n=== Entry redundancy ===')
dup = t[t.Gene.duplicated(keep=False) & t.Gene.notna()].sort_values('Gene')
say(f'entries {len(t)}; distinct genes {t.Gene.nunique()}; entries without a gene name {int(t.Gene.isna().sum())}; unreviewed (TrEMBL) entries {int(t.Is_TrEMBL_entry.sum())}')
say(dup[['Gene', 'UniProt_ID', 'Length', 'PPIDR_MDP', 'Disorder_Classification', 'pLLPS', 'Is_TrEMBL_entry']].round(2).to_string(index=False))
one = t.sort_values(['Is_TrEMBL_entry', 'Mean_iBAQ'], ascending=[True, False]).drop_duplicates('Gene')
c = one.Disorder_Classification.value_counts()
say(f'one entry per gene (reviewed entry preferred): n = {len(one)}; classes {[int(c.get(k, 0)) for k in CLASS_ORDER]} = {[round(c.get(k, 0) / one.PPIDR_MDP.notna().sum() * 100, 1) for k in CLASS_ORDER]} %; drivers among scored highly disordered: {int(one.DRV.sum())} of {int((one.HD & one.pLLPS.notna()).sum())}')

say('\n=== Abundance in the TNT fraction versus the whole U2OS cell (Beck et al. 2011 copy numbers) ===')
b = pd.read_csv(RES / 'beck2011_copies_per_cell.tsv', sep='\t').dropna(subset=['copies_per_cell'])
say(f'U2OS proteins with a copy number: {len(b)}; in the TNTome: {int(b.in_TNTome.sum())}')
b['decile'] = pd.qcut(b.copies_per_cell.rank(method='first'), 10, labels=False) + 1
cap = b.groupby('decile').agg(n=('acc', 'size'), in_TNTome=('in_TNTome', 'sum'), median_copies=('copies_per_cell', 'median'))
cap['pct_in_TNTome'] = cap.in_TNTome / cap.n * 100
cap.to_csv(RES / 'abundance_capture_by_cell_copy_decile.tsv', sep='\t')
say('share of U2OS proteins found in the TNTome, by whole-cell abundance decile (1 = least abundant):')
say(cap.round(1).to_string())
say(f'median copies per cell: TNTome proteins {b[b.in_TNTome].copies_per_cell.median():.0f}; other U2OS proteins {b[~b.in_TNTome].copies_per_cell.median():.0f}; Mann-Whitney p = {stats.mannwhitneyu(b[b.in_TNTome].copies_per_cell, b[~b.in_TNTome].copies_per_cell).pvalue:.1e}')
y = t.dropna(subset=['U2OS_copies_per_cell_Beck2011', 'Mean_iBAQ']).copy()
y = y[(y.U2OS_copies_per_cell_Beck2011 > 0) & (y.Mean_iBAQ > 0)]
lx, ly = np.log10(y.U2OS_copies_per_cell_Beck2011), np.log10(y.Mean_iBAQ)
fit = stats.linregress(lx, ly)
say(f'TNT iBAQ vs whole-cell copies (n = {len(y)}): Spearman rho = {stats.spearmanr(lx, ly)[0]:.3f}; log-log slope = {fit.slope:.2f}, R2 = {fit.rvalue ** 2:.2f}')
y['TNT_enrichment_residual'] = ly - (fit.intercept + fit.slope * lx)
role = pd.read_csv(RES / 'role_class_per_protein.tsv', sep='\t')
y = y.merge(role, on='UniProt_ID', how='left')
rows = []
for lab, d in list(y.groupby('Role_class')) + [('Predicted drivers', y[y.DRV]), ('Driver-network hubs', y[y.STRING_Is_Hub == True]), ('Highly disordered', y[y.HD]), ('Mostly ordered', y[y.Disorder_Classification == 'Mostly Ordered'])]:
    w = stats.wilcoxon(d.TNT_enrichment_residual) if len(d) > 5 else None
    rows.append(dict(group=lab, n=len(d), median_cell_copies=d.U2OS_copies_per_cell_Beck2011.median(), median_residual_log10=d.TNT_enrichment_residual.median(),
                     fold_vs_expected=10 ** d.TNT_enrichment_residual.median(), pct_above_expected=(d.TNT_enrichment_residual > 0).mean() * 100, wilcoxon_p=w.pvalue if w else np.nan))
Rz = pd.DataFrame(rows)
Rz.to_csv(RES / 'abundance_tnt_vs_cell_by_group.tsv', sep='\t', index=False)
say('TNT abundance relative to what whole-cell abundance predicts (residual of the log-log fit; above 0 = over-represented in the TNT fraction):')
say(Rz.round(3).to_string(index=False))
hub = y[y.STRING_Is_Hub == True].sort_values('TNT_enrichment_residual', ascending=False)
say('hubs:', ', '.join(f'{g} {10 ** r:.1f}x' for g, r in zip(hub.Gene, hub.TNT_enrichment_residual)))
y[['UniProt_ID', 'Gene', 'U2OS_copies_per_cell_Beck2011', 'Mean_iBAQ', 'TNT_enrichment_residual']].to_csv(RES / 'abundance_tnt_vs_cell_per_protein.tsv', sep='\t', index=False)

say('\n=== Detection across the 12 preparations ===')
for lab, d in [('all', t), ('predicted drivers', t[t.DRV]), ('other proteins', t[~t.DRV]), ('driver-network hubs', t[t.STRING_Is_Hub == True]), ('highly disordered', t[t.HD]), ('mostly ordered', t[t.Disorder_Classification == 'Mostly Ordered'])]:
    say(f'   {lab}: n = {len(d)}; detected in all 12: {(d.N_preps_detected == 12).mean() * 100:.1f}%; median abundance percentile {d.iBAQ_percentile.median():.0f}')
(RES / 'checks_report.txt').write_text('\n'.join(L) + '\n')
