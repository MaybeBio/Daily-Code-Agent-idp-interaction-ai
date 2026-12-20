"""Which U2OS proteins are found in the TNT fraction?

The U2OS proteome of Beck et al. 2011 is split into the proteins of the TNTome and the control (all others).
Membership of the TNTome is related to whole-cell abundance, to the curated cellular location and to the
UniProt keyword "RNA-binding", which is defined in the same way for both sets. Comparisons at equal abundance
use the Cochran-Mantel-Haenszel test across the ten abundance strata of 06_u2os_control_analysis.py.
Needs 02_build_protein_table.py, 06_u2os_control_analysis.py, 13_compartments_enrichment.py,
19_fetch_control_locations.py and 21_fetch_keywords.py. The location rule is the one of 20_location_role_table.py (in common.py).
Outputs: results/tntome_membership_by_abundance.tsv, tntome_membership_by_location.tsv,
         tntome_membership_rna_binding.tsv, tntome_membership_robustness.tsv, tntome_membership_table.tsv,
         uniprot_keyword_rna_binding_per_protein.tsv, tntome_membership_report.txt
"""
import numpy as np, pandas as pd
from scipy import stats
from common import RES, EXTERNAL, protein_table, uniprot_primary, clean_location, bh

L = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    L.append(s)


def cmh(d, flag, strat='stratum'):
    """Cochran-Mantel-Haenszel common odds ratio of carrying the flag, TNTome against control, and its test."""
    num = den = e = v = a_sum = 0.0
    for _, g in d.groupby(strat):
        x = ((g.set == 'TNTome') & g[flag]).sum(); bb = ((g.set == 'TNTome') & ~g[flag]).sum()
        cc = ((g.set == 'control') & g[flag]).sum(); dd = ((g.set == 'control') & ~g[flag]).sum()
        n = x + bb + cc + dd
        if min(x + bb, cc + dd) == 0 or n < 2:
            continue
        num += x * dd / n; den += bb * cc / n
        a_sum += x; e += (x + bb) * (x + cc) / n
        v += (x + bb) * (cc + dd) * (x + cc) * (bb + dd) / (n ** 2 * (n - 1))
    if den == 0 or v == 0:
        return np.nan, np.nan
    return num / den, stats.chi2.sf((abs(a_sum - e) - 0.5) ** 2 / v, 1)


def compare(d, flag):
    a = d[d.set == 'TNTome'][flag]; c = d[d.set == 'control'][flag]
    o, p = stats.fisher_exact([[a.sum(), (~a).sum()], [c.sum(), (~c).sum()]])
    om, pm = cmh(d, flag)
    return dict(n_TNTome=int(a.sum()), pct_TNTome=a.mean() * 100, n_control=int(c.sum()), pct_control=c.mean() * 100, odds_ratio=o, p=p, odds_ratio_equal_abundance=om, p_equal_abundance=pm)


t = protein_table()
mem = pd.read_csv(RES / 'u2os_control_strata_membership.tsv', sep='\t')
loc = pd.read_csv(EXTERNAL / 'uniprot_location_u2os_control_2026-12' / 'uniprot_location_u2os_control.tsv', sep='\t')
loc['Localization_primary'] = clean_location(loc['Subcellular location [CC]']).map(uniprot_primary)
kw = pd.read_csv(EXTERNAL / 'uniprot_keywords_tntome_and_control_2026-12' / 'uniprot_keywords_tntome_and_control.tsv', sep='\t')
kws = kw.set_index('Entry').Keywords.fillna('').map(lambda s: {x.strip() for x in s.split(';')})
role = pd.read_csv(RES / 'role_class_per_protein.tsv', sep='\t').set_index('UniProt_ID').Role_class

allp = pd.concat([pd.DataFrame({'acc': t.UniProt_ID, 'set': 'TNTome'}), pd.DataFrame({'acc': mem[mem.set == 'control'].acc, 'set': 'control'})], ignore_index=True)
allp['RNA_binding_UniProt_keyword'] = allp.acc.map(lambda a: 'RNA-binding' in kws[a])
allp['Translation_UniProt_keyword'] = allp.acc.map(lambda a: bool(kws[a] & {'Ribosomal protein', 'Protein biosynthesis'}))
assert allp.acc.is_unique and len(allp) == 7359
allp.to_csv(RES / 'uniprot_keyword_rna_binding_per_protein.tsv', sep='\t', index=False)
b = mem.copy()
b['Localization_primary'] = b.acc.map(pd.concat([t.set_index('UniProt_ID').Localization_primary, loc.set_index('Entry').Localization_primary]))
assert b.Localization_primary.notna().all() and b.acc.is_unique and b.acc.isin(kws.index).all()
b['kw_rna_binding'] = b.acc.map(lambda a: 'RNA-binding' in kws[a])
b['kw_rna_binding_or_mrna'] = b.acc.map(lambda a: bool(kws[a] & {'RNA-binding', 'mRNA processing', 'mRNA splicing'}))
b['kw_translation'] = b.acc.map(lambda a: bool(kws[a] & {'Ribosomal protein', 'Protein biosynthesis'}))
b['nuclear'] = b.Localization_primary.isin(['Nucleus only', 'Nucleus and cytoplasm'])
say(f'U2OS proteins with whole-cell copy numbers and disorder predictions: {len(b)} (TNTome {int((b.set == "TNTome").sum())}, control {int((b.set == "control").sum())})')

# ---------------------------------------------------------------- detection against abundance
say('\n=== Share of the U2OS proteome found in the TNTome, by whole-cell abundance ===')
g = b.groupby('stratum')
A = pd.DataFrame({'copies_min': g.copies.min(), 'copies_max': g.copies.max(), 'n_U2OS': g.size(), 'n_in_TNTome': g.set.apply(lambda s: int((s == 'TNTome').sum()))})
A['pct_in_TNTome'] = A.n_in_TNTome / A.n_U2OS * 100
A.reset_index().to_csv(RES / 'tntome_membership_by_abundance.tsv', sep='\t', index=False)
say(A.round(1).to_string())
r = stats.spearmanr(b.copies, b.set == 'TNTome')
say(f'median copies per cell: TNTome {b[b.set == "TNTome"].copies.median():,.0f}; control {b[b.set == "control"].copies.median():,.0f}; Mann-Whitney p = {stats.mannwhitneyu(b[b.set == "TNTome"].copies, b[b.set == "control"].copies).pvalue:.1e}')

# ---------------------------------------------------------------- by curated location
say('\n=== Membership of the TNTome by curated location (odds ratio above 1: over-represented in the TNTome) ===')
rows = []
for name in ['Cell membrane / junction', 'Secreted', 'Cytoskeleton', 'Cytoplasm', 'Nucleus and cytoplasm', 'Nucleus only', 'Mitochondrion', 'ER / Golgi / endo-lysosomal', 'Other', 'No curated location']:
    b['f'] = b.Localization_primary == name
    rows.append(dict(location=name, **compare(b, 'f')))
b['f'] = b.nuclear
rows.append(dict(location='Any nuclear annotation (the two nuclear classes together)', **compare(b, 'f')))
Lc = pd.DataFrame(rows)
k = Lc.index[(Lc.n_TNTome >= 10) & ~Lc.location.str.startswith('Any nuclear')]            # the nine locations with at least 10 TNTome proteins, as in 20_location_role_table.py
assert len(k) == 9
Lc.loc[k, 'fdr'] = bh(Lc.loc[k, 'p'].values); Lc.loc[k, 'fdr_equal_abundance'] = bh(Lc.loc[k, 'p_equal_abundance'].values)
Lc.to_csv(RES / 'tntome_membership_by_location.tsv', sep='\t', index=False)
say(Lc.round({'pct_TNTome': 1, 'pct_control': 1, 'odds_ratio': 2, 'odds_ratio_equal_abundance': 2}).to_string(index=False, float_format=lambda v: f'{v:.3g}'))

# ---------------------------------------------------------------- hubs
say('\n=== Whole-cell abundance of the hubs of the driver network ===')
pct = lambda v: (b.copies < v).mean() * 100
h = b[b.acc.isin(t.UniProt_ID[t.STRING_Is_Hub == True])]
hp = h.copies.map(pct)
say(f'hubs with copy numbers: {len(h)} of 21; median {h.copies.median():,.0f} copies per cell (range {h.copies.min():,.0f}-{h.copies.max():,.0f}); percentile among U2OS proteins: median {hp.median():.1f}, minimum {hp.min():.1f}; '
    f'among the 10% most abundant: {int((hp >= 90).sum())}; in the two highest abundance strata: {int((h.stratum >= 9).sum())}')
tn = b[b.set == 'TNTome']
say(f'all TNTome proteins: median percentile {tn.copies.map(pct).median():.1f}')

# ---------------------------------------------------------------- RNA-binding proteins, same definition in both sets
say('\n=== RNA-binding proteins by UniProt keyword ===')
rc = tn.acc.map(role) == 'RNA-binding / RNA processing'
say(f'agreement with the role class of the manuscript among TNTome proteins: role class {int(rc.sum())}; keyword "RNA-binding" {int(tn.kw_rna_binding.sum())}; both {int((rc & tn.kw_rna_binding).sum())}; '
    f'keyword "RNA-binding", "mRNA processing" or "mRNA splicing" {int(tn.kw_rna_binding_or_mrna.sum())}; both {int((rc & tn.kw_rna_binding_or_mrna).sum())}')
ta = allp[allp.set == 'TNTome']
say(f'all {len(ta)} TNTome proteins: keyword "RNA-binding" {int(ta.RNA_binding_UniProt_keyword.sum())}; by role class of the manuscript:',
    ta[ta.RNA_binding_UniProt_keyword].acc.map(role).value_counts().to_dict())
say(f'TNTome proteins with copy numbers and the keyword ({int(tn.kw_rna_binding.sum())}) by role class:', tn[tn.kw_rna_binding].acc.map(role).value_counts().to_dict())
say(f'TNTome proteins with copy numbers, keyword "RNA-binding" without the translation keywords ({int((tn.kw_rna_binding & ~tn.kw_translation).sum())}) by role class:',
    tn[tn.kw_rna_binding & ~tn.kw_translation].acc.map(role).value_counts().to_dict())
hub_acc = set(t.UniProt_ID[t.STRING_Is_Hub == True])
say(f'hubs with the keyword: {int(ta[ta.acc.isin(hub_acc)].RNA_binding_UniProt_keyword.sum())} of 21; without:', sorted(t.set_index('UniProt_ID').Gene[list(set(ta[ta.acc.isin(hub_acc) & ~ta.RNA_binding_UniProt_keyword].acc))]))
rows = []
for lab, flag in (('RNA-binding (keyword)', b.kw_rna_binding), ('RNA-binding, mRNA processing or mRNA splicing (keywords)', b.kw_rna_binding_or_mrna),
                  ('RNA-binding (keyword), any nuclear annotation', b.kw_rna_binding & b.nuclear), ('RNA-binding (keyword), nucleus only', b.kw_rna_binding & (b.Localization_primary == 'Nucleus only')),
                  ('RNA-binding (keyword), nucleus and cytoplasm', b.kw_rna_binding & (b.Localization_primary == 'Nucleus and cytoplasm')),
                  ('RNA-binding (keyword), no nuclear annotation', b.kw_rna_binding & ~b.nuclear),
                  ('RNA-binding (keyword), without ribosomal proteins and protein biosynthesis (keywords)', b.kw_rna_binding & ~b.kw_translation),
                  ('RNA-binding (keyword), without ribosomal proteins and protein biosynthesis, nucleus only', b.kw_rna_binding & ~b.kw_translation & (b.Localization_primary == 'Nucleus only')),
                  ('RNA-binding (keyword), without ribosomal proteins and protein biosynthesis, nucleus and cytoplasm', b.kw_rna_binding & ~b.kw_translation & (b.Localization_primary == 'Nucleus and cytoplasm')),
                  ('Ribosomal proteins and protein biosynthesis (keywords)', b.kw_translation)):
    b['f'] = flag
    rows.append(dict(group=lab, **compare(b, 'f')))
Rb = pd.DataFrame(rows)
b['f'] = b.kw_rna_binding
o2, p2 = cmh(b.assign(k=b.stratum.astype(str) + '|' + b.Localization_primary), 'f', 'k')
Rb.to_csv(RES / 'tntome_membership_rna_binding.tsv', sep='\t', index=False)
say(Rb.round({'pct_TNTome': 1, 'pct_control': 1, 'odds_ratio': 2, 'odds_ratio_equal_abundance': 2}).to_string(index=False, float_format=lambda v: f'{v:.3g}'))
say(f'RNA-binding (keyword) at equal abundance and equal location: odds ratio {o2:.2f}, p = {p2:.2g}')
say('share of RNA-binding proteins (keyword) found in the TNTome by abundance stratum (%):',
    (b[b.kw_rna_binding].groupby('stratum').set.apply(lambda s: (s == 'TNTome').mean() * 100)).round(0).astype(int).tolist(),
    '| n:', b[b.kw_rna_binding].groupby('stratum').size().tolist())

# ---------------------------------------------------------------- robustness to the way abundance is matched
say('\n=== Robustness: finer abundance matching ===')
b['fine'] = pd.qcut(b.copies.rank(method='first'), 50, labels=False)             # 50 strata of equal size across all U2OS proteins
lc = np.log10(b.copies)
lc = (lc - lc.mean()) / lc.std()


def logit_flag(y, X):
    """Logistic regression by Newton-Raphson; returns the odds ratio and Wald p value of the last column of X."""
    X = np.column_stack([np.ones(len(y)), X]); beta = np.zeros(X.shape[1])
    for _ in range(100):
        mu = 1 / (1 + np.exp(-X @ beta)); H = X.T @ (X * (mu * (1 - mu))[:, None])
        step = np.linalg.solve(H, X.T @ (y - mu)); beta += step
        if np.abs(step).max() < 1e-10:
            break
    se = np.sqrt(np.diag(np.linalg.inv(H)))
    return np.exp(beta[-1]), 2 * stats.norm.sf(abs(beta[-1] / se[-1]))


rows = []
for lab, flag in (('RNA-binding (keyword)', b.kw_rna_binding), ('RNA-binding (keyword), nucleus only', b.kw_rna_binding & (b.Localization_primary == 'Nucleus only')),
                  ('RNA-binding (keyword), nucleus and cytoplasm', b.kw_rna_binding & (b.Localization_primary == 'Nucleus and cytoplasm')),
                  ('Nucleus only', b.Localization_primary == 'Nucleus only'), ('Nucleus and cytoplasm', b.Localization_primary == 'Nucleus and cytoplasm'),
                  ('Cell membrane / junction', b.Localization_primary == 'Cell membrane / junction'), ('Secreted', b.Localization_primary == 'Secreted')):
    b['f'] = flag
    o10, p10 = cmh(b, 'f'); o50, p50 = cmh(b, 'f', 'fine')
    ol, pl = logit_flag((b.set == 'TNTome').to_numpy(float), np.column_stack([lc, lc ** 2, lc ** 3, b.f.to_numpy(float)]))
    rows.append(dict(group=lab, or_10_strata=o10, p_10_strata=p10, or_50_strata=o50, p_50_strata=p50, or_logistic_cubic_log_copies=ol, p_logistic=pl))
Rr = pd.DataFrame(rows)
Rr.to_csv(RES / 'tntome_membership_robustness.tsv', sep='\t', index=False)
say(Rr.to_string(index=False, float_format=lambda v: f'{v:.3g}'))
say('within the ten strata, median copies per cell of RNA-binding (keyword) against other proteins:',
    [(f'{g[g.kw_rna_binding].copies.median():,.0f}', f'{g[~g.kw_rna_binding].copies.median():,.0f}') for _, g in b.groupby('stratum')][:4], '...')

# ---------------------------------------------------------------- the nuclear RNA-binding predicted drivers
say('\n=== Nuclear RNA-binding proteins among the predicted drivers of the TNTome ===')
d = t[t.LLPS_driver == True]
nr = d[(d.UniProt_ID.map(role) == 'RNA-binding / RNA processing') & d.Localization_primary.isin(['Nucleus only', 'Nucleus and cytoplasm'])]
say(f'predicted drivers: {len(d)}; RNA-binding class with a nuclear annotation: {len(nr)} (nucleus only {int((nr.Localization_primary == "Nucleus only").sum())}; nucleus and cytoplasm {int((nr.Localization_primary == "Nucleus and cytoplasm").sum())})')
x = nr.merge(b[['acc', 'copies']], left_on='UniProt_ID', right_on='acc')
say(f'with copy numbers: {len(x)}; median {x.copies.median():,.0f} copies per cell; median percentile among U2OS proteins {x.copies.map(pct).median():.1f}')

T1 = A.reset_index().assign(grouping='Whole-cell abundance stratum', group=lambda d: d.apply(lambda r: f'Stratum {int(r.stratum)} ({r.copies_min:,.0f} to {r.copies_max:,.0f} copies per cell)', axis=1),
                            n_TNTome=lambda d: d.n_in_TNTome, n_control=lambda d: d.n_U2OS - d.n_in_TNTome, pct_of_group_in_TNTome=lambda d: d.pct_in_TNTome)
T2 = Lc.assign(grouping='Cellular location', group=Lc.location, adjusted_p_equal_abundance=Lc.fdr_equal_abundance)
T3 = Rb[~Rb.group.str.contains('mRNA processing')].assign(grouping='RNA-binding proteins and translation machinery (UniProt keywords)', group=lambda d: d.group)
T = pd.concat([T1, T2, T3], ignore_index=True)
T['pct_of_group_in_TNTome'] = T.n_TNTome / (T.n_TNTome + T.n_control) * 100
T = T.rename(columns={'pct_TNTome': 'pct_of_TNTome', 'pct_control': 'pct_of_control'})[['grouping', 'group', 'n_TNTome', 'n_control', 'pct_of_group_in_TNTome', 'pct_of_TNTome', 'pct_of_control',
                                                                                     'odds_ratio', 'p', 'odds_ratio_equal_abundance', 'p_equal_abundance', 'adjusted_p_equal_abundance']]
T.to_csv(RES / 'tntome_membership_table.tsv', sep='\t', index=False)
say(f'\ntable for Supplementary Data 1: {len(T)} rows')

(RES / 'tntome_membership_report.txt').write_text('\n'.join(L) + '\n')
