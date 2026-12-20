"""Disorder, predicted phase separation, network hubs and abundance of the TNTome proteins stratified by
curated cellular location and by role class (Table 6 of the paper).

Location: Localization_primary of the protein table (one class per protein, from the curated UniProt
subcellular location; 02_build_protein_table.py). Role: the heuristic classes of 13_compartments_enrichment.py (structural machinery versus
candidate cargo). The second part repeats the location analysis for the U2OS control, classed by the same
rule. Needs 02_build_protein_table.py, 06_u2os_control_analysis.py, 07_fuzdrop_control.py,
13_compartments_enrichment.py and 19_fetch_control_locations.py.
Outputs: results/location_role_table.tsv, results/location_control_comparison.tsv, results/location_role_report.txt
"""
import numpy as np, pandas as pd
from scipy import stats
from common import RES, EXTERNAL, protein_table, uniprot_primary, clean_location

L = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); L.append(s)

t = protein_table().merge(pd.read_csv(RES / 'role_class_per_protein.tsv', sep='\t'), on='UniProt_ID', how='left')
t['HD'] = t.PPIDR_MDP >= 50
t['MO'] = t.PPIDR_MDP < 10
t['DRV'] = t.pLLPS >= 0.6
t['HUB'] = t.STRING_Is_Hub == True
t['TNT_side'] = t.Vesicle_comparison.isin(['TNT only', 'TNT > vesicles'])
t['IN_CMP'] = t.Vesicle_comparison != 'Not in comparison'


def block(col, label):
    rows = []
    for g, d in t.groupby(col):
        dd, s, c = d[d.PPIDR_MDP.notna()], d[d.pLLPS.notna()], d[d.IN_CMP]
        rows.append(dict(stratification=label, group=g, n=len(d), median_PPIDR=dd.PPIDR_MDP.median(), highly_disordered=int(dd.HD.sum()), pct_highly_disordered=dd.HD.mean() * 100,
                         pct_mostly_ordered=dd.MO.mean() * 100, n_scored=len(s), drivers=int(s.DRV.sum()), pct_drivers=s.DRV.mean() * 100, median_pLLPS=s.pLLPS.median(),
                         hubs=int(d.HUB.sum()), median_iBAQ_percentile=d.iBAQ_percentile.median(), n_in_vesicle_comparison=len(c),
                         pct_TNT_only_or_enriched=c.TNT_side.mean() * 100 if len(c) else np.nan))
    R = pd.DataFrame(rows).sort_values('median_PPIDR', ascending=False)
    big = [g for g, d in t.groupby(col) if len(d) >= 10]
    x = t[t[col].isin(big)]
    kw = stats.kruskal(*[d.PPIDR_MDP.dropna() for _, d in x.groupby(col)])
    c_hd = stats.chi2_contingency(pd.crosstab(x[x.PPIDR_MDP.notna()][col], x[x.PPIDR_MDP.notna()].HD))
    c_dr = stats.chi2_contingency(pd.crosstab(x[x.pLLPS.notna()][col], x[x.pLLPS.notna()].DRV))
    kp = stats.kruskal(*[d.pLLPS.dropna() for _, d in x.groupby(col)])
    say(f'\n=== By {label} (classes with at least 10 proteins: {len(big)}) ===')
    say(R.round(1).to_string(index=False))
    say(f'PPIDR: Kruskal-Wallis H = {kw.statistic:.1f}, p = {kw.pvalue:.1e} | highly disordered share: chi-square = {c_hd[0]:.1f}, df = {c_hd[2]}, p = {c_hd[1]:.1e}')
    say(f'pLLPS: Kruskal-Wallis H = {kp.statistic:.1f}, p = {kp.pvalue:.1e} | driver share: chi-square = {c_dr[0]:.1f}, df = {c_dr[2]}, p = {c_dr[1]:.1e}')
    return R


A = block('Localization_primary', 'curated location')
B = block('Role_class', 'role class')
pd.concat([A, B]).to_csv(RES / 'location_role_table.tsv', sep='\t', index=False)

say('\n=== Structural machinery against all other proteins ===')
st = t.Role_class == 'Structural: membrane, adhesion, cytoskeleton'
for flag, name, base in (('HD', 'highly disordered', t.PPIDR_MDP.notna()), ('DRV', 'predicted driver', t.pLLPS.notna())):
    a, b = t[st & base], t[~st & base]
    tab = [[int(a[flag].sum()), int((~a[flag]).sum())], [int(b[flag].sum()), int((~b[flag]).sum())]]
    o, p = stats.fisher_exact(tab)
    say(f'{name}: structural {tab[0][0]}/{len(a)} ({a[flag].mean() * 100:.1f}%) vs others {tab[1][0]}/{len(b)} ({b[flag].mean() * 100:.1f}%); odds ratio {o:.2f}, Fisher p = {p:.2e}')
say('TNT regulators and markers in the structural class:', ', '.join(f'{g} (PPIDR {p:.1f}%, pLLPS {q:.2f})' for g, p, q in
                                                                       t[st & t.Gene.isin(['CD9', 'CD81', 'CD63', 'CD151', 'MYO10', 'ITGB1', 'ACTB', 'TUBB', 'ANXA2', 'CDC42', 'RAC1'])][['Gene', 'PPIDR_MDP', 'pLLPS']].values))
say('where the tetraspanins sit:', t[t.Gene.isin(['CD9', 'CD81', 'CD63', 'CD151', 'TSPAN4', 'TSPAN14'])][['Gene', 'Localization_primary', 'Role_class', 'PPIDR_MDP', 'pLLPS']].to_string(index=False))

say('\n=== Hubs of the driver network ===')
say('by location:', t[t.HUB].Localization_primary.value_counts().to_dict(), '| by role:', t[t.HUB].Role_class.value_counts().to_dict())

say('\n=== Location within each role class (rows sum to 100%) ===')
say((pd.crosstab(t.Role_class, t.Localization_primary, normalize='index') * 100).round(0).astype(int).to_string())

# ================================================================ U2OS control by curated location
# control: the U2OS proteins of Beck et al. outside the TNTome; location from UniProt (19_fetch_control_locations.py), classed by the rule used for the TNTome
loc = pd.read_csv(EXTERNAL / 'uniprot_location_u2os_control_2026-12' / 'uniprot_location_u2os_control.tsv', sep='\t')
loc['Localization_primary'] = clean_location(loc['Subcellular location [CC]']).map(uniprot_primary)
mem = pd.read_csv(RES / 'u2os_control_strata_membership.tsv', sep='\t')
fz = pd.read_csv(RES / 'fuzdrop_control_per_protein.tsv', sep='\t')[['acc', 'pLLPS', 'sampling_weight']]
c = mem[mem.set == 'control'].merge(loc[['Entry', 'Localization_primary']], left_on='acc', right_on='Entry', how='left').merge(fz, on='acc', how='left')
assert len(c) == 6182 and c.Localization_primary.notna().all()
a = t[['UniProt_ID', 'Localization_primary', 'PPIDR_MDP', 'pLLPS']].merge(mem[mem.set == 'TNTome'][['acc', 'copies', 'stratum']], left_on='UniProt_ID', right_on='acc', how='left')
a['set'] = 'TNTome'; c['set'] = 'control'
both = pd.concat([a[['set', 'Localization_primary', 'PPIDR_MDP', 'pLLPS', 'stratum']], c[['set', 'Localization_primary', 'PPIDR_MDP', 'pLLPS', 'stratum', 'sampling_weight']]], ignore_index=True)
both = both[both.PPIDR_MDP.notna()].copy()
both['HD'] = both.PPIDR_MDP >= 50
both['DRV'] = both.pLLPS >= 0.6


def cmh(d, flag, strat):
    """Cochran-Mantel-Haenszel common odds ratio (TNTome against control) and test, as in 06_u2os_control_analysis.py."""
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
        return np.nan, np.nan, np.nan
    x2 = (abs(a_sum - e) - 0.5) ** 2 / v
    return num / den, x2, stats.chi2.sf(x2, 1)


say('\n\n=== U2OS control by curated location ===')
comp = pd.crosstab(both.Localization_primary, both.set)
x2 = stats.chi2_contingency(comp)
say('share of each location (%):'); say((comp / comp.sum() * 100).round(1).to_string())
say(f'the two sets differ in composition: chi-square = {x2[0]:.1f}, df = {x2[2]}, p = {x2[1]:.1e}')

rows = []
q = both[both.stratum.notna()]                                    # proteins with whole-cell abundance
for g, d in both.groupby('Localization_primary'):
    T, C = d[d.set == 'TNTome'], d[d.set == 'control']
    tab = [[int(T.HD.sum()), int((~T.HD).sum())], [int(C.HD.sum()), int((~C.HD).sum())]]
    o, p = stats.fisher_exact(tab)
    mw = stats.mannwhitneyu(T.PPIDR_MDP, C.PPIDR_MDP).pvalue if len(T) and len(C) else np.nan
    oa, _, pa = cmh(q[q.Localization_primary == g], 'HD', 'stratum')
    Ts, Cs = T[T.pLLPS.notna()], C[C.pLLPS.notna()]
    od, _, pd_ = cmh(q[(q.Localization_primary == g) & q.pLLPS.notna()], 'DRV', 'stratum')
    rows.append(dict(location=g, n_TNTome=len(T), n_control=len(C), median_PPIDR_TNTome=T.PPIDR_MDP.median(), median_PPIDR_control=C.PPIDR_MDP.median(), mannwhitney_p=mw,
                     pct_HD_TNTome=T.HD.mean() * 100, pct_HD_control=C.HD.mean() * 100, HD_odds_ratio=o, HD_fisher_p=p,
                     HD_odds_ratio_equal_abundance=oa, HD_equal_abundance_p=pa,
                     n_scored_TNTome=len(Ts), pct_drivers_TNTome=Ts.DRV.mean() * 100, n_sampled_control=len(Cs),
                     pct_drivers_control_weighted=(Cs.DRV * Cs.sampling_weight).sum() / Cs.sampling_weight.sum() * 100 if len(Cs) else np.nan,
                     driver_odds_ratio_equal_abundance=od, driver_equal_abundance_p=pd_))
K = pd.DataFrame(rows).set_index('location').loc[[g for g in A.group if g in comp.index]].reset_index()
ok = K.n_TNTome >= 10
for col in ('HD_fisher_p', 'HD_equal_abundance_p', 'driver_equal_abundance_p', 'mannwhitney_p'):
    K[col.replace('_p', '_fdr')] = np.nan
    m = ok & K[col].notna()
    K.loc[m, col.replace('_p', '_fdr')] = stats.false_discovery_control(K.loc[m, col], method='bh')
K.to_csv(RES / 'location_control_comparison.tsv', sep='\t', index=False)
say('\nhighly disordered share and median PPIDR, TNTome against control, by location:')
say(K[['location', 'n_TNTome', 'n_control', 'median_PPIDR_TNTome', 'median_PPIDR_control', 'mannwhitney_fdr', 'pct_HD_TNTome', 'pct_HD_control', 'HD_odds_ratio', 'HD_fisher_p', 'HD_fisher_fdr',
       'HD_odds_ratio_equal_abundance', 'HD_equal_abundance_p', 'HD_equal_abundance_fdr']].round(3).to_string(index=False))
say('\npredicted drivers, TNTome against the control sample (weighted to the whole control), by location:')
say(K[['location', 'n_scored_TNTome', 'pct_drivers_TNTome', 'n_sampled_control', 'pct_drivers_control_weighted', 'driver_odds_ratio_equal_abundance', 'driver_equal_abundance_p',
       'driver_equal_abundance_fdr']].round(3).to_string(index=False))

say('\noverall odds ratios for "highly disordered" (TNTome against control):')
tab = [[int((both.set.eq(k) & both.HD).sum()), int((both.set.eq(k) & ~both.HD).sum())] for k in ('TNTome', 'control')]
o, p = stats.fisher_exact(tab)
say(f'  unmatched: {o:.2f} (Fisher p = {p:.2e})')
for lab, d, st in (('matched on location', both, 'Localization_primary'), ('matched on abundance (proteins with whole-cell abundance)', q, 'stratum'),
                   ('matched on location and abundance', q.assign(k=q.Localization_primary + '|' + q.stratum.astype(int).astype(str)), 'k')):
    o, x, p = cmh(d, 'HD', st)
    say(f'  {lab}: {o:.2f} (CMH chi-square {x:.1f}, p = {p:.2e})')
say('overall odds ratios for "predicted driver" (scored proteins with whole-cell abundance):')
qs = q[q.pLLPS.notna()]
for lab, d, st in (('matched on abundance', qs, 'stratum'), ('matched on location and abundance', qs.assign(k=qs.Localization_primary + '|' + qs.stratum.astype(int).astype(str)), 'k')):
    o, x, p = cmh(d, 'DRV', st)
    say(f'  {lab}: {o:.2f} (CMH chi-square {x:.1f}, p = {p:.2e})')
qs = qs.assign(cls=np.select([qs.PPIDR_MDP < 10, qs.PPIDR_MDP < 30, qs.PPIDR_MDP < 50], ['MO', 'PD', 'MD'], default='HD'))
for lab, key in (('matched on abundance and disorder class', qs.stratum.astype(int).astype(str) + '|' + qs.cls),
                 ('matched on location, abundance and disorder class', qs.Localization_primary + '|' + qs.stratum.astype(int).astype(str) + '|' + qs.cls)):
    o, x, p = cmh(qs.assign(k=key), 'DRV', 'k')
    say(f'  {lab}: {o:.2f} (CMH chi-square {x:.1f}, p = {p:.2e})')
say('per-location values at full precision:')
say(K[['location', 'HD_fisher_p', 'HD_fisher_fdr', 'HD_odds_ratio_equal_abundance', 'HD_equal_abundance_p', 'HD_equal_abundance_fdr', 'driver_equal_abundance_p', 'driver_equal_abundance_fdr']].to_string(index=False, float_format=lambda v: f'{v:.3g}'))
nuc = both[both.Localization_primary.isin(['Nucleus only', 'Nucleus and cytoplasm'])]
say(f'nuclear proteins (nucleus only, or nucleus and cytoplasm): TNTome {int((nuc.set == "TNTome").sum())} of {int((both.set == "TNTome").sum())} '
    f'({(nuc.set == "TNTome").sum() / (both.set == "TNTome").sum() * 100:.1f}%); control {int((nuc.set == "control").sum())} of {int((both.set == "control").sum())} '
    f'({(nuc.set == "control").sum() / (both.set == "control").sum() * 100:.1f}%)')
(RES / 'location_role_report.txt').write_text('\n'.join(L) + '\n')
