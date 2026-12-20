#!/usr/bin/env python3
"""Where do the RNA-binding proteins and the driver-network hubs sit?
Numbers quoted in the Discussion: hubs across the TNT/EVP groups of the source study, share of
RNA-binding proteins in each group, curated location of the hubs, membership of the source study's
constitutive TNT-only list. Needs 02_build_protein_table.py,
13_compartments_enrichment.py (role classes) and 15_concordance_and_checks.py (abundance residuals).
Outputs: results/rbp_fraction_report.txt, results/rbp_hubs_fraction.tsv, results/rbp_share_by_fraction.tsv
"""
import numpy as np, pandas as pd
from scipy import stats
from common import RES

t = pd.read_csv(RES / 'S1_protein_table.tsv', sep='\t')
t = t.merge(pd.read_csv(RES / 'role_class_per_protein.tsv', sep='\t'), on='UniProt_ID', how='left')
t = t.merge(pd.read_csv(RES / 'abundance_tnt_vs_cell_per_protein.tsv', sep='\t')[['UniProt_ID', 'TNT_enrichment_residual']], on='UniProt_ID', how='left')
t['RBP'] = t.Role_class == 'RNA-binding / RNA processing'
t['HUB'] = t.STRING_Is_Hub == True
GROUPS = ['TNT only', 'TNT > vesicles', 'TNT = vesicles', 'Vesicles > TNT']
L = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    L.append(s)


say('=== Driver-network hubs ===')
h = t[t.HUB]
cols = ['UniProt_ID', 'Gene', 'PPIDR_MDP', 'pLLPS', 'N_preps_detected', 'iBAQ_percentile', 'Vesicle_comparison', 'TNT_only_constitutive', 'Localization_primary',
        'U2OS_copies_per_cell_Beck2011', 'TNT_enrichment_residual']
h[cols].sort_values('iBAQ_percentile', ascending=False).to_csv(RES / 'rbp_hubs_fraction.tsv', sep='\t', index=False)
inc = h[h.Vesicle_comparison.isin(GROUPS)]
say(f'hubs: {len(h)}; in the TNT/EVP comparison of the source study: {len(inc)}; by group: ' + '; '.join(f'{g} {int((inc.Vesicle_comparison == g).sum())}' for g in GROUPS))
say('   not in the comparison:', ', '.join(sorted(h[~h.Vesicle_comparison.isin(GROUPS)].Gene)))
say('   detected only in the TNT fraction:', ', '.join(sorted(inc[inc.Vesicle_comparison == 'TNT only'].Gene)),
    f'| on the constitutive TNT-only list (89 proteins): {int((h.TNT_only_constitutive == True).sum())}')
say(f'   preparations with the protein (of 12): hubs min {int(h.N_preps_detected.min())}, median {h.N_preps_detected.median():.0f}; all TNTome proteins min '
    f'{int(t.N_preps_detected.min())}, median {t.N_preps_detected.median():.0f}')
say('   curated location (UniProt):', h.Localization_primary.value_counts().to_dict(), '| nucleus only:', ', '.join(sorted(h[h.Localization_primary == 'Nucleus only'].Gene)))
r = h.TNT_enrichment_residual.dropna()
say(f'   TNT abundance relative to whole-cell abundance: n = {len(r)}, median {10 ** r.median():.2f}-fold of expected, Wilcoxon p = {stats.wilcoxon(r).pvalue:.3f}')

say('\n=== RNA-binding / RNA-processing class ===')
rb = t[t.RBP]
say(f'proteins: {len(rb)}; curated location: {rb.Localization_primary.value_counts().to_dict()}')
r = rb.TNT_enrichment_residual.dropna()
say(f'TNT abundance relative to whole-cell abundance: n = {len(r)}, median {10 ** r.median():.2f}-fold of expected, Wilcoxon p = {stats.wilcoxon(r).pvalue:.3f}')
c = t[t.Vesicle_comparison.isin(GROUPS)]
ct = pd.crosstab(c.RBP, c.Vesicle_comparison)[GROUPS]
out = pd.DataFrame(dict(group=GROUPS, n=ct.sum(axis=0).values, rna_binding=ct.loc[True].values, pct_rna_binding=(ct.loc[True] / ct.sum(axis=0) * 100).values))
out.to_csv(RES / 'rbp_share_by_fraction.tsv', sep='\t', index=False)
say(out.round(1).to_string(index=False))
x, n, s = ct.loc[True].values, ct.sum(axis=0).values, np.arange(4)
p = x.sum() / n.sum()
z = (s * (x - n * p)).sum() / np.sqrt(p * (1 - p) * ((n * s ** 2).sum() - (n * s).sum() ** 2 / n.sum()))
say(f'RNA-binding proteins in the comparison: {int(x.sum())} of {int(n.sum())}; chi-square across the four groups p = {stats.chi2_contingency(ct.values)[1]:.3f}; '
    f'Cochran-Armitage trend p = {2 * stats.norm.sf(abs(z)):.3f}')
say(f'on the constitutive TNT-only list: {int((rb.TNT_only_constitutive == True).sum())} of {int((t.TNT_only_constitutive == True).sum())}')
(RES / 'rbp_fraction_report.txt').write_text('\n'.join(L) + '\n')
