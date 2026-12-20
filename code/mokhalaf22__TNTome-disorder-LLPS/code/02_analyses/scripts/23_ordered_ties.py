"""The "15 most ordered" proteins of Table 4 are 15 of the 26 TNTome proteins without any residue predicted to be
disordered (PPIDR = 0%). The selection took the last 15 rows of the list sorted by PPIDR
(01_protein_table/05_extract_extremes.py), so the choice among the tied proteins was arbitrary. This script names the other
11 and compares them with the 15.
Needs 02_build_protein_table.py. Outputs: results/ordered_ties.tsv, results/ordered_ties_report.txt
"""
import pandas as pd
from scipy import stats
from common import RES, ROOT, protein_table

L = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    L.append(s)


t = protein_table()
ex = pd.read_csv(ROOT / '01_protein_table' / 'extremes_annotated.csv')
assert len(ex) == 30
listed = set(ex.UniProt_ID.iloc[15:])
z = t[t.PPIDR_MDP == 0].copy()
assert listed <= set(z.UniProt_ID) and len(listed) == 15
z['Group'] = z.UniProt_ID.map(lambda a: '15 most ordered' if a in listed else 'PPIDR = 0%, not analyzed in detail')
a, b = z[z.Group == '15 most ordered'], z[z.Group != '15 most ordered']
say(f'TNTome proteins with PPIDR = 0%: {len(z)}; analyzed in detail (Table 4): {len(a)}; others: {len(b)}')
say('the others:', ', '.join(sorted(b.Gene)))

# the selection reproduces as the last 15 rows of the RIDAO summary sorted by PPIDR (ties in arbitrary order)
rs = pd.read_csv(ROOT / '01_protein_table' / 'ridao_summary.tsv', sep='\t')
say('reproduced as the last 15 rows of the list sorted by PPIDR:', set(rs.sort_values(by='Percent_Disordered', ascending=False).tail(15).Protein_ID) == listed,
    '| the same with ties kept in file order:', set(rs.sort_values(by='Percent_Disordered', ascending=False, kind='stable').tail(15).Protein_ID) == listed)

say('\nthe 15 against the other 11 (median, range; Mann-Whitney U test):')
for c in ('Length', 'Mean_Disorder_MDP', 'pLLPS', 'PPIDR_VSL2B', 'PPIDR_VLXT', 'PPIDR_PONDR_FIT', 'U2OS_copies_per_cell_Beck2011', 'Log10_iBAQ'):
    p = stats.mannwhitneyu(a[c].dropna(), b[c].dropna()).pvalue
    say(f'  {c:30s} {a[c].median():12.3f} ({a[c].min():.3f}-{a[c].max():.3f}) | {b[c].median():12.3f} ({b[c].min():.3f}-{b[c].max():.3f}) | p = {p:.2f}')
say(f'predicted LLPS drivers among the 26: {int((z.LLPS_driver == True).sum())}; pLLPS {z.pLLPS.min():.2f}-{z.pLLPS.max():.2f} (the 15: {a.pLLPS.min():.2f}-{a.pLLPS.max():.2f})')
say('CH-CDF quadrant of the 26:', z.CH_CDF_Quadrant.value_counts().to_dict())
say('location of the 15:', a.Localization_primary.value_counts().to_dict())
say('location of the other 11:', b.Localization_primary.value_counts().to_dict())

z.sort_values(['Group', 'Gene'])[['Group', 'UniProt_ID', 'Gene', 'Length', 'PPIDR_MDP', 'Mean_Disorder_MDP', 'pLLPS', 'Localization_primary']].to_csv(RES / 'ordered_ties.tsv', sep='\t', index=False)
(RES / 'ordered_ties_report.txt').write_text('\n'.join(L) + '\n')
