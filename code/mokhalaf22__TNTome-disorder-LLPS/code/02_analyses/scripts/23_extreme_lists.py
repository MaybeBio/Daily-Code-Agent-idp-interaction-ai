"""The two lists of Table 4: the most disordered proteins (PPIDR > 97%) and the most ordered proteins (PPIDR < 0.5%).

The lists are defined by a threshold (01_protein_table/05_extract_extremes.py). This script documents that no protein
with the same value as a listed one is left out, names the nearest proteins outside each list, and gives the FuzDrop
scores, the CH-CDF quadrants and the locations of the listed proteins.
Needs 02_build_protein_table.py. Outputs: results/extreme_lists.tsv, results/extreme_lists_report.txt
"""
import pandas as pd
from common import RES, ROOT, protein_table

L = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    L.append(s)


t = protein_table()
ex = pd.read_csv(ROOT / '01_protein_table' / 'extremes_annotated.csv')
dis, ordd = ex[ex.Category == 'Most_Disordered'].UniProt_ID.tolist(), ex[ex.Category == 'Most_Ordered'].UniProt_ID.tolist()
s = t.dropna(subset=['PPIDR_MDP']).sort_values('PPIDR_MDP', ascending=False)

# the lists are exactly the proteins beyond the two thresholds, and the next protein has a different value
assert set(dis) == set(s[s.PPIDR_MDP > 97].UniProt_ID) and set(ordd) == set(s[s.PPIDR_MDP < 0.5].UniProt_ID)
a, b = s[s.UniProt_ID.isin(dis)], s[s.UniProt_ID.isin(ordd)]
nxt_d, nxt_o = s[~s.UniProt_ID.isin(dis)].iloc[0], s[~s.UniProt_ID.isin(ordd)].iloc[-1]
say(f'most disordered (PPIDR > 97%): {len(a)} proteins, PPIDR {a.PPIDR_MDP.min():.1f}-{a.PPIDR_MDP.max():.1f}%; of these at 100%: {int((a.PPIDR_MDP == 100).sum())}')
say(f'  next protein outside the list: {nxt_d.Gene} ({nxt_d.PPIDR_MDP:.1f}%)')
say(f'most ordered (PPIDR < 0.5%): {len(b)} proteins, PPIDR {b.PPIDR_MDP.min():.2f}-{b.PPIDR_MDP.max():.2f}%; of these at 0%: {int((b.PPIDR_MDP == 0).sum())}')
say(f'  proteins of the TNTome without any residue predicted to be disordered: {int((s.PPIDR_MDP == 0).sum())}, all listed: {set(s[s.PPIDR_MDP == 0].UniProt_ID) <= set(ordd)}')
say(f'  next protein outside the list: {nxt_o.Gene} ({nxt_o.PPIDR_MDP:.2f}%)')

for name, g in (('most disordered', a), ('most ordered', b)):
    say(f'\n{name}:')
    say('  genes:', ', '.join(g.Gene))
    say(f'  length {int(g.Length.min())}-{int(g.Length.max())} residues (median {g.Length.median():.0f})')
    say(f'  FuzDrop: scored {int(g.pLLPS.notna().sum())} of {len(g)}; pLLPS {g.pLLPS.min():.2f}-{g.pLLPS.max():.2f}; predicted drivers {int((g.LLPS_driver == True).sum())}')
    say('  CH-CDF quadrant:', g.CH_CDF_Quadrant.value_counts().to_dict())
    say('  disorder class:', g.Disorder_Classification.value_counts().to_dict())
    say('  location:', g.Localization_primary.value_counts().to_dict())

out = pd.concat([a.assign(Group=f'{len(a)} most disordered (PPIDR > 97%)'), b.sort_values('PPIDR_MDP').assign(Group=f'{len(b)} most ordered (PPIDR < 0.5%)')])
out[['Group', 'UniProt_ID', 'Gene', 'Length', 'PPIDR_MDP', 'Mean_Disorder_MDP', 'pLLPS', 'LLPS_driver', 'CH_CDF_Quadrant', 'Localization_primary']].to_csv(RES / 'extreme_lists.tsv', sep='\t', index=False)
(RES / 'extreme_lists_report.txt').write_text('\n'.join(L) + '\n')
