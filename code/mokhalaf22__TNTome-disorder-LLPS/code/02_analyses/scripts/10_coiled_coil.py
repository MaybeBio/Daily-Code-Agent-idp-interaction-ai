#!/usr/bin/env python3
"""Coiled-coil content of the highly disordered set (a sensitivity analysis of the driver fraction).
Disorder predictors trained on globular proteins tend to call coiled coils disordered, so the
driver fraction is recomputed after removing proteins that UniProt annotates as largely coiled coil.
Outputs: results/coiled_coil_per_protein.tsv, results/coiled_coil_sensitivity.tsv
"""
import io, re, time
import pandas as pd, requests
from scipy import stats
from common import RES, protein_table

t = protein_table()
cache = RES / 'uniprot_coiled_coil_raw.tsv'
if not cache.exists():
    parts = []
    acc = t.UniProt_ID.tolist()
    for i in range(0, len(acc), 100):
        q = ' OR '.join(f'accession:{a}' for a in acc[i:i + 100])
        for att in range(4):
            try:
                r = requests.get('https://rest.uniprot.org/uniprotkb/search', params=dict(query=q, fields='accession,reviewed,length,ft_coiled,ft_region', format='tsv', size=500),
                                 headers={'User-Agent': 'python-requests (academic batch client)'}, timeout=120)
                if r.status_code == 200:
                    parts.append(pd.read_csv(io.StringIO(r.text), sep='\t'))
                    break
            except Exception:
                pass
            time.sleep(3 * (att + 1))
        time.sleep(0.3)
    pd.concat(parts).drop_duplicates('Entry').to_csv(cache, sep='\t', index=False)
u = pd.read_csv(cache, sep='\t')


def cc_len(s):
    if not isinstance(s, str):
        return 0
    return sum(int(b) - int(a) + 1 for a, b in re.findall(r'COILED (\d+)\.\.(\d+)', s))


u['coiled_coil_residues'] = u['Coiled coil'].map(cc_len)
u['coiled_coil_pct'] = u.coiled_coil_residues / u.Length * 100
x = t.merge(u[['Entry', 'Reviewed', 'coiled_coil_residues', 'coiled_coil_pct']], left_on='UniProt_ID', right_on='Entry', how='left')
x[['UniProt_ID', 'Gene', 'Length', 'PPIDR_MDP', 'PPIDR_VSL2B', 'PPIDR_IUPred_L', 'Disorder_Classification', 'pLLPS', 'Reviewed', 'coiled_coil_residues', 'coiled_coil_pct']].to_csv(RES / 'coiled_coil_per_protein.tsv', sep='\t', index=False)
print(f'UniProt records retrieved: {int(x.Entry.notna().sum())} of {len(x)}')
print('share of proteins with an annotated coiled coil, and with more than half of the sequence in coiled coil, by disorder class:')
g = x.groupby('Disorder_Classification').agg(n=('Gene', 'size'), any_cc=('coiled_coil_residues', lambda v: (v > 0).mean() * 100), cc_over_50=('coiled_coil_pct', lambda v: (v > 50).mean() * 100),
                                             n_over_50=('coiled_coil_pct', lambda v: int((v > 50).sum())))
print(g.round(1).to_string())
h = x[(x.Disorder_Classification == 'Highly Disordered') & x.pLLPS.notna()]
print('highly disordered proteins that are mostly coiled coil (over 50% of residues):')
print(h[h.coiled_coil_pct > 50].sort_values('coiled_coil_pct', ascending=False)[['Gene', 'UniProt_ID', 'Length', 'PPIDR_MDP', 'PPIDR_IUPred_L', 'coiled_coil_pct', 'pLLPS']].round(1).to_string(index=False))
rows = []
for lab, d in [('All scored highly disordered proteins', h), ('Coiled coil over 50% removed', h[~(h.coiled_coil_pct > 50)]), ('Coiled coil over 25% removed', h[~(h.coiled_coil_pct > 25)]), ('Any annotated coiled coil removed', h[~(h.coiled_coil_residues > 0)])]:
    k, n = int((d.pLLPS >= 0.6).sum()), len(d)
    ci = stats.binomtest(k, n).proportion_ci(method='wilson')
    rows.append(dict(set=lab, n=n, drivers=k, pct=k / n * 100, ci95_low=ci.low * 100, ci95_high=ci.high * 100))
S = pd.DataFrame(rows)
S.to_csv(RES / 'coiled_coil_sensitivity.tsv', sep='\t', index=False)
print(S.round(2).to_string(index=False))
cc = x[(x.coiled_coil_pct > 50)]
print(f'mostly coiled-coil proteins in the TNTome: {len(cc)}; median PPIDR by MDP {cc.PPIDR_MDP.median():.1f}, VSL2B {cc.PPIDR_VSL2B.median():.1f}, IUPred-L {cc.PPIDR_IUPred_L.median():.1f}; classed highly disordered: {int((cc.Disorder_Classification == "Highly Disordered").sum())}')

# ------------------------------------------------------------------ whole TNTome, with the tropomyosin entries (needs results/S1_protein_table.tsv)
# The unreviewed tropomyosin entries H7BYY1 and Q5TCU3 carry no coiled-coil annotation in UniProt, so the tropomyosins are excluded by name.
s1 = pd.read_csv(RES / 'S1_protein_table.tsv', sep='\t').merge(u[['Entry', 'coiled_coil_pct']], left_on='UniProt_ID', right_on='Entry', how='left')
tpm = set(s1[s1.Gene.astype(str).str.match(r'^TPM\d')].UniProt_ID)
d = s1[s1.PPIDR_MDP.notna()]
L = []


def say(*a):
    s = ' '.join(str(v) for v in a)
    print(s)
    L.append(s)


say('\n=== Tropomyosin entries of the TNTome: percentage of disordered residues by predictor ===')
pc = ['PPIDR_MDP', 'PPIDR_VSL2B', 'PPIDR_VL3', 'PPIDR_PONDR_FIT', 'PPIDR_VLXT', 'PPIDR_IUPred_L', 'PPIDR_IUPred_S']
tt = s1[s1.UniProt_ID.isin(tpm)]
say(tt[['Gene', 'UniProt_ID', 'Is_TrEMBL_entry', 'Length', 'Disorder_Classification', 'CH_CDF_Quadrant', 'pLLPS', 'coiled_coil_pct'] + pc].round(1).to_string(index=False))
say('range over the', len(tt), 'entries:', {c: f'{tt[c].min():.1f}-{tt[c].max():.1f}' for c in pc})
say('unreviewed (TrEMBL) entries in the TNTome:', int(s1.Is_TrEMBL_entry.sum()), '| among highly disordered:', int(s1[s1.Disorder_Classification == 'Highly Disordered'].Is_TrEMBL_entry.sum()))
rows = []
for lab, keep in [('All proteins', d),
                  ('Without TPM1 (H7BYY1) and TPM2 (Q5TCU3)', d[~d.UniProt_ID.isin(['H7BYY1', 'Q5TCU3'])]),
                  ('Without the tropomyosin entries', d[~d.UniProt_ID.isin(tpm)]),
                  ('Without tropomyosins and proteins over 50% annotated coiled coil', d[~(d.UniProt_ID.isin(tpm) | (d.coiled_coil_pct > 50))]),
                  ('Without tropomyosins and any annotated coiled coil', d[~(d.UniProt_ID.isin(tpm) | (d.coiled_coil_pct > 0))])]:
    hd = keep[keep.Disorder_Classification == 'Highly Disordered']
    sc = hd[hd.pLLPS.notna()]
    k = int((sc.pLLPS >= 0.6).sum())
    rows.append(dict(set=lab, proteins=len(keep), excluded=len(d) - len(keep), highly_disordered=len(hd), highly_disordered_pct=len(hd) / len(keep) * 100,
                     mostly_ordered_pct=(keep.Disorder_Classification == 'Mostly Ordered').mean() * 100, median_PPIDR=keep.PPIDR_MDP.median(),
                     scored_highly_disordered=len(sc), drivers=k, drivers_pct=k / len(sc) * 100))
S2 = pd.DataFrame(rows)
S2.to_csv(RES / 'coiled_coil_sensitivity_tntome.tsv', sep='\t', index=False)
say('\n=== Sensitivity of the disorder classes and of the driver share to coiled-coil proteins ===')
say(S2.round(1).to_string(index=False))
(RES / 'coiled_coil_report.txt').write_text('\n'.join(L) + '\n')
