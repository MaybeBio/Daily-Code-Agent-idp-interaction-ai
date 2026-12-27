#!/usr/bin/env python3
"""Membrane reference set, step 3: recompute TNTome PPIDR from stored RIDAO .dat per-residue columns.
Computes PPIDR (% residues >=0.5) for MDP (anchor check), VSL2B (primary control),
IUPred-L (fallback control). Classifies into the 4 groups. Saves per-protein table."""
import pandas as pd, numpy as np
from pathlib import Path

RID = Path('ridao_manual/MDP_MODE')
if not (RID/'seq.dat').exists():
    raise SystemExit(f'Missing input: {RID}/seq.dat (run this script from inside 01_protein_table/)\n'
                     '  The per-residue RIDAO output of the TNTome is part of the raw-output archive of the Zenodo record: '
                     'unpack that archive over this folder (see README.md).\n  Nothing was written.')
THRESH = 0.5
def classify(pct):
    return ('Highly Disordered' if pct>=50 else 'Moderately Disordered' if pct>=30
            else 'Partially Disordered' if pct>=10 else 'Mostly Ordered')

# map job_id -> uniprot
mapping={}
with open(RID/'seq.dat') as f:
    for line in f:
        p=line.split()
        if len(p)>=2: mapping[p[0]]=p[1]

cols=['resnum','aa','vlxt','vsl2b','vl3','iupred_s','iupred_l','pondrfit','fiterror','mdp','mdperror','anchor2']
rows=[]
dat_files=[f for f in RID.glob('*.dat') if f.name not in ('fasta.dat','seq.dat')]
for f in dat_files:
    try:
        d=pd.read_csv(f, sep=r'\s+', comment='#', header=None, names=cols)
        if d.empty: continue
    except Exception:
        continue
    uni=mapping.get(f.stem, f.stem)
    L=len(d)
    # consensus = mean of the six predictors, to four decimals (the server's MDP column is not used; see 03_parse_ridao.py)
    d['mdp']=np.round(d[['vlxt','vsl2b','vl3','iupred_s','iupred_l','pondrfit']].values.mean(axis=1)+1e-9,4)
    rows.append({'UniProt_ID':uni,'Length':L,
        'PPIDR_MDP':   (d['mdp']>=THRESH).sum()/L*100,
        'PPIDR_VSL2B': (d['vsl2b']>=THRESH).sum()/L*100,
        'PPIDR_IUPL':  (d['iupred_l']>=THRESH).sum()/L*100})
t=pd.DataFrame(rows)
print(f"parsed {len(t)} TNTome .dat files")
for k in ['MDP','VSL2B','IUPL']:
    t[f'Class_{k}']=t[f'PPIDR_{k}'].apply(classify)

order=['Mostly Ordered','Partially Disordered','Moderately Disordered','Highly Disordered']
def dist(col):
    vc=t[col].value_counts(); return [int(vc.get(c,0)) for c in order]
print("\n== TNTome four-group counts by predictor (this recompute) ==")
print(f"{'class':24s} {'MDP':>12s} {'VSL2B':>12s} {'IUPred-L':>12s}")
for i,c in enumerate(order):
    print(f"{c:24s} {dist('Class_MDP')[i]:12d} {dist('Class_VSL2B')[i]:12d} {dist('Class_IUPL')[i]:12d}")
print(f"{'TOTAL':24s} {sum(dist('Class_MDP')):12d} {sum(dist('Class_VSL2B')):12d} {sum(dist('Class_IUPL')):12d}")
print("\nANCHOR CHECK — the consensus classes of the paper are 358/364/194/260 (N=1176). Computed here:", dist('Class_MDP'))
t.to_csv('membrane_control/tntome_ppidr_by_predictor.tsv', sep='\t', index=False)
print("wrote membrane_control/tntome_ppidr_by_predictor.tsv")
