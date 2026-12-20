#!/usr/bin/env python3
"""
Homology-separated splits at 25% and 30% identity from the all-against-all alignments.
Proteins are linked when identity >= T over >= 80% of the shorter sequence; clusters are the
connected components; clusters are split 70:15:15 of the windows with seed 42.
Writes to data/splits/:
  cluster_split.json, cluster_assignment.json              25% split (used by train.py --protocol cluster)
  cluster_split_30pct.json, cluster_assignment_30pct.json  30% sensitivity split
  split_counts_{25,30}pct.tsv, identity_audit_protein_{25,30}pct.tsv, homology_split.json
"""
import glob, json, os, pickle, sys
import numpy as np, pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from disprot_spmnet.data.dataset import IDRData
from disprot_spmnet.data.splits import grouped_split, save_split

d = IDRData(os.path.join(ROOT, 'data/processed/idp_dataset_L200.npz'), os.path.join(ROOT, 'data/processed/idp_dataset_L200_index.tsv'))
chunks = sorted(glob.glob(os.path.join(ROOT, 'data/splits/pairs/chunk_*.pkl')))
if chunks:   # fresh run of all_pairs_alignment.py
    P = pd.DataFrame([x for f in chunks for x in pickle.load(open(f, 'rb'))], columns=['id_a', 'id_b', 'identity', 'coverage'])
else:        # the released alignments
    P = pd.read_csv(os.path.join(ROOT, 'data/splits/all_pairs_identity.tsv.gz'), sep='\t')
print(f'{len(P)} protein pairs')
seqs, n = {}, None
for l in open(os.path.join(ROOT, 'data/splits/idr_seqs.fasta')):
    l = l.strip()
    if l.startswith('>'): n = l[1:].split()[0]; seqs[n] = ''
    else: seqs[n] += l
acc = sorted(seqs)
idx = d.index.copy()
idx['n'] = d.mask.sum(1); idx['st'] = d.struct.sum(1); idx['an'] = d.angle.sum(1)
out = {}
for T in (0.25, 0.30):
    E = P[(P.identity >= T) & (P.coverage >= 0.8)]
    par = {a: a for a in acc}
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for a, b in zip(E.id_a, E.id_b):
        ra, rb = f(a), f(b)
        if ra != rb: par[ra] = rb
    roots = pd.Series({a: f(a) for a in acc})
    order = roots.value_counts().index.tolist()
    cl = {a: order.index(r) for a, r in roots.items()}
    groups = np.array([cl[a] for a in d.accessions])
    tr, va, te = grouped_split(groups, (0.7, 0.15, 0.15), 42)
    sset = np.empty(d.n, object); sset[tr] = 'train'; sset[va] = 'val'; sset[te] = 'test'
    set_of = {a: s for a, s in zip(d.accessions, sset)}
    assert all(len({set_of[m] for m in acc if cl[m] == c}) == 1 for c in set(cl.values()))
    # audit straight from the stored pairs
    Q = P[P.coverage >= 0.8].copy()
    Q['sa'] = Q.id_a.map(set_of); Q['sb'] = Q.id_b.map(set_of)
    aud = []
    for s1, s2 in (('train', 'val'), ('train', 'test'), ('val', 'test')):
        c = Q[((Q.sa == s1) & (Q.sb == s2)) | ((Q.sa == s2) & (Q.sb == s1))]
        allp = P[((P.id_a.map(set_of) == s1) & (P.id_b.map(set_of) == s2)) | ((P.id_a.map(set_of) == s2) & (P.id_b.map(set_of) == s1))]
        aud.append(dict(sets=f'{s1}-{s2}', pairs=len(allp), pairs_cov80=len(c), max_identity=round(100 * c.identity.max(), 2)))
    rows = []
    for s in ('train', 'val', 'test'):
        t = idx[sset == s]
        rows.append(dict(set=s, clusters=len({cl[a] for a in t.uniprot_acc}), proteins=t.uniprot_acc.nunique(),
                         regions=t.primary_id.nunique(), windows=len(t), residues=int(t.n.sum()),
                         dssp=int(t.st.sum()), phipsi=int(t.an.sum())))
    sz = pd.Series(cl).value_counts()
    print(f'\n=== {int(T*100)}%  edges {len(E)}  clusters {len(sz)}  singletons {(sz==1).sum()}  largest {sz.max()}')
    print(pd.DataFrame(rows).to_string(index=False)); print(pd.DataFrame(aud).to_string(index=False))
    sd, tag = os.path.join(ROOT, 'data/splits'), ('' if T == 0.25 else '_30pct')
    save_split(os.path.join(sd, f'cluster_split{tag}.json'), d.ids, tr, va, te, protocol=f'homology_{int(T*100)}pct')
    json.dump({a: {'cluster': int(cl[a]), 'set': set_of[a]} for a in sorted(set(d.accessions))},
              open(os.path.join(sd, f'cluster_assignment{tag}.json'), 'w'), indent=1)
    pd.DataFrame(rows).to_csv(os.path.join(sd, f'split_counts_{int(T*100)}pct.tsv'), sep='\t', index=False)
    pd.DataFrame(aud).to_csv(os.path.join(sd, f'identity_audit_protein_{int(T*100)}pct.tsv'), sep='\t', index=False)
    out[int(T * 100)] = dict(cluster_of=cl, set_of=set_of, rows=rows, audit=aud, edges=len(E))
json.dump({k: {kk: vv for kk, vv in v.items()} for k, v in out.items()}, open(os.path.join(ROOT, 'data/splits/homology_split.json'), 'w'), default=int)
