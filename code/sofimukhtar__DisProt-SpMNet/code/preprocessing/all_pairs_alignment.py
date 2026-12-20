#!/usr/bin/env python3
"""
All-against-all Needleman-Wunsch identity/coverage of the IDR2505 proteins (BLOSUM62, -10/-0.5).
Resumable: results are written in chunks to data/splits/pairs/; rerun until all chunks exist.

  python preprocessing/all_pairs_alignment.py [time budget in seconds]
then
  python preprocessing/homology_split.py
"""
import os, sys, time, pickle
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, 'data', 'splits', 'pairs')
os.makedirs(OUT, exist_ok=True)
from itertools import combinations
from multiprocessing import Pool
from Bio import Align
from Bio.Align import substitution_matrices

MIN_LEN = 30
seqs, n = {}, None
for l in open(os.path.join(ROOT, 'data', 'splits', 'idr_seqs.fasta')):
    l = l.strip()
    if l.startswith('>'): n = l[1:].split()[0]; seqs[n] = ''
    else: seqs[n] += l
clean = lambda s: "".join(c if c in "ACDEFGHIKLMNPQRSTVWY" else "X" for c in s.upper())
prot = {a: clean(s) for a, s in seqs.items()}
ids = sorted(a for a in prot if len(prot[a]) >= MIN_LEN)
jobs = list(combinations(ids, 2))
_al = None
def ic(ab):
    global _al
    if _al is None:
        _al = Align.PairwiseAligner(); _al.mode = 'global'
        _al.substitution_matrix = substitution_matrices.load('BLOSUM62')
        _al.open_gap_score = -10; _al.extend_gap_score = -0.5
    a, b = ab; x, y = prot[a], prot[b]
    ca, cb = _al.align(x, y)[0].aligned
    if len(ca) == 0: return a, b, 0.0, 0.0
    aligned = same = 0
    for (a0, a1), (b0, b1) in zip(ca, cb):
        aligned += a1 - a0; same += sum(p == q for p, q in zip(x[a0:a1], y[b0:b1]))
    sa, sb = ca[-1][1] - ca[0][0], cb[-1][1] - cb[0][0]
    cols = aligned + (sa - aligned) + (sb - aligned)
    return a, b, same / max(cols, 1), aligned / min(len(x), len(y))
CH = 20000
budget = float(sys.argv[1]) if len(sys.argv) > 1 else 540
t0 = time.time()
with Pool(2) as pool:
    for k in range(0, len(jobs), CH):
        f = os.path.join(OUT, f'chunk_{k // CH:04d}.pkl')
        if os.path.exists(f): continue
        if time.time() - t0 > budget: break
        res = pool.map(ic, jobs[k:k + CH], chunksize=200)
        pickle.dump(res, open(f, 'wb'))
done = len([f for f in os.listdir(OUT) if f.startswith('chunk_')])
print(f'{len(ids)} proteins, {len(jobs)} pairs, chunks done {done}/{-(-len(jobs) // CH)}, {time.time() - t0:.0f}s')
