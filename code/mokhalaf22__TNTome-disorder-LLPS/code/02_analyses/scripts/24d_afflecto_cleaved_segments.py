#!/usr/bin/env python3
"""How much of the flexibility in the AFflecto ensembles of the most ordered proteins (Figure 10) lies in segments
that are cut off in the mature protein: signal peptides, transit peptides and propeptides (Section 3.3).

  python3 scripts/24d_afflecto_cleaved_segments.py fetch     downloads the UniProt annotation (run once)
  python3 scripts/24d_afflecto_cleaved_segments.py analyse   offline

The AlphaFold Database models, and therefore the AFflecto ensembles, cover the full precursor sequence with UniProt
numbering. For each ensemble the conformers are superposed on the Cα atoms of the mature chain only (all residues not
in a cleaved segment), with the same procedure as 01_protein_table/18_analyze_afflecto.py, and the radius of gyration
and the per-residue RMSF of the mature chain are computed. The whole-chain values are those of script 18.
Inputs : 01_protein_table/AFflecto/<UniProt>_AFflecto_results/<UniProt>PDBs/*.pdb (raw-output archive),
         01_protein_table/outputs/afflecto_rg.json (script 18),
         external_data/uniprot_cleaved_segments_2026-12/uniprot_cleaved_segments.tsv (fetch step)
Output : results/afflecto_mature_chain.tsv, results/afflecto_mature_chain_report.txt
"""
import glob, io, json, re, sys, time, urllib.parse, urllib.request
import numpy as np
import pandas as pd
from common import PART1, EXTERNAL, RES, need

SRC = EXTERNAL / 'uniprot_cleaved_segments_2026-12' / 'uniprot_cleaved_segments.tsv'
AF = PART1 / 'AFflecto'
METRICS = PART1 / 'outputs' / 'afflecto_rg.json'
FIELDS = 'accession,gene_primary,length,ft_signal,ft_transit,ft_propep,ft_chain'
mode = sys.argv[1] if len(sys.argv) > 1 else ''

if mode == 'fetch':
    accs = list(json.load(open(METRICS)))
    q = ' OR '.join(f'accession:{a}' for a in accs)
    url = 'https://rest.uniprot.org/uniprotkb/search?' + urllib.parse.urlencode({'query': q, 'fields': FIELDS, 'format': 'tsv', 'size': 100})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'python-urllib (academic batch client)'}), timeout=90) as r:
                text = r.read().decode('utf-8')
            break
        except Exception as e:
            print('retry', type(e).__name__); time.sleep(5 * (attempt + 1))
    else:
        raise SystemExit('UniProt did not answer; nothing was written.')
    SRC.parent.mkdir(parents=True, exist_ok=True)
    SRC.write_text(text, encoding='utf-8')
    print('wrote', SRC)
    sys.exit()
if mode != 'analyse':
    raise SystemExit(__doc__)

need(SRC, 'UniProt annotation of the cleaved segments', 'Run this script with "fetch" first.')
need(METRICS, 'Ensemble metrics of 01_protein_table/18_analyze_afflecto.py', 'Run that script first.')
if not glob.glob(str(AF / '*_AFflecto_results' / '*PDBs' / '*.pdb')):
    need(AF / 'missing', 'AFflecto ensembles')
ann = pd.read_csv(SRC, sep='\t', dtype=str).fillna('')
whole = json.load(open(METRICS))


def ranges(field, kind):
    return [(int(a), int(b)) for a, b in re.findall(kind + r' (\d+)\.\.(\d+)', field)]


def ca_coords(pdb):
    return np.asarray([(float(l[30:38]), float(l[38:46]), float(l[46:54])) for l in open(pdb)
                       if l.startswith('ATOM') and l[12:16].strip() == 'CA'], float)


def kabsch(P, Q):
    V, S, Wt = np.linalg.svd(P.T @ Q)
    d = np.sign(np.linalg.det(V @ Wt))
    return P @ (V @ np.diag([1, 1, d]) @ Wt)


rows, lines = [], []
for _, a in ann.iterrows():
    uid, w = a['Entry'], whole.get(a['Entry'], {})
    if not w.get('n_conf'):
        continue
    cut = ranges(a['Signal peptide'], 'SIGNAL') + ranges(a['Transit peptide'], 'TRANSIT') + ranges(a['Propeptide'], 'PROPEP')
    n = int(w['n_res'])
    assert n == int(a['Length']), (uid, n, a['Length'])
    cleaved = np.zeros(n, bool)
    for s, e in cut:
        cleaved[s - 1:e] = True
    rmsf_whole = np.asarray(w['rmsf'])
    row = {'UniProt_ID': uid, 'Gene': a['Gene Names (primary)'], 'n_residues': n,
           'cleaved_segments': '; '.join(f'{k} {s}-{e}' for k, rr in (('signal', ranges(a['Signal peptide'], 'SIGNAL')),
                                                                       ('transit', ranges(a['Transit peptide'], 'TRANSIT')),
                                                                       ('propeptide', ranges(a['Propeptide'], 'PROPEP'))) for s, e in rr),
           'n_cleaved': int(cleaved.sum()),
           'Rg_CV_pct_whole': round(w['rg_cv_pct'], 2), 'RMSF_max_A_whole': round(w['rmsf_max'], 2),
           'RMSF_max_A_in_cleaved': round(float(rmsf_whole[cleaved].max()), 2) if cleaved.any() else None,
           'residues_RMSF_gt_10A': int((rmsf_whole > 10).sum()),
           'of_them_in_cleaved': int(((rmsf_whole > 10) & cleaved).sum())}
    if cleaved.any():
        pdbs = sorted(glob.glob(str(AF / f'{uid}_AFflecto_results' / f'{uid}PDBs' / '*.pdb')))
        X = [ca_coords(p) for p in pdbs]
        X = np.stack([x for x in X if x.shape[0] == n])[:, ~cleaved]
        ref = X[0] - X[0].mean(0)
        al = np.stack([kabsch(c - c.mean(0), ref) for c in X]); m = al.mean(0)
        al = np.stack([kabsch(c - c.mean(0), m) for c in X]); m = al.mean(0)
        rmsf = np.sqrt(((al - m) ** 2).sum(2).mean(0))
        rgs = np.sqrt(((X - X.mean(1, keepdims=True)) ** 2).sum(2).mean(1))
        assert len(X) == w['n_conf']
        row.update({'Rg_mean_A_mature': round(float(rgs.mean()), 2), 'Rg_CV_pct_mature': round(float(rgs.std() / rgs.mean() * 100), 2),
                    'RMSF_max_A_mature': round(float(rmsf.max()), 2)})
    else:
        row.update({'Rg_mean_A_mature': round(w['rg_mean'], 2), 'Rg_CV_pct_mature': round(w['rg_cv_pct'], 2),
                    'RMSF_max_A_mature': round(w['rmsf_max'], 2)})
    rows.append(row)

t = pd.DataFrame(rows).sort_values('Gene')
t.to_csv(RES / 'afflecto_mature_chain.tsv', sep='\t', index=False)
lines.append('AFflecto ensembles of the most ordered proteins: whole precursor chain against mature chain')
lines.append('(mature chain = without signal peptides, transit peptides and propeptides annotated in UniProt; superposed on the mature chain only)\n')
lines.append(t.to_string(index=False))
c = t[t.n_cleaved > 0]
lines.append(f'\nProteins with a cleaved segment: {len(c)} of {len(t)}: ' + ', '.join(c.Gene))
lines.append(f'Residues with RMSF > 10 Å in the whole-chain ensembles: {int(t.residues_RMSF_gt_10A.sum())}, '
             f'of which {int(t.of_them_in_cleaved.sum())} lie in cleaved segments')
open(RES / 'afflecto_mature_chain_report.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
