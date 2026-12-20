"""
KDD 2027 trust score on the GAIVI_TRUST samples (part 1): integrity checks and the cap score for every region, the
1,007 held-out chains (resampled under their M3 seeds) and the human disordered regions.

Per region: sample count, finite energies, bond lengths of the maps and of the MDS coordinates, the raw and capped
temperature responses with their jackknife SEs, crossing margin and sign flip (cap 1 kT, flips at 0.5 and 2 kT),
clash summaries and composition. The summary checks that the held-out samples reproduce the milestone 1 scores
(same seeds, different GPU), repeats the AUC against the Mpipi-GG labels on them, and gives the first proteome
distribution of the trust label, separately for regions overlapping STARLING's known training data.

    python scripts/trust_gaivi.py --config configs/kdd27/trust_gaivi.yaml [--workers 8] [--summarize]
Writes <results_root>/<out_dir>/{per_region.csv, summary.json, TABLES.md}.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import yaml
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'scripts'))

from trust_cap import AROMATIC, auc, boot_ci, cap_score  # noqa: E402

NB = 20


def one(job):
    name, path, cset, seq = job
    try:
        a = dict(np.load(path))
    except Exception as e:  # unreadable file
        return {'name': name, 'set': cset, 'status': f'unreadable: {type(e).__name__}'}
    n, N = a['xyz_nm'].shape[:2]
    keys = ['rg', 'H', 'Hcap0.5', 'Hcap1', 'Hcap2']
    finite = all(np.isfinite(a[k]).all() for k in keys)
    row = {'name': name, 'set': cset, 'n_residues': N, 'n_samples': n,
           'status': 'ok' if (finite and N == len(seq) and str(a['sequence']) == seq) else 'bad',
           'median_bond_map_nm': float(a['median_bond_map_nm']), 'median_bond_xyz_nm': float(a['median_bond_xyz_nm']),
           'seconds_generate': float(a['seconds_generate']), 'rg_mean': float(a['rg'].mean()),
           'clash_sum_kT': float(a['clash_sum_kT'].mean()), 'clash_max_kT': float(a['clash_max_kT'].mean()),
           'n_hot': float(a['n_hot'].mean()), 'pro_frac': seq.count('P') / N,
           'aro_frac': sum(s in AROMATIC for s in seq) / N}
    if row['status'] != 'ok':
        return row
    s = cap_score(a, 1.0, NB)
    row.update(s)
    row['margin'] = -np.sign(s['raw']) * s['cap'] / s['cap_se']
    for c in (0.5, 2.0):
        sc = cap_score(a, c, NB)
        row[f'flip_c{c:g}'] = sc['flip']
    return row


def label(m):
    return np.where(m < -2, 'trusted', np.where(m > 2, 'distrusted', 'uncertain'))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--config', required=True)
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--summarize', action='store_true')
    a = ap.parse_args()
    cfg = yaml.safe_load(open(os.path.join(ROOT, a.config)))
    paths = yaml.safe_load(open(os.path.join(ROOT, cfg['paths'])))
    out = os.path.join(paths['results_root'], cfg['out_dir'])
    os.makedirs(out, exist_ok=True)
    if not a.summarize:
        reg = pd.read_csv(os.path.join(cfg['stage'], 'regions.tsv'), sep='\t', keep_default_na=False)
        jobs = [(r.name, os.path.join(cfg['samples'], f'{r.name}.npz'), r.set, r.sequence) for r in reg.itertuples()]
        rows = []
        with ProcessPoolExecutor(max_workers=a.workers) as ex:
            for k, row in enumerate(ex.map(one, jobs, chunksize=16)):
                rows.append(row)
                if (k + 1) % 2000 == 0:
                    print(f'{k + 1}/{len(jobs)}', flush=True)
        pd.DataFrame(rows).to_csv(os.path.join(out, 'per_region.csv'), index=False)
    summarize(cfg, paths, out)


def summarize(cfg, paths, out):
    df = pd.read_csv(os.path.join(out, 'per_region.csv'))
    rng, nb = np.random.default_rng(int(cfg['seed'])), int(cfg['n_boot'])
    s = {'n_regions': len(df), 'status': df.status.value_counts().to_dict(),
         'n_samples': df.n_samples.value_counts().to_dict(),
         'median_bond_map_nm': [float(df.median_bond_map_nm.min()), float(df.median_bond_map_nm.max())],
         'median_bond_xyz_nm': [float(df.median_bond_xyz_nm.min()), float(df.median_bond_xyz_nm.max())]}
    df = df[df.status == 'ok'].copy()
    df['label'] = label(df.margin.to_numpy())
    # held-out: reproduction of milestone 1 and AUC against the Mpipi-GG labels
    m1 = pd.read_csv(os.path.join(paths['results_root'], cfg['milestone1'], 'per_region.csv'))
    h = df[df.set == 'heldout'].merge(m1[['UniProt_ID', 'raw', 'cap', 'margin', 'flip', 'chi_md', 'chi_md_se', 'md_sig']],
                                      left_on='name', right_on='UniProt_ID', suffixes=('', '_m1'))
    s['heldout_reproduction'] = {
        'n': len(h), 'pearson_raw': float(stats.pearsonr(h.raw, h.raw_m1)[0]),
        'pearson_cap': float(stats.pearsonr(h.cap, h.cap_m1)[0]),
        'same_raw_sign': float((np.sign(h.raw) == np.sign(h.raw_m1)).mean()),
        'same_flip': float((h.flip == h.flip_m1).mean()),
        'same_label': float((label(h.margin.to_numpy()) == label(h.margin_m1.to_numpy())).mean())}
    L = h[h.md_sig].reset_index(drop=True)
    y = (np.sign(L.raw) != np.sign(L.chi_md)).to_numpy()
    s['heldout_fresh'] = {'n_md_significant': len(L), 'sign_right_raw': float(1 - y.mean()),
                          'sign_right_capped': float((np.sign(L.cap) == np.sign(L.chi_md)).mean()), 'auc': {}}
    for name, col in (('crossing margin', 'margin'), ('sign flip', 'flip'), ('proline fraction', 'pro_frac'),
                      ('mean clash energy', 'clash_sum_kT')):
        v = L[col].to_numpy()
        s['heldout_fresh']['auc'][name] = boot_ci(lambda i: auc(y[i], v[i]), len(L), nb, rng)
    lab = L.assign(label=label(L.margin.to_numpy()))
    s['heldout_fresh']['calibration'] = {k: {'n': int(len(g)), 'sign_right': float((np.sign(g.raw) == np.sign(g.chi_md)).mean())}
                                         for k, g in lab.groupby('label')}
    # proteome
    reg = pd.read_csv(os.path.join(paths['results_root'], cfg['regions_from'], 'regions.tsv'), sep='\t',
                      keep_default_na=False)
    reg = reg[reg.duplicate_of == ''][['name', 'accession', 'gene', 'training_overlap', 'heldout_overlap']]
    p = df[df.set == 'proteome'].merge(reg, on='name', how='left')
    p.to_csv(os.path.join(out, 'proteome_regions.csv'), index=False)
    s['proteome'] = {'n': len(p), 'proteins': int(p.accession.nunique()), 'residues': int(p.n_residues.sum()),
                     'labels': p.label.value_counts().to_dict(),
                     'label_shares': (p.label.value_counts(normalize=True)).round(4).to_dict(),
                     'flip_rate': float(p.flip.mean())}
    s['proteome']['by_training_overlap'] = {
        str(k): {'n': int(len(g)), **(g.label.value_counts(normalize=True).round(4).to_dict())}
        for k, g in p.groupby('training_overlap')}
    q = pd.cut(p.pro_frac, [-1e-9, 0, 0.02, 0.04, 0.08, 1], labels=['0', '0-2%', '2-4%', '4-8%', '>8%'])
    s['proteome']['by_proline'] = {str(k): {'n': int(len(g)), 'distrusted': float((g.label == 'distrusted').mean()),
                                            'trusted': float((g.label == 'trusted').mean())}
                                   for k, g in p.groupby(q, observed=True)}
    qn = pd.cut(p.n_residues, [29, 50, 100, 200, 380])
    s['proteome']['by_length'] = {str(k): {'n': int(len(g)), 'distrusted': float((g.label == 'distrusted').mean()),
                                           'trusted': float((g.label == 'trusted').mean())}
                                  for k, g in p.groupby(qn, observed=True)}
    pr = p.groupby('accession').label.agg(lambda x: (x == 'distrusted').any())
    s['proteome']['proteins_with_a_distrusted_region'] = float(pr.mean())
    s['proteome']['heldout_vs_proteome_flip_rate'] = [float(h.flip.mean()), float(p.flip.mean())]
    json.dump(s, open(os.path.join(out, 'summary.json'), 'w'), indent=2)
    print(json.dumps(s, indent=1))


if __name__ == '__main__':
    main()
