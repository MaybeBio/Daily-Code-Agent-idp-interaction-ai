"""
KDD 2027 trust score: the relaxation score (exact) against the cap score (free), from the GAIVI_TRUST_RELAX results.

Per region, with the raw samples (GAIVI_TRUST part 1) and their relaxed frames (10 ps of Mpipi-GG dynamics, frame k of the
relaxed file derived from sample k): raw and relaxed temperature responses of Rg (Equation 7), the paired gap with its
block-jackknife SE (frames that failed to relax are dropped from both), the relaxation sign flip and crossing margin
m = -sign(raw) * chi_relax / SE(chi_relax), as the cap score defines them.

Two versions can be scored and compared: v1 (the first run, 200 minimization steps, which failed on long regions) and v2
(pinned LAMMPS, longer minimization, frame guard). The summary uses v2 when it exists, else v1.

    python scripts/trust_relax_score.py --config configs/kdd27/trust_relax.yaml [--limit N] [--versions v1 v2] [--summarize]
Writes <results_root>/<out_dir>/{per_region_<v>.csv, summary.json, TABLES.md}.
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
sys.path.insert(0, os.path.join(ROOT, 'src'))

from sresp import R_KJ  # noqa: E402
from trust_cap import auc, boot_ci  # noqa: E402

RT2 = R_KJ * 300.0 ** 2
NB = 20


def chi1(rg, H):
    d = rg - rg.mean()
    return 100 * (d @ (H - H.mean())) / (len(rg) - 1) / RT2 / rg.mean()


def paired(rg_a, H_a, rg_b, H_b, nb=NB):
    """chi of a and of b on the same frames, with jackknife SEs of each and of their difference (a - b)."""
    n = len(rg_a)
    ca, cb = chi1(rg_a, H_a), chi1(rg_b, H_b)
    va, vb = [], []
    for blk in np.array_split(np.arange(n), nb):
        keep = np.setdiff1d(np.arange(n), blk)
        va.append(chi1(rg_a[keep], H_a[keep]))
        vb.append(chi1(rg_b[keep], H_b[keep]))
    va, vb = np.array(va), np.array(vb)
    f = (nb - 1) / nb
    se = lambda v: float(np.sqrt(f * ((v - v.mean()) ** 2).sum()))  # noqa: E731
    return ca, cb, se(va), se(vb), se(va - vb)


def one(job):
    name, cset, samples, relaxed = job
    try:
        with np.load(samples) as s:
            rg0, H0 = s['rg'].astype(float), s['H'].astype(float)
        with np.load(relaxed) as a:
            rg, H = a['rg_md'].astype(float), a['H_md'].astype(float)
            rgm, Hm = a['rg_min'].astype(float), a['H_min'].astype(float)
            failed = a['failed_frames'] if 'failed_frames' in a.files else np.array([], int)
            secs = float(a['seconds_lammps'])
            hot = a['clash_max_kT_md'].astype(float)
    except Exception as e:  # unreadable or missing
        return {'name': name, 'set': cset, 'status': f'unreadable: {type(e).__name__}'}
    ok = np.isfinite(rg) & np.isfinite(H) & np.isfinite(rgm) & np.isfinite(Hm) & np.isfinite(rg0) & np.isfinite(H0)
    if ok.sum() < 100:
        return {'name': name, 'set': cset, 'status': f'too few frames: {int(ok.sum())}'}
    raw, rel, se_raw, se_rel, se_gap = paired(rg0[ok], H0[ok], rg[ok], H[ok])
    mn = chi1(rgm[ok], Hm[ok])
    return {'name': name, 'set': cset, 'status': 'ok', 'n_frames_used': int(ok.sum()), 'n_failed_frames': len(failed),
            'raw_pair': raw, 'relax': rel, 'relax_se': se_rel, 'gap_relax': raw - rel, 'gap_relax_se': se_gap,
            'relax_min': mn, 'margin_relax': -np.sign(raw) * rel / se_rel if se_rel > 0 else np.nan,
            'flip_relax': float(np.sign(raw) != np.sign(rel)), 'z_gap_relax': (raw - rel) / se_gap if se_gap > 0 else np.nan,
            'rg_ratio': float(rg[ok].mean() / rg0[ok].mean()), 'rg_corr': float(np.corrcoef(rg[ok], rg0[ok])[0, 1]),
            'relax_clash_max_kT': float(np.nanmean(hot)), 'seconds_lammps': secs}


def score_version(cfg, tag, rdir, limit, workers, out):
    reg = pd.read_csv(os.path.join(cfg['stage'], 'regions.tsv'), sep='\t', keep_default_na=False)
    if limit:
        reg = pd.concat([reg[reg.set == 'heldout'].head(limit // 2), reg[reg.set == 'proteome'].head(limit // 2)])
    jobs = [(r.name, r.set, os.path.join(cfg['samples'], f'{r.name}.npz'), os.path.join(rdir, f'{r.name}.npz'))
            for r in reg.itertuples() if os.path.exists(os.path.join(rdir, f'{r.name}.npz'))]
    print(f'{tag}: {len(jobs)} relaxed files of {len(reg)} regions', flush=True)
    rows = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for k, row in enumerate(ex.map(one, jobs, chunksize=16)):
            rows.append(row)
            if (k + 1) % 2000 == 0:
                print(f'  {k + 1}/{len(jobs)}', flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(out, f'per_region_{tag}.csv'), index=False)
    return df


def lab3(m):
    return np.where(m < -2, 'trusted', np.where(m > 2, 'distrusted', 'uncertain'))


def summarize(cfg, paths, out, tags):
    rng, nb = np.random.default_rng(int(cfg['seed'])), int(cfg['n_boot'])
    dfs = {t: pd.read_csv(os.path.join(out, f'per_region_{t}.csv')) for t in tags if
           os.path.exists(os.path.join(out, f'per_region_{t}.csv'))}
    main = 'v2' if 'v2' in dfs else 'v1'
    gaivi = pd.read_csv(os.path.join(paths['results_root'], cfg['trust_gaivi'], 'per_region.csv'))
    m1 = pd.read_csv(os.path.join(paths['results_root'], cfg['milestone1'], 'per_region.csv'))
    lab = m1[['UniProt_ID', 'chi_md', 'chi_md_se', 'md_sig']]
    cols = ['name', 'n_residues', 'raw', 'cap', 'margin', 'flip', 'pro_frac', 'aro_frac']
    s = {'main_version': main, 'versions': {}}
    for t, d in dfs.items():
        s['versions'][t] = {'files': len(d), 'status': d.status.value_counts().to_dict(),
                            'regions_with_failed_frames': int((d.get('n_failed_frames', pd.Series([0])) > 0).sum()),
                            'total_failed_frames': int(d.get('n_failed_frames', pd.Series([0])).sum())}
    d = dfs[main]
    d = d[d.status == 'ok'].merge(gaivi[cols], on='name', how='left')
    d['label_cap'] = lab3(d.margin.to_numpy())
    d['label_relax'] = lab3(d.margin_relax.to_numpy())
    d['same_label'] = d.label_cap == d.label_relax
    h = d[d.set == 'heldout'].merge(lab, left_on='name', right_on='UniProt_ID')
    L = h[h.md_sig].reset_index(drop=True)
    y = (np.sign(L.raw) != np.sign(L.chi_md)).to_numpy()
    sign = lambda c: float((np.sign(L[c]) == np.sign(L.chi_md)).mean())  # noqa: E731
    s['heldout'] = {'n_relaxed': len(h), 'n_labeled': len(L), 'sign_right': {'raw': float(1 - y.mean()), 'cap': sign('cap'),
                    'relax': sign('relax'), 'minimized': sign('relax_min')}, 'auc': {}}
    for nm, col in (('relaxation margin', 'margin_relax'), ('cap margin', 'margin'), ('relaxation flip', 'flip_relax'),
                    ('cap flip', 'flip'), ('proline fraction', 'pro_frac')):
        v = L[col].to_numpy()
        s['heldout']['auc'][nm] = boot_ci(lambda i: auc(y[i], v[i]), len(L), nb, rng)
    s['heldout']['vs_simulations'] = {nm: {'pearson': float(stats.pearsonr(L.chi_md, L[col])[0]),
                                           'theil_sen_slope': float(stats.theilslopes(L[col], L.chi_md)[0])}
                                      for nm, col in (('relaxed', 'relax'), ('capped', 'cap'), ('raw', 'raw'))}
    lc = L.assign(label=L.label_relax)
    s['heldout']['relax_calibration'] = {k: {'n': int(len(g)), 'sign_right': float((np.sign(g.raw) == np.sign(g.chi_md)).mean())}
                                         for k, g in lc.groupby('label')}
    # free against exact, on every relaxed region (held-out and proteome)
    def agree(D):
        ct = pd.crosstab(D.label_cap, D.label_relax)
        return {'n': len(D), 'same_label': float(D.same_label.mean()), 'pearson_cap_relax': float(stats.pearsonr(D.cap, D.relax)[0]),
                'same_sign_cap_relax': float((np.sign(D.cap) == np.sign(D.relax)).mean()),
                'confusion_cap_by_relax': {c: {r: int(ct.loc[c, r]) if (c in ct.index and r in ct.columns) else 0
                                               for r in ('trusted', 'uncertain', 'distrusted')}
                                           for c in ('trusted', 'uncertain', 'distrusted')},
                'auc_cap_margin_for_relax_flip': float(auc(D.flip_relax.to_numpy().astype(bool), D.margin.to_numpy()))
                if D.flip_relax.nunique() > 1 else None}
    s['free_vs_exact'] = {'heldout': agree(d[d.set == 'heldout']), 'proteome': agree(d[d.set == 'proteome'])}
    # proteome under the relaxation score
    p = d[d.set == 'proteome']
    s['proteome'] = {'n': len(p), 'relax_labels': p.label_relax.value_counts(normalize=True).round(4).to_dict(),
                     'cap_labels': p.label_cap.value_counts(normalize=True).round(4).to_dict(),
                     'relax_flip_rate': float(p.flip_relax.mean()), 'cap_flip_rate': float(p.flip.mean())}
    for nm, col, bins in (('by_length', 'n_residues', [29, 50, 100, 200, 300, 380]),
                          ('by_proline', 'pro_frac', [-1e-9, 0, 0.02, 0.04, 0.08, 1])):
        s['proteome'][nm] = {str(k): {'n': int(len(g)), 'distrusted_relax': float((g.label_relax == 'distrusted').mean()),
                                      'distrusted_cap': float((g.label_cap == 'distrusted').mean()),
                                      'same_label': float(g.same_label.mean())}
                             for k, g in p.groupby(pd.cut(p[col], bins), observed=True)}
    # v1 against v2 on the regions both relaxed
    if 'v1' in dfs and 'v2' in dfs:
        a, b = dfs['v1'], dfs['v2']
        c = a[a.status == 'ok'].merge(b[b.status == 'ok'], on=['name', 'set'], suffixes=('_v1', '_v2'))
        c = c.merge(gaivi[['name', 'n_residues']], on='name')
        c['same_label'] = lab3(c.margin_relax_v1.to_numpy()) == lab3(c.margin_relax_v2.to_numpy())
        c['same_sign'] = np.sign(c.relax_v1) == np.sign(c.relax_v2)
        s['v1_vs_v2'] = {'n': len(c), 'pearson': float(stats.pearsonr(c.relax_v1, c.relax_v2)[0]),
                         'theil_sen_slope': float(stats.theilslopes(c.relax_v2, c.relax_v1)[0]),
                         'same_sign': float(c.same_sign.mean()), 'same_label': float(c.same_label.mean()),
                         'by_length': {str(k): {'n': int(len(g)), 'same_sign': float(g.same_sign.mean()),
                                                'same_label': float(g.same_label.mean())}
                                       for k, g in c.groupby(pd.cut(c.n_residues, [29, 50, 100, 200, 380]), observed=True)}}
    json.dump(s, open(os.path.join(out, 'summary.json'), 'w'), indent=2)
    d.to_csv(os.path.join(out, f'per_region_{main}_merged.csv'), index=False)
    print(json.dumps(s, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--config', required=True)
    ap.add_argument('--versions', nargs='+', default=['v1', 'v2'])
    ap.add_argument('--limit', type=int, default=None, help='first N/2 held-out and N/2 proteome regions (test)')
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--summarize', action='store_true', help='skip scoring, redo the summary from the csv files')
    a = ap.parse_args()
    cfg = yaml.safe_load(open(os.path.join(ROOT, a.config)))
    paths = yaml.safe_load(open(os.path.join(ROOT, cfg['paths'])))
    out = os.path.join(paths['results_root'], cfg['out_dir'] + ('_test' if a.limit else ''))
    os.makedirs(out, exist_ok=True)
    if not a.summarize:
        for t in a.versions:
            if os.path.isdir(cfg['relaxed'][t]):
                score_version(cfg, t, cfg['relaxed'][t], a.limit, a.workers, out)
    summarize(cfg, paths, out, a.versions)


if __name__ == '__main__':
    main()
