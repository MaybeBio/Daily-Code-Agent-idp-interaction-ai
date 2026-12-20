"""
KDD 2027 trust score: the same cap and relaxation scores for the end-to-end distance (ree) and asphericity (delta), next to
the radius of gyration (rg), from the samples already generated (section 5.7).

  heldout   1,007 labeled regions. Observables from the STARLING distance maps (sresp.observables.geometry_from_maps, the
            definitions of the Mpipi-GG analysis), H and the capped H from the milestone 1 cache, relaxed frames from
            GAIVI_TRUST_RELAX v2. Labels: the simulated responses of E1/profile_confirmatory (|chi| > 2 SE).
  proteome  21,826 human regions. Distance maps were not kept, so observables come from the stored 3D coordinates
            (STARLING's own MDS of the maps) and, for the relaxation score, from the relaxed coordinates. The held-out pass
            reports how closely the coordinate route reproduces the map route.

For observable A: raw response chi(A, H), capped response chi(A, H capped at 1 kT), crossing margin
m = -sign(raw) * cap / SE(cap) (20-block jackknife), and the same with the relaxed frames for the relaxation score.

    python scripts/trust_observables.py --config configs/kdd27/trust_observables.yaml --stage heldout|proteome|summarize
Writes <results_root>/<out_dir>/{heldout.csv, proteome.csv, summary.json}.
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
sys.path.insert(0, os.path.join(ROOT, 'src'))
sys.path.insert(0, os.path.join(ROOT, 'scripts'))

from sresp import R_KJ, io  # noqa: E402
from sresp.observables import geometry_from_maps  # noqa: E402
from trust_cap import auc, boot_ci  # noqa: E402

RT2 = R_KJ * 300.0 ** 2
OBS = ('rg', 'ree', 'delta')
NB = 20


def obs_xyz(xyz: np.ndarray) -> dict:
    """rg, ree and asphericity of (F, N, 3) coordinates; delta from the gyration tensor, as geometry_from_maps."""
    x = xyz.astype(np.float64)
    r = x - x.mean(axis=1, keepdims=True)
    S = np.einsum('fni,fnj->fij', r, r) / x.shape[1]
    lam = np.clip(np.linalg.eigvalsh(S), 0.0, None)
    tr = lam.sum(1)
    return {'rg': np.sqrt(tr), 'ree': np.linalg.norm(x[:, -1] - x[:, 0], axis=1),
            'delta': 1.5 * ((lam - lam.mean(1, keepdims=True)) ** 2).sum(1) / (tr ** 2 + 1e-12)}


def chi1(a, h):
    d = a - a.mean()
    return float((d @ (h - h.mean())) / (len(a) - 1) / RT2)


def chi_se(a, h, nb=NB):
    n = len(a)
    v = np.array([chi1(a[np.setdiff1d(np.arange(n), b)], h[np.setdiff1d(np.arange(n), b)])
                  for b in np.array_split(np.arange(n), nb)])
    return chi1(a, h), float(np.sqrt((nb - 1) / nb * ((v - v.mean()) ** 2).sum()))


def scores(A, H, Hc, Ar, Hr, ok):
    """Raw, capped and relaxed responses of every observable, with crossing margins. ok masks usable relaxed frames."""
    row = {}
    for k in OBS:
        raw, _ = chi_se(A[k], H)
        cap, se_cap = chi_se(A[k], Hc)
        row[f'{k}_raw'], row[f'{k}_cap'] = raw, cap
        row[f'{k}_margin'] = -np.sign(raw) * cap / se_cap if se_cap > 0 else np.nan
        if Ar is not None and ok.sum() >= 100:
            rel, se_rel = chi_se(Ar[k][ok], Hr[ok])
            raw_ok, _ = chi_se(A[k][ok], H[ok])
            row[f'{k}_relax'] = rel
            row[f'{k}_margin_relax'] = -np.sign(raw_ok) * rel / se_rel if se_rel > 0 else np.nan
    return row


def job_heldout(job):
    pid, starling, cache, relaxed = job
    st = io.load_starling(starling)
    A = geometry_from_maps(st.maps)
    with np.load(cache) as c:
        H, Hc = c['H'].astype(float), c['Hcap1'].astype(float)
    Ar, Hr, ok = None, None, None
    if os.path.exists(relaxed):
        with np.load(relaxed) as a:
            xyz, Hr = a['xyz_nm_md'], a['H_md'].astype(float)
        Ar = obs_xyz(np.nan_to_num(xyz))
        ok = np.isfinite(Hr) & np.isfinite(xyz).all(axis=(1, 2))
    row = {'name': pid, **scores(A, H, Hc, Ar, Hr, ok)}
    return row


def job_proteome(job):
    name, samples, relaxed = job
    with np.load(samples) as s:
        xyz, H, Hc = s['xyz_nm'], s['H'].astype(float), s['Hcap1'].astype(float)
    A = obs_xyz(xyz)
    Ar, Hr, ok = None, None, None
    if os.path.exists(relaxed):
        with np.load(relaxed) as a:
            xr, Hr = a['xyz_nm_md'], a['H_md'].astype(float)
        Ar = obs_xyz(np.nan_to_num(xr))
        ok = np.isfinite(Hr) & np.isfinite(xr).all(axis=(1, 2))
    return {'name': name, **scores(A, H, Hc, Ar, Hr, ok)}


def run(cfg, paths, stage, workers, limit):
    R = paths['results_root']
    out = os.path.join(R, cfg['out_dir'])
    os.makedirs(out, exist_ok=True)
    if stage == 'heldout':
        idx = pd.read_csv(os.path.join(R, cfg['heldout_index'], 'per_chain.csv'))
        jobs = [(r.UniProt_ID, os.path.join(paths['starling_cache'], r.starling_file),
                 os.path.join(R, cfg['milestone1'], 'cache', f'{r.UniProt_ID}.npz'),
                 os.path.join(cfg['relaxed'], f'{r.UniProt_ID}.npz')) for r in idx.itertuples()][:limit]
        fn = job_heldout
    else:
        reg = pd.read_csv(os.path.join(cfg['stage'], 'regions.tsv'), sep='\t', keep_default_na=False)
        reg = reg[reg.set == 'proteome']
        jobs = [(r.name, os.path.join(cfg['samples'], f'{r.name}.npz'), os.path.join(cfg['relaxed'], f'{r.name}.npz'))
                for r in reg.itertuples()][:limit]
        fn = job_proteome
    rows = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for k, row in enumerate(ex.map(fn, jobs, chunksize=8)):
            rows.append(row)
            if (k + 1) % 2000 == 0:
                print(f'{stage} {k + 1}/{len(jobs)}', flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(out, f'{stage}.csv'), index=False)


def lab3(m):
    return np.where(m < -2, 'Trusted', np.where(m > 2, 'Distrusted', 'Uncertain'))


def summarize(cfg, paths):
    R = paths['results_root']
    out = os.path.join(R, cfg['out_dir'])
    rng, nb = np.random.default_rng(int(cfg['seed'])), int(cfg['n_boot'])
    h = pd.read_csv(os.path.join(out, 'heldout.csv'))
    prof = pd.read_csv(os.path.join(R, cfg['heldout_labels'], 'per_chain.csv'))
    h = h.merge(prof, left_on='name', right_on='UniProt_ID')
    s = {'heldout': {'n': len(h)}, 'proteome': {}}
    cols = {'rg': ('rg_H_md', 'rg_H_md_se'), 'ree': ('ree_H_md', 'ree_H_md_se'), 'delta': ('delta_H_md', 'delta_H_md_se')}
    for k, (cm, cs) in cols.items():
        sig = (h[cm].abs() > 2 * h[cs]).to_numpy()
        L = h[sig]
        y = (np.sign(L[f'{k}_raw']) != np.sign(L[cm])).to_numpy()
        d = {'n_labeled': int(sig.sum()), 'sign_right_raw': float(1 - y.mean()),
             'sign_right_cap': float((np.sign(L[f'{k}_cap']) == np.sign(L[cm])).mean()),
             'auc_cap_margin': boot_ci(lambda i: auc(y[i], L[f'{k}_margin'].to_numpy()[i]), len(L), nb, rng)}
        if f'{k}_relax' in h:
            Lr = L[np.isfinite(L[f'{k}_relax'])]
            yr = (np.sign(Lr[f'{k}_raw']) != np.sign(Lr[cm])).to_numpy()
            d['sign_right_relax'] = float((np.sign(Lr[f'{k}_relax']) == np.sign(Lr[cm])).mean())
            d['auc_relax_margin'] = boot_ci(lambda i: auc(yr[i], Lr[f'{k}_margin_relax'].to_numpy()[i]), len(Lr), nb, rng)
        d['label_shares_cap'] = pd.Series(lab3(h[f'{k}_margin'].to_numpy())).value_counts(normalize=True).round(3).to_dict()
        s['heldout'][k] = d
    # does the coordinate route reproduce the map route? (rg raw response from milestone 1 against the xyz route is in the
    # proteome pass of held-out regions, compared below when both tables exist)
    pth = os.path.join(out, 'proteome.csv')
    if os.path.exists(pth):
        p = pd.read_csv(pth)
        g = pd.read_csv(os.path.join(R, cfg['trust_gaivi'], 'proteome_regions.csv'))[['name', 'margin']].rename(
            columns={'margin': 'margin_rg_maps'})
        p = p.merge(g, on='name')
        s['proteome']['n'] = len(p)
        s['proteome']['rg_xyz_vs_maps_margin_pearson'] = float(stats.pearsonr(p.rg_margin, p.margin_rg_maps)[0])
        s['proteome']['rg_xyz_vs_maps_same_label'] = float((lab3(p.rg_margin.to_numpy()) == lab3(p.margin_rg_maps.to_numpy())).mean())
        for k in OBS:
            lc = lab3(p[f'{k}_margin'].to_numpy())
            d = {'cap_labels': pd.Series(lc).value_counts(normalize=True).round(4).to_dict(),
                 'cap_flip_rate': float((np.sign(p[f'{k}_raw']) != np.sign(p[f'{k}_cap'])).mean()),
                 'same_label_as_rg_cap': float((lc == lab3(p.rg_margin.to_numpy())).mean()),
                 'margin_pearson_with_rg': float(stats.pearsonr(p[f'{k}_margin'], p.rg_margin)[0])}
            if f'{k}_margin_relax' in p:
                lr = lab3(p[f'{k}_margin_relax'].to_numpy())
                d['relax_labels'] = pd.Series(lr).value_counts(normalize=True).round(4).to_dict()
                d['same_label_cap_vs_relax'] = float((lc == lr).mean())
                d['same_direction_cap_vs_relax'] = float((np.sign(p[f'{k}_cap']) == np.sign(p[f'{k}_relax'])).mean())
            s['proteome'][k] = d
        s['proteome']['all_three_distrusted'] = float(((lab3(p.rg_margin.to_numpy()) == 'Distrusted') &
                                                       (lab3(p.ree_margin.to_numpy()) == 'Distrusted') &
                                                       (lab3(p.delta_margin.to_numpy()) == 'Distrusted')).mean())
    json.dump(s, open(os.path.join(out, 'summary.json'), 'w'), indent=2)
    print(json.dumps(s, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--config', required=True)
    ap.add_argument('--stage', required=True, choices=['heldout', 'proteome', 'summarize'])
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--limit', type=int, default=None)
    a = ap.parse_args()
    cfg = yaml.safe_load(open(os.path.join(ROOT, a.config)))
    paths = yaml.safe_load(open(os.path.join(ROOT, cfg['paths'])))
    if a.stage == 'summarize':
        summarize(cfg, paths)
    else:
        run(cfg, paths, a.stage, a.workers, a.limit)


if __name__ == '__main__':
    main()
