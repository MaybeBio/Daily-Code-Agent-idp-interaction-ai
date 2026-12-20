"""
KDD 2027 trust score, milestone 1: the cap score on the 1,007 held-out (E1 confirmatory) regions.

For each region the temperature response chi_hat(Rg) (% per K, Equation 7 of the AAAI draft) is computed from STARLING's
400 samples with the full Mpipi-GG energy H and again with every non-bonded pair's repulsive Wang-Frenkel energy capped at
c kT (c = 1 is the score; 0.5 and 2 are kept for sensitivity). The cap score needs no reference simulation. It is
reported as a sign flip (raw and capped responses of opposite sign) and as a standardized gap, (raw - capped) divided by
the block-jackknife SE of that difference (samples are independent, so blocks are contiguous index blocks).

Labels come from the Mpipi-GG simulations already scored in E1/temperature_confirmatory: STARLING is wrong where MD's
response is significant (|chi_md| > 2 SE) and the raw STARLING sign differs. Reported: AUC with bootstrap intervals over
regions, Spearman against the absolute error, calibration, and baselines (proline fraction, aromatic fraction, mean
clash energy, sample count 50 to 400).

Two stages, both local and simulation-free:
    python scripts/trust_cap.py --config configs/kdd27/trust_cap.yaml --extract [--workers 4]
    python scripts/trust_cap.py --config configs/kdd27/trust_cap.yaml --score
--extract writes one per-region npz of per-sample arrays to <results_root>/<out_dir>/cache (resumable); --score writes
per_region.csv, summary.json and REPORT.md to <results_root>/<out_dir>.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import zlib
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import yaml
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'src'))
sys.path.insert(0, os.path.join(ROOT, 'scripts'))

from sresp import R_KJ, io  # noqa: E402
from sresp.forcefield.mpipi_gg import MpipiGG  # noqa: E402
from sresp.trust import per_sample  # noqa: E402

T = 300
KT = R_KJ * T
RT2 = R_KJ * T ** 2
AROMATIC = set('FWY')


# ----------------------------------------------------------------------------------------------------------- extract
def extract_one(job):
    pid, run_dir, starling_path, out_path, caps, hot_kT = job
    if os.path.exists(out_path):
        return pid, 'cached'
    ff = MpipiGG.from_run(run_dir)
    st = io.load_starling(starling_path)
    if st.sequence != ff.sequence:
        raise ValueError(f'{pid}: STARLING and Mpipi-GG sequences differ')
    arr = per_sample(ff, st.maps, caps, hot_kT, T)
    tmp = out_path + '.tmp.npz'
    np.savez(tmp, **arr)
    os.replace(tmp, out_path)
    return pid, 'done'


def extract(cfg, paths, out, workers, limit=None):
    chains = pd.read_csv(os.path.join(paths['results_root'], cfg['chains_from'], 'per_chain.csv')).head(limit)
    cache = os.path.join(out, 'cache')
    os.makedirs(cache, exist_ok=True)
    caps = [float(c) for c in cfg['caps']]
    jobs = [(c.UniProt_ID, os.path.join(paths['mpipi_gg']['runs'][T], c.UniProt_ID),
             os.path.join(paths['starling_cache'], c.starling_file), os.path.join(cache, f'{c.UniProt_ID}.npz'),
             caps, float(cfg['hot_kT'])) for c in chains.itertuples()]
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for k, (pid, status) in enumerate(ex.map(extract_one, jobs, chunksize=1)):
            print(f'[{k + 1}/{len(jobs)}] {pid} {status}', flush=True)


# ------------------------------------------------------------------------------------------------------------- score
def chi(rg, E):
    """chi_hat (% per K) for each column of E (n_samples, k), Equation 7 of the AAAI draft."""
    d = rg - rg.mean()
    return 100 * (d @ (E - E.mean(0))) / (len(rg) - 1) / RT2 / rg.mean()


def jack_se(rg, E, n_blocks):
    """Block-jackknife SE of chi_hat for each column of E (raw, capped and their difference, columns as given)."""
    blocks = np.array_split(np.arange(len(rg)), n_blocks)
    v = np.array([chi(np.delete(rg, b), np.delete(E, b, axis=0)) for b in blocks])
    return np.sqrt((n_blocks - 1) / n_blocks * ((v - v.mean(0)) ** 2).sum(0))


def cap_score(a: dict, cap: float, n_blocks: int, pick=None) -> dict:
    """Raw and capped chi_hat, the gap and its jackknife SE, on all samples or the subset `pick`."""
    sel = slice(None) if pick is None else pick
    rg, H, Hc = a['rg'][sel], a['H'][sel], a[f'Hcap{cap:g}'][sel]
    E = np.column_stack([H, Hc, H - Hc])
    c, se = chi(rg, E), jack_se(rg, E, n_blocks)
    return {'raw': c[0], 'cap': c[1], 'gap': c[2], 'raw_se': se[0], 'cap_se': se[1], 'gap_se': se[2],
            'z': c[2] / se[2] if se[2] > 0 else 0.0, 'flip': float(np.sign(c[0]) != np.sign(c[1]))}


def auc(y, s):
    """ROC AUC of score s for binary labels y (ties count one half)."""
    y = np.asarray(y, bool)
    r = stats.rankdata(s)
    n1, n0 = y.sum(), (~y).sum()
    return float((r[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)) if n1 and n0 else np.nan


def boot_ci(fn, n, n_boot, rng):
    est = fn(np.arange(n))
    v = np.array([fn(rng.integers(0, n, n)) for _ in range(n_boot)], float)
    v = v[np.isfinite(v)]
    return [float(est), float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]


def cv_logistic_auc(X, y, n_folds, seed):
    """Out-of-fold AUC of a standardized logistic regression (plain Newton steps, small ridge), stratified folds."""
    rng = np.random.default_rng(seed)
    y = np.asarray(y, float)
    fold = np.empty(len(y), int)
    for cls in (0, 1):
        ix = np.flatnonzero(y == cls)
        fold[rng.permutation(ix)] = np.arange(len(ix)) % n_folds
    p = np.empty(len(y))
    for f in range(n_folds):
        tr, te = fold != f, fold == f
        mu, sd = X[tr].mean(0), X[tr].std(0) + 1e-12
        A = np.column_stack([np.ones(tr.sum()), (X[tr] - mu) / sd])
        w = np.zeros(A.shape[1])
        for _ in range(50):
            q = 1 / (1 + np.exp(-A @ w))
            g = A.T @ (q - y[tr]) + 1e-3 * w
            Hm = (A * (q * (1 - q))[:, None]).T @ A + 1e-3 * np.eye(len(w))
            w -= np.linalg.solve(Hm, g)
        p[te] = np.column_stack([np.ones(te.sum()), (X[te] - mu) / sd]) @ w
    return auc(y.astype(bool), p)


def score(cfg, paths, out):
    nb, n_boot, rng = int(cfg['jack_blocks']), int(cfg['n_boot']), np.random.default_rng(int(cfg['seed']))
    cap = float(cfg['score_cap'])
    lab = pd.read_csv(os.path.join(paths['results_root'], cfg['labels_from'], 'per_chain.csv'))
    rows = []
    for r in lab.itertuples():
        a = dict(np.load(os.path.join(out, 'cache', f'{r.UniProt_ID}.npz')))
        seq = r.sequence
        row = {'UniProt_ID': r.UniProt_ID, 'n_residues': len(seq), 'n_samples': len(a['rg']),
               'chi_md': r.chi_H_md, 'chi_md_se': r.chi_H_md_se, 'chi_starling_e1': r.chi_H_starling,
               'pro_frac': seq.count('P') / len(seq), 'aro_frac': sum(s in AROMATIC for s in seq) / len(seq),
               'clash_sum_kT': float(a['clash_sum_kT'].mean()), 'clash_max_kT': float(a['clash_max_kT'].mean()),
               'n_hot': float(a['n_hot'].mean())}
        for c in cfg['caps']:
            s = cap_score(a, float(c), nb)
            tag = '' if float(c) == cap else f'_c{float(c):g}'
            row.update({f'{k}{tag}': v for k, v in s.items()} if tag == '' else
                       {f'cap{tag}': s['cap'], f'z{tag}': s['z'], f'flip{tag}': s['flip']})
        sub_rng = np.random.default_rng(int(cfg['seed']) + zlib.crc32(r.UniProt_ID.encode()))
        for n in cfg['sample_counts']:
            for d in range(int(cfg['subsample_draws'])):
                pick = np.sort(sub_rng.choice(len(a['rg']), size=int(n), replace=False)) if n < len(a['rg']) else None
                s = cap_score(a, cap, nb, pick)
                row[f'flip_n{n}_d{d}'], row[f'raw_n{n}_d{d}'] = s['flip'], s['raw']
                row[f'margin_n{n}_d{d}'] = -np.sign(s['raw']) * s['cap'] / s['cap_se']
        rows.append(row)
    df = pd.DataFrame(rows)
    df['md_sig'] = df.chi_md.abs() > 2 * df.chi_md_se
    df['wrong'] = np.sign(df.raw) != np.sign(df.chi_md)
    df['wrong_cap'] = np.sign(df.cap) != np.sign(df.chi_md)
    df['abs_err'] = (df.raw - df.chi_md).abs()
    df['abs_z'] = df.z.abs()
    # oriented gap: positive when the cap moves the response toward zero or across it (0 where nothing is capped)
    df['z_oriented'] = np.where(df.gap_se > 0, np.sign(df.raw) * df.gap / df.gap_se.where(df.gap_se > 0, 1), 0.0)
    # crossing margin: SEs by which the capped response lies on the far side of zero from the raw one (> 0 = flip)
    df['margin'] = -np.sign(df.raw) * df.cap / df.cap_se
    # share of the raw response carried by pairs deeper than the cap (> 1 = flip)
    df['rel_gap'] = df.gap / df.raw
    df.to_csv(os.path.join(out, 'per_region.csv'), index=False)
    summarize(df, cfg, out, rng, n_boot)


def summarize(df, cfg, out, rng, n_boot):
    s = {'n_regions': len(df), 'max_abs_diff_raw_vs_E1': float((df.raw - df.chi_starling_e1).abs().max())}
    L = df[df.md_sig].reset_index(drop=True)
    y = L.wrong.to_numpy()
    s.update({'n_md_significant': len(L), 'sign_right_raw': float(1 - y.mean()),
              'sign_right_capped': float(1 - L.wrong_cap.mean())})

    def A(D, yy, col):
        v = D[col].abs().to_numpy() if col == 'gap' else D[col].to_numpy()
        return boot_ci(lambda i: auc(yy[i], v[i]), len(D), n_boot, rng)

    scores = {'cap score: sign flip (binary)': 'flip', 'cap score: crossing margin': 'margin',
              'cap score: share of response from deep pairs': 'rel_gap',
              'cap score: oriented standardized gap': 'z_oriented', 'cap score: |standardized gap|': 'abs_z',
              'cap score: |raw - capped|': 'gap', 'sign flip, cap 0.5 kT': 'flip_c0.5', 'sign flip, cap 2 kT': 'flip_c2',
              'proline fraction': 'pro_frac', 'aromatic fraction': 'aro_frac',
              'mean clash energy (kT per sample)': 'clash_sum_kT', 'mean deepest clash (kT)': 'clash_max_kT',
              'length': 'n_residues'}
    s['auc'] = {name: A(L, y, col) for name, col in scores.items()}
    P = L[L.pro_frac == 0].reset_index(drop=True)
    yp = P.wrong.to_numpy()
    s['proline_free'] = {'n': len(P), 'sign_right_raw': float(1 - yp.mean()),
                         'sign_right_capped': float(1 - P.wrong_cap.mean()),
                         'auc': {name: A(P, yp, col) for name, col in scores.items()
                                 if col in ('flip', 'margin', 'aro_frac', 'clash_sum_kT', 'clash_max_kT', 'n_residues')}}
    # the gap as an estimate of STARLING's error (raw - MD), all regions and labeled regions
    s['error_estimate'] = {}
    for setname, D in (('all', df), ('md_significant', L)):
        g, e = D.gap.to_numpy(), (D.raw - D.chi_md).to_numpy()
        s['error_estimate'][setname] = {'pearson': float(stats.pearsonr(g, e)[0]),
                                        'theil_sen_slope': float(stats.theilslopes(e, g)[0]),
                                        'spearman_abs': float(stats.spearmanr(np.abs(g), np.abs(e))[0])}
    # does the cap score add to the composition baselines? out-of-fold logistic AUC
    X = {'proline + aromatic': L[['pro_frac', 'aro_frac']].to_numpy(),
         'proline + aromatic + length': L[['pro_frac', 'aro_frac', 'n_residues']].to_numpy(),
         'proline + aromatic + length + mean clash energy': L[['pro_frac', 'aro_frac', 'n_residues',
                                                               'clash_sum_kT']].to_numpy(),
         'crossing margin alone': L[['margin']].to_numpy(),
         'proline + aromatic + length + crossing margin': L[['pro_frac', 'aro_frac', 'n_residues', 'margin']].to_numpy()}
    s['cv_logistic_auc'] = {k: cv_logistic_auc(v, y, 10, int(cfg['seed'])) for k, v in X.items()}
    # ranking the size of the error (all labeled regions and all regions)
    s['spearman_abs_err'] = {}
    for name, col in (('|z|', 'abs_z'), ('|raw - capped|', 'gap'), ('crossing margin', 'margin'),
                      ('proline fraction', 'pro_frac'),
                      ('mean clash energy', 'clash_sum_kT')):
        for setname, D in (('md_significant', L), ('all', df)):
            x, e = (D[col].abs() if col == 'gap' else D[col]).to_numpy(), D.abs_err.to_numpy()
            s['spearman_abs_err'][f'{name} [{setname}]'] = boot_ci(
                lambda i: float(stats.spearmanr(x[i], e[i])[0]), len(D), n_boot, rng)
    # calibration: sign right among trusted regions, and by bins of the oriented gap
    cal = {}
    for name, m in (('no flip', L.flip == 0), ('flip', L.flip == 1),
                    ('trusted (margin < -2)', L.margin < -2), ('uncertain (-2 <= margin <= 2)', L.margin.abs() <= 2),
                    ('distrusted (margin > 2)', L.margin > 2)):
        cal[name] = {'n': int(m.sum()), 'share_of_labeled': float(m.mean()),
                     'sign_right': float((~L.wrong[m]).mean()) if m.any() else np.nan,
                     'sign_right_capped': float((~L.wrong_cap[m]).mean()) if m.any() else np.nan}
    s['calibration'] = cal
    s['calibration_all_regions'] = {name: int(m.sum()) for name, m in (
        ('trusted', df.margin < -2), ('uncertain', df.margin.abs() <= 2), ('distrusted', df.margin > 2))}
    q = pd.qcut(L.margin, 10, duplicates='drop')
    s['calibration_deciles_margin'] = [
        {'bin': str(b), 'n': int(g.shape[0]), 'sign_right': float((~g.wrong).mean())} for b, g in L.groupby(q, observed=True)]
    # sample count
    sc = {}
    for n in cfg['sample_counts']:
        a_f, a_z, flip_rate, right = [], [], [], []
        for d in range(int(cfg['subsample_draws'])):
            yn = (np.sign(L[f'raw_n{n}_d{d}']) != np.sign(L.chi_md)).to_numpy()
            a_f.append(auc(yn, L[f'flip_n{n}_d{d}'].to_numpy()))
            a_z.append(auc(yn, L[f'margin_n{n}_d{d}'].to_numpy()))
            flip_rate.append(float(L[f'flip_n{n}_d{d}'].mean()))
            right.append(float(1 - yn.mean()))
        sc[str(n)] = {'auc_flip_mean': float(np.mean(a_f)), 'auc_flip_sd': float(np.std(a_f)),
                      'auc_margin_mean': float(np.mean(a_z)), 'flip_rate': float(np.mean(flip_rate)),
                      'sign_right_raw': float(np.mean(right))}
    s['sample_count'] = sc
    json.dump(s, open(os.path.join(out, 'summary.json'), 'w'), indent=2)
    write_tables(s, out)


def write_tables(s, out):
    f = lambda v: f'{v[0]:.3f} [{v[1]:.3f}, {v[2]:.3f}]'  # noqa: E731
    pct = lambda x: f'{100 * x:.0f}%'  # noqa: E731
    T = ['# Cap score tables (generated by scripts/trust_cap.py; do not edit by hand)', '',
         f'{s["n_regions"]} regions, {s["n_md_significant"]} with a significant Mpipi-GG response. Raw STARLING response '
         f'matches E1 to {s["max_abs_diff_raw_vs_E1"]:.1e}. Sign right: raw {pct(s["sign_right_raw"])}, capped at 1 kT '
         f'{pct(s["sign_right_capped"])}.', '', '## AUC for a wrong temperature sign (95% bootstrap interval over regions)', '',
         '| Score | AUC |', '|---|---|'] + [f'| {k} | {f(v)} |' for k, v in s['auc'].items()]
    P = s['proline_free']
    T += ['', f'## Proline-free regions (n = {P["n"]}; sign right raw {pct(P["sign_right_raw"])}, capped '
          f'{pct(P["sign_right_capped"])})', '', '| Score | AUC |', '|---|---|'] + \
         [f'| {k} | {f(v)} |' for k, v in P['auc'].items()]
    T += ['', '## Out-of-fold logistic AUC (10 folds)', '', '| Features | AUC |', '|---|---|'] + \
         [f'| {k} | {v:.3f} |' for k, v in s['cv_logistic_auc'].items()]
    T += ['', '## Gap (raw - capped) as an estimate of the error (raw - MD)', '',
          '| Regions | Pearson | Theil-Sen slope | Spearman of absolute values |', '|---|---|---|---|'] + \
         [f'| {k} | {v["pearson"]:.3f} | {v["theil_sen_slope"]:.3f} | {v["spearman_abs"]:.3f} |'
          for k, v in s['error_estimate'].items()]
    T += ['', '## Spearman with the absolute error', '', '| Score [regions] | Spearman |', '|---|---|'] + \
         [f'| {k} | {f(v)} |' for k, v in s['spearman_abs_err'].items()]
    T += ['', '## Calibration (labeled regions)', '', '| Group | n | Share | Sign right (raw) | Sign right (capped) |',
          '|---|---|---|---|---|'] + [f'| {k} | {v["n"]} | {pct(v["share_of_labeled"])} | {pct(v["sign_right"])} | '
                                      f'{pct(v["sign_right_capped"])} |' for k, v in s['calibration'].items()]
    T += ['', f'All {s["n_regions"]} regions: ' + ', '.join(f'{k} {v}' for k, v in s['calibration_all_regions'].items()),
          '', '| Crossing-margin decile | n | Sign right (raw) |', '|---|---|---|'] + \
         [f'| {d["bin"]} | {d["n"]} | {pct(d["sign_right"])} |' for d in s['calibration_deciles_margin']]
    T += ['', '## Sample count (5 random subsets per region; labels use the subset\'s own raw sign)', '',
          '| Samples | AUC, sign flip (mean, SD) | AUC, crossing margin | Flip rate | Raw sign right |',
          '|---|---|---|---|---|'] + \
         [f'| {n} | {v["auc_flip_mean"]:.3f} ({v["auc_flip_sd"]:.3f}) | {v["auc_margin_mean"]:.3f} | '
          f'{pct(v["flip_rate"])} | {pct(v["sign_right_raw"])} |' for n, v in s['sample_count'].items()]
    open(os.path.join(out, 'TABLES.md'), 'w').write('\n'.join(T) + '\n')
    print('\n'.join(T))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--config', required=True)
    ap.add_argument('--extract', action='store_true')
    ap.add_argument('--score', action='store_true')
    ap.add_argument('--summarize', action='store_true', help='redo the summary from per_region.csv')
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--limit', type=int, default=None, help='first N regions only (functional test)')
    a = ap.parse_args()
    cfg = yaml.safe_load(open(os.path.join(ROOT, a.config)))
    paths = yaml.safe_load(open(os.path.join(ROOT, cfg['paths'])))
    out = os.path.join(paths['results_root'], cfg['out_dir'])
    os.makedirs(out, exist_ok=True)
    if a.extract:
        extract(cfg, paths, out, a.workers, a.limit)
    if a.score:
        score(cfg, paths, out)
    elif a.summarize:
        summarize(pd.read_csv(os.path.join(out, 'per_region.csv')), cfg, out,
                  np.random.default_rng(int(cfg['seed'])), int(cfg['n_boot']))


if __name__ == '__main__':
    main()
