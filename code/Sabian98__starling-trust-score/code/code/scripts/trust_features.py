"""
KDD 2027 trust score: what predicts distrust at proteome scale (section 5.6 of the paper).

Sequence features of the 21,826 unique human disordered regions (composition, charge, hydropathy, proline patterning,
Mpipi-GG residue size, length and position) are related to the cap score's crossing margin m of each region
(trust_gaivi/proteome_regions.csv). All model scores come from 5-fold cross-validation grouped by protein accession, so
regions of one protein never sit in both training and test folds.

  1. Prediction of distrusted (m > 2), trusted (m < -2) and m itself, from nested feature sets and two learners
     (standardized logistic or ridge regression, histogram gradient boosting)
  2. Grouped permutation importance of feature groups for the boosted model (held-out folds)
  3. Partial dependence of the predicted margin on proline and aromatic fraction
  4. Features that separate distrusted from other regions within proline bins (what proline does not explain)
  5. Transfer: a sequence-only model trained on proteome labels predicts the true wrong sign of the 772 labeled
     held-out regions (Mpipi-GG simulations), against the cap score's AUC

    python scripts/trust_features.py --config configs/kdd27/trust_features.yaml
Writes <results_root>/<out_dir>/{features.csv, summary.json, importance.csv, partial_dependence.json, TABLES.md}.
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd
import yaml
from scipy import stats
from sklearn.ensemble import HistGradientBoostingClassifier, HistGradientBoostingRegressor
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold, StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'src'))
from sresp.mpipi_system import AA_TO_GLOBAL, TEMPLATE  # noqa: E402

AA = 'ACDEFGHIKLMNPQRSTVWY'
KD = {'A': 1.8, 'R': -4.5, 'N': -3.5, 'D': -3.5, 'C': 2.5, 'Q': -3.5, 'E': -3.5, 'G': -0.4, 'H': -3.2, 'I': 4.5,
      'L': 3.8, 'K': -3.9, 'M': 1.9, 'F': 2.8, 'P': -1.6, 'S': -0.8, 'T': -0.7, 'W': -0.9, 'Y': -1.3, 'V': 4.2}


def residue_sigma() -> dict:
    """Mpipi-GG contact distance (A) of each residue with itself, from the public parameter file."""
    out = {}
    inv = {v: k for k, v in AA_TO_GLOBAL.items()}
    for line in open(TEMPLATE):
        p = line.split()
        if len(p) > 5 and p[0] == 'pair_coeff' and p[3] == 'wf/cut' and p[1] == p[2] and int(p[1]) in inv:
            out[inv[int(p[1])]] = float(p[5])
    return out


SIG = residue_sigma()


def features(seq: str, start: int, end: int, prot_len: int) -> dict:
    n = len(seq)
    a = np.array([seq.count(c) / n for c in AA])
    f = dict(zip(AA, a))
    isP = np.array([c == 'P' for c in seq])
    aro = np.array([c in 'FWY' for c in seq])
    sig = np.array([SIG[c] for c in seq])
    kd = np.array([KD[c] for c in seq])
    pos = sum(f[c] for c in 'KR')
    neg = sum(f[c] for c in 'DE')
    w = min(15, n)
    win = np.convolve(isP.astype(float), np.ones(w), mode='valid') / w
    near = 0
    for d in (1, 2, 3):
        near += int((isP[:-d] & aro[d:]).sum() + (aro[:-d] & isP[d:]).sum())
    f.update({
        'length': float(np.log10(n)), 'rel_start': (start - 1) / prot_len, 'n_term': float(start == 1),
        'c_term': float(end == prot_len), 'frac_aromatic': float(aro.mean()), 'pos': pos, 'neg': neg,
        'fcr': pos + neg, 'ncpr': pos - neg, 'hydropathy': float(kd.mean()),
        'pp_adjacent': float((isP[:-1] & isP[1:]).sum() / n), 'pxp': float((isP[:-2] & isP[2:]).sum() / n),
        'pxxp': float((isP[:-3] & isP[3:]).sum() / n) if n > 3 else 0.0, 'pro_window_max': float(win.max()),
        'pro_aromatic_near': near / n, 'mean_sigma': float(sig.mean()), 'sd_sigma': float(sig.std()),
        'sigma_i_i2': float(((sig[:-2] + sig[2:]) / 2).mean()) if n > 2 else float(sig.mean()),
        'frac_large_sigma': float((sig >= 6.9).mean()), 'frac_pro': f['P']})
    return f


GROUPS = {
    'Proline fraction': ['frac_pro'],
    'Proline patterning': ['pp_adjacent', 'pxp', 'pxxp', 'pro_window_max', 'pro_aromatic_near'],
    'Aromatic residues': ['frac_aromatic', 'F', 'W', 'Y'],
    'Charge': ['pos', 'neg', 'fcr', 'ncpr', 'D', 'E', 'K', 'R'],
    'Residue size': ['mean_sigma', 'sd_sigma', 'sigma_i_i2', 'frac_large_sigma'],
    'Hydropathy': ['hydropathy'],
    'Length and position': ['length', 'rel_start', 'n_term', 'c_term'],
    'Other composition': [c for c in 'AGHILMNQSTV' if c not in 'FWYDEKRP'] + ['C']}


def build(cfg, paths):
    R = paths['results_root']
    p = pd.read_csv(os.path.join(R, cfg['proteome_table']))
    reg = pd.read_csv(os.path.join(R, cfg['regions']), sep='\t', keep_default_na=False)
    reg = reg[reg.duplicate_of == ''][['name', 'accession', 'gene', 'protein_length', 'start', 'end', 'sequence']]
    d = p[['name', 'margin', 'label', 'training_overlap', 'heldout_overlap', 'pro_frac', 'aro_frac']].merge(reg, on='name')
    rows = [features(r.sequence, int(r.start), int(r.end), int(r.protein_length)) for r in d.itertuples()]
    F = pd.DataFrame(rows)
    return pd.concat([d.reset_index(drop=True), F], axis=1)


def folds(df, k):
    return list(GroupKFold(n_splits=k).split(df, groups=df.accession))


def cols_of(names):
    out = []
    for n in names:
        out += GROUPS[n]
    return list(dict.fromkeys(out))


def cv_scores(df, cols, learner, k, seed):
    """Out-of-fold P(distrusted), P(trusted) and margin prediction for one feature set and learner."""
    X = df[cols].to_numpy()
    yd, yt, m = (df.margin > 2).to_numpy(), (df.margin < -2).to_numpy(), df.margin.to_numpy()
    out = {'d': np.zeros(len(df)), 't': np.zeros(len(df)), 'm': np.zeros(len(df))}
    for tr, te in folds(df, k):
        if learner == 'linear':
            cl = lambda: make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=3000))  # noqa: E731
            rg = make_pipeline(StandardScaler(), Ridge(alpha=10.0))
        else:
            cl = lambda: HistGradientBoostingClassifier(max_iter=250, learning_rate=0.06, max_leaf_nodes=15,  # noqa: E731
                                                        l2_regularization=1.0, random_state=seed)
            rg = HistGradientBoostingRegressor(max_iter=250, learning_rate=0.06, max_leaf_nodes=15,
                                               l2_regularization=1.0, random_state=seed)
        out['d'][te] = cl().fit(X[tr], yd[tr]).predict_proba(X[te])[:, 1]
        out['t'][te] = cl().fit(X[tr], yt[tr]).predict_proba(X[te])[:, 1]
        out['m'][te] = rg.fit(X[tr], m[tr]).predict(X[te])
    return out, yd, yt, m


def metrics(o, yd, yt, m):
    return {'auc_distrusted': float(roc_auc_score(yd, o['d'])), 'auc_trusted': float(roc_auc_score(yt, o['t'])),
            'spearman_margin': float(stats.spearmanr(o['m'], m)[0]),
            'r2_margin': float(1 - ((m - o['m']) ** 2).sum() / ((m - m.mean()) ** 2).sum())}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--config', required=True)
    a = ap.parse_args()
    cfg = yaml.safe_load(open(os.path.join(ROOT, a.config)))
    paths = yaml.safe_load(open(os.path.join(ROOT, cfg['paths'])))
    out = os.path.join(paths['results_root'], cfg['out_dir'])
    os.makedirs(out, exist_ok=True)
    seed, k = int(cfg['seed']), int(cfg['folds'])
    df = build(cfg, paths)
    if cfg.get('target') == 'exact':   # robustness: relaxation crossing margin as the target instead of the cap score's
        ex = pd.read_csv(os.path.join(paths['results_root'], cfg['exact_table']))
        ex = ex[ex.set == 'proteome'][['name', 'margin_relax']]
        df = df.merge(ex, on='name', how='inner')
        df['margin_free'] = df.margin
        df['margin'] = df.margin_relax
    df.drop(columns=['sequence']).to_csv(os.path.join(out, 'features.csv'), index=False)
    s = {'n_regions': len(df), 'n_proteins': int(df.accession.nunique()),
         'prevalence': {'distrusted': float((df.margin > 2).mean()), 'trusted': float((df.margin < -2).mean())}}

    # 1. nested feature sets and learners
    sets = {'Proline fraction': ['Proline fraction'],
            'Proline, aromatic, length': ['Proline fraction', 'Aromatic residues', 'Length and position'],
            'All 20 residue fractions and length': None,
            'All features': list(GROUPS)}
    comp = [c for c in AA] + ['length']
    s['models'] = {}
    oof = {}
    for nm, g in sets.items():
        cols = comp if g is None else cols_of(g)
        for learner in ('linear', 'boosted'):
            o, yd, yt, m = cv_scores(df, cols, learner, k, seed)
            s['models'][f'{nm} | {learner}'] = {**metrics(o, yd, yt, m), 'n_features': len(cols)}
            oof[(nm, learner)] = o
        print(nm, {l: round(s['models'][f'{nm} | {l}']['auc_distrusted'], 3) for l in ('linear', 'boosted')}, flush=True)
    full = oof[('All features', 'boosted')]
    df['oof_margin'] = full['m']
    df['oof_pro_margin'] = oof[('Proline fraction', 'linear')]['m']

    # 2. grouped permutation importance (boosted, all features, held-out folds), drop in AUC of distrusted and Spearman
    rng = np.random.default_rng(seed)
    cols = cols_of(list(GROUPS))
    X = df[cols].to_numpy()
    yd, m = (df.margin > 2).to_numpy(), df.margin.to_numpy()
    imp = {g: {'auc_drop': [], 'spearman_drop': []} for g in GROUPS}
    for tr, te in folds(df, k):
        cl = HistGradientBoostingClassifier(max_iter=250, learning_rate=0.06, max_leaf_nodes=15, l2_regularization=1.0,
                                            random_state=seed).fit(X[tr], yd[tr])
        rg = HistGradientBoostingRegressor(max_iter=250, learning_rate=0.06, max_leaf_nodes=15, l2_regularization=1.0,
                                           random_state=seed).fit(X[tr], m[tr])
        base_a, base_s = roc_auc_score(yd[te], cl.predict_proba(X[te])[:, 1]), stats.spearmanr(rg.predict(X[te]), m[te])[0]
        for g, names in GROUPS.items():
            idx = [cols.index(c) for c in names]
            for _ in range(3):
                Xp = X[te].copy()
                perm = rng.permutation(len(te))
                Xp[:, idx] = Xp[perm][:, idx]
                imp[g]['auc_drop'].append(base_a - roc_auc_score(yd[te], cl.predict_proba(Xp)[:, 1]))
                imp[g]['spearman_drop'].append(base_s - stats.spearmanr(rg.predict(Xp), m[te])[0])
    imp_df = pd.DataFrame({g: {'auc_drop_mean': np.mean(v['auc_drop']), 'auc_drop_sd': np.std(v['auc_drop']),
                               'spearman_drop_mean': np.mean(v['spearman_drop']),
                               'spearman_drop_sd': np.std(v['spearman_drop']), 'n_features': len(GROUPS[g])}
                           for g, v in imp.items()}).T.sort_values('spearman_drop_mean', ascending=False)
    imp_df.to_csv(os.path.join(out, 'importance.csv'))
    s['importance'] = imp_df.round(4).to_dict('index')

    # linear view: standardized ridge coefficients for the margin from residue fractions and length
    Xc = df[comp]
    sc = StandardScaler().fit(Xc)
    rr = Ridge(alpha=10.0).fit(sc.transform(Xc), df.margin)
    coef = pd.Series(rr.coef_, index=comp).sort_values()
    s['ridge_coefficients_per_sd'] = {'most_trusting': coef.head(6).round(3).to_dict(),
                                      'most_distrusting': coef.tail(6).round(3).to_dict()}

    # 3. partial dependence of the predicted margin (boosted model on all regions)
    rg = HistGradientBoostingRegressor(max_iter=250, learning_rate=0.06, max_leaf_nodes=15, l2_regularization=1.0,
                                       random_state=seed).fit(X, m)
    pdep = {}
    for nm, col, grid in (('proline', 'frac_pro', np.linspace(0, 0.25, 26)),
                          ('aromatic', 'frac_aromatic', np.linspace(0, 0.2, 21)),
                          ('length', 'length', np.linspace(np.log10(30), np.log10(380), 22))):
        j = cols.index(col)
        vals = []
        for g in grid:
            Xg = X.copy()
            Xg[:, j] = g
            vals.append(float(rg.predict(Xg).mean()))
        pdep[nm] = {'x': [float(v) for v in grid], 'margin': vals}
    json.dump(pdep, open(os.path.join(out, 'partial_dependence.json'), 'w'))

    # 4. what proline does not explain: univariate AUC of features within proline bins (excluding proline fraction)
    bins = [(-1e-9, 0.02, 'Up to 2% proline'), (0.02, 0.08, '2 to 8%'), (0.08, 1.0, 'Above 8%')]
    s['within_proline_bin'] = {}
    skip = {'frac_pro', 'P'}
    for lo, hi, nm in bins:
        g = df[(df.pro_frac > lo) & (df.pro_frac <= hi)]
        yd_g = (g.margin > 2).to_numpy()
        res = {}
        if 0 < yd_g.sum() < len(g):
            for c in cols:
                if c in skip or g[c].nunique() < 3:
                    continue
                res[c] = float(roc_auc_score(yd_g, g[c]))
        top = sorted(res.items(), key=lambda kv: -abs(kv[1] - 0.5))[:5]
        s['within_proline_bin'][nm] = {'n': len(g), 'distrusted_share': float(yd_g.mean()),
                                       'top_features_auc': {c: round(v, 3) for c, v in top}}
    pro_only_resid = df.margin - df.oof_pro_margin
    s['proline_only_residual'] = {
        'spearman_oof_full_vs_margin': float(stats.spearmanr(df.oof_margin, df.margin)[0]),
        'spearman_oof_proline_only_vs_margin': float(stats.spearmanr(df.oof_pro_margin, df.margin)[0]),
        'resid_sd': float(pro_only_resid.std()), 'margin_sd': float(df.margin.std())}

    # 5. transfer to the simulation-labeled held-out regions
    R = paths['results_root']
    lab = pd.read_csv(os.path.join(R, cfg['labeled']))
    reg = pd.read_csv(os.path.join(cfg['stage'], 'regions.tsv'), sep='\t', keep_default_na=False)
    reg = reg[reg.set == 'heldout'][['name', 'sequence']].rename(columns={'name': 'UniProt_ID'})
    L = lab[lab.md_sig].merge(reg, on='UniProt_ID')
    yw = (np.sign(L.raw) != np.sign(L.chi_md)).to_numpy()
    FL = pd.DataFrame([features(r.sequence, 1, len(r.sequence), len(r.sequence)) for r in L.itertuples()])
    train = df[~df.heldout_overlap]
    s['transfer'] = {'n_labeled': len(L), 'n_train_regions': len(train), 'auc_cap_margin': float(roc_auc_score(yw, L.margin))}
    for nm, g in (('Proline fraction', ['Proline fraction']), ('All features', list(GROUPS))):
        cc = cols_of(g)
        cl = HistGradientBoostingClassifier(max_iter=250, learning_rate=0.06, max_leaf_nodes=15, l2_regularization=1.0,
                                            random_state=seed).fit(train[cc].to_numpy(), (train.margin > 2).to_numpy())
        pr = cl.predict_proba(FL[cc].to_numpy())[:, 1]
        s['transfer'][f'auc_sequence_model_trained_on_proteome | {nm}'] = float(roc_auc_score(yw, pr))
    # sequence models trained directly on the simulation labels (10-fold, stratified)
    for nm, g in (('Proline fraction', ['Proline fraction']), ('All features', list(GROUPS))):
        cc = cols_of(g)
        Xl = FL[cc].to_numpy()
        pr = np.zeros(len(L))
        for tr, te in StratifiedKFold(10, shuffle=True, random_state=seed).split(Xl, yw):
            mdl = make_pipeline(StandardScaler(), LogisticRegression(C=0.3, max_iter=3000)).fit(Xl[tr], yw[tr])
            pr[te] = mdl.predict_proba(Xl[te])[:, 1]
        s['transfer'][f'auc_logistic_cv_on_simulation_labels | {nm}'] = float(roc_auc_score(yw, pr))
    json.dump(s, open(os.path.join(out, 'summary.json'), 'w'), indent=2)
    print(json.dumps(s, indent=1))


if __name__ == '__main__':
    main()
