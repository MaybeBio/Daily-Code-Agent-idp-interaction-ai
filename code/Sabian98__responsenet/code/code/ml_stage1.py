"""
ml_stage1.py — ML follow-up, stage 1: a sequence model of the three 300 K components of the calibrated heating response,
so that the total is assembled analytically for any forcing strength,
    s = chi_plain + gamma_tea * C_tea + gamma_h * C_hyd      (% of <Rg> per K),
with chi_plain the plain-model susceptibility (energy fluctuation-response), and C_hyd, C_tea the per-unit-strength
covariance terms of the saturating charged-group (DEKR, c_sat 2) and TEA forcings (capped_proteome.py).

Labels: 10,282 BENDER chains per force field (CALVADOS-2, Mpipi-Recharged), from
  Analysis_FDT/total_response/capped_vs_linear/chains_{C,R}.csv  (chi, total_capped)
  Analysis_FDT/capped_300K/capped_dchi_{calvados,recharged}_300K.csv  (dchi_rg_rel_chg_cap, dchi_rg_rel_tea_cap)
Features: the sequence descriptors of thermal_predict.py (length, residue fractions, charge, hydropathy, stickiness,
kappa, SCD, SHD). Learners: the paper's quadratic ridge, and gradient-boosted trees.
Cross-validation is grouped by sequence cluster (BENDER_BIO cluster_id), so homologues never sit on both sides.
Compared: (a) the total learned directly (the paper's ridge target) and (b) the three components learned separately and
assembled with the fitted strengths.
Zero-run predictions for the Amendment 5 primary and secondary constructs are written and hashed before any secondary
run exists (BENDER conditions, 300 K, 150 mM; the model knows nothing of each experiment's salt or pH).
    python ml_stage1.py
Output: analysis/ml_stage1/ (cv_metrics.csv, cv_predictions.csv, amend5_predictions.csv, summary.txt, FROZEN.sha256)
"""
import sys

sys.dont_write_bytecode = True

import hashlib  # noqa: E402
import os  # noqa: E402
from datetime import datetime, timezone  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
from sklearn.ensemble import HistGradientBoostingRegressor  # noqa: E402
from sklearn.model_selection import GroupKFold, cross_val_predict  # noqa: E402

HERE = os.path.dirname(os.path.realpath(__file__))
sys.path.insert(0, HERE)
import thermal_predict as TP  # noqa: E402

ROOT = os.path.dirname(HERE)
TLA = f'{ROOT}/analysis/Traj Level Analysis/Analysis_FDT'
PARAMS = f'{ROOT}/analysis/heldout_temperature/capped_forcing/capped_model_params.csv'
OUT = f'{ROOT}/analysis/ml_stage1'
FASTAS = {'primary': f'{ROOT}/gaivi_staging/GAIVI_AMEND5/calvados/forms.fasta',
          'secondary': f'{ROOT}/gaivi_staging/GAIVI_AMEND5S/calvados/forms.fasta'}
MODELS = {'C': ('calvados', 'CALVADOS-2'), 'R': ('recharged', 'Mpipi-Recharged')}
COMP = ['chi', 'tea', 'hyd']
NFOLD = 5


def labels(key):
    tag, _ = MODELS[key]
    ch = pd.read_csv(f'{TLA}/total_response/capped_vs_linear/chains_{key}.csv').set_index('UniProt_ID')
    dc = pd.read_csv(f'{TLA}/capped_300K/capped_dchi_{tag}_300K.csv',
                     usecols=['UniProt_ID', 'dchi_rg_rel_chg_cap', 'dchi_rg_rel_tea_cap']).set_index('UniProt_ID')
    d = ch[['chi', 'total_capped']].join(dc.rename(columns={'dchi_rg_rel_chg_cap': 'hyd', 'dchi_rg_rel_tea_cap': 'tea'}),
                                        how='inner')
    return d.dropna()


def gammas(key):
    p = pd.read_csv(PARAMS).set_index('name').loc[MODELS[key][0]]
    return float(p.gamma_tea), float(p.gamma_h)


def learners():
    return {'ridge': TP.model,
            'gbt': lambda: HistGradientBoostingRegressor(max_iter=600, learning_rate=0.05, max_leaf_nodes=31,
                                                         l2_regularization=1.0, random_state=0)}


def scores(y, p):
    return {'R2': 1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2), 'spearman': stats.spearmanr(y, p)[0],
            'MAE': float(np.mean(np.abs(y - p)))}


def read_fasta(p):
    out, k = {}, None
    for line in open(p):
        line = line.strip()
        if line.startswith('>'):
            k = line[1:]
            out[k] = ''
        elif k:
            out[k] += line
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    bio = pd.read_csv(TP.BIO_CSV, usecols=['UniProt_ID', 'sequence', 'kingdom'], low_memory=False).set_index('UniProt_ID')
    # BENDER_BIO's cluster_id is unique per chain (one representative per cluster), so it cannot group homologues;
    # groups are the MMseqs2 30 percent identity clusters of ml_stage2/make_splits.py
    grp = pd.read_csv(f'{ROOT}/analysis/ml_stage2/labels.csv', usecols=['id', 'group']).drop_duplicates('id').set_index('id').group
    bio['cluster_id'] = grp.reindex(bio.index)
    assert bio.cluster_id.notna().all()
    cache = f'{OUT}/descriptors_bender.csv'
    if os.path.exists(cache):
        XB = pd.read_csv(cache, index_col=0)
    else:
        XB = TP.descriptors(bio.sequence.tolist())
        XB.index = bio.index
        XB.to_csv(cache)
    new = {}
    for role, f in FASTAS.items():
        for k, s in read_fasta(f).items():
            new[k] = (role, s)
    XN = TP.descriptors([s for _, s in new.values()])
    XN.index = list(new)
    lo, hi = XB[TP.CORE].quantile(0.01), XB[TP.CORE].quantile(0.99)
    in_range = ((XN[TP.CORE] >= lo) & (XN[TP.CORE] <= hi)).all(axis=1)

    metrics, cvp, preds = [], [], {k: {'role': r, 'length': len(s), 'in_range': bool(in_range[k])} for k, (r, s) in new.items()}
    for key, (_, label) in MODELS.items():
        L = labels(key).join(bio.cluster_id, how='inner')
        X = XB.loc[L.index, TP.FEATS].values
        g_t, g_h = gammas(key)
        rebuilt = L.chi + g_t * L.tea + g_h * L.hyd
        assert np.allclose(rebuilt, L.total_capped, atol=1e-6), (key, float(np.abs(rebuilt - L.total_capped).max()))
        cv = GroupKFold(NFOLD)
        for lname, make in learners().items():
            p_total = cross_val_predict(make(), X, L.total_capped.values, cv=cv, groups=L.cluster_id.values)
            pc = {c: cross_val_predict(make(), X, L[c].values, cv=cv, groups=L.cluster_id.values) for c in COMP}
            p_comp = pc['chi'] + g_t * pc['tea'] + g_h * pc['hyd']
            for c in COMP:
                metrics.append({'model': label, 'learner': lname, 'target': c, 'route': 'component',
                                **scores(L[c].values, pc[c])})
            metrics.append({'model': label, 'learner': lname, 'target': 'total', 'route': 'direct',
                            **scores(L.total_capped.values, p_total)})
            metrics.append({'model': label, 'learner': lname, 'target': 'total', 'route': 'assembled',
                            **scores(L.total_capped.values, p_comp)})
            cvp.append(pd.DataFrame({'UniProt_ID': L.index, 'model': label, 'learner': lname,
                                     'total': L.total_capped.values, 'direct': p_total, 'assembled': p_comp,
                                     **{f'{c}_true': L[c].values for c in COMP}, **{f'{c}_pred': pc[c] for c in COMP}}))
            # viral out-of-distribution test (ICLR 2027 design): train on chains outside every cluster with a viral member
            vir = (L.join(bio.kingdom).kingdom == 'Viruses').values
            vtr = ~np.isin(L.cluster_id.values, L.cluster_id.values[vir])
            pv = {c: make().fit(X[vtr], L[c].values[vtr]).predict(X[vir]) for c in COMP}
            pvt = make().fit(X[vtr], L.total_capped.values[vtr]).predict(X[vir])
            metrics.append({'model': label, 'learner': lname, 'target': 'total', 'route': 'direct, viral holdout',
                            **scores(L.total_capped.values[vir], pvt)})
            metrics.append({'model': label, 'learner': lname, 'target': 'total', 'route': 'assembled, viral holdout',
                            **scores(L.total_capped.values[vir], pv['chi'] + g_t * pv['tea'] + g_h * pv['hyd'])})
            # zero-run predictions, refit on all chains
            fits = {c: make().fit(X, L[c].values) for c in COMP}
            ft = make().fit(X, L.total_capped.values)
            Xn = XN[TP.FEATS].values
            comp = {c: fits[c].predict(Xn) for c in COMP}
            for i, k in enumerate(XN.index):
                pre = f'{key}_{lname}'
                preds[k].update({f'{pre}_chi': comp['chi'][i], f'{pre}_tea': comp['tea'][i], f'{pre}_hyd': comp['hyd'][i],
                                 f'{pre}_assembled': comp['chi'][i] + g_t * comp['tea'][i] + g_h * comp['hyd'][i],
                                 f'{pre}_direct': ft.predict(Xn[i:i + 1])[0]})
            print(f'{label} {lname}: done', flush=True)

    M = pd.DataFrame(metrics)
    M.to_csv(f'{OUT}/cv_metrics.csv', index=False)
    pd.concat(cvp).to_csv(f'{OUT}/cv_predictions.csv', index=False)
    P = pd.DataFrame(preds).T
    P.index.name = 'set'
    P.to_csv(f'{OUT}/amend5_predictions.csv')
    pd.set_option('display.width', 220)
    txt = (f'ML stage 1, {datetime.now(timezone.utc):%Y-%m-%d %H:%M} UTC; {NFOLD}-fold CV grouped by sequence cluster\n\n'
           + M.round(3).to_string(index=False) + '\n\nZero-run predictions (% of <Rg> per K at 300 K, BENDER conditions)\n'
           + P[['role', 'length', 'in_range'] + [c for c in P.columns if c.endswith(('assembled', 'direct'))]]
           .to_string(float_format=lambda v: f'{v:.3f}') + '\n')
    open(f'{OUT}/summary.txt', 'w').write(txt)
    with open(f'{OUT}/FROZEN.sha256', 'w') as fh:
        for f in ('amend5_predictions.csv', 'cv_metrics.csv'):
            fh.write(f'{hashlib.sha256(open(f"{OUT}/{f}", "rb").read()).hexdigest()}  {f}\n')
        fh.write(f'{hashlib.sha256(open(os.path.realpath(__file__), "rb").read()).hexdigest()}  code/ml_stage1.py\n')
    print(txt)


if __name__ == '__main__':
    main()
