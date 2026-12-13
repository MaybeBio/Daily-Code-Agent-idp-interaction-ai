"""
interpret.py — what drives each part of the predicted temperature response?

A. Residue attributions (ResponseNet). For every chain, the model of the cross-validation fold that held it out
   (runs/<tag>/fold_<k>.pt, same GroupKFold split as train.py) gives gradient x input at the residue features for the
   three 300 K outputs: chi_plain, the charged-group solvation covariance C_hyd and the TEA covariance C_tea, each
   multiplied by its strength (chi, gamma_h C_hyd, gamma_tea C_tea), so attributions are in % per K of the total.
   Summarised per residue type (mean attribution per residue) and by position along the chain.
B. Descriptor importance (gradient-boosted trees on the 33 stage 1 descriptors). One model per component and force
   field, trained on four homology folds and scored on the fifth; importance of a descriptor group = drop in test R^2
   when its columns are permuted together (mean of 5 permutations).
C. Decomposition map. Per chain, the chain term chi_plain and the solvation term gamma_tea C_tea + gamma_h C_hyd at
   300 K, from simulation (labels) and from ResponseNet out of fold; class "solvation-driven" when the solvation term
   outweighs the chain term in magnitude; shares by kingdom.
    python interpret.py [--tag main_cv_s0]
Output: analysis/ml_stage2/interpret/ (residue_attr.csv, position_attr.csv, descriptor_importance.csv, decomposition.csv,
        summary.txt)
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
import torch
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.model_selection import GroupKFold

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.realpath(__file__))
sys.path.insert(0, HERE)
import model as M  # noqa: E402

ROOT = os.environ['BENDER_MT_ROOT']
DATA = f'{ROOT}/analysis/ml_stage2'
OUT = f'{DATA}/interpret'
RES = os.environ.get('ML2_RESIDUES', 'residues_CALVADOS2.csv')
PARAMS = f'{ROOT}/analysis/heldout_temperature/capped_forcing/capped_model_params.csv'
GAMMA = {'C': 'calvados', 'R': 'recharged'}
GROUPS = {
    'length': ['logN'],
    'charge': ['FCR', 'NCPR', 'absNCPR', 'f_D', 'f_E', 'f_K', 'f_R', 'f_DEK'],
    'patterning': ['kappa', 'SCD', 'SHD'],
    'hydropathy and stickiness': ['hydropathy', 'lambda_avg', 'f_hydres'],
    'aromatic': ['f_F', 'f_W', 'f_Y', 'f_aro', 'f_pi'],
}


def gammas():
    p = pd.read_csv(PARAMS).set_index('name')
    return {ff: (float(p.loc[n, 'gamma_tea']), float(p.loc[n, 'gamma_h'])) for ff, n in GAMMA.items()}


def attribute(net, tok, ff, dev):
    """gradient x input at the residue features for chi300, hyd and tea; returns {head: (L,) array}."""
    x0 = net.tab[tok.unsqueeze(0).to(dev)].transpose(1, 2).detach().requires_grad_(True)   # (1, 23, L)
    m = torch.ones(1, 1, x0.shape[-1], device=dev)
    x = net.inp(x0) * m
    for b in net.blocks:
        x = b(x, m)
    n = m.sum(-1)
    mean = (x * m).sum(-1) / n
    att = (x * net.att(x).softmax(-1)).sum(-1)
    z = torch.cat([mean, att, torch.log(n), net.ff(torch.tensor([ff], device=dev))], -1)
    h = net.mlp(z)
    a = net.curve(h)
    hyd, tea = net.comp(h).unbind(-1)
    outs = {'chi': 5.0 * a[0, 1], 'hyd': hyd[0], 'tea': tea[0]}
    res = {}
    for k, o in outs.items():
        g, = torch.autograd.grad(o, x0, retain_graph=True)
        res[k] = (g * x0).sum(1)[0].detach().cpu().numpy()
    res['pred'] = {k: float(v) for k, v in outs.items()}
    return res


def part_a_c(L, tag, dev):
    lam = pd.read_csv(RES).set_index('one').lambdas.to_dict()
    gam = gammas()
    D = L.reset_index(drop=True)
    rows, pos, dec = [], [], []
    for k, (_, te) in enumerate(GroupKFold(5).split(D, groups=D.group)):
        net = M.ResponseNet(lam).to(dev)
        net.load_state_dict(torch.load(f'{DATA}/runs/{tag}/fold_{k}.pt', map_location=dev))
        net.eval()
        T = D.iloc[te]
        T = T[T.ff.isin(['C', 'R'])]
        for _, r in T.iterrows():
            g_t, g_h = gam[r.ff]
            A = attribute(net, M.encode(r.sequence), M.FFS[r.ff], dev)
            w = {'chi': 1.0, 'hyd': g_h, 'tea': g_t}
            seq = r.sequence
            n = len(seq)
            for head in ('chi', 'hyd', 'tea'):
                v = A[head] * w[head]
                df = pd.DataFrame({'aa': list(seq), 'attr': v})
                agg = df.groupby('aa').attr.agg(['sum', 'count'])
                for aa, s in agg.iterrows():
                    rows.append((r.ff, head, aa, s['sum'], s['count']))
                bins = np.minimum((np.arange(n) / n * 10).astype(int), 9)
                for bi in range(10):
                    sel = bins == bi
                    if sel.any():
                        pos.append((r.ff, head, bi, float(v[sel].sum() / sel.sum())))
            p = A['pred']
            dec.append({'ff': r.ff, 'id': r.id, 'kingdom': r.kingdom, 'fold': k, 'length': n,
                        'chain_true': r.chi_300, 'solv_true': g_t * r.tea + g_h * r.hyd,
                        'chain_pred': p['chi'], 'solv_pred': g_t * p['tea'] + g_h * p['hyd']})
        print(f'fold {k}: {len(T)} chains attributed', flush=True)
    R = pd.DataFrame(rows, columns=['ff', 'head', 'aa', 'sum', 'count']).groupby(['ff', 'head', 'aa']).sum()
    R['mean_per_residue'] = R['sum'] / R['count']
    P = pd.DataFrame(pos, columns=['ff', 'head', 'decile', 'mean']).groupby(['ff', 'head', 'decile'])['mean'].mean()
    Dc = pd.DataFrame(dec)
    for s in ('true', 'pred'):
        Dc[f'total_{s}'] = Dc[f'chain_{s}'] + Dc[f'solv_{s}']
        Dc[f'class_{s}'] = np.where(Dc[f'solv_{s}'].abs() > Dc[f'chain_{s}'].abs(), 'solvation-driven', 'chain-driven')
    return R.reset_index(), P.reset_index(), Dc


def part_b(L):
    X = pd.read_csv(f'{DATA}/descriptors.csv').set_index('id')
    gam = gammas()
    out = []
    rng = np.random.default_rng(0)
    for ff in ('C', 'R'):
        d = L[L.ff == ff].set_index('id')
        g_t, g_h = gam[ff]
        targets = {'chain (chi)': d.chi_300, 'solvation (gamma_h C_hyd)': g_h * d.hyd, 'TEA (gamma_tea C_tea)': g_t * d.tea,
                   'total': d.total}
        Xf = X.reindex(d.index)
        tr, te = next(GroupKFold(5).split(Xf, groups=d.group))
        for name, y in targets.items():
            mdl = HistGradientBoostingRegressor(max_iter=600, learning_rate=0.05, max_leaf_nodes=31, l2_regularization=1.0,
                                                random_state=0).fit(Xf.iloc[tr], y.iloc[tr])
            yt = y.iloc[te].values
            base = 1 - np.sum((yt - mdl.predict(Xf.iloc[te])) ** 2) / np.sum((yt - yt.mean()) ** 2)
            for gname, cols in GROUPS.items():
                drops = []
                for _ in range(5):
                    Xp = Xf.iloc[te].copy()
                    perm = rng.permutation(len(Xp))
                    Xp[cols] = Xp[cols].values[perm]
                    p = mdl.predict(Xp)
                    drops.append(base - (1 - np.sum((yt - p) ** 2) / np.sum((yt - yt.mean()) ** 2)))
                out.append({'ff': ff, 'target': name, 'group': gname, 'R2_test': base, 'R2_drop': float(np.mean(drops))})
    return pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--tag', default='main_cv_s0')
    ap.add_argument('--device', default='cpu')
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    L = pd.read_csv(f'{DATA}/labels.csv')
    B = part_b(L)
    B.to_csv(f'{OUT}/descriptor_importance.csv', index=False)
    R, P, Dc = part_a_c(L, a.tag, torch.device(a.device))
    R.to_csv(f'{OUT}/residue_attr.csv', index=False)
    P.to_csv(f'{OUT}/position_attr.csv', index=False)
    Dc.to_csv(f'{OUT}/decomposition.csv', index=False)
    pd.set_option('display.width', 220)
    lines = ['B. descriptor importance (drop in test R^2 when the group is permuted)',
             B.pivot_table(index=['ff', 'target'], columns='group', values='R2_drop').round(3).to_string(),
             '', 'A. mean attribution per residue (% per K x 1000), by residue type',
             (R.pivot_table(index='aa', columns=['ff', 'head'], values='mean_per_residue') * 1000).round(2).to_string(),
             '', 'C. decomposition classes (share of chains)',
             Dc.groupby(['ff', 'kingdom']).class_true.apply(lambda s: (s == 'solvation-driven').mean()).round(3).unstack(0).to_string(),
             '', 'C. predicted vs simulated class agreement, and R^2 of the two terms',
             Dc.groupby('ff').apply(lambda g: pd.Series({
                 'class_agreement': (g.class_true == g.class_pred).mean(),
                 'R2_chain': 1 - ((g.chain_true - g.chain_pred) ** 2).sum() / ((g.chain_true - g.chain_true.mean()) ** 2).sum(),
                 'R2_solv': 1 - ((g.solv_true - g.solv_pred) ** 2).sum() / ((g.solv_true - g.solv_true.mean()) ** 2).sum()}),
                 include_groups=False).round(3).to_string()]
    txt = '\n'.join(lines)
    open(f'{OUT}/summary.txt', 'w').write(txt + '\n')
    print(txt)


if __name__ == '__main__':
    main()
