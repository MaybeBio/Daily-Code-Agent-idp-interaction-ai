"""
train.py — ML stage 2 (option A): train and cross-validate ResponseNet (model.py) on analysis/ml_stage2/labels.csv.

Folds are grouped (labels.csv 'group', the same for one chain in every force field, so a protein never sits in train
for one force field and in test for another). Inside each training fold, 10 percent of groups are held out for early
stopping. Reported per test fold: R^2 and Spearman of the assembled calibrated slope (C and R), of chi at 300 K and of the
two forcing covariances, against the stage 1 boosted-tree baseline on the same split.
    python train.py [--folds 5] [--fold k] [--epochs 60] [--max-chains N (smoke tests)] [--device mps|cuda|cpu]
Output: analysis/ml_stage2/runs/<tag>/ (fold_<k>.pt, preds_fold_<k>.csv, metrics.csv)
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
import torch
from scipy import stats
from sklearn.model_selection import GroupKFold
from torch.nn.utils.rnn import pad_sequence

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.realpath(__file__))
sys.path.insert(0, HERE)
import model as M  # noqa: E402

ROOT = os.environ['BENDER_MT_ROOT']
DATA = os.environ.get('ML2_DATA', f'{ROOT}/analysis/ml_stage2')
RES = os.environ.get('ML2_RESIDUES', os.environ.get('ML2_RESIDUES', 'residues_CALVADOS2.csv'))
PARAMS = os.environ.get('ML2_PARAMS', f'{ROOT}/analysis/heldout_temperature/capped_forcing/capped_model_params.csv')
GAMMA_NAME = {'C': 'calvados', 'R': 'recharged'}
# Mpipi-GG strengths (not fitted; SD-ratio rule), used only where the labels carry a GG total (labels_v2.csv)
STRENGTHS = os.environ.get('ML2_STRENGTHS', f'{ROOT}/analysis/Traj Level Analysis/Analysis_FDT/capped_300K/strengths.csv')


class Data:
    def __init__(self, L, value_temps=None, deriv_temps=None, desc=None, aux=None):
        self.L = L.reset_index(drop=True)
        self.tok = [M.encode(s) for s in self.L.sequence]
        self.ff = torch.tensor(self.L.ff.map(M.FFS).values)
        T = M.TEMPS
        self.lnRg = torch.tensor(self.L[[f'lnRg_{t}' for t in T]].values, dtype=torch.float32)
        self.chi = torch.tensor(self.L[[f'chi_{t}' for t in T]].values, dtype=torch.float32)
        # held-out temperatures: labels at the other temperatures are hidden from training (and early stopping);
        # evaluation reads the full labels from self.L. Values (ln Rg) and derivatives (chi) can be hidden separately.
        if value_temps:
            self.lnRg[:, [i for i, t in enumerate(T) if t not in value_temps]] = float('nan')
        if deriv_temps:
            self.chi[:, [i for i, t in enumerate(T) if t not in deriv_temps]] = float('nan')
        self.g = None if desc is None else torch.tensor(desc, dtype=torch.float32)
        self.auxt = None if aux is None else torch.tensor(aux, dtype=torch.float32)
        self.n_global = 0 if desc is None else desc.shape[1]
        self.n_aux = 0 if aux is None else aux.shape[1]
        self.chise = torch.tensor(self.L[[f'chise_{t}' for t in T]].values, dtype=torch.float32)
        self.hyd = torch.tensor(self.L.hyd.values, dtype=torch.float32)
        self.tea = torch.tensor(self.L.tea.values, dtype=torch.float32)

    def batches(self, idx, size, shuffle, rng):
        idx = np.array(idx)
        if shuffle:
            idx = idx[rng.permutation(len(idx))]
        # length bucketing: sort within chunks of 50 batches to limit padding
        chunk = size * 50
        out = []
        for c in range(0, len(idx), chunk):
            part = sorted(idx[c:c + chunk], key=lambda i: len(self.tok[i]))
            out += [part[b:b + size] for b in range(0, len(part), size)]
        if shuffle:
            out = [out[i] for i in rng.permutation(len(out))]
        return out

    def collate(self, ids, dev, reverse=False):
        toks = [self.tok[i].flip(0) if reverse else self.tok[i] for i in ids]
        out = {'tok': pad_sequence(toks, batch_first=True).to(dev),
                'ff': self.ff[ids].to(dev), 'lnRg': self.lnRg[ids].to(dev), 'chi': self.chi[ids].to(dev),
                'chise': self.chise[ids].to(dev), 'hyd': self.hyd[ids].to(dev), 'tea': self.tea[ids].to(dev)}
        if self.g is not None:
            out['g'] = self.g[ids].to(dev)
        if self.auxt is not None:
            out['aux'] = self.auxt[ids].to(dev)
        return out


def inputs(batch):
    return {k: batch[k] for k in ('tok', 'ff', 'g') if k in batch}


def predict(net, D, idx, dev, size=64, tta=False):
    net.eval()
    rows = {k: [] for k in ('lnRg', 'chi', 'hyd', 'tea')}
    order = []
    with torch.no_grad():
        for b in D.batches(idx, size, False, None):
            out = net(**inputs(D.collate(b, dev)))
            if tta:                                   # average with the reversed sequence (the CG models have no direction)
                rev = net(**inputs(D.collate(b, dev, reverse=True)))
                out = {k: (out[k] + rev[k]) / 2 for k in rows}
            for k in rows:
                rows[k].append(out[k].cpu())
            order += b
    return order, {k: torch.cat(v).numpy() for k, v in rows.items()}


def evaluate(net, D, idx, dev, cfg):
    tot = 0.0
    n = 0
    net.eval()
    with torch.no_grad():
        for b in D.batches(idx, 64, False, None):
            batch = D.collate(b, dev)
            loss, _ = M.sobolev_loss(net(**inputs(batch)), batch, cfg)
            tot += loss.item() * len(b)
            n += len(b)
    return tot / max(n, 1)


def train_fold(D, tr, va, dev, args, cfg, seed):
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    lam = pd.read_csv(RES).set_index('one').lambdas.to_dict()
    net = M.ResponseNet(lam, hidden=args.hidden, free_chi=args.free_chi, n_global=D.n_global, n_aux=D.n_aux,
                        attn_layers=args.attn).to(dev)
    opt = torch.optim.AdamW(net.parameters(), lr=args.lr, weight_decay=1e-2)
    sched = torch.optim.lr_scheduler.OneCycleLR(opt, max_lr=args.lr, total_steps=args.epochs * len(D.batches(tr, args.batch, True, rng)))
    best, best_state, wait = np.inf, None, 0
    for ep in range(args.epochs):
        net.train()
        parts = []
        for b in D.batches(tr, args.batch, True, rng):
            batch = D.collate(b, dev, reverse=bool(args.reverse_aug and rng.random() < 0.5))
            loss, p = M.sobolev_loss(net(**inputs(batch)), batch, cfg)
            opt.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(net.parameters(), 1.0)
            opt.step()
            sched.step()
            parts.append(p)
        v = evaluate(net, D, va, dev, cfg)
        tr_p = pd.DataFrame(parts).mean()
        print(f'  epoch {ep:3d} train val {tr_p.val:.4f} der {tr_p.der:.4f} comp {tr_p.comp:.5f} | valid {v:.4f}', flush=True)
        if v < best - 1e-5:
            best, best_state, wait = v, {k: t.detach().cpu().clone() for k, t in net.state_dict().items()}, 0
        else:
            wait += 1
            # early stopping is off by default (patience 0): with a one-cycle schedule the validation loss is noisy
            # near the learning-rate peak, and stopping there froze two CV folds half trained (2026-11-18); the full
            # schedule runs and the best validation checkpoint is kept
            if args.patience and wait >= args.patience:
                break
    net.load_state_dict(best_state)
    return net


def scores(y, p):
    ok = np.isfinite(y)
    y, p = y[ok], p[ok]
    return {'n': int(ok.sum()), 'R2': 1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2),
            'spearman': stats.spearmanr(y, p)[0], 'MAE': float(np.mean(np.abs(y - p)))}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--folds', type=int, default=5)
    ap.add_argument('--labels', default='labels.csv', help='label table in the data folder (labels_v2.csv adds GG components)')
    ap.add_argument('--test-ff', default='G', help='force field held out by --split ffout')
    ap.add_argument('--strict', action='store_true', help='ffout: also drop from training every cluster of a test chain')
    ap.add_argument('--split', choices=['cluster', 'viral', 'ffout'], default='cluster',
                    help='cluster: k-fold over 30 percent identity clusters; viral: train on non-viral, test on viral')
    ap.add_argument('--fold', type=int, default=None, help='run one fold only (for GAIVI arrays)')
    ap.add_argument('--epochs', type=int, default=60)
    ap.add_argument('--patience', type=int, default=0, help='early-stopping patience in epochs; 0 = run the full schedule')
    ap.add_argument('--batch', type=int, default=32)
    ap.add_argument('--lr', type=float, default=2e-3)
    ap.add_argument('--hidden', type=int, default=128)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--max-chains', type=int, default=None)
    ap.add_argument('--ffs', default='C,R,G', help='force fields to train and test on (ablation: R alone)')
    ap.add_argument('--free-chi', action='store_true', help='ablation: chi from a free head, no Sobolev tie')
    ap.add_argument('--w-val', type=float, default=0.5, help='weight of the ln Rg values term (ablation: 0)')
    ap.add_argument('--w-der', type=float, default=1.0)
    ap.add_argument('--w-comp', type=float, default=1.0)
    ap.add_argument('--train-temps', default=None, help='comma-separated K, e.g. 278,300,320: hide the other temperatures')
    ap.add_argument('--frac', type=float, default=1.0, help='label budget: fraction of training clusters kept')
    ap.add_argument('--value-temps', default=None, help='K list: ln Rg labels kept only here (default --train-temps)')
    ap.add_argument('--deriv-temps', default=None, help='K list: chi labels kept only here (default --train-temps)')
    ap.add_argument('--ff-frac', default=None, help='e.g. R=0.1: keep this fraction of one force field\'s training clusters')
    ap.add_argument('--descriptors', action='store_true', help='fuse the 33 stage 1 descriptors (descriptors.csv)')
    ap.add_argument('--aux', action='store_true', help='auxiliary targets from aux_targets.csv (ln Ree, asphericity, graph metrics)')
    ap.add_argument('--w-aux', type=float, default=0.5)
    ap.add_argument('--attn', type=int, default=0, help='transformer layers after the CNN')
    ap.add_argument('--reverse-aug', action='store_true', help='random sequence reversal in training, reverse averaging at test')
    ap.add_argument('--device', default='mps' if torch.backends.mps.is_available() else ('cuda' if torch.cuda.is_available() else 'cpu'))
    ap.add_argument('--tag', default='default')
    args = ap.parse_args()
    dev = torch.device(args.device)
    cfg = vars(args)

    L = pd.read_csv(f'{DATA}/{args.labels}')
    L = L[L.ff.isin(args.ffs.split(','))]
    if args.max_chains:
        keep = pd.Series(L.id.unique()).sample(args.max_chains, random_state=0)
        L = L[L.id.isin(keep)]
    tl = lambda v: [int(t) for t in v.split(',')] if v else None  # noqa: E731
    value_temps = tl(args.value_temps) or tl(args.train_temps)
    deriv_temps = tl(args.deriv_temps) or tl(args.train_temps)
    desc = aux = None
    if args.descriptors:
        X = pd.read_csv(f'{DATA}/descriptors.csv').set_index('id').reindex(L.id)
        desc = ((X - X.mean()) / X.std().replace(0, 1)).fillna(0).values   # standardised on all chains (label-free)
    if args.aux:
        A = pd.read_csv(f'{DATA}/aux_targets.csv').set_index(['ff', 'id'])
        A = (A - A.groupby(level='ff').transform('mean')) / A.groupby(level='ff').transform('std')  # z-score per force field
        aux = A.reindex(pd.MultiIndex.from_arrays([L.ff, L.id])).values
    D = Data(L, value_temps, deriv_temps, desc, aux)
    par = pd.read_csv(PARAMS).set_index('name')
    out_dir = f'{DATA}/runs/{args.tag}'
    os.makedirs(out_dir, exist_ok=True)
    if args.split == 'ffout':
        # held-out force field: test on every chain of --test-ff, train on the others; --strict also removes the test
        # chains' clusters from training, so both the physics and the sequences are unseen
        isf = (D.L.ff == args.test_ff).values
        te = np.where(isf)[0]
        keep = ~isf & (~D.L.group.isin(set(D.L.group[isf])).values if args.strict else True)
        splits = [(np.where(keep)[0], te)]
    elif args.split == 'viral':
        # out-of-distribution test as in the ICLR 2027 paper: every viral chain is held out, and so is every non-viral
        # chain that shares a 30 percent identity cluster with one
        vg = set(D.L.group[D.L.kingdom == 'Viruses'])
        te = np.where(D.L.kingdom == 'Viruses')[0]
        tr_all = np.where(~D.L.group.isin(vg))[0]
        splits = [(tr_all, te)]
    else:
        splits = list(GroupKFold(args.folds).split(D.L, groups=D.L.group))
    metrics = []
    for k, (tr_all, te) in enumerate(splits):
        if args.fold is not None and k != args.fold:
            continue
        rng = np.random.default_rng(args.seed + k)
        g = D.L.group.values[tr_all]
        ug = np.unique(g)
        va_g = set(rng.choice(ug, max(1, len(ug) // 10), replace=False))
        va = tr_all[np.isin(g, list(va_g))]
        tr = tr_all[~np.isin(g, list(va_g))]
        if args.frac < 1:
            # label budget: keep a random fraction of the training clusters (all force fields of a chain together)
            tg = np.unique(D.L.group.values[tr])
            kg = rng.choice(tg, max(1, int(round(args.frac * len(tg)))), replace=False)
            tr = tr[np.isin(D.L.group.values[tr], kg)]
        if args.ff_frac:
            # heterotopic transfer test: one force field keeps only a fraction of its training clusters
            ffk, fv = args.ff_frac.split('=')
            isk = (D.L.ff.values[tr] == ffk)
            kg = np.unique(D.L.group.values[tr][isk])
            kg = set(rng.choice(kg, max(1, int(round(float(fv) * len(kg)))), replace=False))
            tr = tr[~isk | np.isin(D.L.group.values[tr], list(kg))]
        print(f'fold {k}: train {len(tr)}, early-stop {len(va)}, test {len(te)} rows on {dev}', flush=True)
        net = train_fold(D, tr, va, dev, args, cfg, args.seed + k)
        if args.split == 'ffout':
            # the held-out force field's embedding was never trained; use the mean of the trained ones
            with torch.no_grad():
                seen = [M.FFS[f] for f in sorted(set(D.L.ff.iloc[tr]))]
                net.ff.weight[M.FFS[args.test_ff]] = net.ff.weight[seen].mean(0)
        torch.save(net.state_dict(), f'{out_dir}/fold_{k}.pt')
        order, P = predict(net, D, te, dev, tta=args.reverse_aug)
        T = D.L.iloc[order].reset_index(drop=True)
        pred = pd.DataFrame({'ff': T.ff, 'id': T.id, 'chi300_true': T.chi_300, 'chi300_pred': P['chi'][:, 2],
                             'hyd_true': T.hyd, 'hyd_pred': P['hyd'], 'tea_true': T.tea, 'tea_pred': P['tea'],
                             'total_true': T.total})
        pred['total_pred'] = np.nan
        gam = {ff: (float(par.loc[n, 'gamma_tea']), float(par.loc[n, 'gamma_h'])) for ff, n in GAMMA_NAME.items()}
        if os.path.exists(STRENGTHS):
            st = pd.read_csv(STRENGTHS).set_index('model')
            gam['G'] = (float(st.loc['M', 'gamma_tea']), float(st.loc['M', 'gamma_h']))
        for ff, (g_t, g_h) in gam.items():
            s = pred.ff == ff
            pred.loc[s, 'total_pred'] = pred.chi300_pred[s] + g_t * pred.tea_pred[s] + g_h * pred.hyd_pred[s]
        # chi at every temperature; with a free chi head and hidden temperatures, the hidden ones are read off by linear
        # interpolation between the predicted chi at the neighbouring training temperatures (the free head never saw them)
        chi_p = P['chi'].copy()
        if args.free_chi and deriv_temps:
            ti = [i for i, t in enumerate(M.TEMPS) if t in deriv_temps]
            for r in range(len(chi_p)):
                chi_p[r] = np.interp(M.TEMPS, [M.TEMPS[i] for i in ti], chi_p[r, ti])
        for i, t in enumerate(M.TEMPS):
            pred[f'chi{t}_true'] = T[f'chi_{t}'].values
            pred[f'chi{t}_pred'] = chi_p[:, i]
        for i, t in enumerate(M.TEMPS):               # size change relative to 300 K, ln Rg(T) - ln Rg(300)
            if t != 300:
                pred[f'dlnRg{t}_true'] = T[f'lnRg_{t}'].values - T['lnRg_300'].values
                pred[f'dlnRg{t}_pred'] = P['lnRg'][:, i] - P['lnRg'][:, 2]
        pred.to_csv(f'{out_dir}/preds_fold_{k}.csv', index=False)
        for ff in ('C', 'R', 'G'):
            s = pred.ff == ff
            for tgt in ('total', 'chi300', 'hyd', 'tea') + tuple(f'chi{t}' for t in M.TEMPS if t != 300) + tuple(f'dlnRg{t}' for t in M.TEMPS if t != 300):
                if s.any() and pred.loc[s, f'{tgt}_true'].notna().any():
                    metrics.append({'fold': k, 'ff': ff, 'target': tgt,
                                    **scores(pred.loc[s, f'{tgt}_true'].values, pred.loc[s, f'{tgt}_pred'].values)})
        M_ = pd.DataFrame(metrics)
        M_.to_csv(f'{out_dir}/metrics{"" if args.fold is None else f"_fold{args.fold}"}.csv', index=False)
        print(M_[M_.fold == k].round(3).to_string(index=False), flush=True)
    if metrics:
        print(pd.DataFrame(metrics).groupby(['ff', 'target'])[['R2', 'spearman', 'MAE']].mean().round(3).to_string())


if __name__ == '__main__':
    main()
