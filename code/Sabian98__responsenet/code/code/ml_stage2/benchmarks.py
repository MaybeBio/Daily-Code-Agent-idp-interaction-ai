"""
benchmarks.py — reference models for the ISMB paper, scored on simulated labels (viral holdout) and on every measured
temperature series of the held-out proteins (Amendment 5 primary and secondary series).

Models
  composition rules   linear fits of the calibrated total on fraction of charged residues (FCR alone) and on FCR, net
                      charge per residue and log length, trained on the non-viral chains of the viral split
  plain ResponseNet   ResponseNet trained without the solvation terms (--w-comp 0, runs/plain_viral_s0..2), whose
                      response is chi alone, as for a model trained on a force field without temperature-dependent
                      solvation (the setting of Chao et al. 2023)
  ResponseNet         the main model (construct_predictions.csv, runs/main_viral_s0..2)
  boosted trees       stage 1 (analysis/ml_stage1/v1_random_folds/amend5_predictions.csv)
  simulations         ``calibrated'' and ``plain'' force fields (amend5 and amend5s results)
    python benchmarks.py
Output: analysis/ml_stage2/benchmarks/ (viral_holdout.csv, experiment_table.csv, experiment_summary.csv, summary.txt)
"""
import os
import sys

import numpy as np
import pandas as pd
import torch
from scipy import stats

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.realpath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import model as M  # noqa: E402
import thermal_predict as TP  # noqa: E402

BM = os.environ['BENDER_MT_ROOT']
DATA = f'{BM}/analysis/ml_stage2'
OUT = f'{DATA}/benchmarks'
RES = os.environ.get('ML2_RESIDUES', 'residues_CALVADOS2.csv')
FASTAS = [f'{BM}/gaivi_staging/GAIVI_AMEND5/calvados/forms.fasta', f'{BM}/gaivi_staging/GAIVI_AMEND5S/calvados/forms.fasta']
PRIMARY = ['p53GLY', 'p53MET', 'p53ILE', 'hst5SAXS', 'hst5NMR', 'tau', 'hef', 'cytr']
RULES = {'FCR rule': ['FCR'], 'charge and length rule': ['FCR', 'NCPR', 'logN']}
FFS = {'C': 'CALVADOS-2', 'R': 'Mpipi-Recharged'}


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


def r2(y, p):
    return 1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2)


def main():
    os.makedirs(OUT, exist_ok=True)
    L = pd.read_csv(f'{DATA}/labels.csv')
    X = pd.read_csv(f'{DATA}/descriptors.csv').set_index('id')
    seqs = {}
    for f in FASTAS:
        seqs.update(read_fasta(f))
    XC = TP.descriptors(list(seqs.values()))
    XC.index = list(seqs)

    # ---------- viral holdout on simulated labels
    vir_groups = set(L.group[L.kingdom == 'Viruses'])
    hold, cons = [], []
    for ff in ('C', 'R'):
        d = L[L.ff == ff].set_index('id')
        tr = d[~d.group.isin(vir_groups)]
        te = d[d.kingdom == 'Viruses']
        for name, cols in RULES.items():
            A = np.c_[np.ones(len(tr)), X.loc[tr.index, cols].values]
            b = np.linalg.lstsq(A, tr.total.values, rcond=None)[0]
            p = np.c_[np.ones(len(te)), X.loc[te.index, cols].values] @ b
            hold.append({'model': name, 'ff': FFS[ff], 'target': 'total', 'R2': r2(te.total.values, p),
                         'spearman': stats.spearmanr(te.total, p)[0]})
            pc = np.c_[np.ones(len(XC)), XC[cols].values] @ b
            cons += [{'set': k, 'ff': ff, 'model': name, 'pred': v} for k, v in zip(XC.index, pc)]
        # plain ResponseNet: its response is chi alone
        P = []
        for s in range(3):
            q = pd.read_csv(f'{DATA}/runs/plain_viral_s{s}/preds_fold_0.csv')
            P.append(q[q.ff == ff].set_index('id').chi300_pred)
        pchi = pd.concat(P, axis=1).mean(1)
        tt = te.total.reindex(pchi.index)
        hold.append({'model': 'plain ResponseNet', 'ff': FFS[ff], 'target': 'total',
                     'R2': r2(tt.values, pchi.values), 'spearman': stats.spearmanr(tt, pchi)[0]})
    lam = pd.read_csv(RES).set_index('one').lambdas.to_dict()
    nets = []
    for s in range(3):
        net = M.ResponseNet(lam)
        net.load_state_dict(torch.load(f'{DATA}/runs/plain_viral_s{s}/fold_0.pt', map_location='cpu'))
        net.eval()
        nets.append(net)
    with torch.no_grad():
        for k, sq in seqs.items():
            for ff in ('C', 'R'):
                v = np.mean([n(M.encode(sq).unsqueeze(0), torch.tensor([M.FFS[ff]]))['chi'][0, 2].item() for n in nets])
                cons.append({'set': k, 'ff': ff, 'model': 'plain ResponseNet', 'pred': v})
    rn = pd.read_csv(f'{DATA}/construct_predictions.csv')
    cons += [{'set': r.set, 'ff': r.ff, 'model': 'ResponseNet', 'pred': r.total} for r in rn.itertuples()]
    s1 = pd.read_csv(f'{BM}/analysis/ml_stage1/v1_random_folds/amend5_predictions.csv', index_col=0)
    for k in s1.index:
        for ff in ('C', 'R'):
            cons.append({'set': k, 'ff': ff, 'model': 'boosted trees', 'pred': float(s1.loc[k, f'{ff}_gbt_assembled'])})
    H = pd.DataFrame(hold)
    H.to_csv(f'{OUT}/viral_holdout.csv', index=False)
    Cn = pd.DataFrame(cons)

    # ---------- measured series
    rows = []
    p1 = pd.read_csv(f'{BM}/analysis/heldout_temperature/amendment5/results/amend5_results.csv')
    for r in p1[p1.set.isin(PRIMARY)].itertuples():
        rows.append({'set': r.set, 'series': f'{r.set} ({r.observable})', 'ff': 'C' if r.model == 'CALVADOS-2' else 'R',
                     'measured': r.measured, 'measured_se': r.measured_se, 'calibrated simulations': r.calibrated,
                     'plain simulations': r.plain, 'class': 'primary'})
    sc = pd.read_csv(f'{BM}/analysis/heldout_temperature/amendment5s/results/score.csv')
    for r in sc.itertuples():
        cls = 'elastin-like' if r.set in ('mini1', 'mini3', 'mini4', 'mod24', 'elp') else 'charge-rich unfolded'
        rows.append({'set': r.set, 'series': f'{r.set} ({r.measurement})', 'ff': 'C' if r.model == 'CALVADOS-2' else 'R',
                     'measured': r.measured, 'measured_se': r.measured_se, 'calibrated simulations': r.calibrated,
                     'plain simulations': r.plain, 'class': cls})
    E = pd.DataFrame(rows)
    for m in ('ResponseNet', 'plain ResponseNet', 'boosted trees', 'FCR rule', 'charge and length rule'):
        sub = Cn[Cn.model == m].set_index(['set', 'ff']).pred
        E[m] = [sub.get((s, f), np.nan) for s, f in zip(E.set, E.ff)]
    E.to_csv(f'{OUT}/experiment_table.csv', index=False)
    models = ['calibrated simulations', 'plain simulations', 'ResponseNet', 'plain ResponseNet', 'boosted trees',
              'FCR rule', 'charge and length rule']
    summ = []
    for cls_name, sel in (('all series', E.measured.notna()), ('excluding elastin-like', E['class'] != 'elastin-like'),
                          ('elastin-like only', E['class'] == 'elastin-like')):
        e = E[sel]
        comp = e.measured < -2 * e.measured_se.fillna(0)
        for m in models:
            summ.append({'subset': cls_name, 'model': m, 'n': len(e), 'MAE': float((e[m] - e.measured).abs().mean()),
                         'sign_right_where_compacting': float((e[m][comp] < 0).mean()),
                         'pearson': float(np.corrcoef(e[m], e.measured)[0, 1])})
    S = pd.DataFrame(summ)
    S.to_csv(f'{OUT}/experiment_summary.csv', index=False)
    pd.set_option('display.width', 220)
    txt = ('Viral holdout (simulated calibrated total)\n' + H.round(3).to_string(index=False) + '\n\nMeasured series\n'
           + S.round(3).to_string(index=False))
    open(f'{OUT}/summary.txt', 'w').write(txt + '\n')
    print(txt)


if __name__ == '__main__':
    main()
