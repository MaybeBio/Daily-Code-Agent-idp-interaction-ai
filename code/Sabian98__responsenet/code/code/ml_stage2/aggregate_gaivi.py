"""
aggregate_gaivi.py — summarise the GAIVI_ML2 runs (analysis/ml_stage2/runs_gaivi/): R^2 per setting, force field and
target as mean +- SE over 5 seeds (cross-validation folds averaged within a seed first), and paired seed-by-seed
differences for the comparisons the paper makes.
    python aggregate_gaivi.py
Output: analysis/ml_stage2/gaivi_summary/ (long.csv, settings.csv, comparisons.csv, summary.txt)
"""
import glob
import os
import re

import numpy as np
import pandas as pd

BM = os.environ['BENDER_MT_ROOT']
G = f'{BM}/analysis/ml_stage2/runs_gaivi'
OUT = f'{BM}/analysis/ml_stage2/gaivi_summary'

# (label, setting A, setting B, force field, target): paired difference A - B
COMPARISONS = [
    ('tie vs free, full data', 'core_tie', 'core_free', 'C', 'total'),
    ('tie vs free, full data', 'core_tie', 'core_free', 'R', 'total'),
    *[(f'tie vs free, {f} of clusters', f'budget{f}_tie', f'budget{f}_free', ff, 'total')
      for f in ('0.03', '0.1', '0.3') for ff in ('C', 'R')],
    *[(f'tie vs free, {f} of clusters', f'budget{f}_tie', f'budget{f}_free', 'G', t)
      for f in ('0.03', '0.1', '0.3') for t in ('chi288', 'chi310')],
    *[('tie vs free, interpolation', 'ht_interp_tie', 'ht_interp_free', ff, t) for ff in ('C', 'G') for t in ('chi288', 'chi310')],
    *[('tie vs free, extrapolation', 'ht_extrap_tie', 'ht_extrap_free', ff, t) for ff in ('C', 'G') for t in ('chi278', 'chi320')],
    *[(f'joint vs solo, Recharged at {f}', f'transfer_R{f}_joint', f'transfer_R{f}_solo', 'R', t)
      for f in ('0.1', '0.2') for t in ('total', 'chi300', 'hyd')],
    *[(f'{imp} vs core', imp, 'core_tie', ff, t) for imp in ('imp_desc', 'imp_aux', 'imp_attn2', 'imp_rev', 'imp_combo')
      for ff in ('C', 'R') for t in ('total', 'hyd', 'chi300')],
    *[('combo vs core, homology CV', 'cv_imp_combo', 'cv_core_tie', ff, 'total') for ff in ('C', 'R')],
    *[('tie vs free, homology CV', 'cv_core_tie', 'cv_core_free', ff, 'total') for ff in ('C', 'R')],
]


def load():
    rows = []
    for d in sorted(glob.glob(f'{G}/*_s[0-9]')):
        tag = os.path.basename(d)
        m = re.match(r'(.+)_s(\d)$', tag)
        setting, seed = m.group(1), int(m.group(2))
        files = glob.glob(f'{d}/metrics*.csv')
        files = [f for f in files if not os.path.basename(f).startswith('._')]
        if not files:
            continue
        M = pd.concat(pd.read_csv(f) for f in files).drop_duplicates(['fold', 'ff', 'target'])
        A = M.groupby(['ff', 'target'])[['R2', 'spearman', 'MAE']].mean().reset_index()
        A['setting'], A['seed'] = setting, seed
        rows.append(A)
    return pd.concat(rows)


def main():
    os.makedirs(OUT, exist_ok=True)
    L = load()
    L.to_csv(f'{OUT}/long.csv', index=False)
    S = L.groupby(['setting', 'ff', 'target']).R2.agg(['mean', 'sem', 'count']).reset_index()
    S.to_csv(f'{OUT}/settings.csv', index=False)
    W = L.pivot_table(index=['setting', 'ff', 'target'], columns='seed', values='R2')
    comp = []
    for lab, a, b, ff, t in COMPARISONS:
        if (a, ff, t) not in W.index or (b, ff, t) not in W.index:
            continue
        d = W.loc[(a, ff, t)] - W.loc[(b, ff, t)]
        comp.append({'comparison': lab, 'A': a, 'B': b, 'ff': ff, 'target': t,
                     'R2_A': W.loc[(a, ff, t)].mean(), 'R2_B': W.loc[(b, ff, t)].mean(),
                     'diff': d.mean(), 'diff_se': d.std(ddof=1) / np.sqrt(d.notna().sum()),
                     'seeds_A_better': int((d > 0).sum()), 'n': int(d.notna().sum())})
    C = pd.DataFrame(comp)
    C.to_csv(f'{OUT}/comparisons.csv', index=False)
    pd.set_option('display.width', 220)
    key = S[S.target.isin(['total', 'chi300']) & S.setting.isin(
        ['core_tie', 'core_free', 'cv_core_tie', 'cv_core_free', 'cv_imp_combo', 'imp_combo', 'zeroshot_chi',
         'gg_v2_core', 'gg_out_strict'])]
    txt = ('Key settings (R2 mean, SE over seeds)\n' + key.round(3).to_string(index=False) +
           '\n\nPaired comparisons (A - B over seeds)\n' + C.round(3).to_string(index=False))
    open(f'{OUT}/summary.txt', 'w').write(txt + '\n')
    print(txt)


if __name__ == '__main__':
    main()
