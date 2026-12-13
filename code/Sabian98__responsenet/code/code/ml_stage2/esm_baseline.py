"""
esm_baseline.py — protein language model baseline for the ISMB paper: frozen embeddings of IDP-ESM2-150M (InstaDeep,
ESM-2 further pretrained on disordered regions) and ESM-2 8M (facebook/esm2_t6_8M_UR50D), both from the local Hugging Face
cache, mean-pooled over residues (sliding windows of 1,022 residues with stride 511 for longer chains), with the stage 1
heads (ridge on standardised embeddings and gradient-boosted trees), per component (chi, gamma_h C_hyd, gamma_tea C_tea)
and assembled, or on the total directly. Scored on the 30 percent identity homology folds (5-fold GroupKFold) and on the
viral holdout, the splits used for ResponseNet.
    python esm_baseline.py embed     (Apple GPU; caches analysis/ml_stage2/esm/<model>.npz)
    python esm_baseline.py score
Output: analysis/ml_stage2/esm/esm_scores.csv
"""
import os
import sys

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
BM = os.environ['BENDER_MT_ROOT']
DATA = f'{BM}/analysis/ml_stage2'
OUT = f'{DATA}/esm'
PARAMS = f'{BM}/analysis/heldout_temperature/capped_forcing/capped_model_params.csv'
MODELS = {'IDP-ESM2-150M': 'InstaDeepAI/IDP-ESM2-150M', 'ESM2-8M': 'facebook/esm2_t6_8M_UR50D'}
WIN, STRIDE = 1022, 511


def embed():
    import torch
    from transformers import AutoModel, AutoTokenizer
    os.makedirs(OUT, exist_ok=True)
    L = pd.read_csv(f'{DATA}/labels.csv', usecols=['id', 'sequence']).drop_duplicates('id')
    dev = torch.device('mps' if torch.backends.mps.is_available() else 'cpu')
    for name, hf in MODELS.items():
        out = f'{OUT}/{name}.npz'
        if os.path.exists(out):
            print(f'{name}: cached')
            continue
        # every ESM-2 model shares one vocabulary; the IDP-ESM2 cache has weights only, so use the ESM-2 tokenizer
        tok = AutoTokenizer.from_pretrained('facebook/esm2_t6_8M_UR50D', local_files_only=True)
        net = AutoModel.from_pretrained(hf, local_files_only=True).to(dev).eval()
        E = []
        order = np.argsort(L.sequence.str.len().values)
        seqs = L.sequence.values
        embs = [None] * len(seqs)
        with torch.no_grad():
            for n, i in enumerate(order):
                s = seqs[i]
                starts = list(range(0, max(1, len(s) - WIN) + 1, STRIDE)) if len(s) > WIN else [0]
                if len(s) > WIN and starts[-1] + WIN < len(s):
                    starts.append(len(s) - WIN)
                acc, cnt = None, np.zeros(len(s))
                for a in starts:
                    piece = s[a:a + WIN]
                    t = tok(piece, return_tensors='pt').to(dev)
                    h = net(**t).last_hidden_state[0, 1:-1].float().cpu().numpy()   # drop BOS/EOS
                    if acc is None:
                        acc = np.zeros((len(s), h.shape[1]))
                    acc[a:a + len(piece)] += h
                    cnt[a:a + len(piece)] += 1
                embs[i] = (acc / cnt[:, None]).mean(0)
                if n % 2000 == 0:
                    print(f'{name}: {n}/{len(seqs)}', flush=True)
        np.savez_compressed(out, ids=L.id.values, emb=np.vstack(embs))
        print(f'{name}: done, dim {embs[0].shape[0]}', flush=True)


def score():
    from sklearn.ensemble import HistGradientBoostingRegressor
    from sklearn.linear_model import RidgeCV
    from sklearn.model_selection import GroupKFold
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    L = pd.read_csv(f'{DATA}/labels.csv')
    par = pd.read_csv(PARAMS).set_index('name')
    learners = {'ridge': lambda: make_pipeline(StandardScaler(), RidgeCV(alphas=np.logspace(-1, 5, 13))),
                'gbt': lambda: HistGradientBoostingRegressor(max_iter=600, learning_rate=0.05, max_leaf_nodes=31,
                                                             l2_regularization=1.0, random_state=0)}
    rows = []
    for name in MODELS:
        z = np.load(f'{OUT}/{name}.npz', allow_pickle=True)
        emb = pd.DataFrame(z['emb'], index=z['ids'])
        for ff, pname in (('C', 'calvados'), ('R', 'recharged')):
            g_t, g_h = float(par.loc[pname, 'gamma_tea']), float(par.loc[pname, 'gamma_h'])
            d = L[L.ff == ff].reset_index(drop=True)
            X = emb.loc[d.id].values
            vir_groups = set(L.group[L.kingdom == 'Viruses'])
            splits = {'homology CV': list(GroupKFold(5).split(X, groups=d.group)),
                      'viral holdout': [(np.where(~d.group.isin(vir_groups))[0], np.where(d.kingdom == 'Viruses')[0])]}
            for lname, make in learners.items():
                for sname, sp in splits.items():
                    pa = np.full(len(d), np.nan)
                    pdir = np.full(len(d), np.nan)
                    for tr, te in sp:
                        comp = {c: make().fit(X[tr], d[c].values[tr]).predict(X[te]) for c in ('chi_300', 'hyd', 'tea')}
                        pa[te] = comp['chi_300'] + g_t * comp['tea'] + g_h * comp['hyd']
                        pdir[te] = make().fit(X[tr], d.total.values[tr]).predict(X[te])
                    ok = ~np.isnan(pa)
                    y = d.total.values[ok]
                    for route, p in (('assembled', pa[ok]), ('direct', pdir[ok])):
                        r2 = 1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2)
                        rows.append({'embedding': name, 'ff': ff, 'learner': lname, 'split': sname, 'route': route,
                                     'R2_total': r2})
                    print(f'{name} {ff} {lname} {sname}: done', flush=True)
    S = pd.DataFrame(rows)
    S.to_csv(f'{OUT}/esm_scores.csv', index=False)
    pd.set_option('display.width', 200)
    print(S.pivot_table(index=['embedding', 'learner', 'route'], columns=['split', 'ff'], values='R2_total').round(3).to_string())


if __name__ == '__main__':
    {'embed': embed, 'score': score}[sys.argv[1]]()
