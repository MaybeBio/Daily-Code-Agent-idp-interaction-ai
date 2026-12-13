"""Your regression.py fit/predict/pooled_wmse, unchanged, with y = contact (0/1).
Saves each model the moment it is fitted (models/<name>.npz) and prints as it goes."""
import time
import numpy as np
from common import *
(HERE / "models").mkdir(exist_ok=True)

tr = pairs_obs(SPLIT["train"])
print(f"train: {len(tr)} pairs, {tr.protein.nunique()} proteins, contact rate {tr.y.mean():.4f}", flush=True)
P, U = regression.build_features(tr, ("attn", "sep"))
w = np.ones(len(tr)); g = tr.group.to_numpy()
for name in ("attn_lasso", "attn_ridge", "attn_ridge_nosep"):
    cfg = regression.CONFIGS[name]
    Ptr, Utr = (P, U) if "sep" in cfg["features"] else (P, U[:, :0])
    lams = regression.GRIDS[cfg["penalty"]]
    t0 = time.time()
    # whole path on all 20 training proteins: how many maps survive at each lambda
    path = regression.fit(Ptr, Utr, tr, w, cfg, lams, 1.5)
    print(f"\n{name}: nonzero coefficients along the lambda grid (fit on all 20 proteins)", flush=True)
    for lam, (sc, b, gm) in zip(lams, path):
        print(f"   lambda={lam:<9.3g} nonzero={int((np.abs(b) > 1e-10).sum()):3d}/660  max|coef|={np.abs(b).max():.4f}", flush=True)
    inner = np.zeros(len(lams))
    for g_in in np.unique(g):                     # run_config's inner leave-one-protein-out
        a, bb = g != g_in, g == g_in
        ms = regression.fit(Ptr[a], Utr[a], tr[a].reset_index(drop=True), w[a], cfg, lams, 1.5)
        ob = tr[bb].reset_index(drop=True)
        for k, m in enumerate(ms):
            inner[k] += regression.pooled_wmse(ob, regression.predict(Ptr[bb], Utr[bb], m), w[bb]) * bb.sum()
    k = int(np.argmin(inner))
    sc, b, gm = path[k]
    np.savez(HERE / "models" / f"pipeline_{name}.npz", w=b / sc, b=0.0, gsep=float(gm[0]) if len(gm) else 0.0,
             lam=lams[k], coef_std=b)
    print(f"{name}: inner CV picked lambda={lams[k]:.3g} -> nonzero={int((np.abs(b) > 1e-10).sum())}/660  "
          f"({time.time()-t0:.0f}s)  CV curve: {np.round(inner/len(tr), 5).tolist()}", flush=True)
