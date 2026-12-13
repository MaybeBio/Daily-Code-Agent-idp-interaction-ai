"""Rao et al.: L1-penalised logistic regression on the 660 standardised attention maps, one intercept,
trained on the same 20 proteins (pairs with |i-j| >= 6). C chosen on the 20 validation proteins by
mean long-range P@L. Also stores ESM-2's shipped contact head. Each model saved as it finishes."""
import time
import numpy as np, torch
from sklearn.linear_model import LogisticRegression
from common import *
(HERE / "models").mkdir(exist_ok=True)

tr = pairs_obs(SPLIT["train"])
P, _ = regression.build_features(tr, ("attn",))
mu, sd = P.mean(0), P.std(0); sd[sd == 0] = 1
P -= mu; P /= sd
y = tr.y.to_numpy().astype(int)
val = {p: np.load(regression.FEAT / f"{p}_attn_apc.npy").astype(np.float32) for p in SPLIT["val"]}

def val_long_PL(wv, b):
    return np.mean([precisions(np.tensordot(wv, F, 1) + b, p)["long_P@L"] for p, F in val.items()])

best = None
for C in (0.0003, 0.001, 0.003, 0.01, 0.03):
    t0 = time.time()
    lr = LogisticRegression(penalty="l1", C=C, solver="liblinear", intercept_scaling=100, tol=1e-4, max_iter=200)
    lr.fit(P, y)
    wv = lr.coef_[0] / sd; b = float(lr.intercept_[0] - wv @ mu)
    nz = int((lr.coef_[0] != 0).sum()); v = val_long_PL(wv, b)
    np.savez(HERE / "models" / f"rao_C{C}.npz", w=wv, b=b, gsep=0.0, lam=C, coef_std=lr.coef_[0])
    print(f"rao L1 logistic C={C:<7} nonzero={nz:3d}/660  val long P@L={100*v:.1f}  ({time.time()-t0:.0f}s)", flush=True)
    if best is None or v > best[1]:
        best = (C, v)
print(f"best C on validation: {best[0]}", flush=True)
(HERE / "models" / "rao_best.txt").write_text(str(best[0]))

ck = torch.load(pathlib.Path.home() / ".cache/torch/hub/checkpoints/esm2_t33_650M_UR50D-contact-regression.pt",
                map_location="cpu")
ck = ck.get("model", ck)
W = [v for k, v in ck.items() if k.endswith("regression.weight")][0].numpy()[0].astype(float)
B = float([v for k, v in ck.items() if k.endswith("regression.bias")][0].numpy()[0])
np.savez(HERE / "models" / "esm_shipped_head.npz", w=W, b=B, gsep=0.0, lam=np.nan, coef_std=W)
print(f"esm shipped head: nonzero={(np.abs(W) > 1e-8).sum()}/660  val long P@L={100*val_long_PL(W, B):.1f}", flush=True)
