"""Score every model on val (saved features) and test (features computed on the fly with the
same code as esm_features.py, rounded through float16 like the saved files)."""
import sys, time
import numpy as np, pandas as pd, torch, esm
from common import *
from esm_features import apc

models = {f.stem: dict(np.load(f)) for f in sorted((HERE / "models").glob("*.npz"))}
names = list(models)
Wm = np.stack([models[n]["w"] for n in names])           # (M, 660)
bm = np.array([models[n]["b"] for n in names])
gm = np.array([float(models[n]["gsep"]) for n in names])
bm = bm.astype(float)

def score_all(F, L):
    i = np.arange(L)
    sep = np.log1p(np.abs(i[:, None] - i[None]))
    S_ = np.tensordot(Wm, F, 1)                          # (M, L, L)
    return S_ + bm[:, None, None] + gm[:, None, None] * sep

rows = []
which = sys.argv[1]
if which == "val":
    for p in SPLIT["val"]:
        F = np.load(regression.FEAT / f"{p}_attn_apc.npy").astype(np.float64)
        Sc = score_all(F, F.shape[1])
        for n, s in zip(names, Sc):
            rows.append(dict(split="val", protein=p, L=F.shape[1], model=n, **precisions(s, p)))
else:
    model, alphabet = esm.pretrained.esm2_t33_650M_UR50D(); model.eval()
    conv = alphabet.get_batch_converter()
    t0 = time.time()
    for n_done, p in enumerate(SPLIT["test"]):
        seq = S[p]["seq"]; L = len(seq)
        _, _, toks = conv([(p, seq)])
        with torch.no_grad():
            out = model(toks, need_head_weights=True)
        att = out["attentions"][0, :, :, 1:L + 1, 1:L + 1]
        att = att + att.transpose(-1, -2)
        F = apc(att).reshape(-1, L, L).numpy().astype(np.float16).astype(np.float64)
        Sc = score_all(F, L)
        for n, s in zip(names, Sc):
            rows.append(dict(split="test", protein=p, L=L, model=n, **precisions(s, p)))
        if n_done % 20 == 0:
            print(f"{n_done}/{len(SPLIT['test'])}  {time.time()-t0:.0f}s", flush=True)
pd.DataFrame(rows).to_csv(HERE / f"precision_{which}.csv", index=False)
d = pd.DataFrame(rows)
print(d.groupby("model", sort=False)[[c for c in d.columns if "@" in c]].mean().mul(100).round(1).to_string())
