import json, pathlib, sys
import numpy as np, pandas as pd
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "scripts"))
import regression                                   # the main pipeline, unchanged
regression.FEAT = HERE / "featroot/Data/Features/esm2_650M"
S = json.load(open(HERE / "structures.json"))
SPLIT = json.load(open(HERE / "split.json"))
RANGES = {"short": (6, 12), "medium": (12, 24), "long": (24, 10**9)}

def contact_map(p):
    x = np.array(S[p]["xyz"], float)
    D = np.sqrt(((x[:, None] - x[None]) ** 2).sum(-1))
    obs = ~np.isnan(x[:, 0])
    return (D < 8.0), obs[:, None] & obs[None]

def pairs_obs(proteins, min_sep=6):
    """obs table in the pipeline's format: one row per (site=i, residue=j) pair, i<j."""
    rows = []
    for p in proteins:
        C, V = contact_map(p)
        i, j = np.triu_indices(len(C), min_sep)
        k = V[i, j]
        rows.append(pd.DataFrame(dict(protein=p, site=i[k] + 1, residue=j[k] + 1,
                                      y=C[i[k], j[k]].astype(float))))
    d = pd.concat(rows, ignore_index=True)
    d["group"] = d.protein; d["og"] = d.protein; d["dataset"] = d.protein; d["sigma"] = 0.0
    return d

def precisions(score, p):
    """P@L, P@L/2, P@L/5 per range; score is an (L, L) matrix."""
    C, V = contact_map(p)
    L = len(C)
    i, j = np.triu_indices(L, 6)
    out = {}
    for r, (lo, hi) in RANGES.items():
        m = V[i, j] & (j - i >= lo) & (j - i < hi)
        s, c = score[i[m], j[m]], C[i[m], j[m]]
        order = np.argsort(-s, kind="stable")
        for tag, k in (("L", L), ("L2", L // 2), ("L5", L // 5)):
            k = min(k, m.sum())
            out[f"{r}_P@{tag}"] = float(c[order[:k]].mean()) if k else np.nan
    return out
