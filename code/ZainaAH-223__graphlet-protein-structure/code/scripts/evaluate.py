"""Alignment-free structural comparison and its evaluation, following GRAFENE.

Run from the project folder:  pixi run evaluate
Reads:  metadata/domains.tsv (class, fold, superfamily), results/networks/network_summary.tsv,
        data/processed/{graphlets,ordered_graphlets,network_measures}/<domain>.tsv
Writes: results/evaluation/results.tsv   one row per data set x cutoff x feature set x K x
                                         PCA scaling x CATH level
Feature sets (GRAFENE names, Faisal et al. 2017):
  Existing-all              7 network measures
  Graphlet-3-4              8 graphlet counts G1-G8
  NormGraphlet-3-4          G1-G8 / total
  OrderedGraphlet-3-4(K)    42 ordered graphlet counts, for each long-range K
  NormOrderedGraphlet-3-4(K) 42 / total, for each K
Comparison (GRAFENE): PCA on the feature table; keep the first r components, r >= 2 and as
small as possible with >= 90% of the variance; similarity = cosine of the r-dimensional
PC scores; distance = 1 - similarity. Features are centred; scaling to unit variance is a
config option (evaluation.pca_scale: first value = main analysis, others = robustness).
Evaluation (GRAFENE): rank all domain pairs by distance; AUPR and AUROC for
  class   same CATH class vs different class
  fold    same CATH topology (fold) vs different fold
  fold_nohomology  same fold but different superfamily vs different fold
                   (same-superfamily pairs left out; Lindahl & Elofsson 2000)
Data sets: "main" = all domains at the main cutoff; "sweep" = domains that pass the network
filters at every cutoff, evaluated at every cutoff (cutoff sensitivity).
"""
import csv
from pathlib import Path

import numpy as np
import yaml
from sklearn.metrics import average_precision_score, roc_auc_score

cfg = yaml.safe_load(open("config/config.yaml"))
ev = cfg["evaluation"]
MAIN = cfg["network"]["cutoff"]
CUTOFFS = sorted(set(cfg["network"]["cutoffs_sweep"]) | {MAIN})
KS = sorted(cfg["graphlets"]["K"])
SCALES = ev["pca_scale"] if isinstance(ev["pca_scale"], list) else [ev["pca_scale"]]
P = Path("data/processed")
OUT = Path("results/evaluation")
OUT.mkdir(parents=True, exist_ok=True)


def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


meta = read_tsv("metadata/domains.tsv")
domains = [m["domain"] for m in meta]
labels = {lvl: np.array([m[col] for m in meta]) for lvl, col in
          [("class", "class"), ("fold", "fold"), ("superfamily", "superfamily")]}

summary = read_tsv("results/networks/network_summary.tsv")
passes = {(r["domain"], float(r["cutoff"])): r["passes"] == "True" for r in summary}
sweep_idx = np.array([all(passes[(d, c)] for c in CUTOFFS) for d in domains])

# ---- load features: feat[(name, cutoff, K)] = (n_domains x n_features) array
feat = {}
for i, d in enumerate(domains):
    for r in read_tsv(P / "graphlets" / f"{d}.tsv"):
        v = [float(r[f"G{k}"]) for k in range(1, 9)]
        feat.setdefault(("Graphlet-3-4", float(r["cutoff"]), None), [None] * len(domains))[i] = v
    for r in read_tsv(P / "ordered_graphlets" / f"{d}.tsv"):
        v = [float(x) for k, x in r.items() if k.startswith("O")]
        feat.setdefault(("OrderedGraphlet-3-4", float(r["cutoff"]), int(r["K"])),
                        [None] * len(domains))[i] = v
    for r in read_tsv(P / "network_measures" / f"{d}.tsv"):
        v = [float(x) if x != "" else np.nan for k, x in r.items() if k != "cutoff"]
        feat.setdefault(("Existing-all", float(r["cutoff"]), None), [None] * len(domains))[i] = v
feat = {k: np.array(v, dtype=float) for k, v in feat.items()}
for (name, c, K) in [k for k in feat if k[0] in ("Graphlet-3-4", "OrderedGraphlet-3-4")]:
    X = feat[(name, c, K)]
    tot = X.sum(axis=1, keepdims=True)
    feat[("Norm" + name, c, K)] = np.divide(X, tot, out=np.zeros_like(X), where=tot > 0)


def pca_distance(X, scale):
    """GRAFENE: PCA, first r >= 2 PCs with >= 90% variance, distance = 1 - cosine."""
    X = X - X.mean(axis=0)
    if scale:
        sd = X.std(axis=0)
        X = np.divide(X, sd, out=np.zeros_like(X), where=sd > 0)
    U, S, _ = np.linalg.svd(X, full_matrices=False)
    var = S ** 2 / max((S ** 2).sum(), 1e-300)
    r = max(ev["pca_min_components"], int(np.searchsorted(np.cumsum(var), ev["pca_variance"]) + 1))
    r = min(r, len(S))
    Z = U[:, :r] * S[:r]                                  # PC scores
    norm = np.linalg.norm(Z, axis=1, keepdims=True)
    Zn = np.divide(Z, norm, out=np.zeros_like(Z), where=norm > 0)
    return 1 - Zn @ Zn.T, r, float(np.cumsum(var)[r - 1])


def evaluate(D, idx):
    """AUPR/AUROC per CATH level over all pairs of the domains in idx."""
    iu = np.triu_indices(len(idx), k=1)
    score = -D[iu]                                        # closer = more similar
    out = {}
    lab = {k: v[idx] for k, v in labels.items()}
    same = {k: (lab[k][:, None] == lab[k][None, :])[iu] for k in lab}
    for level, y, keep in [("class", same["class"], None),
                           ("fold", same["fold"], None),
                           ("fold_nohomology", same["fold"] & ~same["superfamily"],
                            ~same["superfamily"])]:
        s, t = (score, y) if keep is None else (score[keep], y[keep])
        out[level] = (average_precision_score(t, s), roc_auc_score(t, s), int(t.sum()), int((~t).sum()))
    return out


rows = []
jobs = [("main", MAIN, np.arange(len(domains)))] + \
       [("sweep", c, np.where(sweep_idx)[0]) for c in CUTOFFS]
for dataset, c, idx in jobs:
    for (name, fc, K), X in sorted(feat.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2] or 0)):
        if fc != c:
            continue
        Xs = X[idx]
        if np.isnan(Xs).any():
            raise SystemExit(f"missing values in {name} at {c} Å for the {dataset} set")
        for scale in SCALES:
            D, r, var = pca_distance(Xs, scale)
            for level, (aupr, auroc, npos, nneg) in evaluate(D, idx).items():
                rows.append({"dataset": dataset, "cutoff": c, "feature_set": name,
                             "K": "" if K is None else K, "pca_scale": scale, "level": level,
                             "n_domains": len(idx), "n_pcs": r, "variance": round(var, 4),
                             "aupr": round(aupr, 4), "auroc": round(auroc, 4),
                             "random_aupr": round(npos / (npos + nneg), 4),
                             "n_pos": npos, "n_neg": nneg})
    print(f"  {dataset} {c} Å done", flush=True)

with open(OUT / "results.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerows(rows)

# ---- short summary: main set, main PCA setting, best K for ordered sets
print(f"\nMain set: {len(domains)} domains at {MAIN} Å, pca_scale={SCALES[0]}   "
      f"(sweep set: {int(sweep_idx.sum())} domains)")
main = [r for r in rows if r["dataset"] == "main" and r["pca_scale"] == SCALES[0]]
for level in ("class", "fold", "fold_nohomology"):
    lv = [r for r in main if r["level"] == level]
    print(f"\n{level}  (random AUPR = {lv[0]['random_aupr']})")
    for name in ["Existing-all", "Graphlet-3-4", "NormGraphlet-3-4",
                 "OrderedGraphlet-3-4", "NormOrderedGraphlet-3-4"]:
        cand = [r for r in lv if r["feature_set"] == name]
        if not cand:
            continue
        best = max(cand, key=lambda r: r["aupr"])
        k = f" (best K = {best['K']})" if best["K"] != "" else ""
        print(f"  {name:<26} AUPR {best['aupr']:.3f}  AUROC {best['auroc']:.3f}  PCs {best['n_pcs']}{k}")
