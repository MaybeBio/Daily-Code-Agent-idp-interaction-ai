"""Graphlets vs TM-align on the same bounded subset of domain pairs.

Run from the project folder:  pixi run compare-tmalign
Reads:  results/tmalign/{subset,pairs}.tsv,
        data/processed/{graphlets,ordered_graphlets,network_measures}/<domain>.tsv
TM-align distance = 1 - TM-score (tmalign.normalise: shorter / longer / average).
Graphlet distances: same GRAFENE steps as evaluate.py (evaluation_lib), PCA fitted on the
subset, main cutoff, main PCA setting; ordered sets at the fixed long-range K
(evaluation.main_K), the same K used for every figure.
95% CIs for TM-align and normalised ordered graphlets: bootstrap over domains (resample
domains with replacement; pairs of a domain with its own copy are dropped), and the paired
difference between the two on the same resamples.
Writes: results/tmalign/comparison.tsv  AUPR/AUROC per method x CATH level (+ CIs where computed)
        results/tmalign/difference.tsv  graphlets minus TM-align, AUPR, with 95% CI
        results/tmalign/agreement.tsv   Spearman rho between TM-score and graphlet similarity
        results/tmalign/runtime.tsv     TM-align time on the subset and extrapolated
"""
import csv
import sys
from pathlib import Path

import numpy as np
import yaml
from scipy.stats import spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score

sys.path.insert(0, str(Path(__file__).parent))
from evaluation_lib import load_features, pca_distance, read_tsv  # noqa: E402

full = yaml.safe_load(open("config/config.yaml"))
ev, tcfg = full["evaluation"], full["tmalign"]
MAIN = full["network"]["cutoff"]
K = ev["main_K"]
B = ev.get("bootstrap", 1000)
SCALE = ev["pca_scale"][0] if isinstance(ev["pca_scale"], list) else ev["pca_scale"]
OUT = Path("results/tmalign")
LEVELS = ["class", "fold", "fold_nohomology"]


def write(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, list(dict.fromkeys(k for r in rows for k in r)), delimiter="\t",
                           lineterminator="\n", restval="")
        w.writeheader(); w.writerows(rows)


meta = read_tsv(OUT / "subset.tsv")
domains = [m["domain"] for m in meta]
idx = {d: i for i, d in enumerate(domains)}
n = len(domains)
i0, j0 = np.triu_indices(n, k=1)
lab = {k: np.array([m[k] for m in meta]) for k in ("class", "fold", "superfamily")}

# ---- TM-score matrix
tm, secs = np.full((n, n), np.nan), []
for r in read_tsv(OUT / "pairs.tsv"):
    a, b = idx[r["domain_a"]], idx[r["domain_b"]]
    ta, tb, la, lb = float(r["tm_a"]), float(r["tm_b"]), int(r["len_a"]), int(r["len_b"])
    tm[a, b] = tm[b, a] = {"shorter": ta if la <= lb else tb, "longer": tb if la <= lb else ta,
                           "average": (ta + tb) / 2}[tcfg["normalise"]]
    secs.append(float(r["seconds"]))
if np.isnan(tm[i0, j0]).any():
    raise SystemExit(f"{int(np.isnan(tm[i0, j0]).sum())} pairs missing: run tmalign-subset first")

# ---- distances: 1 - TM-score, and the GRAFENE distance of each feature set
feat = load_features(domains, cutoffs=[MAIN])
dist = {"TM-align": 1 - tm}
for name in ["Existing-all", "Graphlet-3-4", "NormGraphlet-3-4", "OrderedGraphlet-3-4",
             "NormOrderedGraphlet-3-4"]:
    key = (name, MAIN, K if name.startswith(("Ordered", "NormOrdered")) else None)
    dist[name], _, _ = pca_distance(feat[key], SCALE, ev)


def targets(level, a, b):
    """(positive, kept) for the pairs (a, b) at one CATH level (same rules as evaluate.py)."""
    same = {k: v[a] == v[b] for k, v in lab.items()}
    if level == "fold_nohomology":
        return same["fold"] & ~same["superfamily"], ~same["superfamily"]
    return same[level], np.ones(len(a), dtype=bool)


def aupr(name, level, a, b):
    y, keep = targets(level, a, b)
    return average_precision_score(y[keep], -dist[name][a, b][keep])


# ---- point estimates over all pairs
rows = []
for level in LEVELS:
    y, keep = targets(level, i0, j0)
    for name, D in dist.items():
        s = -D[i0, j0][keep]
        rows.append({"level": level, "method": name,
                     "K": K if name.startswith(("Ordered", "NormOrdered")) else "",
                     "n_domains": n, "aupr": round(average_precision_score(y[keep], s), 4),
                     "auroc": round(roc_auc_score(y[keep], s), 4),
                     "random_aupr": round(y[keep].mean(), 4),
                     "n_pos": int(y[keep].sum()), "n_neg": int((~y[keep]).sum())})

# ---- bootstrap over domains: TM-align and normalised ordered graphlets, paired
CI_METHODS = ["NormOrderedGraphlet-3-4", "TM-align"]
rng = np.random.default_rng(full["seed"])
boot = {(lv, m): [] for lv in LEVELS for m in CI_METHODS}
for _ in range(B):
    pick = rng.integers(0, n, n)
    a, b = pick[i0], pick[j0]
    keep = a != b
    a, b = a[keep], b[keep]
    for lv in LEVELS:
        for m in CI_METHODS:
            boot[(lv, m)].append(aupr(m, lv, a, b))
for r in rows:
    if (r["level"], r["method"]) in boot:
        lo, hi = np.percentile(boot[(r["level"], r["method"])], [2.5, 97.5])
        r["aupr_lo"], r["aupr_hi"] = round(lo, 4), round(hi, 4)
diff = []
for lv in LEVELS:
    d = np.subtract(boot[(lv, CI_METHODS[0])], boot[(lv, CI_METHODS[1])])
    point = next(r["aupr"] for r in rows if r["level"] == lv and r["method"] == CI_METHODS[0]) - \
        next(r["aupr"] for r in rows if r["level"] == lv and r["method"] == "TM-align")
    lo, hi = np.percentile(d, [2.5, 97.5])
    diff.append({"level": lv, "comparison": "NormOrderedGraphlet-3-4 minus TM-align",
                 "aupr_difference": round(point, 4), "lo": round(lo, 4), "hi": round(hi, 4)})
write(OUT / "comparison.tsv", rows)
write(OUT / "difference.tsv", diff)

# ---- agreement: does graphlet similarity rank pairs like TM-score? (all pairs)
agree = [{"method": name, "K": K if name.startswith("NormOrdered") else "",
          "spearman_rho": round(float(spearmanr(tm[i0, j0], 1 - dist[name][i0, j0]).statistic), 4),
          "n_pairs": len(i0)}
         for name in ["Existing-all", "NormGraphlet-3-4", "NormOrderedGraphlet-3-4"]]
write(OUT / "agreement.tsv", agree)

# ---- runtime
n_all = len(read_tsv("metadata/domains.tsv"))
per_pair = float(np.mean(secs))
write(OUT / "runtime.tsv", [{
    "pairs": len(secs), "tmalign_cpu_hours": round(sum(secs) / 3600, 3),
    "seconds_per_pair": round(per_pair, 4), "all_domains": n_all,
    "all_pairs": n_all * (n_all - 1) // 2,
    "tmalign_cpu_hours_all_pairs": round(per_pair * n_all * (n_all - 1) / 2 / 3600, 1)}])

# ---- summary
print(f"{n} domains, {len(i0):,} pairs; TM-score normalised by the {tcfg['normalise']} domain; "
      f"ordered graphlets at K = {K}; {B} bootstraps over domains")
for level in LEVELS:
    lv = [r for r in rows if r["level"] == level]
    print(f"\n{level}  (random AUPR = {lv[0]['random_aupr']})")
    for r in lv:
        ci = f"  [{r['aupr_lo']:.3f}-{r['aupr_hi']:.3f}]" if "aupr_lo" in r else ""
        print(f"  {r['method']:<26} AUPR {r['aupr']:.3f}{ci}  AUROC {r['auroc']:.3f}")
print("\ngraphlets minus TM-align (AUPR, 95% CI):")
for r in diff:
    print(f"  {r['level']:<16} {r['aupr_difference']:+.3f} [{r['lo']:+.3f}, {r['hi']:+.3f}]")
print("\nSpearman rho, TM-score vs graphlet similarity (all pairs):")
for a in agree:
    print(f"  {a['method']:<26} {a['spearman_rho']:.3f}")
