"""Sensitivity of the structural comparison to protein length (brief: "test sensitivity
to protein length").

Run from the project folder:  pixi run length-sensitivity
Reads:  results/evaluation/results.tsv (to pick each feature set's best K per level),
        metadata/domains.tsv, results/networks/network_summary.tsv (node counts),
        data/processed/{graphlets,ordered_graphlets,network_measures}/<domain>.tsv
Writes: results/evaluation/length_sensitivity.tsv
For the main set (all domains, main cutoff, main PCA setting), per CATH level:
  1. length-only baseline: distance = |n_i - n_j| (number of residues/nodes). If this alone
     scores well, length differences could be driving the graphlet results.
  2. Spearman correlation between each feature set's distance and |n_i - n_j|.
  3. AUPR/AUROC on length-matched pairs only (|n_i - n_j| <= evaluation.length_match),
     where length cannot help. Same idea as GRAFENE's equal-size PSN sets (Faisal et al.
     2017), applied as a pair filter because our data set is smaller.
"""
import csv
from pathlib import Path

import numpy as np
import yaml
from scipy.stats import spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score

from evaluation_lib import level_targets, load_features, pca_distance, read_tsv

cfg = yaml.safe_load(open("config/config.yaml"))
ev = cfg["evaluation"]
MAIN = cfg["network"]["cutoff"]
SCALE = (ev["pca_scale"] if isinstance(ev["pca_scale"], list) else [ev["pca_scale"]])[0]
MATCH = ev["length_match"]
OUT = Path("results/evaluation")

meta = read_tsv("metadata/domains.tsv")
domains = [m["domain"] for m in meta]
nodes = {r["domain"]: int(r["nodes"]) for r in read_tsv("results/networks/network_summary.tsv")
         if float(r["cutoff"]) == MAIN}
n = np.array([nodes[d] for d in domains], dtype=float)
iu = np.triu_indices(len(domains), k=1)
dlen = np.abs(n[:, None] - n[None, :])[iu]
matched = dlen <= MATCH
targets = level_targets(meta, iu)          # level -> (y, keep-mask)

feat = load_features(domains, cutoffs=[MAIN])
best = {}                                  # (feature_set, level) -> best K at main setting
for r in read_tsv(OUT / "results.tsv"):
    if r["dataset"] == "main" and r["pca_scale"] == str(SCALE) and r["K"] != "":
        key = (r["feature_set"], r["level"])
        if key not in best or float(r["aupr"]) > best[key][1]:
            best[key] = (int(r["K"]), float(r["aupr"]))


def scores(t, s):
    return average_precision_score(t, s), roc_auc_score(t, s)


rows = []
for level, (y, keep) in targets.items():
    base = keep.copy()
    # 1. length-only baseline (all pairs of this level)
    a, b = scores(y[base], -dlen[base])
    rows.append({"level": level, "feature_set": "length only", "K": "",
                 "aupr_all": round(a, 4), "auroc_all": round(b, 4),
                 "aupr_matched": "", "auroc_matched": "", "spearman_vs_dlen": "",
                 "random_all": round(y[base].mean(), 4),
                 "random_matched": round(y[base & matched].mean(), 4),
                 "n_matched_pairs": int((base & matched).sum())})
    for name in ["Existing-all", "Graphlet-3-4", "NormGraphlet-3-4",
                 "OrderedGraphlet-3-4", "NormOrderedGraphlet-3-4"]:
        K = best[(name, level)][0] if (name, level) in best else None
        D, _, _ = pca_distance(feat[(name, MAIN, K)], SCALE, ev)
        dist = D[iu]
        a, b = scores(y[base], -dist[base])
        am, bm = scores(y[base & matched], -dist[base & matched])
        rho = spearmanr(dist[base], dlen[base]).statistic
        rows.append({"level": level, "feature_set": name, "K": "" if K is None else K,
                     "aupr_all": round(a, 4), "auroc_all": round(b, 4),
                     "aupr_matched": round(am, 4), "auroc_matched": round(bm, 4),
                     "spearman_vs_dlen": round(rho, 3),
                     "random_all": round(y[base].mean(), 4),
                     "random_matched": round(y[base & matched].mean(), 4),
                     "n_matched_pairs": int((base & matched).sum())})

with open(OUT / "length_sensitivity.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerows(rows)

print(f"Length sensitivity: {len(domains)} domains at {MAIN} Å, pca_scale={SCALE}, "
      f"length-matched = |Δn| <= {MATCH} residues")
for level in targets:
    lv = [r for r in rows if r["level"] == level]
    print(f"\n{level}  (random AUPR: all {lv[0]['random_all']}, matched {lv[0]['random_matched']}; "
          f"{lv[0]['n_matched_pairs']} matched pairs)")
    print(f"  {'feature set':<26}{'AUPR all':>10}{'AUPR matched':>14}{'ρ(dist,|Δn|)':>14}")
    for r in lv:
        k = f" K={r['K']}" if r["K"] != "" else ""
        print(f"  {r['feature_set'] + k:<26}{r['aupr_all']:>10}{str(r['aupr_matched']):>14}"
              f"{str(r['spearman_vs_dlen']):>14}")
