"""Disorder extension, step 3: do residue graphlet features recognise disorder beyond degree?

Run from the project folder:  pixi run extension-analysis   (Snakemake rule: extension_analysis)
Reads:  metadata/idp_proteins.tsv, data/processed/extension/<acc>.tsv (extension_residues.py)
Writes: results/extension/
  predictors.tsv     AUROC / AUPR / F-max of each disorder predictor vs DisProt, with 95% CIs
  differences.tsv    paired differences (with GDV minus without), with 95% CIs
  cond_folded.tsv    how disordered each predictor rates ordered / conditionally folded /
                     low-pLDDT disordered residues (median percentile)
  coefficients.tsv   standardised logistic-regression weights of the degree + GDV model
  degree_control.tsv AUROC of graphlet shape among residues with the same degree (95% CIs)
  degree_profiles.tsv  orbit proportions, disordered minus ordered, at each degree
  fig_ext_predictors.png, fig_ext_cond_folded.png, fig_ext_degree_control.png (journal style,
                     scripts/figstyle.py)

Design (CAID-style evaluation; Necci et al. 2021):
  reference   DisProt disordered residues = positive, all other residues = negative
  predictors  FoldIndex (sequence only; Prilusky et al. 2005), 1 - pLDDT (AlphaFold-disorder;
              Piovesan et al. 2022) and degree (contact count) are used directly as scores;
              degree + GDV and pLDDT + GDV are logistic regressions (Newaz et al. 2020) on
              residue node orbits (graphlet degree vectors; Milenković & Pržulj 2008).
  window      network features are log(1 + count), averaged over a window centred on each
              residue (AlphaFold-disorder smooths RSA over 25 residues; applying the same
              window to network features is our choice).
  validation  cross-validation with whole proteins held out (GroupKFold), so no protein is in
              both the training and the test set. Paired comparisons (with vs without GDV) put
              both sides through the same cross-validated logistic regression.
  metrics     AUROC, AUPR and F-max (CAID) over all residues; 95% CIs from bootstrapping
              proteins.
  degree      (planned degree control) graphlet *shape* = each residue's orbit counts divided by
  control     their total (count / total, as the Norm feature sets of the core analysis); a
              cross-validated logistic regression on shape is evaluated only among residues
              with the same degree, where contact count cannot help. Degrees with fewer than
              extension.degree_bin_min residues (or < 50 of either class) are skipped (own choice).
"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yaml
from scipy.stats import rankdata
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, precision_recall_curve, roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from matplotlib.patches import Patch

import sys
sys.path.insert(0, str(Path(__file__).parent))
from figstyle import (BLUE, DARKGREY, GREY, LIGHTBLUE, LIGHTGREY, bars,  # noqa: E402
                      bottom_legend, letter, random_handle, random_line, save, setup)

full = yaml.safe_load(open("config/config.yaml"))
cfg = full["extension"]
HI, LO, WIN = cfg["plddt_ordered"], cfg["plddt_disordered"], cfg["window"]
rng = np.random.default_rng(full["seed"])
IN, OUT = Path("data/processed/extension"), Path("results/extension")
OUT.mkdir(parents=True, exist_ok=True)
ORB = [f"o{i}" for i in range(1, 15)]          # o0 = degree, kept separately
# ORCA node orbits of 2-4-node graphlets (Pržulj 2007 numbering)
ORBIT_NAME = ["edge (degree)", "3-path end", "3-path middle", "triangle", "4-path end",
              "4-path middle", "star leaf", "star centre", "4-cycle", "paw tail",
              "paw triangle", "paw centre", "diamond side", "diamond hub", "4-clique"]


def window_mean(x, w):
    """Mean over a window of w residues centred on each residue (clipped at the ends)."""
    c = np.concatenate([np.zeros((1,) + x.shape[1:]), np.cumsum(x, axis=0)])
    n, h = len(x), w // 2
    lo, hi = np.clip(np.arange(n) - h, 0, n), np.clip(np.arange(n) + h + 1, 0, n)
    return (c[hi] - c[lo]) / (hi - lo).reshape(-1, *([1] * (x.ndim - 1)))


# ---- residues of all proteins
acc = [p["acc"] for p in csv.DictReader(open("metadata/idp_proteins.tsv"), delimiter="\t")]
cols = {k: [] for k in ["protein", "y", "plddt", "foldindex", "degree", "gdv", "raw"]}
for g, a in enumerate(acc):
    rows = list(csv.DictReader(open(IN / f"{a}.tsv"), delimiter="\t"))
    deg = np.log1p(np.array([float(r["degree"]) for r in rows]))
    gdv = np.log1p(np.array([[float(r[o]) for o in ORB] for r in rows]))
    cols["protein"].append(np.full(len(rows), g))
    cols["y"].append(np.array([int(r["disprot"]) for r in rows]))
    cols["plddt"].append(np.array([float(r["plddt"]) for r in rows]))
    cols["foldindex"].append(np.array([float(r["foldindex"]) for r in rows]))
    cols["degree"].append(window_mean(deg, WIN))
    cols["gdv"].append(window_mean(gdv, WIN))
    cols["raw"].append(np.array([[float(r[f"o{i}"]) for i in range(15)] for r in rows]))
d = {k: np.concatenate(v) for k, v in cols.items()}
y, groups = d["y"], d["protein"]
print(f"{len(acc)} proteins, {len(y):,} residues, {y.mean():.1%} DisProt-disordered; "
      f"window {WIN}, {cfg['cv_folds']}-fold CV by protein, {cfg['bootstrap']} bootstraps")


def cv_scores(X):
    """Out-of-fold P(disordered) from logistic regression, whole proteins held out."""
    p = np.zeros(len(y))
    for tr, te in GroupKFold(n_splits=cfg["cv_folds"]).split(X, y, groups):
        m = make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000))
        p[te] = m.fit(X[tr], y[tr]).predict_proba(X[te])[:, 1]
    return p


# higher score = more disordered
deg1 = d["degree"].reshape(-1, 1)
pl1 = d["plddt"].reshape(-1, 1)
scores = {                                     # published predictors, used as they are
    "FoldIndex": -d["foldindex"],
    "1 - pLDDT": -d["plddt"],
    "Degree": -d["degree"],
    # logistic regressions (cross-validated); the GDV-only model shows what graphlets
    # recover without being given the contact count
    "GDV only": cv_scores(d["gdv"]),
    "Degree + GDV": cv_scores(np.hstack([deg1, d["gdv"]])),
    "pLDDT + GDV": cv_scores(np.hstack([pl1, deg1, d["gdv"]])),
}
# For the paired comparisons, the baselines go through the same cross-validated logistic
# regression, so both sides are pooled across folds in the same way (like with like).
models = {"Degree (model)": cv_scores(deg1), "pLDDT + degree (model)": cv_scores(np.hstack([pl1, deg1]))}


def fmax(t, s):
    p, r, _ = precision_recall_curve(t, s)
    f = np.divide(2 * p * r, p + r, out=np.zeros_like(p), where=(p + r) > 0)
    return float(f.max())


def metrics(t, s):
    return roc_auc_score(t, s), average_precision_score(t, s), fmax(t, s)


# ---- bootstrap over proteins (same resamples for every predictor, so differences are paired)
by_prot = [np.where(groups == g)[0] for g in range(len(acc))]
allsc = {**scores, **models}
boot = {k: [] for k in allsc}
for _ in range(cfg["bootstrap"]):
    idx = np.concatenate([by_prot[g] for g in rng.integers(0, len(acc), len(acc))])
    for k, s in allsc.items():
        boot[k].append(metrics(y[idx], s[idx]))
boot = {k: np.array(v) for k, v in boot.items()}
NAMES = ["auroc", "aupr", "fmax"]

rows = []
for k, s in scores.items():
    m = metrics(y, s)
    row = {"predictor": k}
    for i, n in enumerate(NAMES):
        lo, hi = np.percentile(boot[k][:, i], [2.5, 97.5])
        row.update({n: round(m[i], 4), f"{n}_lo": round(lo, 4), f"{n}_hi": round(hi, 4)})
    rows.append(row)
rows.append({"predictor": "random", "auroc": 0.5, "aupr": round(y.mean(), 4)})
diffs = []
for a, b in [("Degree + GDV", "Degree (model)"), ("pLDDT + GDV", "pLDDT + degree (model)")]:
    for i, n in enumerate(NAMES):
        delta = boot[a][:, i] - boot[b][:, i]
        diffs.append({"comparison": f"{a} minus {b}", "metric": n,
                      "difference": round(metrics(y, allsc[a])[i] - metrics(y, allsc[b])[i], 4),
                      "lo": round(np.percentile(delta, 2.5), 4),
                      "hi": round(np.percentile(delta, 97.5), 4)})

# ---- conditionally folded residues (Alderson et al. 2023): where does each predictor put them?
groups3 = {"ordered (not DisProt, pLDDT > 70)": (y == 0) & (d["plddt"] > HI),
           f"conditionally folded (DisProt, pLDDT ≥ {HI})": (y == 1) & (d["plddt"] >= HI),
           f"disordered, low pLDDT (DisProt, pLDDT < {LO})": (y == 1) & (d["plddt"] < LO)}
pct = {k: (rankdata(s) - 1) / (len(s) - 1) for k, s in scores.items()}   # 0 = most ordered
cf = [{"predictor": k, "group": gname, "n": int(mask.sum()),
       "median_percentile": round(float(np.median(pct[k][mask])), 3)}
      for k in scores for gname, mask in groups3.items()]

# ---- which orbits carry the signal (degree + GDV model fitted on all residues)
model = make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000))
model.fit(np.hstack([deg1, d["gdv"]]), y)
coef = [{"feature": f, "weight": round(float(w), 4)}
        for f, w in zip(["degree"] + ORB, model[-1].coef_[0])]


# ---- degree control: graphlet shape among residues with the same degree
raw = d["raw"]
shape = raw / np.maximum(raw.sum(axis=1, keepdims=True), 1)   # orbit proportions
shape_score = cv_scores(shape)
rdeg = raw[:, 0].astype(int)
bins = [k for k in np.unique(rdeg) if (rdeg == k).sum() >= cfg["degree_bin_min"]
        and ((rdeg == k) & (y == 1)).sum() >= 50 and ((rdeg == k) & (y == 0)).sum() >= 50]
dc_boot = {k: [] for k in bins}
for _ in range(cfg["bootstrap"]):
    idx = np.concatenate([by_prot[g] for g in rng.integers(0, len(acc), len(acc))])
    for k in bins:
        m = idx[rdeg[idx] == k]
        if 0 < y[m].sum() < len(m):
            dc_boot[k].append(roc_auc_score(y[m], shape_score[m]))
dc, prof = [], []
for k in bins:
    m = rdeg == k
    lo, hi = np.percentile(dc_boot[k], [2.5, 97.5])
    dc.append({"degree": int(k), "residues": int(m.sum()), "frac_disordered": round(y[m].mean(), 3),
               "auroc_shape": round(roc_auc_score(y[m], shape_score[m]), 4),
               "auroc_lo": round(lo, 4), "auroc_hi": round(hi, 4)})
    diff = shape[m & (y == 1)].mean(axis=0) - shape[m & (y == 0)].mean(axis=0)
    prof.append({"degree": int(k), **{f"o{i}": round(100 * v, 2) for i, v in enumerate(diff)}})


def write(name, data):
    keys = list(dict.fromkeys(k for r in data for k in r))
    with open(OUT / name, "w", newline="") as f:
        w = csv.DictWriter(f, keys, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader(); w.writerows(data)


write("predictors.tsv", rows)
write("differences.tsv", diffs)
write("cond_folded.tsv", cf)
write("coefficients.tsv", coef)
write("degree_control.tsv", dc)
write("degree_profiles.tsv", prof)

# ---- figures (journal style: scripts/figstyle.py)
setup(font_size=9)
EXT_COLOR = {"FoldIndex": LIGHTGREY, "1 - pLDDT": GREY, "Degree": LIGHTBLUE,
             "GDV only": "#6baed6", "Degree + GDV": BLUE, "pLDDT + GDV": DARKGREY}
EXT_LABEL = {"FoldIndex": "FoldIndex (sequence)", "1 - pLDDT": "1 − pLDDT (AlphaFold)",
             "Degree": "Degree (contacts)", "GDV only": "Graphlets only",
             "Degree + GDV": "Degree + graphlets", "pLDDT + GDV": "pLDDT + graphlets"}
pr = [r for r in rows if r["predictor"] != "random"]
fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.6))
for ax, n, L, ylab in zip(axes, ["auroc", "aupr"], "ab", ["AUROC (95% CI)", "AUPR (95% CI)"]):
    bars(ax, [r[n] for r in pr], [EXT_COLOR[r["predictor"]] for r in pr], None,
         [r[f"{n}_lo"] for r in pr], [r[f"{n}_hi"] for r in pr])
    random_line(ax, 0.5 if n == "auroc" else float(y.mean()))
    ax.set_ylim(0.4 if n == "auroc" else 0.3, 0.9)
    ax.set_ylabel(ylab)
    letter(ax, L, x=-0.2)
axes[0].set_title("Discrimination")
axes[1].set_title("Precision–recall")
fig.tight_layout(w_pad=2)
bottom_legend(fig, [Patch(facecolor=EXT_COLOR[k], edgecolor="black", linewidth=0.6,
                          label=EXT_LABEL[k]) for k in EXT_COLOR] + [random_handle("random")],
              ncol=4)
save(fig, OUT / "fig_ext_predictors.png")

fig, ax = plt.subplots(figsize=(6.6, 2.6))
gcol = [LIGHTGREY, BLUE, DARKGREY]
width = 0.24
for j, (gname, mask) in enumerate(groups3.items()):
    pos = [i + (j - 1) * width for i in range(len(scores))]
    bp = ax.boxplot([pct[k][mask] for k in scores], positions=pos, widths=width * 0.8,
                    showfliers=False, patch_artist=True,
                    medianprops={"color": "white" if j else "black", "linewidth": 1},
                    boxprops={"linewidth": 0.6}, whiskerprops={"linewidth": 0.6},
                    capprops={"linewidth": 0.6})
    for box in bp["boxes"]:
        box.set(facecolor=gcol[j], edgecolor="black")
ax.set_xticks(range(len(scores)), [EXT_LABEL[k].replace(" (", "\n(") for k in scores])
ax.tick_params(axis="x", labelsize=7)
ax.set_ylabel("Predicted disorder\n(percentile)")
ax.set_ylim(0, 1)
fig.tight_layout()
bottom_legend(fig, [Patch(facecolor=c, edgecolor="black", linewidth=0.6,
                          label=f"{g} (n = {int(m.sum()):,})")
                    for c, (g, m) in zip(gcol, groups3.items())], ncol=1, y=-0.0)
save(fig, OUT / "fig_ext_cond_folded.png")

fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 2.8), gridspec_kw={"width_ratios": [1, 1.35]})
lo = [r["auroc_lo"] for r in dc]
bars(a1, [r["auroc_shape"] for r in dc], [BLUE if l > 0.5 else LIGHTGREY for l in lo],
     [str(r["degree"]) for r in dc], lo, [r["auroc_hi"] for r in dc])
random_line(a1, 0.5)
a1.set_ylim(0.3, 0.9)
a1.set_xlabel("Number of contacts (degree)")
a1.set_ylabel("AUROC of graphlet shape\n(95% CI)")
a1.set_title("Disordered vs ordered at equal degree")
letter(a1, "a", x=-0.24)
M = np.array([[r[f"o{i}"] for i in range(1, 15)] for r in prof])
lim = np.abs(M).max()
im = a2.imshow(M, cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
a2.set_yticks(range(len(prof)), [str(r["degree"]) for r in prof])
a2.set_ylabel("Degree")
a2.set_xticks(range(14), ORBIT_NAME[1:], rotation=50, ha="right", fontsize=7)
a2.tick_params(axis="y", labelsize=7)
for side in a2.spines.values():
    side.set_visible(True)
cb = fig.colorbar(im, ax=a2, fraction=0.04, pad=0.02)
cb.set_label("Disordered − ordered\n(percentage points)", fontsize=7)
cb.ax.tick_params(labelsize=7)
a2.set_title("Orbit proportions")
letter(a2, "b", x=-0.16)
fig.tight_layout(w_pad=1.5)
save(fig, OUT / "fig_ext_degree_control.png")

# ---- summary
print(f"\n{'predictor':<16}{'AUROC':>16}{'AUPR':>16}{'F-max':>8}   (random AUPR {y.mean():.3f})")
for r in rows[:-1]:
    print(f"{r['predictor']:<16}{r['auroc']:>7.3f} [{r['auroc_lo']:.3f}-{r['auroc_hi']:.3f}]"
          f"{r['aupr']:>7.3f} [{r['aupr_lo']:.3f}-{r['aupr_hi']:.3f}]{r['fmax']:>8.3f}")
print("\nadded by graphlets (95% CI):")
for r in diffs:
    print(f"  {r['comparison']:<44}{r['metric']:<7}{r['difference']:+.3f}  [{r['lo']:+.3f}, {r['hi']:+.3f}]")
print("\ndegree control: AUROC of graphlet shape among residues with the same degree")
for r in dc:
    print(f"  degree {r['degree']:>2}: {r['residues']:>6,} residues, {r['frac_disordered']:.0%} disordered, "
          f"AUROC {r['auroc_shape']:.3f} [{r['auroc_lo']:.3f}-{r['auroc_hi']:.3f}]")
print("\nmedian predicted-disorder percentile:")
for k in scores:
    print(f"  {k:<14}" + "  ".join(f"{r['median_percentile']:.2f}" for r in cf if r["predictor"] == k)
          + "   (ordered / conditionally folded / low-pLDDT disordered)")
