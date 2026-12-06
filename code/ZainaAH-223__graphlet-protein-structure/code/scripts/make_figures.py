"""Figures for the report, made only from the result tables (no recomputation).

Run from the project folder:  pixi run make-figures   (Snakemake rule: make_figures)
Reads:  results/evaluation/{results,length_sensitivity}.tsv, results/tmalign/comparison.tsv
Writes: results/figures/
  fig1_feature_sets.png  AUPR of each feature set at class / topology / topology without homology
  fig2_long_range_K.png  AUPR of the ordered graphlet sets vs long-range K
  fig3_cutoff.png        AUPR vs Cα contact cutoff (sweep set: domains passing at every cutoff)
  fig4_length.png        length sensitivity: correlation with |Δ length|; length-matched pairs
  fig5_tmalign.png       graphlets vs TM-align on the same subset of pairs (95% CIs)
Main PCA setting (first value of evaluation.pca_scale); ordered sets at the fixed long-range K
(evaluation.main_K) except in fig 2, which shows every K, and fig 4, which uses each set's
best K from length_sensitivity.py. Style: scripts/figstyle.py.
"""
import csv
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import yaml

sys.path.insert(0, str(Path(__file__).parent))
from figstyle import (BLACK, BLUE, FEATURE_SETS, LEVEL_TITLE, LIGHTBLUE,  # noqa: E402
                      RANDOM_STYLE, SET_COLOR, SET_LABEL, bars, bottom_legend, letter,
                      random_handle, random_line, save, set_handles, setup)
from matplotlib.lines import Line2D  # noqa: E402

cfg = yaml.safe_load(open("config/config.yaml"))
ev = cfg["evaluation"]
MAIN = float(cfg["network"]["cutoff"])
K = ev["main_K"]
SCALE = str((ev["pca_scale"] if isinstance(ev["pca_scale"], list) else [ev["pca_scale"]])[0])
OUT = Path("results/figures")
OUT.mkdir(parents=True, exist_ok=True)
LEVELS = ["class", "fold", "fold_nohomology"]
setup(font_size=9)


def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def k_of(name):
    return str(K) if name.startswith(("Ordered", "NormOrdered")) else ""


rows = read_tsv("results/evaluation/results.tsv")
main = [r for r in rows if r["dataset"] == "main" and float(r["cutoff"]) == MAIN
        and r["pca_scale"] == SCALE]
sweep = [r for r in rows if r["dataset"] == "sweep" and r["pca_scale"] == SCALE]


def value(table, level, name, cutoff=None):
    return next(float(r["aupr"]) for r in table if r["level"] == level and r["feature_set"] == name
                and r["K"] == k_of(name) and (cutoff is None or float(r["cutoff"]) == cutoff))


def random_of(table, level):
    return float(next(r["random_aupr"] for r in table if r["level"] == level))


# ---- Fig 1: feature sets
fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.7))
for ax, level, L in zip(axes, LEVELS, "abc"):
    bars(ax, [value(main, level, n) for n in FEATURE_SETS], [SET_COLOR[n] for n in FEATURE_SETS])
    random_line(ax, random_of(main, level))
    ax.set_title(LEVEL_TITLE[level])
    letter(ax, L, x=-0.22)
axes[0].set_ylabel("AUPR")
fig.tight_layout(w_pad=1.2)
bottom_legend(fig, set_handles(FEATURE_SETS) + [random_handle("random")])
save(fig, OUT / "fig1_feature_sets.png")

# ---- Fig 2: long-range K
fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.4))
for ax, level, L in zip(axes, LEVELS, "abc"):
    for name, col in [("OrderedGraphlet-3-4", LIGHTBLUE), ("NormOrderedGraphlet-3-4", BLUE)]:
        pts = sorted((int(r["K"]), float(r["aupr"])) for r in main
                     if r["level"] == level and r["feature_set"] == name)
        ax.plot([p[0] for p in pts], [p[1] for p in pts], color=col, marker="o",
                markeredgecolor=BLACK, markeredgewidth=0.4,
                label=SET_LABEL[name].replace("\n", " "))
    random_line(ax, random_of(main, level))
    ax.axvline(K, color=BLACK, linestyle=":", linewidth=0.7)
    ax.set_ylim(bottom=0)
    ax.set_xlabel("Long-range K")
    ax.set_title(LEVEL_TITLE[level])
    letter(ax, L, x=-0.22)
axes[0].set_ylabel("AUPR")
fig.tight_layout(w_pad=1.2)
bottom_legend(fig, axes[0].get_legend_handles_labels()[0] + [
    random_handle("random"), Line2D([], [], color=BLACK, linestyle=":", linewidth=0.7,
                                    label=f"K = {K} (used throughout)")])
save(fig, OUT / "fig2_long_range_K.png")

# ---- Fig 3: contact cutoff (sweep set)
cutoffs = sorted({float(r["cutoff"]) for r in sweep})
fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.4))
for ax, level, L in zip(axes, LEVELS, "abc"):
    for name in FEATURE_SETS:
        ax.plot(cutoffs, [value(sweep, level, name, c) for c in cutoffs], color=SET_COLOR[name],
                marker="o", markeredgecolor=BLACK, markeredgewidth=0.4,
                label=SET_LABEL[name].replace("\n", " "))
    random_line(ax, random_of(sweep, level))
    ax.axvline(MAIN, color=BLACK, linestyle=":", linewidth=0.7)
    ax.set_ylim(bottom=0)
    ax.set_xlabel("Cα–Cα contact cutoff (Å)")
    ax.set_title(LEVEL_TITLE[level])
    letter(ax, L, x=-0.22)
axes[0].set_ylabel("AUPR")
fig.tight_layout(w_pad=1.2)
bottom_legend(fig, axes[0].get_legend_handles_labels()[0] + [
    random_handle("random"), Line2D([], [], color=BLACK, linestyle=":", linewidth=0.7,
                                    label=f"main cutoff ({MAIN:g} Å)")], ncol=4)
save(fig, OUT / "fig3_cutoff.png")

# ---- Fig 4: protein length (topology level)
MIDGREY_FILL = "#bdbdbd"
ls = {r["feature_set"]: r for r in read_tsv("results/evaluation/length_sensitivity.tsv")
      if r["level"] == "fold"}
fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.7))
bars(a1, [float(ls[n]["spearman_vs_dlen"]) for n in FEATURE_SETS],
     [SET_COLOR[n] for n in FEATURE_SETS])
a1.set_ylim(0, 1)
a1.set_ylabel("Spearman ρ (distance vs\nlength difference)")
a1.set_title("Distance tracks protein size?")
letter(a1, "a", x=-0.2)
x = range(len(FEATURE_SETS))
allx = [float(ls[n]["aupr_all"]) / float(ls[n]["random_all"]) for n in FEATURE_SETS]
matx = [float(ls[n]["aupr_matched"]) / float(ls[n]["random_matched"]) for n in FEATURE_SETS]
a2.bar([i - 0.19 for i in x], allx, width=0.36, color="white", edgecolor=BLACK, linewidth=0.6)
a2.bar([i + 0.19 for i in x], matx, width=0.36, color=[SET_COLOR[n] for n in FEATURE_SETS],
       edgecolor=BLACK, linewidth=0.6)
lo = ls["length only"]
random_line(a2, 1.0)
a2.axhline(float(lo["aupr_all"]) / float(lo["random_all"]), color=BLACK, linestyle="-.",
           linewidth=0.7, zorder=0)
a2.set_xticks([])
a2.set_xlim(-0.6, len(FEATURE_SETS) - 0.4)
a2.set_ylabel("Topology AUPR ÷ random")
a2.set_title("Topology recognition at matched length")
a2.legend(handles=[Line2D([], [], marker="s", linestyle="", markerfacecolor="white",
                          markeredgecolor=BLACK, markersize=7, label="all pairs"),
                   Line2D([], [], marker="s", linestyle="", markerfacecolor=MIDGREY_FILL,
                          markeredgecolor=BLACK, markersize=7,
                          label=f"length-matched (|Δ| ≤ {ev['length_match']} residues)"),
                   Line2D([], [], color=BLACK, linestyle="-.", linewidth=0.7,
                          label="length only")], loc="upper left", fontsize=7)
letter(a2, "b", x=-0.14)
fig.tight_layout(w_pad=1.5)
bottom_legend(fig, set_handles(FEATURE_SETS) + [random_handle("random")])
save(fig, OUT / "fig4_length.png")

# ---- Fig 5: graphlets vs TM-align on the same pairs
cmp_ = {(r["level"], r["method"]): r for r in read_tsv("results/tmalign/comparison.tsv")}
methods = ["Existing-all", "NormOrderedGraphlet-3-4", "TM-align"]
fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.6))
for ax, level, L in zip(axes, LEVELS, "abc"):
    r = [cmp_[(level, m)] for m in methods]
    v = [float(x["aupr"]) for x in r]
    lo = [float(x["aupr_lo"]) if x.get("aupr_lo") else val for x, val in zip(r, v)]
    hi = [float(x["aupr_hi"]) if x.get("aupr_hi") else val for x, val in zip(r, v)]
    bars(ax, v, [SET_COLOR[m] for m in methods], [SET_LABEL[m] for m in methods], lo, hi)
    ax.tick_params(axis="x", labelsize=7.5)
    random_line(ax, float(r[0]["random_aupr"]))
    ax.set_title(LEVEL_TITLE[level])
    letter(ax, L, x=-0.22)
axes[0].set_ylabel("AUPR (95% CI)")
fig.tight_layout(w_pad=1.2)
bottom_legend(fig, [random_handle("random")], y=-0.08)
save(fig, OUT / "fig5_tmalign.png")
print(f"figures -> {OUT}/")
