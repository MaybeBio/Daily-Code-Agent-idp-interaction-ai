"""Publication-grade figure suite, Figures 1-7, tardigrade TDP paper.
Outputs only to figures_expanded/. Matplotlib only, Liberation Sans
(metric-compatible Arial substitute; Arial not installed).
"""
import json, math, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors as mcolors
from matplotlib.patches import Patch
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import squareform
from scipy.stats import gaussian_kde, pearsonr

ROOT = os.path.expanduser("~/workspace/tardigrade-tdp")
EXP = os.path.join(ROOT, "results", "expanded")
OUT = os.path.join(ROOT, "figures_expanded")
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "Liberation Sans", "font.size": 9,
    "axes.titlesize": 11, "axes.titleweight": "bold",
    "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9,
    "axes.spines.top": False, "axes.spines.right": False,
    "savefig.dpi": 300, "figure.dpi": 300,
})
FAM = {"LEAM": "#E69F00", "CAHS": "#56B4E9", "MAHS": "#009E73",
       "SAHS": "#CC79A7", "Dsup": "#D55E00", "Controls": "#7F7F7F"}
GREY = "#555555"

rank = pd.read_csv(os.path.join(ROOT, "results", "ranking_track_a.csv"))
with open(os.path.join(EXP, "analysis_results.json")) as f:
    AR = json.load(f)

def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, name + "." + ext), bbox_inches="tight")
    plt.close(fig)
    print("saved", name)

def despine(ax):
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

def panel_label(ax, letter, x=-0.06, y=1.02):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=12,
            fontweight="bold", va="bottom", ha="right")

# ---------------------------------------------------------------- Fig 1
loo = pd.read_csv(os.path.join(EXP, "loo_sensitivity.csv"))
loos = pd.read_csv(os.path.join(EXP, "loo_summary.csv"))
abl = ["disorder", "neg_plddt", "neg_kd", "cf_helix", "max_idr", "gelation"]
abl_lab = ["disorder", "-pLDDT", "-KD", "CF helix", "max IDR", "gelation"]
rho = dict(zip(loos.dropped_component, loos.spearman_rho_vs_full))

fig, (a1, a2) = plt.subplots(1, 2, figsize=(13.5, 7.2),
                             gridspec_kw={"width_ratios": [1.05, 1]})
r = rank.sort_values("track_a_score", ascending=True)  # rank 21 bottom, 1 top
cols = [FAM[f] for f in r.family]
a1.barh(r.accession, r.track_a_score, color=cols, height=0.72,
        edgecolor="none")
a1.axvline(0, color="black", lw=0.9)
for i, (acc, v) in enumerate(zip(r.accession, r.track_a_score)):
    a1.text(v + (0.05 if v >= 0 else -0.05), i, f"{v:+.2f}",
            va="center", ha="left" if v >= 0 else "right", fontsize=8)
# highlight J7M3T1
j = list(r.accession).index("J7M3T1")
a1.get_yticklabels()[j].set_fontweight("bold")
a1.annotate("J7M3T1: rank 13 without\nmax-IDR term, rank 5 with it",
            xy=(0.47, j), xytext=(0.62, j + 5.5), fontsize=8,
            arrowprops=dict(arrowstyle="->", color="black", lw=0.9),
            ha="left", va="center")
a1.set_xlim(-1.75, 1.75)
a1.set_xlabel("Track A score (mean of 6 z: disorder, -pLDDT, -KD, CF helix, max IDR, gelation)")
a1.set_title("A. Track A ranking, all 21 TDPs", loc="left")
a1.tick_params(axis="y", labelsize=8.5)
a1.legend(handles=[Patch(color=FAM[k], label=k) for k in
                   ["LEAM", "CAHS", "MAHS", "SAHS", "Dsup"]],
          fontsize=8, loc="lower right", frameon=False, ncols=3,
          handlelength=1.1, columnspacing=0.8)
despine(a1)

piv = loo.pivot(index="accession", columns="dropped_component",
                values="loo_rank")[abl]
full_rank = dict(zip(rank.accession, rank["rank"]))
top5 = list(rank.sort_values("rank").accession[:5])
for acc in piv.index:
    lw = 1.8 if acc in top5 or acc == "P0DOW4" else 0.7
    al = 0.95 if acc in top5 or acc == "P0DOW4" else 0.28
    c = FAM[rank.set_index("accession").loc[acc, "family"]] \
        if acc in top5 or acc == "P0DOW4" else "#BBBBBB"
    a2.plot(range(6), piv.loc[acc], color=c, lw=lw, alpha=al,
            marker="o" if acc in top5 or acc == "P0DOW4" else None,
            markersize=3.5)
    if acc in top5:
        a2.annotate(acc, (5, piv.loc[acc].iloc[-1]),
                    fontsize=7.5, va="center", ha="left", xytext=(4, 0),
                    textcoords="offset points", color=c, fontweight="bold")
    if acc == "P0DOW4":
        a2.annotate("P0DOW4", (0, piv.loc["P0DOW4"].iloc[0]),
                    fontsize=7.5, va="center", ha="right", xytext=(-4, 0),
                    textcoords="offset points", color=FAM["Dsup"],
                    fontweight="bold")
a2.set_xlim(-0.3, 6.6)
a2.set_xticks(range(6))
a2.set_xticklabels([f"{l}\nρ={rho[a]:.3f}" for l, a in zip(abl_lab, abl)],
                   fontsize=8)
a2.set_ylabel("Rank after dropping component")
a2.set_ylim(22, 0.4)
a2.set_yticks([1, 5, 10, 15, 21])
a2.set_title("B. Leave-one-out rank trajectories", loc="left")
a2.text(0.02, 0.03, "A0A0E4AVP3 keeps rank 1 in every ablation.\n"
        "Spearman ρ vs full ranking 0.926–0.987.",
        transform=a2.transAxes, fontsize=8, va="bottom", ha="left")
despine(a2)
fig.suptitle("Track A Glass-Forming Ranking and Component Leave-One-Out "
             "Sensitivity Across 21 TDPs", fontsize=12, fontweight="bold",
             y=1.01)
fig.tight_layout()
save(fig, "fig1_track_a_loo")

# ---------------------------------------------------------------- Fig 2
def read_ca(acc):
    xyz, pl = [], []
    with open(os.path.join(ROOT, "data", "pdb",
                           f"AF-{acc}-F1-model_v6.pdb")) as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                xyz.append([float(line[30:38]), float(line[38:46]),
                            float(line[46:54])])
                pl.append(float(line[60:66]))
    return np.array(xyz), np.array(pl)

cmap = plt.cm.RdYlBu  # low pLDDT red, high pLDDT blue
norm = mcolors.Normalize(0, 100)
fig = plt.figure(figsize=(13.5, 8.0))
gs = fig.add_gridspec(2, 3, height_ratios=[1.25, 1],
                      hspace=0.45, wspace=0.25)
specs = [("A0A0E4AVP3", "LEAM, extended, disordered"),
         ("P0CU43", "CAHS, central helix residues 83–192"),
         ("P0CU39", "SAHS, compact folded core")]
for k, (acc, note) in enumerate(specs):
    ax = fig.add_subplot(gs[0, k], projection="3d")
    xyz, pl = read_ca(acc)
    full_mean = rank.set_index("accession").loc[acc, "plddt_mean"]
    for i in range(len(xyz) - 1):
        ax.plot(xyz[i:i + 2, 0], xyz[i:i + 2, 1], xyz[i:i + 2, 2],
                color=cmap(norm(pl[i])), lw=1.4)
    ax.scatter(*xyz[0], color="black", s=22, zorder=5)
    ax.scatter(*xyz[-1], color="white", s=22, edgecolors="black",
               linewidths=0.8, zorder=5)
    ax.text(*xyz[0], " N", fontsize=8, fontweight="bold")
    coff = np.array([-18.0, 8.0, 0.0]) if acc == "P0CU39" else np.array([0.0, 0.0, 0.0])
    ax.text(*(xyz[-1] + coff), " C", fontsize=8, fontweight="bold")
    ax.set_title(f"{acc}\nmean pLDDT {full_mean:.1f} — {note}",
                 fontsize=10)
    ax.set_axis_off()
    ax.set_box_aspect((1, 1, 1))
    for d, setter in enumerate((ax.set_xlim, ax.set_ylim, ax.set_zlim)):
        lo, hi = xyz[:, d].min(), xyz[:, d].max()
        pad = 0.08 * (hi - lo if hi > lo else 1.0)
        setter(lo - pad, hi + pad)
cax = fig.add_axes([0.35, 0.56, 0.3, 0.015])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax,
                  orientation="horizontal")
cb.set_label("pLDDT (0 low confidence, 100 high confidence)", fontsize=9)
cb.ax.tick_params(labelsize=8)

def contact_map(ax, acc, letter):
    xyz, _ = read_ca(acc)
    d = np.sqrt(((xyz[:, None, :] - xyz[None, :, :]) ** 2).sum(-1))
    cm = (d < 12).astype(float)
    np.fill_diagonal(cm, 0)
    ax.imshow(cm, cmap="Greys", origin="lower", aspect="auto",
              interpolation="nearest")
    n = len(xyz)
    ax.set_xlim(0, n); ax.set_ylim(0, n)
    ax.set_xlabel("Residue")
    ax.set_ylabel("Residue")
    ax.set_title(f"{letter}. {acc} — CA contacts <12 Å (n={n} residues)",
                 loc="left", fontsize=10)
    despine(ax)
contact_map(fig.add_subplot(gs[1, 0]), "A0A0E4AVP3", "D")
contact_map(fig.add_subplot(gs[1, 1]), "P0CU39", "E")
ax = fig.add_subplot(gs[1, 2]); ax.axis("off")
ax.text(0.05, 0.92,
        "Reading the panels\n\n"
        "A0A0E4AVP3 (LEAM) is extended with almost\n"
        "no residue contacts away from the diagonal:\n"
        "a disordered chain with no folded core.\n\n"
        "P0CU39 (SAHS) shows dense off-diagonal\n"
        "contacts: a compact folded core, consistent\n"
        "with mean pLDDT 89.5.\n\n"
        "P0CU43 (CAHS) sits between the two: a\n"
        "central high-confidence helix (residues\n"
        "83–192, pLDDT >70) flanked by low-\n"
        "confidence termini.",
        fontsize=9, va="top", ha="left", transform=ax.transAxes)
fig.suptitle("AlphaFold Structural Regimes and Residue Contact Maps "
             "Across Functional TDP Families", fontsize=12,
             fontweight="bold", y=0.99)
fig.tight_layout(rect=[0, 0, 1, 0.96])
save(fig, "fig2_structures_contacts")

# ---------------------------------------------------------------- Fig 3
rms = pd.read_csv(os.path.join(EXP, "rmsd_matrix.csv"), index_col=0)
leaf = list(pd.read_csv(os.path.join(EXP, "rmsd_leaf_order.csv").accession) \
    if False else pd.read_csv(os.path.join(EXP, "rmsd_leaf_order.csv"))["accession"])
uv = pd.read_csv(os.path.join(EXP, "u versatility.csv")) if False else \
    pd.read_csv(os.path.join(EXP, "uversky_sasa.csv"))
fam_of = dict(zip(rank.accession, rank.family))
Z = linkage(squareform(rms.values, checks=False), method="average")
fig = plt.figure(figsize=(13.5, 6.8))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 4.2], width_ratios=[1.15, 1],
                      hspace=0.08, wspace=0.28)
axd = fig.add_subplot(gs[0, 0])
dendrogram(Z, labels=list(rms.index), ax=axd, no_labels=True,
           color_threshold=0, above_threshold_color="black", link_color_func=lambda k: "black")
axd.set_axis_off()
axd.set_title("A. Aligned-core RMSD (Å), dendrogram order", loc="left", pad=4)
axh = fig.add_subplot(gs[1, 0])
M = rms.loc[leaf, leaf].values
im = axh.imshow(M, cmap="YlOrRd", vmin=0, vmax=80, aspect="auto")
axh.set_xticks(range(21)); axh.set_yticks(range(21))
axh.set_xticklabels([])  # columns repeat the row labels; kept off so the
axh.set_yticklabels(leaf, fontsize=7.5)  # caption below cannot collide
for i, acc in enumerate(leaf):
    axh.add_patch(plt.Rectangle((-0.9, i - 0.5), 0.7, 1,
                                color=FAM[fam_of[acc]], clip_on=False))
    axh.add_patch(plt.Rectangle((i - 0.5, 21 - 0.1), 1, 0.7,
                                color=FAM[fam_of[acc]], clip_on=False))
cb = fig.colorbar(im, ax=axh, shrink=0.85, pad=0.02)
cb.set_label("RMSD (Å)", fontsize=9); cb.ax.tick_params(labelsize=8)
axh.tick_params(length=0)
fig.text(0.01, 0.035,
         "Range 4.60–75.64 Å, median 47.98 Å; within-family mean 25.36 Å, "
         "between-family 52.54 Å.\nLong disordered tails inflate RMSD; it "
         "measures overall similarity, not domain similarity.",
         fontsize=8, va="bottom", ha="left")

axb = fig.add_subplot(gs[0:2, 1])
x = uv.kd_norm; y = uv.ncpr_abs
xs = np.linspace(x.min() - 0.02, x.max() + 0.02, 100)
axb.plot(xs, 2.785 * xs - 1.151, color="black", lw=1.2, ls="--",
         label="Uversky boundary: |charge| = 2.785·hydropathy − 1.151")
for fam in ["LEAM", "CAHS", "MAHS", "SAHS", "Dsup"]:
    s = uv[uv.family == fam]
    axb.scatter(s.kd_norm, s.ncpr_abs, c=FAM[fam], s=55, label=fam,
                edgecolors="white", linewidths=0.6, zorder=3)
for _, r_ in uv.iterrows():
    if r_.accession in ("A0A0E4AVP3", "P0CU40", "P0CU39", "P0DOW4"):
        axb.annotate(r_.accession, (r_.kd_norm, r_.ncpr_abs),
                     fontsize=7.5, xytext=(4, 4), textcoords="offset points")
axb.set_xlabel("Normalised Kyte–Doolittle hydropathy (KD + 4.5) / 9")
axb.set_ylabel("Mean net charge  |R+K−D−E| / N")
axb.set_title("B. Uversky charge–hydropathy plot", loc="left")
axb.text(0.03, 0.42, "Disordered side\n(n = 15)", transform=axb.transAxes,
         fontsize=9, ha="left", va="center", color=GREY)
axb.text(0.97, 0.93, "Folded side\n(n = 6)", transform=axb.transAxes,
         fontsize=9, ha="right", va="top", color=GREY)
axb.legend(fontsize=8, loc="upper left", frameon=False)
axb.set_xlim(0.35, 0.49); axb.set_ylim(-0.005, 0.062)
despine(axb)
fig.suptitle("Structural Clustering and Charge–Hydropathy Phase "
             "Distribution of Tardigrade Stress Proteins", fontsize=12,
             fontweight="bold", y=1.0)
fig.tight_layout(rect=[0, 0.11, 1, 0.96])
save(fig, "fig3_rmsd_uversky")

# ---------------------------------------------------------------- Fig 4
import sys
sys.path.insert(0, os.path.join(ROOT, "src"))
from scoring import DISP
tdp = pd.read_csv(os.path.join(ROOT, "data", "tdp_proteins.csv"))
iup = pd.read_csv(os.path.join(ROOT, "data", "processed", "iupred3_per_residue.csv"))
pld = pd.read_csv(os.path.join(ROOT, "data", "processed", "plddt_per_residue.csv"))
seq_of = dict(zip(tdp.accession, tdp.sequence))
order = list(rank.sort_values("rank").accession)
maxlen = max(len(seq_of[a]) for a in order)
prof = np.full((21, maxlen), np.nan)
for i, acc in enumerate(order):
    p = np.array([DISP[a] for a in seq_of[acc]])
    sm = np.array([p[max(0, j - 4):min(len(p), j + 5)].mean()
                   for j in range(len(p))])
    prof[i, :len(sm)] = sm

fig = plt.figure(figsize=(13.5, 9.5))
gs = fig.add_gridspec(3, 1, height_ratios=[1.15, 1, 1.25], hspace=0.55)
axA = fig.add_subplot(gs[0])
im = axA.imshow(prof, cmap="YlOrRd", vmin=0.2, vmax=1.0, aspect="auto",
                interpolation="nearest")
axA.set_yticks(range(21)); axA.set_yticklabels(order, fontsize=8)
axA.set_xlabel("Residue position")
axA.set_ylabel("Protein (Track A rank order)")
axA.set_title("A. 9-residue smoothed disorder propensity (DISP scale, "
              "src/scoring.py)", loc="left")
cb = fig.colorbar(im, ax=axA, shrink=0.9, pad=0.01)
cb.set_label("Disorder propensity", fontsize=9); cb.ax.tick_params(labelsize=8)
for i, acc in enumerate(order):
    axA.add_patch(plt.Rectangle((-14, i - 0.5), 10, 1,
                                color=FAM[fam_of[acc]], clip_on=False))
axA.set_xlim(-15, maxlen)

axB = fig.add_subplot(gs[1])
top5 = order[:5]
for acc in top5:
    s = seq_of[acc]
    p = np.array([DISP[a] for a in s])
    sm = np.array([p[max(0, j - 4):min(len(p), j + 5)].mean()
                   for j in range(len(p))])
    axB.plot(range(1, len(s) + 1), sm, color=FAM[fam_of[acc]], lw=1.4,
             label=f"{acc} disorder")
    pp = pld[pld.accession == acc].sort_values("position")
    axB.plot(pp.position, pp.plddt / 100.0, color=FAM[fam_of[acc]], lw=1.0,
             ls="--", alpha=0.75)
# J7M3T1 IDR shading: longest pLDDT<50 run, residues 19-145
axB.axvspan(19, 145, color="#D55E00", alpha=0.13)
axB.annotate("J7M3T1 IDR run, residues 19–145\n(127 residues, pLDDT <50)",
             xy=(82, 0.97), fontsize=8, ha="center", va="top")
axB.set_xlim(1, 303); axB.set_ylim(0, 1.05)
axB.set_xlabel("Residue position")
axB.set_ylabel("Disorder propensity /\npLDDT (÷100)")
axB.set_title("B. Top-5 traces: disorder propensity (solid) and pLDDT "
              "(dashed)", loc="left")
axB.legend(fontsize=7.5, loc="lower left", frameon=False, ncols=5,
           handlelength=1.4, columnspacing=1.0)
despine(axB)

axC = fig.add_subplot(gs[2])
j = iup.merge(pld, on=["accession", "position"], suffixes=("_iup", "_pld"))
assert len(j) == 3892, len(j)
hb = axC.hexbin(j.iupred3_score, j.plddt, gridsize=45, cmap="Blues",
                mincnt=1)
axC.axvline(0.5, color=GREY, lw=0.9, ls=":")
axC.axhline(50, color=GREY, lw=0.9, ls=":")
axC.axhline(70, color=GREY, lw=0.9, ls=":")
axC.set_xlabel("IUPred3 score")
axC.set_ylabel("AlphaFold pLDDT")
axC.set_title("C. Per-residue IUPred3 vs pLDDT, joined n = 3,892 residues",
              loc="left")
cb = fig.colorbar(hb, ax=axC, shrink=0.9, pad=0.01)
cb.set_label("Residues per bin", fontsize=9); cb.ax.tick_params(labelsize=8)
axC.text(0.03, 0.97,
         "Pearson r = −0.395, Spearman ρ = −0.376\n"
         "589 residues (15.1%) IUPred3 >0.5 but pLDDT >70;\n"
         "366 residues (9.4%) IUPred3 <0.5 but pLDDT <50.\n"
         "Per-protein r: −0.571 (J7M3T1) to +0.746 (P0CU40).",
         transform=axC.transAxes, fontsize=8.5, va="top", ha="left",
         bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=3))
despine(axC)
fig.suptitle("Per-Residue Intrinsic Disorder Architecture and "
             "Multi-Predictor Agreement Across 3,892 Residues",
             fontsize=12, fontweight="bold", y=0.99)
fig.tight_layout(rect=[0, 0, 1, 0.97])
save(fig, "fig4_disorder_profiles")

# ---------------------------------------------------------------- Fig 5
z = np.load(os.path.join(EXP, "bootstrap_nulls_top5.npz"))
accs = list(z["accessions"])
obs = AR["bootstrap_top5"]["observed_seq_composite"]
ta = AR["bootstrap_top5"]["track_a"]
pc = AR["bootstrap_top5"]["p_csv"]; qc = AR["bootstrap_top5"]["q_csv"]
fig, axes = plt.subplots(5, 1, figsize=(11.5, 8.0), sharex=True)
fig.subplots_adjust(hspace=0.45)
for k, acc in enumerate(accs):
    ax = axes[k]
    nulls = z[acc]
    kde = gaussian_kde(nulls)
    xs = np.linspace(nulls.min() - 0.05, nulls.max() + 0.05, 300)
    ax.fill_between(xs, kde(xs), color=FAM[fam_of[acc]], alpha=0.35)
    ax.plot(xs, kde(xs), color=FAM[fam_of[acc]], lw=1.2)
    ax.hist(nulls, bins=60, density=True, color=FAM[fam_of[acc]],
            alpha=0.25)
    o = obs[acc]
    ax.plot([o], [kde(o) * 1.12], marker="D", color="#DC0000",
            markersize=9, markeredgecolor="white", markeredgewidth=0.8,
            zorder=5, clip_on=False)
    ax.axvline(o, color="#DC0000", lw=1.0, ls="--", alpha=0.7)
    star = "  -- ONLY FDR SURVIVOR (q = 0.019 < 0.05)" \
        if acc == "A0A0E4AVP3" else ""
    ax.set_title(f"{acc}  —  observed sequence composite (diamond) {o:+.3f}   |   "
                 f"Track A {ta[acc]:+.3f}   |   p = {pc[acc]:.3g}   |   "
                 f"q = {qc[acc]:.3g}{star}", loc="left", fontsize=10)
    ax.set_yticks([]); despine(ax)
    ax.set_ylim(0, kde(xs).max() * 1.35)
axes[-1].set_xlabel("Sequence-composite score (10,000 shuffled nulls per "
                    "protein; observed value marked with a diamond)")
fig.suptitle("Sequence-Shuffled Bootstrap Null Distributions and "
             "Benjamini–Hochberg Significance Thresholds", fontsize=12,
             fontweight="bold", y=0.99)
fig.text(0.5, -0.01,
         "Scale note: a shuffled sequence has no AlphaFold model, so nulls "
         "live on the 4-component sequence-composite scale (disorder, −KD, "
         "CF helix, longest disordered stretch), NOT the Track A scale. "
         "Track A scores are printed in the ridge labels only; p and q are "
         "the CSV values (seed 7).",
         ha="center", fontsize=8.5, wrap=True)
fig.tight_layout()
save(fig, "fig5_bootstrap_nulls")

# ---------------------------------------------------------------- Fig 6
fig, (a, b1, b2) = plt.subplots(1, 3, figsize=(13.5, 5.6),
                                gridspec_kw={"width_ratios": [1.25, 1, 1]})
for fam in ["LEAM", "CAHS", "MAHS", "SAHS", "Dsup"]:
    s = rank[rank.family == fam]
    a.scatter(s.track_a_score, s.track_b_score, c=FAM[fam], s=60,
              label=fam, edgecolors="white", linewidths=0.6, zorder=3)
a.axhline(0, color="black", lw=0.9); a.axvline(0, color="black", lw=0.9)
for acc in ("P0CU40", "P0CU49", "A0A0E4AVP3"):
    r_ = rank.set_index("accession").loc[acc]
    off = (8, -14) if acc == "P0CU40" else (6, 6)
    a.annotate(f"{acc}\nA {r_.track_a_score:+.2f}, B {r_.track_b_score:+.2f}",
               (r_.track_a_score, r_.track_b_score), fontsize=8,
               xytext=off, textcoords="offset points", fontweight="bold")
a.set_xlabel("Track A score (glass-forming)")
a.set_ylabel("Track B score (structured protection)")
a.set_title("A. Dual-track quadrant scatter", loc="left")
a.legend(fontsize=8, loc="lower left", frameon=False)
despine(a)

for ax, col, lab, rval in [
        (b1, "sasa_total", "SASA total (Å²)", -0.775),
        (b2, "basic_patch_frac", "Basic patch fraction", 0.008)]:
    for fam in ["LEAM", "CAHS", "MAHS", "SAHS", "Dsup"]:
        s = uv[uv.family == fam]
        ax.scatter(s[col], s.track_b_score, c=FAM[fam], s=55,
                   edgecolors="white", linewidths=0.6, zorder=3)
    m_, c_ = np.polyfit(uv[col], uv.track_b_score, 1)
    xs = np.linspace(uv[col].min(), uv[col].max(), 50)
    ax.plot(xs, m_ * xs + c_, color="black", lw=1.1, ls="--")
    ax.set_xlabel(lab); ax.set_ylabel("Track B score")
    ax.text(0.55, 0.95, f"Pearson r = {rval:+.3f}", transform=ax.transAxes,
            fontsize=9, va="top", ha="left", fontweight="bold",
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=2))
    despine(ax)
b1.set_title("B. Track B vs SASA total", loc="left")
b2.set_title("C. Track B vs basic patch fraction", loc="left")
b2.text(0.05, 0.12, "No correlation: surface\nbasic patches do not\nexplain Track B.",
        transform=b2.transAxes, fontsize=8.5, va="bottom", ha="left")
fig.suptitle("Dual-Track Architectural Decoupling and Surface Patch "
             "Scaling on Track B", fontsize=12, fontweight="bold", y=1.03)
fig.tight_layout()
save(fig, "fig6_dual_track")

# ---------------------------------------------------------------- Fig 7
ldh = pd.read_csv(os.path.join(ROOT, "data", "ldh_validation.csv"))
ctrl = pd.read_csv(os.path.join(ROOT, "results", "controls.csv"))
cahs_mean = rank[rank.family == "CAHS"].track_a_score.mean()
fig, (a, b) = plt.subplots(1, 2, figsize=(13.5, 6.0),
                           gridspec_kw={"width_ratios": [1.25, 1]})
groups = ["LDH alone", "Trehalose", "BSA", "CAHS D/G"]
vals = [0.5, 10, 10, 100]
a.plot(range(4), vals, color="#56B4E9", lw=1.6, marker="o", markersize=9,
       markerfacecolor="#56B4E9", markeredgecolor="white", zorder=3)
a.set_yscale("log")
a.set_ylim(0.3, 160)
a.set_yticks([0.5, 1, 5, 10, 50, 100])
a.set_yticklabels(["0.5", "1", "5", "10", "50", "100"])
a.set_xticks(range(4)); a.set_xticklabels(groups, fontsize=9)
a.set_ylabel("Retained LDH activity after desiccation (%)")
a.set_title("A. Published LDH desiccation benchmarks\n(Boothby et al. 2017)",
            loc="left")
for x, v in enumerate(vals):
    a.annotate(f"{v:g}%", (x, v), fontsize=9, fontweight="bold",
               xytext=(0, 10), textcoords="offset points", ha="center")
a.annotate(f"CAHS family-mean\nTrack A = {cahs_mean:+.2f} (n = 11 CAHS)",
           xy=(3, 100), fontsize=8.5, xytext=(-8, -52),
           textcoords="offset points", ha="center",
           arrowprops=dict(arrowstyle="->", lw=0.9))
a.grid(axis="y", alpha=0.25, lw=0.6)
despine(a)

labels = {"P37840": "α-synuclein", "P0CG48": "Ubiquitin",
          "P02769": "BSA (bovine)", "P00338": "Human LDH"}
status = {"P37840": "no protection\n(Boothby 2017)",
          "P0CG48": "no LDH data",
          "P02769": "~10% protection",
          "P00338": "the enzyme itself"}
b.axvspan(-2.4, -0.3, color="#EDEDED", zorder=0)
b.set_xlim(-2.4, -0.3)
for _, r_ in ctrl.iterrows():
    acc = r_.accession
    b.plot([r_.track_a_score], [0], marker="o", color="#7F7F7F",
           markersize=10, markeredgecolor="white", zorder=3)
    if acc == "P0CG48":  # ubiquitin: label below to avoid BSA overlap
        b.annotate(f"{labels[acc]}\nTrack A {r_.track_a_score:+.2f}\n{status[acc]}",
                   (r_.track_a_score, 0), fontsize=8.5, ha="center",
                   va="top", xytext=(0, -14), textcoords="offset points")
    else:
        b.annotate(f"{labels[acc]}\nTrack A {r_.track_a_score:+.2f}\n{status[acc]}",
                   (r_.track_a_score, 0), fontsize=8.5, ha="center",
                   va="bottom", xytext=(0, 12), textcoords="offset points")
b.set_ylim(-0.6, 1)
b.set_yticks([])
b.set_xlabel("Track A score")
b.set_title("B. Calibration controls (shaded reference zone)",
            loc="left")
b.text(0.5, 0.06,
       "Controls have no LDH activity value plotted:\n"
       "only α-synuclein and BSA have a published\n"
       "protection status; no activity was invented.",
       transform=b.transAxes, fontsize=8.5, ha="center", va="bottom")
despine(b)
fig.suptitle("Functional Validation Against Lactate Dehydrogenase "
             "Desiccation Benchmarks and Calibration Controls",
             fontsize=12, fontweight="bold", y=1.03)
fig.tight_layout()
save(fig, "fig7_ldh_validation")
print("CAHS mean Track A:", round(cahs_mean, 4))
print("joined n:", len(j))
print("done")
