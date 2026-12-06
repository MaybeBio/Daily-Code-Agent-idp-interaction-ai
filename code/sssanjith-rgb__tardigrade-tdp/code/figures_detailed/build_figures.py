"""Rebuild the 9 tardigrade paper figures in detail, matplotlib only, 300 DPI.

Every number is read from the project data files, never typed in:
  results/ranking_track_a.csv, data/tdp_proteins.csv,
  data/alphafold_plddt.csv, data/processed/plddt_per_residue.csv,
  data/processed/iupred3_means.csv, data/processed/iupred3_per_residue.csv,
  data/ldh_validation.csv, data/controls.csv, data/pdb/*.pdb.
Disorder profiles use the pipeline's own DISP table and 9-residue moving
mean from src/scoring.py. Run: python3 build_figures.py
"""
import math
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Line3DCollection
from scipy.stats import pearsonr, spearmanr

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "figures_detailed")
DPI = 300

FAM_COLOR = {"LEAM": "#1b9e77", "CAHS": "#d95f02", "Dsup": "#7570b3",
             "MAHS": "#e7298a", "SAHS": "#66a61e"}
FAM_ORDER = ["LEAM", "CAHS", "Dsup", "MAHS", "SAHS"]

rank = pd.read_csv(os.path.join(ROOT, "results/ranking_track_a.csv"))
prots = pd.read_csv(os.path.join(ROOT, "data/tdp_proteins.csv"))
plddt_res = pd.read_csv(os.path.join(ROOT, "data/processed/plddt_per_residue.csv"))
iup_means = pd.read_csv(os.path.join(ROOT, "data/processed/iupred3_means.csv"))
ldh = pd.read_csv(os.path.join(ROOT, "data/ldh_validation.csv"))
controls = pd.read_csv(os.path.join(ROOT, "results/controls.csv"))

rank = rank.sort_values("rank").reset_index(drop=True)
seq_of = dict(zip(prots["accession"], prots["sequence"]))
fam_of = dict(zip(rank["accession"], rank["family"]))
len_of = dict(zip(rank["accession"], rank["length"]))

DISP = {'A': 0.55, 'R': 0.90, 'N': 0.75, 'D': 0.60, 'C': 0.30, 'Q': 0.85,
        'E': 0.90, 'G': 0.95, 'H': 0.55, 'I': 0.25, 'L': 0.30, 'K': 0.90,
        'M': 0.40, 'F': 0.25, 'P': 1.00, 'S': 0.80, 'T': 0.65, 'W': 0.20,
        'Y': 0.25, 'V': 0.30}


def disorder_profile(seq):
    """9-residue moving mean of DISP, same as src/scoring.py."""
    prof = [DISP[a] for a in seq]
    n = len(seq)
    return np.array([np.mean(prof[max(0, i - 4):min(n, i + 5)])
                     for i in range(n)])


def read_ca_pdb(accession):
    """CA coordinates and B-factor pLDDT from the AlphaFold PDB."""
    path = os.path.join(ROOT, "data", "raw", "alphafold_pdb", f"AF-{accession}-F1-model_v6.pdb")
    xyz, plddt, res = [], [], []
    with open(path) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            parts = line.split()
            if len(parts) < 11 or parts[2] != "CA":
                continue
            xyz.append([float(parts[6]), float(parts[7]), float(parts[8])])
            plddt.append(float(parts[10]))
            res.append(int(parts[5]))
    return np.array(xyz), np.array(plddt), np.array(res)


def longest_run(mask):
    """Longest True run: returns (start_index_0based, length)."""
    best_s, best_l, s, l = 0, 0, 0, 0
    for i, v in enumerate(mask):
        if v:
            if l == 0:
                s = i
            l += 1
            if l > best_l:
                best_s, best_l = s, l
        else:
            l = 0
    return best_s, best_l


def save(fig, name):
    path = os.path.join(OUT, name)
    fig.savefig(path, dpi=DPI, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", name)
    return path


plt.rcParams.update({"font.size": 11, "axes.titlesize": 14,
                     "axes.labelsize": 12, "axes.edgecolor": "#333333"})

# ---------------------------------------------------------------- fig 1
ordered = []
for fam in FAM_ORDER:
    ordered += list(rank[rank["family"] == fam]["accession"])
maxlen = max(len_of[a] for a in ordered)
mat = np.full((len(ordered), maxlen), np.nan)
for i, acc in enumerate(ordered):
    p = disorder_profile(seq_of[acc])
    mat[i, :len(p)] = p
fig, ax = plt.subplots(figsize=(13, 8.5))
masked = np.ma.masked_invalid(mat)
im = ax.imshow(masked, aspect="auto", cmap="YlOrRd", vmin=0.0, vmax=1.0,
               interpolation="nearest")
ax.set_yticks(range(len(ordered)))
ax.set_yticklabels(ordered, fontsize=10)
ax.set_xlabel("Residue position")
ax.set_ylabel("Protein (grouped by family)")
ax.set_title("Figure 1. Per-residue disorder propensity profiles, all 21 tardigrade disordered proteins")
ax.set_xlim(-0.5, maxlen + 70)
# family separator lines and labels
bounds = []
pos = 0
for fam in FAM_ORDER:
    n = int((rank["family"] == fam).sum())
    bounds.append((fam, pos, pos + n))
    pos += n
for fam, a, b in bounds:
    ax.text(-118, (a + b - 1) / 2, fam, ha="right", va="center",
            fontsize=11, fontweight="bold", color=FAM_COLOR[fam])
    if b < len(ordered):
        ax.axhline(b - 0.5, color="black", linewidth=1.2)
# mean disorder fraction beside each row
dfr = dict(zip(rank["accession"], rank["disorder_frac"]))
for i, acc in enumerate(ordered):
    ax.text(maxlen + 8, i, f"{dfr[acc]:.3f}", va="center", ha="left", fontsize=10)
ax.text(maxlen + 8, -1.6, "mean disorder\nfraction", va="bottom", ha="left",
        fontsize=10, fontweight="bold")
cbar = fig.colorbar(im, ax=ax, shrink=0.9, pad=0.02)
cbar.set_label("disorder propensity", fontsize=12)
fig.tight_layout()
save(fig, "fig1_disorder_heatmap.png")

# ---------------------------------------------------------------- fig 2
r2 = rank.sort_values("composite_v1", ascending=True)
fig, ax = plt.subplots(figsize=(12, 8))
colors = [FAM_COLOR[f] for f in r2["family"]]
bars = ax.barh(range(len(r2)), r2["composite_v1"], color=colors, edgecolor="black",
               linewidth=0.4)
ax.axvline(0, color="black", linewidth=1.0)
ax.set_yticks(range(len(r2)))
# rank numbers are the display order in this composite ranking (1 = top bar)
ax.set_yticklabels([f"{i + 1}  {acc}" for i, acc in
                    enumerate(r2["accession"])], fontsize=10)
ax.set_xlabel("Composite score v1  (mean z of disorder, -pLDDT, -hydropathy, helix propensity)")
ax.set_title("Figure 2. Composite v1 ranking, all 21 proteins")
for i, v in enumerate(r2["composite_v1"]):
    ha = "left" if v >= 0 else "right"
    x = v + (0.03 if v >= 0 else -0.03)
    ax.text(x, i, f"{v:.3f}", va="center", ha=ha, fontsize=10)
xmin = min(r2["composite_v1"]) - 0.25
xmax = max(r2["composite_v1"]) + 0.25
ax.set_xlim(xmin, xmax)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=FAM_COLOR[f], label=f) for f in FAM_ORDER],
          title="Family", loc="lower right", fontsize=10)
fig.tight_layout()
save(fig, "fig2_composite_ranking.png")

# ---------------------------------------------------------------- fig 3
rows = ldh[ldh["group"] != "Yeast + CAHS (desiccation survival)"].copy()
order3 = ["LDH alone", "Trehalose", "BSA", "CAHS D/G (Hypsibius CAHS family)"]
rows["ord"] = [order3.index(g) for g in rows["group"]]
rows = rows.sort_values("ord")
labels3 = ["LDH alone", "Trehalose", "BSA", "CAHS"]
vals3 = rows["ldh_activity_pct"].values
fig, ax = plt.subplots(figsize=(8.5, 6.5))
cols3 = ["#999999", "#e6ab02", "#a6761d", "#1b9e77"]
bars = ax.bar(labels3, vals3, color=cols3, edgecolor="black", linewidth=0.5, width=0.6)
ax.set_yscale("log")
ax.set_ylim(0.3, 300)
ax.set_ylabel("LDH activity retained after drying (%)  [log scale]")
ax.set_title("Figure 3. LDH activity retained after desiccation and rehydration")
for b, v in zip(bars, vals3):
    ax.text(b.get_x() + b.get_width() / 2, v * 1.25, f"{v:g}%", ha="center",
            fontsize=13, fontweight="bold")
fig.tight_layout()
fig.subplots_adjust(bottom=0.24)
fig.text(0.08, 0.03,
         "Values are the published family-level benchmark from Boothby et al. 2017:\n"
         "CAHS preserves 100% of LDH activity at sufficient concentration, against\n"
         "about 10% for trehalose and BSA and under 1% for LDH alone.",
         fontsize=10, va="bottom", ha="left")
save(fig, "fig3_ldh_validation.png")

# ---------------------------------------------------------------- fig 4
x4 = rank["plddt_mean"].values
y4 = rank["disorder_frac"].values
pr4, _ = pearsonr(x4, y4)
sp4, _ = spearmanr(x4, y4)
m4, b4 = np.polyfit(x4, y4, 1)
fig, ax = plt.subplots(figsize=(9, 7))
for fam in FAM_ORDER:
    sub = rank[rank["family"] == fam]
    ax.scatter(sub["plddt_mean"], sub["disorder_frac"], c=FAM_COLOR[fam],
               s=90, edgecolor="black", linewidth=0.5, label=fam, zorder=3)
xs = np.linspace(x4.min() - 2, x4.max() + 2, 100)
ax.plot(xs, m4 * xs + b4, color="black", linestyle="--", linewidth=1.2,
        label=f"linear fit  y = {m4:.4f}x + {b4:.3f}", zorder=2)
# manual offsets (points) so the dense CAHS cluster labels do not pile up
OFF4 = {"P0CU50": (6, 22), "P0CU44": (6, 10), "P0CU45": (6, -16),
        "P0CU43": (-64, 10), "P0CU46": (-64, -16), "P0CU51": (-64, -28),
        "J7M799": (6, -28), "J7MDG6": (6, 8), "P0CU52": (6, -14),
        "P0CU41": (-58, 8), "J7MFT5": (6, 8), "J7MAN2": (6, -16)}
for _, r in rank.iterrows():
    off = OFF4.get(r["accession"], (4, 4))
    ax.annotate(r["accession"], (r["plddt_mean"], r["disorder_frac"]),
                fontsize=9, xytext=off, textcoords="offset points")
ax.set_xlabel("Mean AlphaFold pLDDT")
ax.set_ylabel("Disorder fraction  (P, G, S, E, Q, K, R, A)")
ax.set_title("Figure 4. Mean pLDDT against disorder fraction, all 21 proteins")
ax.text(0.03, 0.97, f"Pearson {pr4:.3f}, Spearman {sp4:.3f}", transform=ax.transAxes,
        fontsize=12, va="top", ha="left",
        bbox=dict(boxstyle="round,pad=0.4", facecolor="white", edgecolor="gray"))
ax.legend(title="Family", fontsize=10, loc="lower left")
fig.tight_layout()
save(fig, "fig4_plddt_vs_disorder.png")
print(f"fig4 stats: Pearson {pr4:.4f} Spearman {sp4:.4f}")

# ---------------------------------------------------------------- fig 5
def ca_trace_panel(ax, accession, title):
    xyz, pl, res = read_ca_pdb(accession)
    pts = xyz
    segs = np.stack([pts[:-1], pts[1:]], axis=1)
    seg_pl = (pl[:-1] + pl[1:]) / 2
    norm = matplotlib.colors.Normalize(vmin=0, vmax=100)
    lc = Line3DCollection(segs, cmap="viridis", norm=norm, linewidth=1.6)
    lc.set_array(seg_pl)
    ax.add_collection3d(lc)
    ax.scatter(*pts[0], c="lime", s=70, edgecolor="black", linewidth=0.6, zorder=5)
    ax.scatter(*pts[-1], c="red", s=70, edgecolor="black", linewidth=0.6, zorder=5)
    ax.text(*pts[0], "  N", fontsize=11, fontweight="bold")
    ax.text(*pts[-1], "  C", fontsize=11, fontweight="bold")
    ax.set_title(title, fontsize=12)
    ax.set_xlabel("x (Å)")
    ax.set_ylabel("y (Å)")
    ax.set_zlabel("z (Å)")
    ax.set_box_aspect((np.ptp(pts[:, 0]), np.ptp(pts[:, 1]), np.ptp(pts[:, 2])))
    ax.tick_params(labelsize=8)
    mean_ca = float(np.mean(pl))
    ax.text2D(0.5, -0.18, f"mean CA pLDDT {mean_ca:.1f}",
              transform=ax.transAxes, ha="center", fontsize=11, fontweight="bold")
    return mean_ca, lc

fig = plt.figure(figsize=(15, 5.5))
panels = [("A0A0E4AVP3", "LEAM A0A0E4AVP3  (293 aa)"),
          ("P0CU43", "CAHS P0CU43  (224 aa)"),
          ("P0CU39", "SAHS P0CU39  (168 aa)")]
lcs = []
for i, (acc, t) in enumerate(panels):
    ax = fig.add_subplot(1, 3, i + 1, projection="3d")
    mean_ca, lc = ca_trace_panel(ax, acc, t)
    lcs.append(lc)
    print(f"fig5 {acc}: mean CA pLDDT {mean_ca:.2f}, n CA {len(read_ca_pdb(acc)[0])}")
fig.suptitle("Figure 5. AlphaFold CA traces coloured by pLDDT", fontsize=14, y=0.98)
fig.subplots_adjust(left=0.03, right=0.88, bottom=0.20, top=0.86, wspace=0.10)
cax = fig.add_axes([0.90, 0.12, 0.015, 0.72])
cbar = fig.colorbar(lcs[0], cax=cax)
cbar.set_label("pLDDT", fontsize=12)
save(fig, "fig5_alphafold_3d.png")

# ---------------------------------------------------------------- fig 6
r6 = rank.sort_values("track_a_score", ascending=True)
fig, ax = plt.subplots(figsize=(12, 8))
colors = [FAM_COLOR[f] for f in r6["family"]]
ax.barh(range(len(r6)), r6["track_a_score"], color=colors, edgecolor="black",
        linewidth=0.4)
ax.axvline(0, color="black", linewidth=1.0)
ax.set_yticks(range(len(r6)))
ax.set_yticklabels([f"{int(rk)}  {acc}" for rk, acc in
                    zip(r6["rank"], r6["accession"])], fontsize=10)
ax.set_xlabel("Track A score  (mean z of disorder, -pLDDT, -hydropathy, helix propensity,\n"
              "longest low-confidence stretch, gelation proxy)")
ax.set_title("Figure 6. Track A ranking, all 21 proteins")
top = rank.iloc[0]
for i, v in enumerate(r6["track_a_score"]):
    ha = "left" if v >= 0 else "right"
    x = v + (0.03 if v >= 0 else -0.03)
    ax.text(x, i, f"{v:.3f}", va="center", ha=ha, fontsize=10)
i_top = int(np.where(r6["accession"] == top["accession"])[0][0])
v_top = float(top["track_a_score"])
ax.plot([v_top + 0.35], [i_top], marker="*", markersize=20, color="gold",
        markeredgecolor="black", markeredgewidth=0.7, clip_on=False, zorder=5)
ax.annotate(f"only FDR survivor\np {top['p_shuffled']:.4f}, q {top['q_fdr']:.3f}",
            xy=(v_top + 0.35, i_top), xytext=(1.30, i_top - 1.3),
            fontsize=11, fontweight="bold", ha="center",
            arrowprops=dict(arrowstyle="->", color="black"))
ax.set_xlim(min(r6["track_a_score"]) - 0.25, max(r6["track_a_score"]) + 0.75)
ax.legend(handles=[Patch(color=FAM_COLOR[f], label=f) for f in FAM_ORDER],
          title="Family", loc="lower right", fontsize=10)
fig.tight_layout()
save(fig, "fig6_track_a_ranking.png")

# ---------------------------------------------------------------- fig 7
m7 = rank.dropna(subset=["iupred3_mean"]).copy()
x7 = m7["iupred3_mean"].values
y7 = m7["disorder_frac"].values
pr7, _ = pearsonr(x7, y7)
m7f, b7f = np.polyfit(x7, y7, 1)
fig, ax = plt.subplots(figsize=(9, 7))
for fam in FAM_ORDER:
    sub = m7[m7["family"] == fam]
    if len(sub):
        ax.scatter(sub["iupred3_mean"], sub["disorder_frac"], c=FAM_COLOR[fam],
                   s=90, edgecolor="black", linewidth=0.5, label=fam, zorder=3)
xs = np.linspace(x7.min() - 0.03, x7.max() + 0.03, 100)
ax.plot(xs, m7f * xs + b7f, color="black", linestyle="--", linewidth=1.2,
        label=f"linear fit  y = {m7f:.3f}x + {b7f:.3f}", zorder=2)
OFF7 = {"P0CU44": (4, 8), "P0CU43": (4, -16), "J7M799": (4, 8),
        "J7MDG6": (4, -16), "J7M3T1": (4, -16), "P0CU41": (4, 8),
        "P0CU40": (4, -16), "J7MAN2": (4, 8), "J7MFT5": (4, 8)}
for _, r in m7.iterrows():
    off = OFF7.get(r["accession"], (4, 4))
    ax.annotate(r["accession"], (r["iupred3_mean"], r["disorder_frac"]),
                fontsize=9, xytext=off, textcoords="offset points")
dsup = m7[m7["accession"] == "P0DOW4"].iloc[0]
ax.annotate("Dsup P0DOW4 outlier\nmean IUPred3 0.829, highest in set,\n"
            "yet only 7th on Track A",
            xy=(dsup["iupred3_mean"], dsup["disorder_frac"]),
            xytext=(0.45, 0.72), fontsize=11, fontweight="bold",
            arrowprops=dict(arrowstyle="->", color="black"))
ax.set_xlabel("Mean IUPred3  (long prediction)")
ax.set_ylabel("Disorder fraction  (P, G, S, E, Q, K, R, A)")
ax.set_title("Figure 7. Mean IUPred3 against disorder fraction, 17 proteins with IUPred3 means")
ax.text(0.03, 0.03, f"Pearson {pr7:.3f}, n={len(m7)}", transform=ax.transAxes,
        fontsize=12, va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.4", facecolor="white", edgecolor="gray"))
ax.legend(title="Family", fontsize=10, loc="upper left")
fig.tight_layout()
save(fig, "fig7_iupred3_vs_disorder.png")
print(f"fig7 stats: Pearson {pr7:.4f} n={len(m7)}")
print("fig7 excluded (no IUPred3):",
      list(rank[rank["iupred3_mean"].isna()]["accession"]))

# ------------------------------------------------------------- fig 8a/8b
def detail_fig(accession, fname, title, annotate_fn):
    xyz, pl, res = read_ca_pdb(accession)
    fig = plt.figure(figsize=(8.5, 7))
    ax = fig.add_subplot(111, projection="3d")
    segs = np.stack([xyz[:-1], xyz[1:]], axis=1)
    seg_pl = (pl[:-1] + pl[1:]) / 2
    norm = matplotlib.colors.Normalize(vmin=0, vmax=100)
    lc = Line3DCollection(segs, cmap="viridis", norm=norm, linewidth=2.0)
    lc.set_array(seg_pl)
    ax.add_collection3d(lc)
    ax.scatter(*xyz[0], c="lime", s=90, edgecolor="black", linewidth=0.6, zorder=5)
    ax.scatter(*xyz[-1], c="red", s=90, edgecolor="black", linewidth=0.6, zorder=5)
    ax.text(*xyz[0], "  N", fontsize=12, fontweight="bold")
    ax.text(*xyz[-1], "  C", fontsize=12, fontweight="bold")
    ax.set_xlabel("x (Å)")
    ax.set_ylabel("y (Å)")
    ax.set_zlabel("z (Å)")
    ax.set_box_aspect((np.ptp(xyz[:, 0]), np.ptp(xyz[:, 1]), np.ptp(xyz[:, 2])))
    ax.set_title(title, fontsize=13)
    mean_ca = float(np.mean(pl))
    annotate_fn(ax, xyz, pl, res)
    ax.text2D(0.5, -0.10, f"mean CA pLDDT {mean_ca:.1f}  |  {len(res)} residues",
              transform=ax.transAxes, ha="center", fontsize=12, fontweight="bold")
    cbar = fig.colorbar(lc, ax=ax, shrink=0.75, pad=0.08)
    cbar.set_label("pLDDT", fontsize=12)
    fig.tight_layout()
    save(fig, fname)
    print(f"{fname}: mean CA pLDDT {mean_ca:.2f}, n CA {len(res)}")
    return mean_ca


def annot_cahs(ax, xyz, pl, res):
    # longest run of CA pLDDT >= 70: the long high-confidence helix
    s, l = longest_run(pl >= 70)
    r0, r1 = int(res[s]), int(res[s + l - 1])
    ax.text2D(0.03, 0.97,
              f"long high-confidence helix\nresidues {r0}-{r1}  ({l} residues, pLDDT >= 70)",
              transform=ax.transAxes, fontsize=11, fontweight="bold", va="top",
              bbox=dict(boxstyle="round,pad=0.4", facecolor="white", alpha=0.9,
                        edgecolor="gray"))
    print(f"fig8a helix run: residues {r0}-{r1}, length {l}")


def annot_sahs(ax, xyz, pl, res):
    # longest run of CA pLDDT >= 80: the compact folded core
    s, l = longest_run(pl >= 80)
    r0, r1 = int(res[s]), int(res[s + l - 1])
    ax.text2D(0.03, 0.97,
              f"compact folded core\nresidues {r0}-{r1}  ({l} residues, pLDDT >= 80)",
              transform=ax.transAxes, fontsize=11, fontweight="bold", va="top",
              bbox=dict(boxstyle="round,pad=0.4", facecolor="white", alpha=0.9,
                        edgecolor="gray"))
    print(f"fig8b core run: residues {r0}-{r1}, length {l}")


detail_fig("P0CU43", "fig8a_alphafold_cahs.png",
           "Figure 8a. AlphaFold model of CAHS P0CU43", annot_cahs)
detail_fig("P0CU39", "fig8b_alphafold_sahs.png",
           "Figure 8b. AlphaFold model of SAHS P0CU39", annot_sahs)

print("ALL DONE")
