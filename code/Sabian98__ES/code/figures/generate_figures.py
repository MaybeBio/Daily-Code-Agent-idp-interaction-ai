"""
generate_figures.py — every figure in the paper.

Every value is read from the result files; nothing is hard-coded.
  RES   = ../results/                     (summary/, paired_bootstrap/, arms/<arm>/preds_*)
  PROBE = ../results/probe_analyses/      (logp_baseline.csv, charge_decoding.csv,
                                           charge_from_logp.csv)
  figA3 also needs FCR and NCPR of the viral sequences from the BENDER table, read from
  $BENDER_CSV (default ../data/BENDER_BIO.csv); without it, figA3 is skipped.

Palette: fixed hue families (blue IDP-ESM2, lavender ProtT5, amber SeqDance,
coral GeoGraph, peach supervised) stepped to pass validate_palette.py (colour-blind dE >= 8, normal
dE >= 15 on all co-plotted pairs); neutral dark grey for random-weight controls.
Contrast on white is below 3:1, so every series also carries marker shape, a dark
outline and a legend.

Outputs PDF + PNG to ./pdf/:
  fig0_overview.pdf     schematic of the configurations compared
  fig1_es.pdf           ES by target, shallow vs deep probe, per backbone
  fig2_mechanism.pdf    (a) log p vs embedding  (b) charge decoding  (c) pretraining gains
  figA1_kingdom.pdf     simulator-pretrained encoders vs. the scratch model by kingdom
  figA2_kingdom_es.pdf  ES within each kingdom for the frozen evolutionary PLMs
  figA3_errors.pdf      where the shallow probe's excess error falls, and what the deep probe fixes
  figA4_parity.pdf      predicted vs true nu and A0 on the viral set
Source data for A2-A4 are written to ./source_data/.
"""

import glob
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

HERE  = os.path.dirname(os.path.abspath(__file__))
RES   = os.path.normpath(os.path.join(HERE, os.pardir, "results"))
PROBE = os.path.join(RES, "probe_analyses")
BENDER = os.environ.get("BENDER_CSV",                                   # charge descriptors
                        os.path.join(HERE, os.pardir, "data", "BENDER_BIO.csv"))
OUT   = os.path.join(HERE, "pdf")
SRC   = os.path.join(HERE, "source_data")
os.makedirs(OUT, exist_ok=True)
os.makedirs(SRC, exist_ok=True)

C = {
    "esm2":     "#63ade2",
    "esm2_150": "#27548a",   # IDP-ESM2-150M, same hue family, darker (validated vs all series)
    "prott5":   "#9675b6",
    "seqdance": "#dcaa68",
    "geograph": "#db6c64",
    "kestrel":  "#e49977",
    "random":   "#565553",
    "ink":      "#2b2b2b",   # text / outlines
    "muted":    "#6b6b6b",   # secondary text
    "grid":     "#e6e4e0",   # recessive hairlines
}
TARGETS = ["rg", "ree", "delta", "nu", "a0"]             # ordered by the ES gradient
TLABEL  = {"rg": r"$R_g$", "ree": r"$R_{ee}$", "nu": r"$\nu$", "delta": r"$\Delta$", "a0": r"$A_0$"}

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7, "axes.titlesize": 7.5, "axes.labelsize": 7, "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5, "legend.fontsize": 6.5, "axes.linewidth": 0.6,
    "axes.edgecolor": C["muted"], "axes.labelcolor": C["ink"], "text.color": C["ink"],
    "xtick.color": C["muted"], "ytick.color": C["muted"], "xtick.major.width": 0.6,
    "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 300,
})


def style(ax, grid_axis="y"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis=grid_axis, color=C["grid"], linewidth=0.5, linestyle="-")
    ax.set_axisbelow(True)


def panel(ax, letter):
    ax.text(-0.02, 1.04, letter, transform=ax.transAxes, fontsize=8.5, fontweight="bold",
            ha="right", va="bottom")


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    print("wrote", name)

# ─────────────────────────────────────────────
# DATA
# ─────────────────────────────────────────────

res = pd.read_csv(os.path.join(RES, "summary", "all_results.csv"))
ood = res[res.split == "ood_viruses"]
kest = ood[ood.arm == "K_kestrel"].set_index("seed")[TARGETS]


def es_per_seed(arm):
    """ES per seed against the KESTREL run on the same split, then mean and s.e.m."""
    a = ood[ood.arm == arm].set_index("seed")[TARGETS]
    r = a / kest.loc[a.index]
    return r.mean(), r.std(ddof=1) / np.sqrt(len(r))


def boot(a, b):
    """Paired-bootstrap CSV written by finetune_arms.summarize: R2(b) - R2(a)."""
    return pd.read_csv(os.path.join(RES, "paired_bootstrap", f"bootstrap_{b}_minus_{a}_ood.csv")).set_index("target")

# ─────────────────────────────────────────────
# FIGURE 0 — overview of the configurations (replaces the configurations table)
# ─────────────────────────────────────────────

from matplotlib.colors import to_rgb
from matplotlib.patches import FancyBboxPatch


def tint(col, a=0.22):
    r, gg, b = to_rgb(col)
    return (1 - a + a * r, 1 - a + a * gg, 1 - a + a * b)

def box(ax, x, y, w, h, col, lw=0.8, fill=None):
    a = 0.13 if col == C["random"] else 0.22
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.8",
                                fc=fill if fill is not None else tint(col, a), ec=col, lw=lw, zorder=2))

def arrow(ax, x0, y0, x1, y1, col=None):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), zorder=1,
                arrowprops=dict(arrowstyle="-|>", lw=0.7, color=col or C["muted"], shrinkA=0,
                                shrinkB=0, mutation_scale=6))

def chip(ax, x, y, letter):
    ax.add_patch(FancyBboxPatch((x, y - 1.25), 2.6, 2.5, boxstyle="round,pad=0,rounding_size=0.6",
                                fc="white", ec=C["muted"], lw=0.6, zorder=3))
    ax.text(x + 1.3, y, letter, ha="center", va="center", fontsize=5.6, fontweight="bold",
            color=C["ink"], zorder=4)

def line(ax, xs, ys):
    ax.plot(xs, ys, color=C["muted"], lw=0.7, zorder=1, solid_capstyle="butt")


ARIAL_MATH = {"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.sf": "Arial",
              "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold"}


def fig0():
    """Schematic of the frozen backbones, probes, end-to-end models, targets and ES (all Arial)."""
    with plt.rc_context(ARIAL_MATH):
        _fig0()


RG_SEED = 7


def target_icon(ax, kind, xc, yc):
    """Pictogram for each ensemble target, about 4 x 3.2 plot units, centred at (xc, yc)."""
    ink, mut = C["ink"], C["muted"]
    lw = 0.55
    rng = np.random.default_rng({"rg": 1, "ree": 7}.get(kind, 0))

    def coil(n, cx, cy, r):
        ang = np.cumsum(rng.normal(0, 1.1, n))
        xy = np.cumsum(np.c_[np.cos(ang), np.sin(ang)], axis=0)
        xy -= xy.mean(0)
        xy *= r / np.abs(xy).max()
        return cx + xy[:, 0], cy + xy[:, 1]

    if kind == "rg":                                   # compact bead chain, centre of mass, R_g
        R = 1.75
        th = np.linspace(0, 2 * np.pi, 90)
        ax.plot(xc + R * np.cos(th), yc + R * np.sin(th), color=mut, lw=lw, ls=(0, (1.5, 1.2)), zorder=4)
        r2 = np.random.default_rng(RG_SEED)
        ang = np.cumsum(r2.normal(0, 1.35, 7))
        xy = np.cumsum(np.c_[np.cos(ang), np.sin(ang)], axis=0)
        xy -= xy.mean(0)
        xy *= 1.2 / np.hypot(*xy.T).max()
        bx, by = xc + xy[:, 0], yc + xy[:, 1]
        ax.plot(bx, by, color=ink, lw=0.5, solid_joinstyle="round", zorder=5)
        ax.scatter(bx, by, s=1.1, facecolor="white", edgecolor=ink, linewidths=0.35, zorder=6)
        a = 0.55
        ax.annotate("", xy=(xc + R * np.cos(a), yc + R * np.sin(a)), xytext=(xc, yc), zorder=7,
                    arrowprops=dict(arrowstyle="-|>", lw=0.8, color=C["esm2"], shrinkA=0, shrinkB=0,
                                    mutation_scale=4.2))
        ax.scatter([xc], [yc], s=4.0, color=C["esm2"], edgecolor=ink, linewidths=0.35, zorder=8)
    elif kind == "ree":                                # humped chain with its end-to-end vector
        u = np.linspace(0, 1, 60)
        x = xc - 1.9 + 3.8 * u
        y = yc - 0.75 + 1.75 * np.sin(np.pi * u) + 0.32 * np.sin(4 * np.pi * u)
        ax.plot(x, y, color=ink, lw=lw, zorder=5)
        ax.scatter([x[0], x[-1]], [y[0], y[-1]], s=3, facecolor="white", edgecolor=ink, linewidths=0.45, zorder=6)
        ax.annotate("", xy=(x[-1], y[-1] - 0.05), xytext=(x[0], y[0] - 0.05), zorder=7,
                    arrowprops=dict(arrowstyle="<|-|>", lw=0.6, color=C["esm2"], shrinkA=1.4,
                                    shrinkB=1.4, mutation_scale=3.5))
    elif kind == "delta":                              # elongated shape vs a sphere
        th = np.linspace(0, 2 * np.pi, 80)
        ax.plot(xc + 1.25 * np.cos(th), yc + 1.25 * np.sin(th), color=mut, lw=lw, ls=(0, (1.5, 1.2)), zorder=4)
        rot = 0.45
        ex, ey = 2.0 * np.cos(th), 0.8 * np.sin(th)
        ax.fill(xc + ex * np.cos(rot) - ey * np.sin(rot), yc + ex * np.sin(rot) + ey * np.cos(rot),
                fc=tint(C["esm2"], 0.35), ec=ink, lw=lw, zorder=5)
    else:                                              # nu, A0: R_ij vs |i-j| on log-log axes
        ax0, ay0, w, h = xc - 1.8, yc - 1.35, 3.6, 2.7
        ax.plot([ax0, ax0, ax0 + w], [ay0 + h, ay0, ay0], color=mut, lw=lw, zorder=4)
        x = np.linspace(ax0 + 0.5, ax0 + w - 0.2, 4)
        y = ay0 + 0.7 + (x - ax0) * 0.52
        ax.plot([ax0, x[-1]], [ay0 + 0.7, y[-1]], color=ink, lw=lw, zorder=5)
        ax.scatter(x, y, s=2.2, color=ink, zorder=6)
        if kind == "nu":                               # slope triangle
            ax.plot([x[1], x[2], x[2]], [y[1], y[1], y[2]], color=C["esm2"], lw=0.7, zorder=6)
        else:                                          # intercept (prefactor)
            ax.scatter([ax0], [ay0 + 0.7], s=6, color=C["esm2"], edgecolor=ink, linewidths=0.4, zorder=7)


def chain_ensemble(ax, x0, x1, y0, y1, n_beads=14, n_ghosts=2, seed=0, jitter=0.22):
    """
    Pictogram of a disordered chain drawn like a coarse-grained model: beads joined by straight
    bonds, placed at equal spacing along a gently curving path (turning angle = sum of a few
    random sinusoids) and jittered so bond angles are irregular. Faint alternative
    conformations sit behind it. Shapes are scaled uniformly.
    """
    rng = np.random.default_rng(seed)
    t = np.linspace(0, 1, 400)

    def beads(n):
        ang = rng.uniform(0, 2 * np.pi)
        for _ in range(2):
            ang = ang + rng.uniform(1.1, 2.1) * np.sin(2 * np.pi * rng.uniform(0.5, 1.4) * t
                                                        + rng.uniform(0, 2 * np.pi))
        xy = np.cumsum(np.c_[np.cos(ang), np.sin(ang)], axis=0)
        arc = np.r_[0, np.cumsum(np.hypot(*np.diff(xy, axis=0).T))]
        at = np.linspace(0, arc[-1], n)
        b = np.c_[np.interp(at, arc, xy[:, 0]), np.interp(at, arc, xy[:, 1])]
        b += rng.normal(0, jitter * arc[-1] / (n - 1), b.shape)      # irregular bond angles
        b -= (b.max(0) + b.min(0)) / 2
        scale = min((x1 - x0) / np.ptp(b[:, 0]), (y1 - y0) / np.ptp(b[:, 1]))
        return (x0 + x1) / 2 + b[:, 0] * scale, (y0 + y1) / 2 + b[:, 1] * scale

    for _ in range(n_ghosts):
        gx, gy = beads(n_beads)
        ax.plot(gx, gy, color=C["muted"], lw=0.6, alpha=0.3, solid_joinstyle="round", zorder=3)
    cx, cy = beads(n_beads)
    ax.plot(cx, cy, color=C["ink"], lw=0.7, solid_joinstyle="round", zorder=4)
    ax.scatter(cx, cy, s=4.5, facecolor="white", edgecolor=C["ink"], linewidths=0.5, zorder=5)


def small_arrow(ax, x0, y0, x1, y1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), zorder=5,
                arrowprops=dict(arrowstyle="-|>", lw=0.6, color=C["ink"], shrinkA=0, shrinkB=0,
                                mutation_scale=4.5))


def probe_icon(ax, px, pw, yc, deep):
    """Readout pictogram: per-residue bars -> pooled vector -> MLP (shallow) or residual blocks (deep)."""
    n, w, gap, h = 6, 0.7, 0.28, 2.4
    x = px + 1.1
    y0 = yc - h / 2
    weights = [0.35, 0.95, 0.25, 0.7, 1.0, 0.45]
    for k in range(n):
        xk = x + k * (w + gap)
        ax.add_patch(plt.Rectangle((xk, y0), w, h, fc=tint(C["esm2"], 0.35), ec="none", zorder=3))
        if deep:   # attention weight per residue
            ax.add_patch(plt.Rectangle((xk, y0), w, h * weights[k], fc=C["esm2"], ec="none", zorder=4))
    xe = x + n * (w + gap) - gap
    small_arrow(ax, xe + 0.35, yc, xe + 1.9, yc)
    xp = xe + 2.15                                   # pooled vector
    ax.add_patch(plt.Rectangle((xp, y0), 0.95, h, fc=C["esm2"], ec=C["ink"], lw=0.4, zorder=4))
    small_arrow(ax, xp + 1.3, yc, xp + 2.85, yc)
    xm = xp + 3.0
    if not deep:                                     # two-layer MLP as a tiny network
        xs = [xm + 0.3, xm + 2.3]
        ys = [[yc - 0.9, yc, yc + 0.9], [yc - 0.45, yc + 0.45]]
        for ya in ys[0]:
            for yb in ys[1]:
                ax.plot([xs[0], xs[1]], [ya, yb], color=C["muted"], lw=0.35, zorder=3)
        for xx, col in zip(xs, ys):
            ax.scatter([xx] * len(col), col, s=3.2, facecolor="white", edgecolor=C["ink"],
                       linewidths=0.45, zorder=5)
    else:                                            # residual blocks with a skip connection
        bw, bgap = 0.75, 0.3
        for k in range(3):
            ax.add_patch(FancyBboxPatch((xm + k * (bw + bgap), yc - 0.9), bw, 1.8,
                                        boxstyle="round,pad=0,rounding_size=0.2",
                                        fc="white", ec=C["ink"], lw=0.45, zorder=4))
        xa, xb = xm + bw / 2, xm + 2 * (bw + bgap) + bw / 2
        ax.plot([xa, xa, xb, xb], [yc + 0.9, yc + 1.55, yc + 1.55, yc + 0.9], color=C["muted"],
                lw=0.45, zorder=3)


def _fig0():
    fig = plt.figure(figsize=(5.5, 1.95))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 110); ax.set_ylim(0, 42); ax.axis("off")
    INK, MUT = C["ink"], C["muted"]
    PANEL = "#f7f6f3"

    def panel_bg(x, y, w, h):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2",
                                    fc=PANEL, ec=C["grid"], lw=0.8, zorder=0))

    def title(x, y, text, letter=None, gap=0.6):
        t = ax.text(x, y, text, fontsize=6.5, color=INK, fontweight="bold", va="center")
        if letter:
            fig.canvas.draw()
            bb = t.get_window_extent().transformed(ax.transData.inverted())
            chip(ax, bb.x1 + gap, y, letter)

    def model_rows(rows, top, h, step):
        ys = [top - i * step for i in range(len(rows))]
        for (name, sig, arm, col), y in zip(rows, ys):
            box(ax, BX, y, BW, h, col)
            ax.text(BX + 0.9, y + h / 2, name, fontsize=6.2, fontweight="bold", color=INK, va="center")
            ax.text(BX + BW - 5.8, y + h / 2, sig, fontsize=5.5, color=MUT, va="center", ha="right")
            ax.text(BX + BW - 0.8, y + h / 2, arm, fontsize=5.8, fontweight="bold", color=INK, va="center", ha="right")
            line(ax, [BX + BW, BUS], [y + h / 2] * 2)          # to the output bus
            line(ax, [LB, BX], [y + h / 2] * 2)                # from the input bus
        mids = [y + h / 2 for y in ys]
        line(ax, [BUS, BUS], [min(mids), max(mids)])
        line(ax, [LB, LB], [min(mids), max(mids)])
        return mids

    BX, BW, LB, BUS = 14.2, 33.8, 12.9, 50.6
    PX, PW = 53.6, 17.0
    TX, TW = 74.8, 12.8

    # ---- input
    box(ax, 0.3, 5.5, 9.6, 30.5, MUT, fill="white")
    chain_ensemble(ax, x0=2.1, x1=8.1, y0=25.6, y1=33.4)
    ax.text(5.1, 15.2, "Disordered\nSequence\n(≤256\nResidues)", ha="center", va="center", fontsize=6.0,
            color=INK, linespacing=1.3)

    # ---- frozen panel: backbones + probes
    panel_bg(11.4, 16.0, 61.6, 25.6)
    title(13.0, 39.6, "Frozen Backbone", "D")
    ax.text(BX + BW - 0.3, 39.6, "Arm, Shallow | Deep", fontsize=5.5, color=MUT, va="center", ha="right")
    title(PX, 39.6, "Probe (Trained)", "R")
    frozen = [("IDP-ESM2-8M", "Evolutionary", "E | C", C["esm2"]),
              ("IDP-ESM2-150M", "Evolutionary", "O | N", C["esm2_150"]),
              ("ProtT5-XL", "Evolutionary", "J | I", C["prott5"]),
              ("SeqDance-35M", "Simulated Dynamics", "H | G", C["seqdance"]),
              ("GeoGraph-2.2M", "IDRome Geometry", "M | L", C["geograph"]),
              ("ESM2-8M", "Random Weights", "F | D", C["random"])]
    fmids = model_rows(frozen, top=34.6, h=2.95, step=3.5)
    SH_LO, SH_HI = 28.4, 37.6          # shallow probe box
    DP_LO, DP_HI = 16.7, 27.4          # deep probe box
    SH_Y, DP_Y = (SH_LO + SH_HI) / 2, (DP_LO + DP_HI) / 2
    box(ax, PX, SH_LO, PW, SH_HI - SH_LO, INK, lw=0.6, fill="white")
    ax.text(PX + PW / 2, SH_HI - 1.45, "Shallow Probe", ha="center", va="center", fontsize=6.1,
            fontweight="bold", color=INK)
    probe_icon(ax, PX, PW, (SH_LO + SH_HI) / 2 - 0.2, deep=False)
    ax.text(PX + PW / 2, SH_LO + 1.35, "Mean Pooling + MLP", ha="center", va="center", fontsize=5.3,
            color=INK)
    box(ax, PX, DP_LO, PW, DP_HI - DP_LO, INK, lw=0.6, fill=tint(MUT, 0.18))
    ax.text(PX + PW / 2, DP_HI - 1.45, "Deep Probe", ha="center", va="center", fontsize=6.1,
            fontweight="bold", color=INK)
    probe_icon(ax, PX, PW, DP_HI - 5.0, deep=True)
    ax.text(PX + PW / 2, DP_LO + 2.15, "Attention Pooling\n+ Residual MLP", ha="center", va="center",
            fontsize=5.3, color=INK, linespacing=1.15)
    arrow(ax, BUS, SH_Y, PX, SH_Y)
    arrow(ax, BUS, DP_Y, PX, DP_Y)
    arrow(ax, 9.9, np.mean(fmids), LB, np.mean(fmids))

    # ---- trained panel: backbones trained end-to-end with a shallow head
    panel_bg(11.4, 0.3, 61.6, 14.6)
    title(13.0, 13.1, "Trained End-to-End", "S")
    ax.text(BX + BW - 0.3, 13.1, "Arm", fontsize=5.5, color=MUT, va="center", ha="right")
    trained = [("ESM2-8M", "Random Weights", "A", C["random"]),
               ("IDP-ESM2-8M", "Pretrained Weights", "B", C["esm2"]),
               ("KESTREL", "One-Hot Transformer", "K", C["kestrel"])]
    tmids = model_rows(trained, top=8.2, h=3.0, step=3.75)
    HD_Y = tmids[1]
    box(ax, PX, HD_Y - 3.3, PW, 6.6, INK, lw=0.6, fill="white")
    ax.text(PX + PW / 2, HD_Y + 1.1, "Task Head", ha="center", va="center", fontsize=6.1,
            fontweight="bold", color=INK)
    ax.text(PX + PW / 2, HD_Y - 1.3, "All Weights Trained", ha="center", va="center", fontsize=5.3,
            color=INK)
    arrow(ax, BUS, HD_Y, PX, HD_Y)
    arrow(ax, 9.9, HD_Y, LB, HD_Y)

    # ---- targets, spanning both panels
    box(ax, TX, 2.0, TW, 36.4, INK, lw=0.6, fill="white")
    ax.text(TX + TW / 2, 35.6, "Ensemble\nTargets", ha="center", va="center", fontsize=6.2,
            fontweight="bold", color=INK, linespacing=1.15)
    for k, t in enumerate(["rg", "ree", "delta", "nu", "a0"]):
        if t == "nu":   # Arial's nu is indistinguishable from "v", so this one glyph uses DejaVu Sans
            ax.text(TX + 2.9, 29.0 - k * 4.6, "\u03bd", ha="center", va="center", fontsize=7.6,
                    color=INK, fontfamily="DejaVu Sans", style="italic")
        else:
            ax.text(TX + 2.9, 29.0 - k * 4.6, TLABEL[t], ha="center", va="center", fontsize=7.2, color=INK)
        target_icon(ax, t, TX + 8.7, 29.0 - k * 4.6)
    ax.text(TX + TW / 2, 5.3, "From\nCALVADOS-2\nTrajectories", ha="center", va="center", fontsize=5.1,
            color=MUT, linespacing=1.15)
    for y in (SH_Y, DP_Y, HD_Y):
        arrow(ax, PX + PW, y, TX, y)

    # ---- sufficiency
    EX, EW = 89.6, 20.0
    ax.add_patch(FancyBboxPatch((EX, 11.5), EW, 19.0, boxstyle="round,pad=0,rounding_size=1.2",
                                fc=PANEL, ec=C["grid"], lw=0.8, zorder=0))
    ax.text(EX + EW / 2, 28.0, "Sufficiency", fontsize=6.5, color=INK, fontweight="bold", ha="center",
            va="center")
    ax.text(EX + EW / 2, 21.4, r"$\mathrm{ES}=\frac{R^2_{\,\mathrm{Frozen+Probe}}}{R^2_{\,\mathrm{KESTREL}}}$",
            ha="center", va="center", fontsize=8.3, color=INK)
    ax.text(EX + EW / 2, 14.6, "On 1,015 Held-Out\nViral Sequences", ha="center", va="center", fontsize=5.6,
            color=MUT, linespacing=1.2)
    arrow(ax, TX + TW, 21.4, EX, 21.4)
    save(fig, "fig0_overview")

# ─────────────────────────────────────────────
# FIGURE 1 — ES by target
# ─────────────────────────────────────────────

def fig1():
    series = [  # label, colour, shallow arm, deep arm, marker
        ("IDP-ESM2-8M",      C["esm2"],     "E_frozen_shallow",   "C_frozen_deep",   "o"),
        ("IDP-ESM2-150M",    C["esm2_150"], "O_idp150_shallow",   "N_idp150_deep",   "p"),
        ("ProtT5-XL",        C["prott5"],   "J_prott5_shallow",   "I_prott5_deep",   "D"),
        ("SeqDance-35M",     C["seqdance"], "H_seqdance_shallow", "G_seqdance_deep", "s"),
        ("GeoGraph-2.2M",    C["geograph"], "M_geograph_shallow", "L_geograph_deep", "h"),
        ("ESM2-8M, random",  C["random"],   "F_random_shallow",   "D_frozen_random", "v"),
    ]
    present = set(ood.arm)
    series = [s_ for s_ in series if s_[2] in present and s_[3] in present]
    fig, ax = plt.subplots(figsize=(5.5, 1.9))
    style(ax)
    x0 = np.arange(len(TARGETS))
    off = np.linspace(-0.3, 0.3, len(series))
    ax.axhline(1.0, color=C["ink"], linewidth=0.8, zorder=1)
    for (label, col, sh, dp, mk), dx in zip(series, off):
        ms, ss = es_per_seed(sh)
        md, sd = es_per_seed(dp)
        xs = x0 + dx
        for i, t in enumerate(TARGETS):
            ax.plot([xs[i], xs[i]], [ms[t], md[t]], color=col, linewidth=1.4, zorder=2,
                    solid_capstyle="round")
        ax.errorbar(xs, ms.values, yerr=ss.values, fmt=mk, ms=4.6, mfc="white", mec=col,
                    mew=1.3, ecolor=col, elinewidth=0.7, capsize=0, zorder=3)
        ax.errorbar(xs, md.values, yerr=sd.values, fmt=mk, ms=4.6, mfc=col, mec=C["ink"],
                    mew=0.5, ecolor=col, elinewidth=0.7, capsize=0, zorder=4)
    ax.set_xticks(x0, [TLABEL[t] for t in TARGETS])
    ax.set_xlim(-0.5, len(TARGETS) - 0.5)
    ax.set_ylim(0.25, 1.08)
    ax.set_ylabel("Evolutionary sufficiency (ES)")
    handles = [Line2D([], [], marker=mk, ls="", ms=4.6, mfc=col, mec=C["ink"], mew=0.5, label=lab)
               for lab, col, _, _, mk in series]
    handles += [Line2D([], [], marker="o", ls="", ms=4.6, mfc="white", mec=C["muted"], mew=1.2,
                       label="shallow probe"),
                Line2D([], [], marker="o", ls="", ms=4.6, mfc=C["muted"], mec=C["ink"], mew=0.5,
                       label="deep probe"),
                Line2D([], [], color=C["ink"], linewidth=0.8, label="supervised ceiling (KESTREL)")]
    ax.legend(handles=handles, ncol=3, frameon=False, loc="lower left",
              bbox_to_anchor=(0.0, 0.0), handletextpad=0.3, columnspacing=1.0)
    save(fig, "fig1_es")

# ─────────────────────────────────────────────
# FIGURE 2 — mechanism
# ─────────────────────────────────────────────

def fig2():
    fig, axes = plt.subplots(1, 3, figsize=(5.5, 2.0), gridspec_kw={"width_ratios": [1.0, 1.3, 0.95], "wspace": 0.5})

    # (a) fitness-bottleneck test: log p + length vs embedding (boosted trees, OOD)
    ax = axes[0]; style(ax, "x")
    lp = pd.read_csv(os.path.join(PROBE, "logp_baseline.csv"))
    g = lp[lp.model == "gbt"].groupby(["features", "target"]).r2_ood.mean()
    cf = pd.read_csv(os.path.join(PROBE, "charge_from_logp.csv"))
    cf_g = cf[cf.model == "gbt"].groupby("feature").r2_ood.mean()
    cd = pd.read_csv(os.path.join(PROBE, "charge_decoding.csv"))
    emb_ncpr = cd[(cd.representation == "IDP-ESM2-8M") & (cd.feature == "NCPR")].r2_ood.mean()
    rows = [(TLABEL[t], g[("logp+length", t)], g[("IDP-ESM2-8M", t)]) for t in TARGETS]
    rows.append(("NCPR", cf_g["NCPR"], emb_ncpr))
    y = np.arange(len(rows))[::-1]
    for yi, (lab, a, b) in zip(y, rows):
        ax.plot([max(a, 0), b], [yi, yi], color=C["grid"], linewidth=2.2, zorder=1, solid_capstyle="round")
        ax.plot(max(a, 0), yi, marker="D", ms=4, mfc="white", mec=C["ink"], mew=0.9, ls="", zorder=3)
        ax.plot(b, yi, marker="o", ms=4.6, mfc=C["esm2"], mec=C["ink"], mew=0.5, ls="", zorder=3)
    ax.set_yticks(y, [r[0] for r in rows])
    ax.axhline(y[-1] + 0.5, color=C["grid"], linewidth=0.6)
    ax.set_xlim(-0.02, 1.02)
    ax.set_xlabel(r"OOD $R^2$")
    ax.set_title(r"$\bf{a}$  Fitness proxy", loc="left")
    ax.legend(handles=[Line2D([], [], marker="D", ls="", ms=4, mfc="white", mec=C["ink"], mew=0.9, label=r"$\log p$ + length"),
                       Line2D([], [], marker="o", ls="", ms=4.6, mfc=C["esm2"], mec=C["ink"], mew=0.5, label="embedding")],
              frameon=False, loc="upper center", bbox_to_anchor=(0.42, -0.26), ncol=2, handletextpad=0.2,
              columnspacing=0.8, borderaxespad=0)

    # (b) charge-descriptor decoding (ridge, OOD)
    ax = axes[1]; style(ax)
    feats = ["FCR", "NCPR", "abs_NCPR", "kappa", "SCD"]
    flab = ["FCR", "NCPR", "|NCPR|", r"$\kappa$", "SCD"]
    reps = [("IDP-ESM2-8M", C["esm2"], "o", "IDP-ESM2"), ("random-init", C["random"], "v", "random weights"),
            ("composition", "white", "s", "composition")]
    m = cd.groupby(["representation", "feature"]).r2_ood.mean()
    x = np.arange(len(feats)); off = [-0.2, 0, 0.2]
    for (rep, col, mk, lab), dx in zip(reps, off):
        vals = np.clip([m[(rep, f)] for f in feats], -0.1, None)
        ax.plot(x + dx, vals, marker=mk, ms=4.4, ls="", mfc=col, mec=C["ink"], mew=0.5 if col != "white" else 0.9,
                label=lab, zorder=3)
    ax.set_xticks(x, flab, rotation=35, ha="right", rotation_mode="anchor")
    ax.set_ylim(-0.12, 1.05)
    ax.set_ylabel(r"decoding $R^2$ (linear)")
    ax.set_title(r"$\bf{b}$  Charge features decoded", loc="left")
    ax.legend(frameon=False, loc="lower left", bbox_to_anchor=(-0.02, 0.12), handletextpad=0.2, borderaxespad=0)

    # (c) pretraining gain: frozen (deep probe, C - D) vs fine-tuned (B - A), with bootstrap CIs
    ax = axes[2]; style(ax)
    fr = boot("D_frozen_random", "C_frozen_deep")
    ft = boot("A_scratch", "B_evo_ft")
    x = np.arange(len(TARGETS)); w = 0.34
    for dx, df, fill, lab in [(-w/2, fr, C["esm2"], "frozen"), (w/2, ft, "white", "fine-tuned")]:
        v = df.loc[TARGETS]
        err = np.vstack([v.delta_r2 - v.ci_lo, v.ci_hi - v.delta_r2])
        ax.bar(x + dx, v.delta_r2, width=w, color=fill, edgecolor=C["esm2"] if fill == "white" else "white",
               linewidth=1.0 if fill == "white" else 0.6, label=lab, zorder=2)
        ax.errorbar(x + dx, v.delta_r2, yerr=err, fmt="none", ecolor=C["ink"], elinewidth=0.6, capsize=0, zorder=3)
    ax.axhline(0, color=C["muted"], linewidth=0.6)
    ax.set_xticks(x, [TLABEL[t] for t in TARGETS])
    ax.set_ylabel(r"gain from pretraining, $\Delta R^2$")
    ax.set_title(r"$\bf{c}$  Pretraining gain", loc="left")
    ax.legend(frameon=False, loc="upper left", handletextpad=0.3)
    save(fig, "fig2_mechanism")

# ─────────────────────────────────────────────
# FIGURE A.1 — SeqDance advantage by kingdom
# ─────────────────────────────────────────────

def figA1():
    """Advantage of each simulator-pretrained encoder (frozen, deep probe) over the scratch model, by kingdom."""
    def r2(y, p): return 1 - ((y - p) ** 2).sum() / (((y - y.mean()) ** 2).sum() + 1e-12)
    models = [("G_seqdance_deep", "SeqDance", C["seqdance"]), ("L_geograph_deep", "GeoGraph", C["geograph"])]
    models = [mdl for mdl in models if glob.glob(os.path.join(RES, "arms", mdl[0], f"preds_{mdl[0]}_s*_*.csv"))]
    rows = []
    for arm in ["A_scratch"] + [mdl[0] for mdl in models]:
        for f in glob.glob(os.path.join(RES, "arms", arm, f"preds_{arm}_s*_*.csv")):
            seed = int(re.search(r"_s(\d+)_", f).group(1)); d = pd.read_csv(f)
            for k, grp in d.groupby("kingdom"):
                rows.append({"arm": arm, "seed": seed, "kingdom": k,
                             **{t: r2(grp[f"{t}_true"].values, grp[f"{t}_pred"].values) for t in ("nu", "a0")}})
    df = pd.DataFrame(rows).set_index(["kingdom", "seed", "arm"]).unstack("arm")
    order = ["Mammals", "Plants", "Fungi", "Protists", "Bacteria", "Viruses"]
    fig, axes = plt.subplots(1, 2, figsize=(5.5, 2.2), sharey=True, gridspec_kw={"wspace": 0.12})
    y = np.arange(len(order))[::-1]
    for ax, t in zip(axes, ("nu", "a0")):
        style(ax, "x")
        for (arm, lab, col), dy, mk in zip(models, (0.12, -0.12), ("s", "h")):
            diff = df[(t, arm)] - df[(t, "A_scratch")]
            mu = diff.groupby("kingdom").mean().loc[order]
            se = (diff.groupby("kingdom").std(ddof=1) / np.sqrt(3)).loc[order]
            ax.errorbar(mu.values, y + dy, xerr=se.values, fmt=mk, ms=4.4, mfc=col, mec=C["ink"], mew=0.5,
                        ecolor=C["ink"], elinewidth=0.6, capsize=0, label=lab, zorder=3)
        ax.axvline(0, color=C["muted"], linewidth=0.6)
        ax.set_title(TLABEL[t], loc="left")
        ax.set_xlabel(r"frozen encoder $-$ scratch model, $\Delta R^2$")
    axes[0].set_yticks(y, [k + (" (OOD)" if k == "Viruses" else "") for k in order])
    axes[1].legend(frameon=False, loc="lower right", handletextpad=0.2)
    save(fig, "figA1_kingdom")

# ─────────────────────────────────────────────
# FIGURE A.2 — ES within each kingdom
# ─────────────────────────────────────────────

KORDER = ["Mammals", "Plants", "Fungi", "Protists", "Bacteria", "Viruses"]


def load_preds(arm, split="*"):
    """Per-sequence predictions of all seeds for one arm, with a seed column."""
    out = []
    for f in sorted(glob.glob(os.path.join(RES, "arms", arm, f"preds_{arm}_s*_{split}.csv"))):
        d = pd.read_csv(f)
        d["seed"] = int(re.search(r"_s(\d+)_", f).group(1))
        out.append(d)
    return pd.concat(out, ignore_index=True)


def r2_cols(y, p):
    return 1 - ((y - p) ** 2).sum(0) / ((y - y.mean(0)) ** 2).sum(0)


def kingdom_es(arm, kest, n_boot=1000):
    """
    ES per kingdom with the test predictions of the three seeds pooled (in-distribution
    test sets are 44-270 sequences per seed). ES = pooled R2(arm) / pooled R2(KESTREL)
    on the same rows; 95% interval from a paired bootstrap over distinct sequences.
    """
    a = load_preds(arm)
    m = a.merge(kest, on=["sequence", "seed", "kingdom"], suffixes=("", "_k"))
    assert len(m) == len(a) == len(kest), f"{arm}: prediction rows do not match KESTREL"
    yc = [f"{t}_true" for t in TARGETS]
    pc = [f"{t}_pred" for t in TARGETS]
    kc = [c + "_k" for c in pc]
    rng = np.random.default_rng(0)
    rows = []
    for k in KORDER:
        g = m[m.kingdom == k]
        y, pa, pk = g[yc].values, g[pc].values, g[kc].values
        es = r2_cols(y, pa) / r2_cols(y, pk)
        _, inv = np.unique(g.sequence.values, return_inverse=True)
        groups = [np.flatnonzero(inv == i) for i in range(inv.max() + 1)]
        bs = []
        for _ in range(n_boot):
            pick = np.concatenate([groups[i] for i in rng.integers(0, len(groups), len(groups))])
            bs.append(r2_cols(y[pick], pa[pick]) / r2_cols(y[pick], pk[pick]))
        lo, hi = np.percentile(np.array(bs), [2.5, 97.5], axis=0)
        for t, e, l, h in zip(TARGETS, es, lo, hi):
            rows.append({"arm": arm, "kingdom": k, "n_sequences": len(groups), "target": t,
                         "es": e, "ci_lo": l, "ci_hi": h})
    return pd.DataFrame(rows)


def figA2():
    from matplotlib.colors import LinearSegmentedColormap, to_rgb
    panels = [("E_frozen_shallow", "IDP-ESM2-8M, shallow"), ("C_frozen_deep", "IDP-ESM2-8M, deep"),
              ("J_prott5_shallow", "ProtT5-XL, shallow"), ("I_prott5_deep", "ProtT5-XL, deep")]
    kest = load_preds("K_kestrel")
    es = pd.concat([kingdom_es(arm, kest) for arm, _ in panels], ignore_index=True)
    es.to_csv(os.path.join(SRC, "figA2_kingdom_es.csv"), index=False)

    # sequential, one hue (the IDP-ESM2 blue family), light -> dark; ES clipped to [0.3, 1]
    cmap = LinearSegmentedColormap.from_list(
        "es", ["#f7f4ee", "#cfe2f2", "#8fc1e8", "#4d93cc", "#2a6aa3", "#173f66"])
    vmin, vmax = 0.3, 1.0
    n = es[es.arm == panels[0][0]].groupby("kingdom").n_sequences.first()
    ylab = [f"{k} ({n[k]:,})" if k != "Viruses" else f"Viruses, OOD ({n[k]:,})" for k in KORDER]

    fig = plt.figure(figsize=(5.5, 1.95))
    gs = fig.add_gridspec(1, 5, width_ratios=[1, 1, 1, 1, 0.06], wspace=0.07)
    for j, (arm, title) in enumerate(panels):
        ax = fig.add_subplot(gs[0, j])
        d = es[es.arm == arm]
        M = d.pivot(index="kingdom", columns="target", values="es").loc[KORDER, TARGETS]
        W = (d.pivot(index="kingdom", columns="target", values="ci_hi")
             - d.pivot(index="kingdom", columns="target", values="ci_lo")).loc[KORDER, TARGETS]
        im = ax.imshow(M.values, cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto")
        for i in range(M.shape[0]):
            for c in range(M.shape[1]):
                v = M.values[i, c]
                r, g_, b = to_rgb(cmap(np.clip((v - vmin) / (vmax - vmin), 0, 1)))
                lum = 0.2126 * r + 0.7152 * g_ + 0.0722 * b
                txt = f"{v:.2f}"
                txt = txt[1:] if txt.startswith("0.") else txt
                ax.text(c, i, txt, ha="center", va="center", fontsize=5.6,
                        color="white" if lum < 0.45 else C["ink"],
                        style="italic" if W.values[i, c] > 0.4 else "normal")
        # 1px surface gaps between cells, a wider one before the OOD row
        ax.set_xticks(np.arange(-0.5, M.shape[1]), minor=True)
        ax.set_yticks(np.arange(-0.5, M.shape[0]), minor=True)
        ax.grid(which="minor", color="white", linewidth=0.8)
        ax.axhline(len(KORDER) - 1.5, color="white", linewidth=2.4)
        ax.tick_params(which="minor", length=0)
        ax.tick_params(which="major", length=0, pad=2)
        for s in ax.spines.values():
            s.set_visible(False)
        ax.set_xticks(range(len(TARGETS)), [TLABEL[t] for t in TARGETS])
        ax.set_yticks(range(len(KORDER)), ylab if j == 0 else [])
        ax.set_title(title, fontsize=6.8, pad=3)
    cax = fig.add_subplot(gs[0, 4])
    cb = fig.colorbar(im, cax=cax, ticks=[0.4, 0.6, 0.8, 1.0])
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=2, width=0.5, labelsize=6)
    cb.set_label("ES", labelpad=2)
    save(fig, "figA2_kingdom_es")

# ─────────────────────────────────────────────
# FIGURE A.3 — where the shallow probe's excess error falls
# ─────────────────────────────────────────────

RES_CLASSES = [("acidic", "DE"), ("basic", "KR"), ("aliphatic", "AILMV"), ("polar", "STNQ"),
               ("Gly", "G"), ("Pro", "P"), ("aromatic", "FWY")]
NCPR_EDGES = [-np.inf, -0.05, 0.05, 0.15, np.inf]
NCPR_LABELS = ["< −0.05", "−0.05\nto 0.05", "0.05\nto 0.15", "> 0.15"]


def figA3():
    """
    Viral set; predictions averaged over the three seeds. Excess error of a frozen probe =
    |error| - |KESTREL error| on the same sequence, divided by the target's s.d. on the
    viral set. (a, b) mean excess error by NCPR bin; (c) residue-class composition of the
    worst decile of excess error on nu, relative to the whole viral set.
    """
    arms = {"K": "K_kestrel", "E": "E_frozen_shallow", "C": "C_frozen_deep"}
    P = {k: load_preds(a, "ood_viruses").groupby("sequence").mean(numeric_only=True) for k, a in arms.items()}
    idx = P["K"].index
    bender = (pd.read_csv(BENDER, usecols=["sequence", "FCR", "NCPR"])
              .drop_duplicates("sequence").set_index("sequence").loc[idx])
    ncpr_bin = pd.cut(bender.NCPR, NCPR_EDGES, labels=False).values
    comp = pd.DataFrame({lab: [sum(s.count(a) for a in aa) / len(s) for s in idx]
                         for lab, aa in RES_CLASSES}, index=idx) * 100
    rng = np.random.default_rng(0)

    def excess(k, t):
        y = P["K"][f"{t}_true"]
        return (((P[k].loc[idx, f"{t}_pred"] - y).abs() - (P["K"][f"{t}_pred"] - y).abs())
                / y.std()).values

    def mean_ci(v, n_boot=2000):
        bs = [rng.choice(v, len(v)).mean() for _ in range(n_boot)]
        return v.mean(), *np.percentile(bs, [2.5, 97.5])

    rows = []
    fig = plt.figure(figsize=(5.5, 2.1))
    gs = fig.add_gridspec(1, 4, width_ratios=[1, 1, 0.22, 1.0], wspace=0.34)
    axes = [fig.add_subplot(gs[0, 0]), None, fig.add_subplot(gs[0, 3])]
    axes[1] = fig.add_subplot(gs[0, 1], sharey=axes[0])
    lims = []
    probes = [("E", "shallow probe", "white", 1.2, C["esm2"], -0.12),
              ("C", "deep probe", C["esm2"], 0.5, C["ink"], 0.12)]
    for ax, t, letter in zip(axes[:2], ("nu", "a0"), ("a", "b")):
        style(ax)
        x = np.arange(len(NCPR_LABELS))
        for k, lab, fc, mew, ec, dx in probes:
            ex = excess(k, t)
            stats = np.array([mean_ci(ex[ncpr_bin == b]) for b in range(len(NCPR_LABELS))])
            ax.errorbar(x + dx, stats[:, 0], yerr=[stats[:, 0] - stats[:, 1], stats[:, 2] - stats[:, 0]],
                        fmt="o", ms=4.4, mfc=fc, mec=ec, mew=mew, ecolor=C["esm2"], elinewidth=0.8,
                        capsize=0, label=lab, zorder=3)
            lims += [stats[:, 1].min(), stats[:, 2].max()]
            for b in range(len(NCPR_LABELS)):
                rows.append({"panel": letter, "target": t, "probe": lab, "ncpr_bin": NCPR_LABELS[b].replace("\n", " "),
                             "n": int((ncpr_bin == b).sum()), "mean": stats[b, 0], "ci_lo": stats[b, 1],
                             "ci_hi": stats[b, 2]})
        ax.axhline(0, color=C["muted"], linewidth=0.6)
        counts = [int((ncpr_bin == b).sum()) for b in range(len(NCPR_LABELS))]
        ax.set_xticks(x, [f"{l}\n(n={c})" for l, c in zip(NCPR_LABELS, counts)], fontsize=5.6)
        ax.set_xlabel("NCPR", labelpad=2)
        ax.set_title(rf"$\bf{{{letter}}}$  {TLABEL[t]}", loc="left")
    axes[0].set_ylabel("excess |error| vs. KESTREL (s.d.)")
    pad = 0.04 * (max(lims) - min(lims))
    axes[0].set_ylim(min(lims) - pad, max(lims) + pad)
    plt.setp(axes[1].get_yticklabels(), visible=False)

    # (c) composition of the worst decile of excess error on nu
    ax = axes[2]; style(ax, "x")
    y = np.arange(len(RES_CLASSES))[::-1]
    for k, lab, fc, mew, ec, dy in probes:
        ex = excess(k, "nu")
        top = np.flatnonzero(ex >= np.quantile(ex, 0.9))
        base = comp.mean()
        diff = comp.iloc[top].mean() - base
        bs = np.array([(comp.iloc[rng.choice(top, len(top))].mean() - base).values for _ in range(2000)])
        lo, hi = np.percentile(bs, [2.5, 97.5], axis=0)
        ax.errorbar(diff.values, y - dy, xerr=[diff.values - lo, hi - diff.values], fmt="o", ms=4.4,
                    mfc=fc, mec=ec, mew=mew, ecolor=C["esm2"], elinewidth=0.8, capsize=0, zorder=3)
        for c, lab_c in enumerate(comp.columns):
            rows.append({"panel": "c", "target": "nu", "probe": lab, "residue_class": lab_c,
                         "n": len(top), "mean": diff.values[c], "ci_lo": lo[c], "ci_hi": hi[c],
                         "viral_mean_pct": base.values[c]})
    ax.axvline(0, color=C["muted"], linewidth=0.6)
    ax.set_yticks(y, [lab for lab, _ in RES_CLASSES])
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("composition vs. all viral (pct. points)")
    ax.set_title(r"$\bf{c}$  Worst 10% on $\nu$", loc="left")
    axes[0].legend(handles=[Line2D([], [], marker="o", ls="", ms=4.4, mfc=fc, mec=ec, mew=mew, label=lab)
                            for _, lab, fc, mew, ec, _ in probes],
                   frameon=False, loc="upper right", handletextpad=0.2, borderaxespad=0.1)
    pd.DataFrame(rows).to_csv(os.path.join(SRC, "figA3_errors.csv"), index=False)

    # numbers quoted in the appendix text
    from scipy.stats import spearmanr
    for t in ("nu", "a0"):
        for k in ("E", "C"):
            ex = excess(k, t)
            neg = ex[ncpr_bin == 0].sum() / ex.sum()
            print(f"  {t} {k}: rho(FCR)={spearmanr(ex, bender.FCR).statistic:+.2f} "
                  f"rho(|NCPR|)={spearmanr(ex, bender.NCPR.abs()).statistic:+.2f} "
                  f"share of total excess in NCPR<-0.05: {neg:.2f}")
    save(fig, "figA3_errors")


# ─────────────────────────────────────────────
# FIGURE A.4 — parity plots on the viral set
# ─────────────────────────────────────────────

def figA4():
    """
    Predicted vs true nu and A0 on the viral set (all three seeds pooled, 3 x 1,015 points).
    Each panel gives the mean over seeds of R^2 and of the least-squares slope of predicted
    on true; the dark line is the mean prediction in bins of the true value, with bins at
    quantiles 0, 1, 3, 10, 25, 50, 75, 90, 97, 99 and 100% so that the tails stay visible.
    """
    models = [("K_kestrel", "KESTREL", C["kestrel"]),
              ("E_frozen_shallow", "IDP-ESM2-8M, shallow", C["esm2"]),
              ("C_frozen_deep", "IDP-ESM2-8M, deep", C["esm2"]),
              ("L_geograph_deep", "GeoGraph-2.2M, deep", C["geograph"])]
    preds = {arm: load_preds(arm, "ood_viruses") for arm, _, _ in models}
    fig, axes = plt.subplots(2, 4, figsize=(5.5, 2.95), gridspec_kw={"wspace": 0.12, "hspace": 0.32})
    rows = []
    for r, t in enumerate(("nu", "a0")):
        y_all = preds["K_kestrel"][f"{t}_true"].values
        allv = np.concatenate([y_all] + [preds[a][f"{t}_pred"].values for a, _, _ in models])
        lo, hi = allv.min(), allv.max()
        pad = 0.04 * (hi - lo)
        lim = (lo - pad, hi + pad)
        for c, (arm, lab, col) in enumerate(models):
            ax = axes[r, c]
            d = preds[arm]
            ax.plot(lim, lim, color=C["muted"], linewidth=0.6, zorder=1)
            ax.scatter(d[f"{t}_true"], d[f"{t}_pred"], s=1.2, color=col, alpha=0.35,
                       linewidths=0, rasterized=True, zorder=2)
            # binned mean prediction, with finer bins in the tails
            q = pd.qcut(d[f"{t}_true"], [0, .01, .03, .1, .25, .5, .75, .9, .97, .99, 1], labels=False)
            g = d.groupby(q)[[f"{t}_true", f"{t}_pred"]].mean()
            ax.plot(g[f"{t}_true"], g[f"{t}_pred"], color=C["ink"], linewidth=1.0, marker="o",
                    ms=1.8, zorder=3)
            per_seed = []
            for _, ds in d.groupby("seed"):
                yy, pp = ds[f"{t}_true"].values, ds[f"{t}_pred"].values
                per_seed.append((1 - ((yy - pp) ** 2).sum() / ((yy - yy.mean()) ** 2).sum(),
                                 np.polyfit(yy, pp, 1)[0]))
            r2m, slope = np.mean(per_seed, axis=0)
            rows.append({"target": t, "model": lab, "r2_mean": r2m, "slope_mean": slope})
            ax.text(0.04, 0.96, f"$R^2$ {r2m:.2f}\nslope {slope:.2f}", transform=ax.transAxes,
                    ha="left", va="top", fontsize=5.8, color=C["ink"], linespacing=1.15)
            ax.set_xlim(lim)
            ax.set_ylim(lim)
            ax.set_aspect("equal")
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
            ax.tick_params(labelsize=5.6, length=2, pad=1.5)
            ax.locator_params(nbins=3)
            if c > 0:
                ax.set_yticklabels([])
            else:
                ax.set_ylabel(f"predicted {TLABEL[t]}", labelpad=1.5)
            ax.set_xlabel(f"true {TLABEL[t]}", labelpad=1.0)
            if r == 0:
                ax.set_title(lab, fontsize=6.6, pad=3)
    pd.DataFrame(rows).to_csv(os.path.join(SRC, "figA4_parity.csv"), index=False)
    save(fig, "figA4_parity")


if __name__ == "__main__":
    fig0(); fig1(); fig2(); figA1(); figA2()
    if os.path.exists(BENDER):
        figA3()
    else:
        print(f"figA3 skipped: BENDER table not found at {BENDER} (set BENDER_CSV)")
    figA4()
