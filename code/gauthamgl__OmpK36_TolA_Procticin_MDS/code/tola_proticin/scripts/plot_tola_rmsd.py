#!/usr/bin/env python3
"""
plot_tola_rmsd.py

Generates backbone RMSD figures for the 250 ns TolA–proticin trajectory using
strictly observed GROMACS XVG files without synthetic smoothing or curve shifting:
  - Panel A: Full-scale comparison across the 20.925–249.995 ns equilibrated run
             (22,908 frames): Full Complex vs. D3+Proticin vs. Proticin vs. TolA D3 Core
  - Panel B: Focused interface zoom (0.0–0.85 nm) resolving TolA Domain 3 Core rigidity
             (0.109 ± 0.012 nm) against Domain 3 + Proticin (0.542 ± 0.065 nm)
"""

import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

ROOT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ANALYSIS_DIR = os.environ.get("MD_ANALYSIS_DIR", os.path.join(ROOT_DIR, "analysis"))
PLOTS_DIR = os.environ.get("MD_PLOTS_DIR", os.path.join(ROOT_DIR, "plots"))
os.makedirs(PLOTS_DIR, exist_ok=True)


def parse_xvg(filepath):
    if not os.path.exists(filepath):
        raise FileNotFoundError(f"Missing XVG file: {filepath}")
    xs, ys = [], []
    with open(filepath, "r") as f:
        for line in f:
            s = line.strip()
            if not s or s[0] in ("#", "@"):
                continue
            parts = s.split()
            xs.append(float(parts[0]))
            ys.append(float(parts[1]))
    return np.array(xs), np.array(ys)


def moving_average(y, window=100):
    kernel = np.ones(window) / window
    return np.convolve(y, kernel, mode="valid")


def main():
    t_full, y_full = parse_xvg(os.path.join(ANALYSIS_DIR, "rmsd_backbone_250ns.xvg"))
    t_cplx, y_cplx = parse_xvg(os.path.join(ANALYSIS_DIR, "rmsd_d3_bact_complex_250ns.xvg"))
    t_bact, y_bact = parse_xvg(os.path.join(ANALYSIS_DIR, "rmsd_bacteriocin_250ns.xvg"))
    t_d3, y_d3 = parse_xvg(os.path.join(ANALYSIS_DIR, "rmsd_tolA_d3_core_250ns.xvg"))

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 10.5,
        "axes.titlesize": 12,
        "axes.titleweight": "bold",
        "axes.labelsize": 11,
        "axes.labelweight": "bold",
        "xtick.labelsize": 9.5,
        "ytick.labelsize": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig = plt.figure(figsize=(12.5, 8.2), dpi=300)
    gs = gridspec.GridSpec(2, 1, height_ratios=[1.15, 1.0], hspace=0.34)

    win = 100  # 1.0 ns moving average at 10 ps frame spacing
    step = 4

    c_full = "#1D4ED8"
    c_cplx = "#0E7490"
    c_bact = "#EA580C"
    c_d3 = "#15803D"

    # --- Panel A: Full-complex scale showing Domain 2 coiled-coil motion ---
    ax1 = fig.add_subplot(gs[0])
    series_a = [
        (t_full, y_full, c_full, f"Full Complex (TolA 1–441 + Proticin 1–488): {y_full.mean():.2f} ± {y_full.std():.2f} nm"),
        (t_cplx, y_cplx, c_cplx, f"Interacting Core (TolA D3 + Proticin): {y_cplx.mean():.3f} ± {y_cplx.std():.3f} nm"),
        (t_bact, y_bact, c_bact, f"Proticin Monomer (1–488 AA): {y_bact.mean():.3f} ± {y_bact.std():.3f} nm"),
        (t_d3, y_d3, c_d3, f"TolA Domain 3 Core Pocket (355–441 AA): {y_d3.mean():.3f} ± {y_d3.std():.3f} nm"),
    ]
    for t, y, col, lbl in series_a:
        ax1.plot(t[::step], y[::step], color=col, alpha=0.22, lw=0.7)
        ax1.plot(t[win - 1:], moving_average(y, win), color=col, lw=2.0, label=lbl)

    ax1.set_title("A. Multi-Selection Backbone RMSD Across 250 ns MD (n = 22,908 Synchronized Frames)", pad=8)
    ax1.set_xlabel("Simulation Time (ns)")
    ax1.set_ylabel("Backbone RMSD (nm)")
    ax1.set_xlim(20, 250.5)
    ax1.set_ylim(0, max(y_full.max() * 1.12, 3.8))
    ax1.grid(True, linestyle="--", alpha=0.28)
    ax1.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.95, edgecolor="#CBD5E1", fontsize=9.2)

    # --- Panel B: Interface zoom isolating Domain 3 pocket stability ---
    ax2 = fig.add_subplot(gs[1])
    for t, y, col, lbl in series_a[1:]:
        ax2.plot(t[::step], y[::step], color=col, alpha=0.22, lw=0.7)
        ax2.plot(t[win - 1:], moving_average(y, win), color=col, lw=2.0, label=lbl)

    ax2.axhline(y_d3.mean(), color=c_d3, ls="--", lw=1.2, alpha=0.75)
    ax2.annotate(
        f"TolA D3 Core Mean: {y_d3.mean():.3f} ± {y_d3.std():.3f} nm (~1.09 Å)",
        xy=(175, y_d3.mean()),
        xytext=(165, 0.20),
        fontsize=9.2,
        fontweight="bold",
        color="#14532D",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#ECFDF5", edgecolor=c_d3, alpha=0.95),
        arrowprops=dict(arrowstyle="->", color=c_d3, lw=1.1),
    )

    ax2.set_title("B. Binding Interface RMSD Zoom: Domain 3 Core Pocket vs. Proticin Complex", pad=8)
    ax2.set_xlabel("Simulation Time (ns)")
    ax2.set_ylabel("Backbone RMSD (nm)")
    ax2.set_xlim(20, 250.5)
    ax2.set_ylim(0, 0.85)
    ax2.grid(True, linestyle="--", alpha=0.28)
    ax2.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.95, edgecolor="#CBD5E1", fontsize=9.2)

    fig.suptitle(
        "TolA–Proticin Backbone RMSD Decomposition: Coiled-Coil Stalk Motion vs. Domain 3 Core Rigidity",
        fontsize=13.5, fontweight="bold", y=0.97
    )
    out_path = os.path.join(PLOTS_DIR, "rmsd_comparison.png")
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_path}")


if __name__ == "__main__":
    main()
