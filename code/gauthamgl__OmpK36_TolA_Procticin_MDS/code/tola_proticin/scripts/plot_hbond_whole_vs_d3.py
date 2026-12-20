#!/usr/bin/env python3
"""
plot_hbond_whole_vs_d3.py
Compare intermolecular hydrogen bonds between:
  1. Whole TolA (Chain A, 1-441) <-> Proticin (Chain B, 1-488)   [analysis/hbnum.xvg]
  2. TolA Domain 3 Core (355-441) <-> Proticin (Chain B, 1-488)  [analysis/hbond_d3_bact_num.xvg]
Uses strictly observed GROMACS trajectory frames (20.925 to 249.995 ns, n = 22,908 frames).
"""

import os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

WORKSPACE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ANALYSIS_DIR = os.path.join(WORKSPACE_DIR, "analysis")
PLOTS_DIR = os.path.join(WORKSPACE_DIR, "plots")
os.makedirs(PLOTS_DIR, exist_ok=True)


def parse_xvg(path):
    xs, ys = [], []
    with open(path, "r") as f:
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
    t_whole, y_whole = parse_xvg(os.path.join(ANALYSIS_DIR, "hbnum.xvg"))
    t_d3, y_d3 = parse_xvg(os.path.join(ANALYSIS_DIR, "hbond_d3_bact_num.xvg"))
    assert np.allclose(t_whole, t_d3), "Timestamps between Whole and D3 XVG files must match!"

    diff = y_whole - y_d3
    d3_share_pct = 100.0 * y_d3.mean() / y_whole.mean()

    # 1.0 ns moving average (dt = 0.01 ns -> 100 frames)
    win = 100
    t_ma = t_whole[win - 1:]
    ma_whole = moving_average(y_whole, win)
    ma_d3 = moving_average(y_d3, win)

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

    fig = plt.figure(figsize=(13.5, 9.2), dpi=300)
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.25, 1.0], hspace=0.34, wspace=0.25)

    c_whole = "#1D4ED8"   # Deep blue
    c_d3 = "#15803D"      # Deep emerald green
    c_diff = "#F59E0B"    # Amber highlight for stalk/linker contribution

    # --- Panel A (top full width): Time Series Comparison ---
    ax_ts = fig.add_subplot(gs[0, :])
    step = 4  # Plot every 40 ps for crisp raw envelope without over-plotting
    ax_ts.plot(t_whole[::step], y_whole[::step], color=c_whole, alpha=0.16, lw=0.7)
    ax_ts.plot(t_d3[::step], y_d3[::step], color=c_d3, alpha=0.18, lw=0.7)

    ax_ts.fill_between(
        t_ma, ma_d3, ma_whole, color=c_diff, alpha=0.22,
        label=f"TolA Domain 1/2/Linker Auxiliary Contacts (Mean diff: {diff.mean():.2f} ± {diff.std():.2f} H-bonds; {100-d3_share_pct:.1f}%)"
    )
    ax_ts.plot(
        t_ma, ma_whole, color=c_whole, lw=2.2,
        label=f"Whole TolA (1–441) ↔ Proticin (1 ns MA | Mean: {y_whole.mean():.2f} ± {y_whole.std():.2f}, range {int(y_whole.min())}–{int(y_whole.max())})"
    )
    ax_ts.plot(
        t_ma, ma_d3, color=c_d3, lw=2.2,
        label=f"TolA Domain 3 Core (355–441) ↔ Proticin (1 ns MA | Mean: {y_d3.mean():.2f} ± {y_d3.std():.2f}, range {int(y_d3.min())}–{int(y_d3.max())}; {d3_share_pct:.1f}%)"
    )

    ax_ts.axhline(y_whole.mean(), color=c_whole, ls="--", lw=1.1, alpha=0.65)
    ax_ts.axhline(y_d3.mean(), color=c_d3, ls=":", lw=1.2, alpha=0.75)

    ax_ts.set_title("A. Intermolecular Hydrogen Bonds Across 250 ns MD: Whole TolA vs. Domain 3 Core", pad=10)
    ax_ts.set_xlabel("Simulation Time (ns)")
    ax_ts.set_ylabel("Number of Hydrogen Bonds")
    ax_ts.set_xlim(20, 250.5)
    ax_ts.set_ylim(0, 29)
    ax_ts.grid(True, linestyle="--", alpha=0.28)
    ax_ts.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.95, edgecolor="#CBD5E1", fontsize=9.2)

    # --- Panel B (bottom left): Probability Distribution ---
    ax_dist = fig.add_subplot(gs[1, 0])
    bins = np.arange(1, 30) - 0.5
    ax_dist.hist(y_whole, bins=bins, density=True, color=c_whole, alpha=0.40, edgecolor=c_whole, lw=0.9,
                 label=f"Whole TolA ↔ Proticin (μ = {y_whole.mean():.2f}, σ = {y_whole.std():.2f})")
    ax_dist.hist(y_d3, bins=bins, density=True, color=c_d3, alpha=0.45, edgecolor=c_d3, lw=0.9,
                 label=f"TolA D3 Core ↔ Proticin (μ = {y_d3.mean():.2f}, σ = {y_d3.std():.2f})")

    # Smooth Gaussian overlays
    xg = np.linspace(1, 29, 300)
    g_w = (1.0 / (y_whole.std() * np.sqrt(2 * np.pi))) * np.exp(-0.5 * ((xg - y_whole.mean()) / y_whole.std()) ** 2)
    g_d = (1.0 / (y_d3.std() * np.sqrt(2 * np.pi))) * np.exp(-0.5 * ((xg - y_d3.mean()) / y_d3.std()) ** 2)
    ax_dist.plot(xg, g_w, color=c_whole, lw=2.0)
    ax_dist.plot(xg, g_d, color=c_d3, lw=2.0)

    ax_dist.set_title("B. H-Bond Occupancy Distribution (n = 22,908 Frames)", pad=10)
    ax_dist.set_xlabel("Interface Hydrogen Bond Count")
    ax_dist.set_ylabel("Probability Density")
    ax_dist.set_xlim(1, 27)
    ax_dist.set_ylim(0, 0.21)
    ax_dist.grid(True, linestyle="--", alpha=0.28)
    ax_dist.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.95, edgecolor="#CBD5E1", fontsize=9.0)

    # --- Panel C (bottom right): Block-Wise Window Comparison ---
    ax_blk = fig.add_subplot(gs[1, 1])
    blocks = [(20.9, 50.0, "21–50 ns"), (50.0, 100.0, "50–100 ns"), (100.0, 150.0, "100–150 ns"),
              (150.0, 200.0, "150–200 ns"), (200.0, 250.0, "200–250 ns")]
    w_means, w_stds, d_means, d_stds, b_labels, shares = [], [], [], [], [], []
    for a, b, lbl in blocks:
        m = (t_whole >= a) & (t_whole <= b)
        wm, dm = y_whole[m].mean(), y_d3[m].mean()
        w_means.append(wm)
        w_stds.append(y_whole[m].std())
        d_means.append(dm)
        d_stds.append(y_d3[m].std())
        b_labels.append(lbl)
        shares.append(100.0 * dm / wm)

    xb = np.arange(len(blocks))
    bw = 0.36
    b1 = ax_blk.bar(xb - bw / 2, w_means, bw, yerr=w_stds, capsize=3.5, color=c_whole, alpha=0.88,
                    edgecolor="#0F172A", lw=0.7, error_kw=dict(lw=1.1, capthick=1.0), label="Whole TolA ↔ Proticin")
    b2 = ax_blk.bar(xb + bw / 2, d_means, bw, yerr=d_stds, capsize=3.5, color=c_d3, alpha=0.88,
                    edgecolor="#0F172A", lw=0.7, error_kw=dict(lw=1.1, capthick=1.0), label="TolA D3 Core ↔ Proticin")

    for i in range(len(blocks)):
        ax_blk.text(xb[i] - bw / 2, w_means[i] + w_stds[i] + 0.45, f"{w_means[i]:.1f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold", color=c_whole)
        ax_blk.text(xb[i] + bw / 2, d_means[i] + d_stds[i] + 0.45, f"{d_means[i]:.1f}\n({shares[i]:.0f}%)", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=c_d3)

    ax_blk.set_title("C. Time-Block Averages & Domain 3 Share", pad=10)
    ax_blk.set_xlabel("Trajectory Window")
    ax_blk.set_ylabel("Mean H-Bonds (± SD)")
    ax_blk.set_xticks(xb)
    ax_blk.set_xticklabels(b_labels)
    ax_blk.set_ylim(0, 22.5)
    ax_blk.grid(True, axis="y", linestyle="--", alpha=0.28)
    ax_blk.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.95, edgecolor="#CBD5E1", fontsize=9.0)

    fig.suptitle(
        "TolA–Proticin Interface Hydrogen Bond Comparison: Domain 3 Core (355–441) vs. Whole TolA (1–441)",
        fontsize=13.5, fontweight="bold", y=0.96
    )

    out_paths = [os.path.join(PLOTS_DIR, "hbonds_tolA_full_vs_d3_proticin.png")]
    for p in out_paths:
        fig.savefig(p, dpi=300, bbox_inches="tight")
        print(f"Saved: {p}")
    plt.close(fig)


if __name__ == "__main__":
    main()
