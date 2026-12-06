#!/usr/bin/env python3
"""compare.py - put two analysed systems (e.g. WT and K120R) on the same plots.
Usage: python compare.py ~/p53/results_WT ~/p53_K120R/results_K120R --labels WT K120R --out compare"""
import argparse, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REGIONS = [("TAD", 1, 61), ("PRR", 64, 92), ("DBD", 94, 292),
           ("Linker", 293, 324), ("TET", 325, 356), ("CTD", 357, 393)]

def load(d, name):
    return np.loadtxt(os.path.join(d, name), delimiter=",", skiprows=1)

def block_se(x, nblocks=5):
    """Standard error from block averages (frames next to each other are correlated)."""
    b = np.array([blk.mean() for blk in np.array_split(x, nblocks)])
    return b.std(ddof=1) / np.sqrt(nblocks)

def shade(ax):
    for name, s, e in REGIONS:
        if name in ("DBD", "TET"):
            ax.axvspan(s, e, color="0.9", zorder=0)
        ax.text((s + e) / 2, 1.0, name, transform=ax.get_xaxis_transform(),
                ha="center", va="bottom", fontsize=8)

p = argparse.ArgumentParser()
p.add_argument("dir_a"); p.add_argument("dir_b")
p.add_argument("--labels", nargs=2, default=["WT", "mutant"])
p.add_argument("--out", default="compare")
p.add_argument("--skip-ns", type=float, default=10.0)
a = p.parse_args()
os.makedirs(a.out, exist_ok=True)
A, B = a.labels
dirs = {A: a.dir_a, B: a.dir_b}
col = {A: "tab:blue", B: "tab:red"}
data = {k: {f: load(d, f + ".csv") for f in ("rmsf", "rg", "tail_dbd_contacts")}
        for k, d in dirs.items()}
cmap = {k: np.loadtxt(os.path.join(d, "contact_map.csv"), delimiter=",") for k, d in dirs.items()}

# 1. RMSF overlay + difference
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9, 5.5), sharex=True,
                               gridspec_kw={"height_ratios": [2, 1]})
shade(ax1)
for k in (A, B):
    ax1.plot(data[k]["rmsf"][:, 0], data[k]["rmsf"][:, 1], lw=1, color=col[k], label=k)
ax1.axvline(120, color="k", ls=":", lw=0.8)
ax1.set(ylabel="RMSF (nm)"); ax1.legend(frameon=False)
diff = data[B]["rmsf"][:, 1] - data[A]["rmsf"][:, 1]
ax2.bar(data[A]["rmsf"][:, 0], diff, width=1, color=np.where(diff > 0, "tab:red", "tab:blue"))
ax2.axhline(0, color="k", lw=0.6); ax2.axvline(120, color="k", ls=":", lw=0.8)
ax2.set(xlabel="Residue", ylabel=f"{B} - {A} (nm)", xlim=(1, 393))
fig.suptitle("Flexibility per residue"); fig.tight_layout()
fig.savefig(f"{a.out}/rmsf_compare.png", dpi=150); plt.close(fig)

# 2. Radius of gyration: time series + distribution
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.8), gridspec_kw={"width_ratios": [2, 1]})
rg_stats = {}
for k in (A, B):
    t, rg = data[k]["rg"][:, 0], data[k]["rg"][:, 1]
    ax1.plot(t, rg, lw=0.8, color=col[k], label=k, alpha=0.8)
    keep = rg[t >= a.skip_ns]
    ax2.hist(keep, bins=30, alpha=0.5, color=col[k], label=k, density=True)
    rg_stats[k] = (keep.mean(), block_se(keep))
ax1.set(xlabel="Time (ns)", ylabel="Rg (nm)", title="Radius of gyration"); ax1.legend(frameon=False)
ax2.set(xlabel="Rg (nm)", ylabel="Probability", title=f"Distribution (t >= {a.skip_ns:g} ns)")
fig.tight_layout(); fig.savefig(f"{a.out}/rg_compare.png", dpi=150); plt.close(fig)

# 3. Contacts with the DNA-binding domain
fig, ax = plt.subplots(figsize=(9, 3.5))
shade(ax)
for k in (A, B):
    c = data[k]["tail_dbd_contacts"]
    ax.plot(c[:, 0], c[:, 1], lw=1, color=col[k], label=k)
ax.set(xlabel="Residue", ylabel="Fraction of frames", xlim=(1, 393), ylim=(0, 1))
ax.set_title("How often each residue touches the DNA-binding domain", pad=14)
ax.legend(frameon=False); fig.tight_layout()
fig.savefig(f"{a.out}/dbd_contacts_compare.png", dpi=150); plt.close(fig)

# 4. Contact map difference
dm = cmap[B] - cmap[A]
fig, ax = plt.subplots(figsize=(6, 5.2))
im = ax.imshow(dm, origin="lower", cmap="RdBu_r", vmin=-0.5, vmax=0.5, extent=[0.5, 393.5, 0.5, 393.5])
for _, s, e in REGIONS:
    ax.axhline(s, color="0.5", lw=0.3); ax.axvline(s, color="0.5", lw=0.3)
ax.axhline(120, color="k", ls=":", lw=0.6); ax.axvline(120, color="k", ls=":", lw=0.6)
fig.colorbar(im, ax=ax, label=f"Contact frequency: {B} - {A}")
ax.set(xlabel="Residue", ylabel="Residue", title="Contact map difference (red = more in " + B + ")")
fig.tight_layout(); fig.savefig(f"{a.out}/contact_map_diff.png", dpi=150); plt.close(fig)

# 5. Summary
r = data[A]["rmsf"][:, 0].astype(int)
lines = [f"Comparison: {A} vs {B}  (averages use t >= {a.skip_ns:g} ns; one run each)",
         f"Radius of gyration: {A} {rg_stats[A][0]:.2f} +/- {rg_stats[A][1]:.2f} nm | "
         f"{B} {rg_stats[B][0]:.2f} +/- {rg_stats[B][1]:.2f} nm  (+/- = block standard error)",
         "Per region:            RMSF (nm)              touching DBD (fraction)"]
for name, s, e in REGIONS:
    m = (r >= s) & (r <= e)
    ra, rb = data[A]["rmsf"][m, 1].mean(), data[B]["rmsf"][m, 1].mean()
    ca, cb = data[A]["tail_dbd_contacts"][m, 1].mean(), data[B]["tail_dbd_contacts"][m, 1].mean()
    lines.append(f"  {name:7s} {A} {ra:.3f}  {B} {rb:.3f}   |   {A} {ca:.2f}  {B} {cb:.2f}")
i120 = np.where(r == 120)[0][0]
lines.append(f"  Residue 120: RMSF {A} {data[A]['rmsf'][i120, 1]:.3f}  {B} {data[B]['rmsf'][i120, 1]:.3f}")
near = (r >= 110) & (r <= 130)
lines.append(f"  Contacts made by residues 110-130 (sum over partners): "
             f"{A} {cmap[A][near].sum():.1f}  {B} {cmap[B][near].sum():.1f}")
big = np.argsort(-np.abs(dm[np.triu_indices(len(r), 3)]))[:5]
iu = np.triu_indices(len(r), 3)
lines.append("  Largest contact changes (residue pair: change in fraction of frames):")
for k in big:
    i, j = iu[0][k], iu[1][k]
    lines.append(f"    {r[i]:3d}-{r[j]:3d}: {dm[i, j]:+.2f}")
text = "\n".join(lines)
open(f"{a.out}/summary.txt", "w").write(text + "\n")
print(text)
