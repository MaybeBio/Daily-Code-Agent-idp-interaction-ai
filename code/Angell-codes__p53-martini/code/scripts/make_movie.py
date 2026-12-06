#!/usr/bin/env python3
"""make_movie.py - turn the p53 trajectory into an animated GIF (no viewer needed).
Usage: python make_movie.py p53_protein.gro p53_movie.xtc p53_movie.gif ["Title"]
Blue = DNA-binding domain, green = tetramerization domain, orange = floppy regions."""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
import MDAnalysis as mda

gro, xtc, out = sys.argv[1], sys.argv[2], sys.argv[3]
title = sys.argv[4] if len(sys.argv) > 4 else "p53 (Martini 3)"
u = mda.Universe(gro, xtc)
bb = u.select_atoms("name BB")
r = bb.resids
colors = np.where((r >= 94) & (r <= 292), "tab:blue",
         np.where((r >= 325) & (r <= 356), "tab:green", "tab:orange"))
dbd = (r >= 94) & (r <= 292)

frames = range(0, len(u.trajectory), 5)          # every 5th frame = every 0.5 ns
pos, times = [], []
for ts in u.trajectory[::5]:
    x = bb.positions / 10.0                        # Angstrom -> nm
    pos.append(x - x[dbd].mean(axis=0))            # keep the DNA-binding domain in the middle
    times.append(ts.time / 1000.0)
lim = np.percentile(np.abs(np.concatenate(pos)), 99.5)

fig = plt.figure(figsize=(5, 5))
ax = fig.add_subplot(projection="3d")

def draw(i):
    ax.cla()
    x = pos[i]
    ax.plot(x[:, 0], x[:, 1], x[:, 2], color="0.6", lw=0.6)
    ax.scatter(x[:, 0], x[:, 1], x[:, 2], c=colors, s=12, depthshade=False)
    ax.set(xlim=(-lim, lim), ylim=(-lim, lim), zlim=(-lim, lim))
    ax.set_axis_off()
    ax.view_init(elev=20, azim=30 + i * 0.5)       # slow rotation
    ax.set_title(f"{title}   t = {times[i]:.1f} ns", fontsize=10)

anim = FuncAnimation(fig, draw, frames=len(pos))
anim.save(out, writer=PillowWriter(fps=15), dpi=80)
print(f"Saved {out} ({len(pos)} frames)")
