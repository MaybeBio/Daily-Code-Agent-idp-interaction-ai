"""Snapshots and movies of the anchored chain, drawn from saved trajectories (no new simulation).

The simulation is fully 3D, with the cylinder axis along z.
We draw two orthographic views, both with the cylinder at the bottom and height above the surface pointing up:

  end view   looking along the cylinder axis; the cylinder is a disc.
  side view  looking across the axis; the cylinder is a band and its axis runs left to right.
             Beads whose line of sight passes behind the cylinder are hidden by it.

Beads are drawn to scale (diameter = CALVADOS sigma), coloured by charge, and nearer beads are drawn on top.

  snapshots  reports/figures/snapshots.png: three frames each for an uncharged and a strongly charged cylinder.
  movie      <output root>/movies/anchored_hst5.mp4: both runs, both views.
  gif        reports/figures/anchored_hst5.gif: a small, coarser version for the report and README.

Usage: uv run python scripts/render.py [part ...]   (default: all)
"""

import sys

import numpy as np
from matplotlib import animation
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Rectangle

from anchored_idp import plotting as pl
from anchored_idp.io import REPORT_FIGURES, output_root
from anchored_idp.run import load

RUNS = output_root() / "runs"
PAIR = [("sweep_s+0.00", "σ = 0"), ("sweep_s-0.75", "σ = −0.75 e/nm²")]
VIEWS = {"end": "end view", "side": "side view"}
POS, NEG, NEUTRAL = "#257de0", "#ec4647", "#d4d4d4"
CYL_UNCHARGED, CYL_CHARGED = "#ececec", "#f8dada"
BOND = "#666666"


class Run:
    """Bead coordinates relative to the cylinder: X points from the axis to the anchor, Z runs along the axis."""

    def __init__(self, tag: str):
        self.params, data = load(RUNS / tag)
        xc, yc = self.params.cylinder_axis_xy
        rel = data["positions"] - np.array([xc, yc, self.params.anchor_point[2]])
        self.X, self.Y, self.Z = rel[..., 0], rel[..., 1], rel[..., 2]
        self.time_ns = data["time_ps"] / 1000
        self.colors = [POS if c > 0.5 else NEG if c < -0.5 else NEUTRAL for c in data["charges"]]
        self.radii = data["sigmas"] / 2
        self.R = self.params.cylinder.radius
        self.anchor_X = self.params.cylinder.radius + self.params.anchor.gap
        self.charged = self.params.cylinder.sigma != 0


class Scene:
    """One panel: one run seen from one view, with artists updated in place."""

    def __init__(self, ax, run: Run, view: str, window: tuple):
        self.run, self.view = run, view
        fill = CYL_CHARGED if run.charged else CYL_UNCHARGED
        if view == "end":
            cyl = Circle((0, 0), run.R, facecolor=fill, edgecolor=pl.TEXT2, lw=0.8, zorder=1.5)
            ax.set_xlabel("y (nm)")
        else:
            cyl = Rectangle((-100, -run.R), 200, 2 * run.R, facecolor=fill, edgecolor=pl.TEXT2, lw=0.8, zorder=1.5)
            ax.set_xlabel("z (nm, along cylinder axis)")
        ax.add_patch(cyl)
        ax.plot(0, run.anchor_X, marker="x", color=pl.TEXT, ms=6, mew=1.5, zorder=100)
        (self.bonds,) = ax.plot([], [], color=BOND, lw=1.0, zorder=1.6)
        self.beads = [Circle((0, 0), r, facecolor=c, edgecolor="white", lw=0.5) for r, c in zip(run.radii, run.colors)]
        for b in self.beads:
            ax.add_patch(b)
        ax.set_xlim(-window[1], window[1])
        ax.set_ylim(*window[0])
        ax.set_aspect("equal")
        ax.grid(False)
        ax.set_ylabel("x (nm, from axis)")

    def draw(self, k: int):
        r = self.run
        X = r.X[k]
        if self.view == "end":
            horiz, depth = r.Y[k], r.Z[k]  # Viewer at +z.
            hidden = np.zeros(len(X), bool)
        else:
            horiz, depth = r.Z[k], r.Y[k]  # Viewer at +y.
            hidden = (np.abs(X) < r.R) & (r.Y[k] < -np.sqrt(np.clip(r.R**2 - X**2, 0, None)))
        rank = np.argsort(np.argsort(depth))
        for b, h, v, d, hid in zip(self.beads, horiz, X, rank, hidden):
            b.center = (h, v)
            b.set_zorder(1.0 if hid else 2 + d)
        bh, bv = horiz.astype(float).copy(), X.astype(float).copy()
        bh[hidden] = np.nan
        bv[hidden] = np.nan
        self.bonds.set_data(bh, bv)
        return [self.bonds, *self.beads]


def window_for(runs) -> tuple:
    """Shared limits holding 99.5% of bead positions in every view; rare excursions run off the edge."""
    X = np.concatenate([r.X.ravel() for r in runs])
    side = np.concatenate([np.abs(np.concatenate([r.Y.ravel(), r.Z.ravel()])) for r in runs])
    R = runs[0].R
    return (R - 1.2, np.percentile(X, 99.5) + 0.5), np.percentile(side, 99.5) + 0.5


def legend(fig, y=0.0, ncol=4):
    handles = [
        Line2D([], [], marker="o", ls="", mfc=POS, mec="white", ms=8, label="Positive residue (K, R)"),
        Line2D([], [], marker="o", ls="", mfc=NEG, mec="white", ms=8, label="Negative residue (D, E, C-terminus)"),
        Line2D([], [], marker="o", ls="", mfc=NEUTRAL, mec="white", ms=8, label="Neutral residue"),
        Line2D([], [], marker="x", ls="", color=pl.TEXT, ms=6, mew=1.5, label="Anchor point"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=ncol, fontsize=7, bbox_to_anchor=(0.5, y))


def part_snapshots():
    """Rows: (run, view); columns: three moments in time."""
    pl.setup()
    runs = [Run(tag) for tag, _ in PAIR]
    window = window_for(runs)
    times_ns = [50, 100, 150]
    fig, axes = pl.plt.subplots(4, 3, figsize=(7.2, 8.4), sharey=True)
    for i, ((_, title), run) in enumerate(zip(PAIR, runs)):
        for j, view in enumerate(VIEWS):
            row = 2 * i + j
            for col, t in enumerate(times_ns):
                ax = axes[row, col]
                sc = Scene(ax, run, view, window)
                sc.draw(int(np.argmin(np.abs(run.time_ns - t))))
                if col != 1:
                    ax.set_xlabel("")
                if col != 0:
                    ax.set_ylabel("")
                ax.text(0.98, 0.96, f"t = {t} ns", transform=ax.transAxes, ha="right", va="top", fontsize=7, color=pl.TEXT2)
            axes[row, 0].set_title(f"{title}, {VIEWS[view]}", loc="left", fontsize=9)
    fig.tight_layout(rect=(0, 0.04, 1, 1), h_pad=1.2)
    legend(fig)
    fig.savefig(REPORT_FIGURES / "snapshots.png")
    print(f"wrote {REPORT_FIGURES / 'snapshots.png'}")


def _animate(path, stride: int, figsize, dpi: int, writer, legend_cols: int = 4, legend_space: float = 0.07):
    """Columns: the two runs; rows: end view and side view."""
    pl.setup()
    runs = [Run(tag) for tag, _ in PAIR]
    window = window_for(runs)
    fig, axes = pl.plt.subplots(2, 2, figsize=figsize, sharey=True)
    scenes = []
    for col, ((_, title), run) in enumerate(zip(PAIR, runs)):
        for row, view in enumerate(VIEWS):
            ax = axes[row, col]
            scenes.append(Scene(ax, run, view, window))
            ax.set_title(f"{title}, {VIEWS[view]}", loc="left", fontsize=8)
            if col:
                ax.set_ylabel("")
    clock = fig.text(0.99, 0.99, "", ha="right", va="top", fontsize=8, color=pl.TEXT2)
    fig.tight_layout(rect=(0, legend_space, 1, 0.97), h_pad=2.0)
    legend(fig, ncol=legend_cols)
    frames = range(0, len(runs[0].time_ns), stride)

    def update(k):
        clock.set_text(f"t = {runs[0].time_ns[k]:.1f} ns")
        return [clock, *[a for sc in scenes for a in sc.draw(k)]]

    anim = animation.FuncAnimation(fig, update, frames=frames, blit=False)
    anim.save(path, writer=writer, dpi=dpi)
    pl.plt.close(fig)
    print(f"wrote {path} ({len(frames)} frames, {path.stat().st_size / 1e6:.1f} MB)")


def part_movie():
    out = output_root() / "movies"
    out.mkdir(exist_ok=True)
    writer = animation.FFMpegWriter(fps=25, codec="libx264", extra_args=["-pix_fmt", "yuv420p", "-crf", "20"])
    # Every 10th saved frame: 0.2 ns of simulation per movie frame, 5 ns per second of video.
    _animate(out / "anchored_hst5.mp4", stride=10, figsize=(8.0, 6.8), dpi=160, writer=writer)


def part_gif():
    # Every 50th saved frame: 1 ns per GIF frame, 12 ns per second.
    writer = animation.PillowWriter(fps=12)
    _animate(
        REPORT_FIGURES / "anchored_hst5.gif", stride=50, figsize=(6.0, 5.4), dpi=90, writer=writer,
        legend_cols=2, legend_space=0.1,
    )


PARTS = {"snapshots": part_snapshots, "movie": part_movie, "gif": part_gif}

if __name__ == "__main__":
    for name in sys.argv[1:] or list(PARTS):
        PARTS[name]()
