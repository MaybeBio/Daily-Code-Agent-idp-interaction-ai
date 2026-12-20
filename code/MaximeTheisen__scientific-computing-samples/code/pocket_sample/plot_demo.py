"""Render 1AS3 in one orientation, with a close-up of the GDP site."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
from scipy.interpolate import CubicSpline

from .demo import DATA, coordinates, detect, gdp_contacts, protein


INK = "#142d45"
TEAL = "#007c78"
PINK = "#bb476a"
BLUE = "#5062b2"
GOLD = "#ed9f1d"


def backbone(ax, xyz, resnums, width):
    # Draw each contiguous C-alpha trace separately, ordered by depth.
    segments = []
    for chain in np.split(xyz, np.flatnonzero(np.diff(resnums) != 1) + 1):
        if len(chain) < 2:
            continue
        t = np.arange(len(chain))
        curve = CubicSpline(t, chain)(np.linspace(0, t[-1], 10 * len(t)))
        segments.extend(np.stack([curve[:-1], curve[1:]], axis=1))
    lines = np.asarray(segments)
    lines = lines[lines[:, 0, 2].argsort()]
    depth = lines[:, 0, 2]
    light = (depth - depth.min()) / np.ptp(depth)
    colors = LinearSegmentedColormap.from_list("depth", ["#e7eef3", "#819cb2"])
    ax.add_collection(LineCollection(lines[:, :, :2], colors=colors(light),
                                     linewidths=width, capstyle="round"))


def ligand():
    records = (DATA / "1as3_gdp.pdb").read_text().splitlines()
    atoms = [line for line in records if line.startswith("HETATM")]
    index = {int(line[6:11]): i for i, line in enumerate(atoms)}
    bonds = []
    for line in records:
        if line.startswith("CONECT"):
            i, *others = [index[int(j)] for j in line.split()[1:]]
            bonds.extend((i, j) for j in others if i < j)
    return coordinates(atoms), bonds


def main():
    pocket, = detect()
    predicted = set(pocket.residue_ids)
    contacts = gdp_contacts()
    points, residues = protein()
    gdp, bonds = ligand()
    ca = [i for i, line in enumerate((DATA / "1as3_protein.pdb").read_text().splitlines())
          if line[12:16].strip() == "CA"]
    ids = np.array(residues)[ca]
    seq = np.array([int(r[:-1]) for r in ids])
    # Use the same view in all three panels, looking across the GDP site.
    origin = gdp.mean(axis=0)
    basis = np.array([[ 0.59387047, -0.66996227, -0.44549794],
                      [-0.23117069, -0.67245523,  0.70311029],
                      [-0.77063479, -0.31457037, -0.55422694]])
    xyz = (points - origin) @ basis
    gdp = (gdp - origin) @ basis

    fig, (a, b, c) = plt.subplots(1, 3, figsize=(13.5, 5.4))
    fig.subplots_adjust(left=.025, right=.975, top=.82, bottom=.15, wspace=.075)
    for ax, title, subtitle in zip((a, b, c),
            ("Protein structure", "GrASP atom scores", "GDP overlay"),
            ("1AS3   /   chain A", "1,398 scored surface atoms", "23 shared residues   /   close-up")):
        ax.set(aspect="equal", xlim=(-39, 39), ylim=(-39, 39))
        ax.axis("off")
        ax.text(0, 1.115, title, transform=ax.transAxes, size=16, weight="bold", color=INK)
        ax.text(0, 1.04, subtitle, transform=ax.transAxes, size=11, color="#526679")
    c.set(xlim=(-15, 15), ylim=(-15, 15))
    backbone(a, xyz[ca], seq, 3.5)
    backbone(c, xyz[ca], seq, 4.3)
    for ax in (a, b):
        ax.add_patch(plt.Rectangle((-15, -15), 30, 30, lw=1.1, ls=(0, (4, 3)),
                                   ec=INK, facecolor="none", zorder=4))
    with np.load(DATA / "1as3_grasp.npz") as scores:
        rows = scores["atom_indices"][scores["surf_mask"]]
        pts = (scores["mol2_coords"][rows] - origin) @ basis
        values = scores["probs"][:, 1]
    # Paint high scores last so they remain visible in projection.
    palette = LinearSegmentedColormap.from_list("score", ["#dbe5ed", "#5bc8bb", "#004e55"])
    order = np.argsort(values)
    dots = b.scatter(*pts[order, :2].T, c=values[order], cmap=palette, vmin=0, vmax=1,
                     edgecolors="white", linewidths=.23, s=42)
    bar = fig.colorbar(dots, cax=b.inset_axes([.14, -.066, .72, .032]),
                       orientation="horizontal", ticks=[0, .3, 1])
    bar.outline.set_visible(False)
    bar.ax.tick_params(labelsize=10, colors=INK, length=2)
    for group, color in ((predicted & contacts, TEAL), (predicted - contacts, PINK),
                         (contacts - predicted, BLUE)):
        selected = np.isin(ids, list(group))
        c.scatter(*xyz[ca][selected, :2].T, c=color, s=74, edgecolors="white",
                  linewidths=.9, zorder=3)
    for i, j in bonds:
        c.plot(*gdp[[i, j], :2].T, color="white", lw=6, zorder=4)
    for i, j in bonds:
        c.plot(*gdp[[i, j], :2].T, color="#985c0f", lw=2.4, zorder=5)
    c.scatter(*gdp[:, :2].T, c=GOLD, s=22, edgecolors="#965707", linewidths=.6, zorder=6)
    a.text(.5, -.07, "Cα trace   ·   dashed box marks detail", transform=a.transAxes,
           ha="center", fontsize=10, color=INK)
    for x, y, color, text in [(.02, -.045, TEAL, "Both (23)"), (.49, -.045, GOLD, "GDP"),
                              (.02, -.138, PINK, "Pocket only (3)"), (.49, -.138, BLUE, "GDP contact only (3)")]:
        c.scatter(x, y, c=color, s=52, transform=c.transAxes, clip_on=False)
        c.text(x+.045, y, text, transform=c.transAxes, va="center", size=9.5, color=INK)
    path = Path(__file__).resolve().parents[1] / "figures" / "grasp-1as3.png"
    fig.savefig(path, dpi=150, facecolor="white", bbox_inches="tight", pad_inches=.24)
    plt.close(fig)


if __name__ == "__main__":
    main()
