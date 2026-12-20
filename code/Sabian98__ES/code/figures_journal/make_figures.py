"""
make_figures.py, figures for the journal version (10,282-sequence BENDER release).

Every value is read from the NAS result files. Run with the openmpipi env (matplotlib, scikit-learn):
    python make_figures.py            # writes fig1..fig5 (PDF + PNG) next to this script

Style follows the ICLR submission (Figure Scripts v2/generate_figures_v2.py): the validated palette
(blue IDP-ESM2, lavender ProtT5, amber SeqDance, coral GeoGraph, peach KESTREL, dark grey random
weights), marker shape per model, open = shallow probe and filled = deep probe. All text is Arial and
upright, mathematical symbols included, at 7.5 pt or more at the final 7.15 in width (ACS double column).
check_layout() reports overlapping text and text outside the figure.
"""

import glob
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
from sklearn.metrics import r2_score

HERE = os.path.dirname(os.path.abspath(__file__))
# Inputs default to ../results_journal; set ES_RESULTS to read another copy of the result folders.
NAS = os.environ.get("ES_RESULTS", os.path.join(HERE, os.pardir, "results_journal"))
CAL = [f"{NAS}/ft_results_calvados_saxs", f"{NAS}/ft_results_calvados_extra"]
RECH = [f"{NAS}/ft_results_recharged_saxs"]
SHUF = f"{NAS}/shuffle_test"
PROBE = f"{NAS}/probe_analyses_10282"
SAXS = os.environ.get("SAXS_EVAL", os.path.join(NAS, "saxs_eval_63.csv"))
BIOEMU = os.environ.get("BIOEMU_RG", os.path.join(NAS, "BioEmu", "bioemu_rg_per_construct.csv"))
SRC = f"{NAS}/ACS_figures_source_data"
os.makedirs(SRC, exist_ok=True)

W = 7.15                      # ACS double-column width, inches
# light ALBATROSS/IDRome palette, as in the STARLING-response and RECOMB figures: colour by role, fills with
# thin outlines one shade darker (LINE, applied at save time by restyle()). Orange = frozen evolutionary PLMs
# (three shades, separated by marker shape), teal = simulation-pretrained encoders, lavender = supervised
# reference, grey = random weights, sky blue = simulations and experiment, coral = BioEmu.
C = {"esm2": "#E7A479", "esm2_150": "#CF8650", "prott5": "#F3CBA9", "seqdance": "#A9D8D1",
     "geograph": "#6BB6AC", "kestrel": "#ABA3D9", "random": "#C8C8C8", "sim": "#7DB9E2", "bioemu": "#E58A7E",
     "ink": "#0b0b0b", "muted": "#52514e", "grid": "#e6e5e1", "light": "#bdbcb8"}
LINE = {"#E7A479": "#C0703C", "#CF8650": "#94531F", "#F3CBA9": "#C0703C", "#A9D8D1": "#3C8A80",
        "#6BB6AC": "#3C8A80", "#ABA3D9": "#6E64B0", "#C8C8C8": "#7A7A7A", "#7DB9E2": "#3F7FB0",
        "#E58A7E": "#B8524A", "#DCEEF8": "#3F7FB0", "#A9D2EE": "#3F7FB0"}
FS = 8.0
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial"], "font.size": FS,
    "axes.titlesize": FS, "axes.labelsize": FS, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "legend.fontsize": 7.5, "axes.linewidth": 0.6, "axes.edgecolor": C["muted"],
    "axes.labelcolor": C["ink"], "text.color": C["ink"], "xtick.color": C["muted"],
    "ytick.color": C["muted"], "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42, "ps.fonttype": 42,
    "savefig.dpi": 300, "legend.frameon": False,
    # upright Arial for every symbol (house rule: never italic, mathtext included); \mathit is
    # mapped to upright DejaVu Sans and used only for nu, whose Arial glyph reads as a v
    "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "DejaVu Sans",
    "mathtext.sf": "Arial", "mathtext.bf": "Arial:bold", "mathtext.default": "regular",
})
NU = r"$\mathit{\nu}$"        # upright DejaVu Sans nu inside any label (see mathtext.it above)
TL = {"rg": "R$_g$", "ree": "R$_{ee}$", "delta": "Δ", "nu": NU, "a0": "A$_0$"}
TARGETS = ["rg", "ree", "delta", "nu", "a0"]

# frozen configurations: label, shallow arm, deep arm, colour, marker
FROZEN = [("IDP-ESM2-8M", "E_frozen_shallow", "C_frozen_deep", C["esm2"], "o"),
          ("IDP-ESM2-150M", "O_idp150_shallow", "N_idp150_deep", C["esm2_150"], "p"),
          ("ProtT5-XL", "J_prott5_shallow", "I_prott5_deep", C["prott5"], "D"),
          ("SeqDance-35M", "H_seqdance_shallow", "G_seqdance_deep", C["seqdance"], "s"),
          ("GeoGraph-2.2M", "M_geograph_shallow", "L_geograph_deep", C["geograph"], "h"),
          ("ESM2-8M, random weights", "F_random_shallow", "D_frozen_random", C["random"], "v")]


def style(ax, grid_axis="y"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    if grid_axis:
        ax.grid(axis=grid_axis, color=C["grid"], linewidth=0.5)
    ax.set_axisbelow(True)


def nu_text(ax, x, y, **kw):
    """Greek nu in DejaVu Sans, upright, so it never reads as a v."""
    kw.setdefault("fontsize", FS)
    return ax.text(x, y, NU, fontfamily="DejaVu Sans", **kw)


def panel(ax, letter, x=-0.02, y=1.03):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", ha="right", va="bottom")


def fix_nu_ticks(ax, axis="x"):
    """Draw any tick label equal to the nu character in DejaVu Sans."""
    labels = ax.get_xticklabels() if axis == "x" else ax.get_yticklabels()
    for lab in labels:
        if lab.get_text() == NU:
            lab.set_fontfamily("DejaVu Sans")


def check_layout(fig, name):
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    fb = fig.bbox
    texts = [t for t in fig.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text().strip()]
    boxes = [(t, t.get_window_extent(r)) for t in texts]
    issues = []
    for t, b in boxes:
        if b.x0 < fb.x0 - 1 or b.y0 < fb.y0 - 1 or b.x1 > fb.x1 + 1 or b.y1 > fb.y1 + 1:
            issues.append(f"outside figure: {t.get_text()[:30]!r}")
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            a, b = boxes[i][1], boxes[j][1]
            ov = max(0, min(a.x1, b.x1) - max(a.x0, b.x0)) * max(0, min(a.y1, b.y1) - max(a.y0, b.y0))
            if ov > 4:
                issues.append(f"overlap: {boxes[i][0].get_text()[:25]!r} / {boxes[j][0].get_text()[:25]!r}")
    print(f"{name}: {len(issues)} layout issues")
    for s in issues[:12]:
        print("   ", s)


def restyle(fig):
    """Give every palette fill its darker outline (markers, bars, boxes, error bars, legend handles)."""
    from matplotlib.collections import LineCollection, PathCollection
    from matplotlib.colors import to_hex
    from matplotlib.patches import Patch
    hx = lambda c: to_hex(c, keep_alpha=False).upper()
    ink = {"#0B0B0B", "#2B2B2B"}

    def fix_coll(c):
        fc, ec = c.get_facecolor(), c.get_edgecolor()
        f = hx(fc[0]) if len(fc) and fc[0][3] > 0 else None
        e = hx(ec[0]) if len(ec) and ec[0][3] > 0 else None
        if isinstance(c, LineCollection):
            if e in LINE:
                c.set_color(LINE[e])
        elif e in LINE:
            c.set_edgecolor(LINE[e])
        elif e in ink and f in LINE:
            c.set_edgecolor(LINE[f])

    def fix_line(l):
        if hx(l.get_color()) in LINE:
            l.set_color(LINE[hx(l.get_color())])
        mec, mfc = l.get_markeredgecolor(), l.get_markerfacecolor()
        if mec not in ("none", None) and hx(mec) in LINE:
            l.set_markeredgecolor(LINE[hx(mec)])
        elif mec not in ("none", None) and hx(mec) in ink and mfc not in ("none", None) and hx(mfc) in LINE:
            l.set_markeredgecolor(LINE[hx(mfc)])

    def fix_patch(p):
        f, e = hx(p.get_facecolor()), hx(p.get_edgecolor())
        if e in LINE:
            p.set_edgecolor(LINE[e])
        elif f in LINE and p.get_facecolor()[3] > 0 and p.get_edgecolor()[3] > 0:   # skip edge-less cells
            p.set_edgecolor(LINE[f]); p.set_linewidth(max(p.get_linewidth(), 0.8))

    legends = list(fig.legends) + [a.get_legend() for a in fig.axes if a.get_legend()]
    for a in fig.axes:
        for c in a.collections:
            fix_coll(c)
        for l in a.lines:
            fix_line(l)
        for p in a.patches:
            fix_patch(p)
    for lg in legends:
        for h in lg.legend_handles:
            if isinstance(h, PathCollection) or isinstance(h, LineCollection):
                fix_coll(h)
            elif isinstance(h, Line2D):
                fix_line(h)
            elif isinstance(h, Patch):
                fix_patch(h)


KEEP_LOWER = re.compile(r"^([a-z]\s*=|n\.d\.$)")   # symbols such as "r = 0.92" and "n.d." stay as written


def cap(s):
    """House rule (STYLE_GUIDE, 2026-11-08): every label, legend entry, annotation, tick category and panel
    header starts with a capital letter; panel letters (single characters), symbols, numbers and Greek stay."""
    if len(s) < 2 or not ("a" <= s[0] <= "z") or KEEP_LOWER.match(s):
        return s
    return s[0].upper() + s[1:]


def capitalize_labels(fig):
    fig.canvas.draw()
    for ax in fig.findobj(matplotlib.axes.Axes):          # includes inset axes, which fig.axes omits
        for axis in (ax.xaxis, ax.yaxis):
            labs = [l.get_text() for l in axis.get_ticklabels()]
            if any(cap(s) != s for s in labs):
                locs = list(axis.get_ticklocs())
                axis.set_ticks(locs, labels=[cap(s) for s in labs])
    fig.canvas.draw()
    for t_ in fig.findobj(matplotlib.text.Text):
        s = t_.get_text()
        if cap(s) != s:
            t_.set_text(cap(s))


def save(fig, name):
    restyle(fig)
    capitalize_labels(fig)
    check_layout(fig, name)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(HERE, f"{name}.{ext}"), bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)


# ─────────────────────────────── data ───────────────────────────────

def ood(dirs):
    d = pd.concat([pd.read_csv(f"{x}/all_results.csv") for x in dirs])
    return d[d.split == "ood_viruses"]


def es_seed(o, arm):
    """ES per seed against KESTREL on the same split, as mean and standard error."""
    k = o[o.arm == "K_kestrel"].set_index("seed")[TARGETS]
    a = o[o.arm == arm].set_index("seed")[TARGETS]
    if a.empty:
        return None, None
    r = a / k.loc[a.index]
    return r.mean(), r.std(ddof=1) / np.sqrt(len(r))


# ─────────────────────── Figure 1, design and SAXS ───────────────────────

def tint(col, a=0.22):
    r, g, b = to_rgb(col)
    return (1 - a + a * r, 1 - a + a * g, 1 - a + a * b)


def schematic(ax, k):
    """
    Study design drawn as objects rather than boxes, after Fig. 1 of ALBATROSS and STARLING: a sequence is
    simulated into an ensemble that gives the labels; a frozen PLM gives residue embeddings that a probe reads
    out; a supervised reference is trained end to end; ES compares the two on held-out sequences.
    Coordinates 0-110 by 0-40; k scales every font size.
    """
    INK, MUT = C["ink"], C["muted"]
    ax.set_xlim(0, 110); ax.set_ylim(0, 40); ax.axis("off")
    fs = lambda x: x * k

    def arrow(x0, y0, x1, y1, col=MUT):
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0), zorder=1,
                    arrowprops=dict(arrowstyle="-|>", lw=0.9, color=col, shrinkA=0, shrinkB=0, mutation_scale=8))

    def stack(x, y, w, h, fill, n=4, dx=1.2, dy=0.9):
        """A model drawn as a stack of layers; returns the centre of the front layer."""
        for i in range(n):
            ax.add_patch(FancyBboxPatch((x + i * dx, y + i * dy), w, h, boxstyle="round,pad=0,rounding_size=0.6",
                                        fc=fill, ec=LINE[fill], lw=0.8, zorder=2 + i))
        return x + (n - 1) * dx + w / 2, y + (n - 1) * dy + h / 2

    # sequence coloured by charge (blue Lys/Arg, coral Asp/Glu)
    seq = pd.read_csv(BENDER).set_index("UniProt_ID").loc["A0A0E3Z619"].sequence[:14]   # the protein rendered below
    col = {"K": "#3F7FB0", "R": "#3F7FB0", "D": "#B8524A", "E": "#B8524A"}
    for i, aa in enumerate(seq):
        ax.text(3.0 + i * 1.32, 36.2, aa, fontsize=fs(5.8), color=col.get(aa, INK), ha="left", va="center",
                fontweight="bold")
    ax.text(3.0 + len(seq) * 1.32, 36.2, "...", fontsize=fs(5.8), color=INK, va="center")
    ax.text(3.0, 39.0, "Disordered sequence", fontsize=fs(5.6), color=MUT, va="center")

    # simulation -> ensemble -> labels
    arrow(12.0, 34.4, 12.0, 30.6)
    ax.text(13.0, 32.5, "simulation", fontsize=fs(5.0), color=MUT, va="center")
    im = load_renders(["expanded_A0A0E3Z619"], pad=6)[0]
    ins = ax.inset_axes([2.5, 10.5, 19, 19.5], transform=ax.transData)
    show_render(ins, im)
    ax.text(12.0, 8.3, "Labels: " + ", ".join(TL[t] for t in TARGETS), fontsize=fs(5.4), ha="center", va="center")
    ax.text(12.0, 5.6, "CALVADOS-2 or Mpipi-Recharged", fontsize=fs(4.8), color=MUT, ha="center", va="center")

    # route 1: frozen PLM -> residue embeddings -> probe -> prediction
    arrow(23.5, 36.2, 27.5, 33.5)
    cx, cy = stack(27.5, 27.0, 9.0, 6.0, C["esm2"])
    ax.text(cx, cy + 1.2, "PLM", fontsize=fs(6.2), fontweight="bold", ha="center", va="center", zorder=10)
    ax.text(cx, cy - 1.3, "frozen", fontsize=fs(5.0), ha="center", va="center", zorder=10)
    ax.text(27.5, 25.6, "pretrained on", fontsize=fs(4.8), color=MUT, va="center")
    for i, (lab_, c) in enumerate((("evolution", C["esm2"]), ("simulations", C["geograph"]), ("nothing", C["random"]))):
        ax.scatter([28.4], [23.2 - i * 2.4], s=fs(9), color=c, edgecolor=LINE[c], lw=0.6, zorder=3)
        ax.text(29.6, 23.2 - i * 2.4, lab_, fontsize=fs(4.8), va="center", color=INK)
    arrow(41.8, 31.0, 45.0, 31.0)
    rng = np.random.default_rng(7)
    vals = rng.random((6, 8))
    cm = matplotlib.colors.LinearSegmentedColormap.from_list("o", ["#FBEDE2", "#E9A87E", "#C0703C"])
    for r_ in range(6):
        for c_ in range(8):
            ax.add_patch(plt.Rectangle((45.2 + c_ * 1.05, 27.4 + r_ * 1.05), 1.0, 1.0, facecolor=cm(vals[r_, c_]),
                                       edgecolor="none", lw=0, zorder=2))
    ax.text(49.4, 25.6, "residue\nembeddings", fontsize=fs(4.8), color=MUT, ha="center", va="top", linespacing=1.05)
    arrow(54.2, 30.6, 57.6, 30.6)
    xs = [58.6, 61.6, 64.6]
    ys = [[28.0, 30.6, 33.2], [29.2, 32.0], [30.6]]
    for (x0, y0s), (x1, y1s) in zip(zip(xs, ys), zip(xs[1:], ys[1:])):
        for ya in y0s:
            for yb in y1s:
                ax.plot([x0, x1], [ya, yb], color=C["light"], lw=0.5, zorder=1)
    for x_, y_s in zip(xs, ys):
        ax.scatter([x_] * len(y_s), y_s, s=fs(10), facecolor="white", edgecolor=INK, lw=0.6, zorder=3)
    ax.text(61.6, 25.6, "probe, trained\non the labels", fontsize=fs(4.8), color=MUT, ha="center", va="top",
            linespacing=1.05)
    arrow(65.6, 30.6, 69.0, 30.6)
    ax.text(70.0, 30.6, "predicted " + NU, fontsize=fs(5.6), va="center")

    # route 2: supervised reference trained end to end
    arrow(23.0, 35.4, 27.5, 13.5)
    cx, cy = stack(27.5, 7.5, 30.0, 6.0, C["kestrel"], n=3, dx=1.0, dy=0.8)
    ax.text(cx, cy + 1.3, "Supervised reference", fontsize=fs(6.0), fontweight="bold", ha="center", va="center",
            zorder=10)
    ax.text(cx, cy - 1.3, "trained end to end on the labels (KESTREL)", fontsize=fs(5.0), ha="center",
            va="center", zorder=10)
    arrow(61.0, 11.0, 69.0, 11.0)
    ax.text(70.0, 11.0, "predicted " + NU, fontsize=fs(5.6), va="center")

    # evolutionary sufficiency as two bars, with the real numbers for nu (shallow IDP-ESM2-8M against KESTREL)
    o = ood(CAL)
    r_p = o[o.arm == "E_frozen_shallow"].nu.mean(); r_r = o[o.arm == "K_kestrel"].nu.mean()
    es = es_seed(o, "E_frozen_shallow")[0]["nu"]
    bx = ax.inset_axes([84.0, 8.0, 13.0, 19.0], transform=ax.transData)
    bx.bar([0, 1], [r_p, r_r], width=0.6, color=[C["esm2"], C["kestrel"]],
           edgecolor=[LINE[C["esm2"]], LINE[C["kestrel"]]], lw=0.8)
    for xi, v in enumerate((r_p, r_r)):
        bx.text(xi, v + 0.03, f"{v:.2f}", ha="center", va="bottom", fontsize=fs(5.2))
    bx.set_ylim(0, 1.1); bx.set_xlim(-0.55, 1.55); bx.set_yticks([])
    bx.set_xticks([0, 1]); bx.set_xticklabels(["probe", "reference"], fontsize=fs(5.0))
    bx.tick_params(axis="x", length=0, pad=2)
    for sp in ("top", "right", "left"):
        bx.spines[sp].set_visible(False)
    ax.text(90.5, 29.8, NU + " R$^2$ on held-out IDPs", fontsize=fs(5.0), color=MUT, ha="center", va="center")
    arrow(78.5, 30.6, 83.5, 24.5); arrow(78.5, 11.0, 83.5, 13.0)
    ax.text(104.0, 22.0, "ES", fontsize=fs(7.0), fontweight="bold", ha="center", va="center")
    ax.text(104.0, 17.4, f"{r_p:.2f} / {r_r:.2f}\n= {es:.2f}", fontsize=fs(5.4), ha="center", va="center",
            linespacing=1.2)
    ax.text(104.0, 11.2, "1 when frozen\nfeatures suffice", fontsize=fs(4.8), color=MUT, ha="center", va="center",
            linespacing=1.1)


# ─────────────────────────── shared panel helpers ───────────────────────────

ENS = os.path.join(HERE, "ensembles")
# The BENDER tables are not redistributed here, so Figure 2e,f needs them from the BENDER release.
BENDER = os.environ.get("BENDER_CSV", os.path.join(HERE, os.pardir, "data", "BENDER_BIO.csv"))
BENDER_RECHARGED = os.environ.get("BENDER_RECHARGED_CSV", os.path.join(HERE, os.pardir, "data", "BENDER_BIO_recharged_keep_all.csv"))
QCOL = {"K": "#7DB9E2", "R": "#7DB9E2", "D": "#E58A7E", "E": "#E58A7E"}    # charge colours, as in the renders


def letter(fig, x, y, s):
    fig.text(x, y, s, fontsize=10, fontweight="bold", ha="left", va="top")


def legend_above(ax, **kw):
    kw.setdefault("fontsize", 7.5)
    return ax.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.02), borderaxespad=0, handletextpad=0.3, **kw)


def load_renders(names, pad=20):
    """Load ChimeraX renders (transparent background) and crop all to one common box, so scale is shared."""
    imgs = [plt.imread(os.path.join(ENS, f"{n}.png")) for n in names]
    boxes = []
    for im in imgs:
        ys, xs = np.where(im[..., 3] > 0.02)
        boxes.append((ys.min(), ys.max(), xs.min(), xs.max()))
    h = max(b[1] - b[0] for b in boxes) + 2 * pad
    w = max(b[3] - b[2] for b in boxes) + 2 * pad
    out = []
    for im, (y0, y1, x0, x1) in zip(imgs, boxes):
        cy, cx = (y0 + y1) // 2, (x0 + x1) // 2
        a, b = max(cy - h // 2, 0), max(cx - w // 2, 0)
        out.append(im[a:a + h, b:b + w])
    return out


def show_render(ax, im):
    ax.imshow(im, interpolation="lanczos")
    ax.set_axis_off()


def charge_strip(ax, seq, y, h=0.8):
    for i, aa in enumerate(seq):
        ax.add_patch(plt.Rectangle((i, y), 1, h, facecolor=QCOL.get(aa, "#ECEBE7"), edgecolor="none", lw=0))


def nu_eff(rg_nm, n):
    return np.log(rg_nm / 0.1963) / np.log(n)


# ─────────────────────── Figure 1, overview of the study ───────────────────────

TAXA = ["Bacteria", "Plants", "Fungi", "Mammals", "Protists", "Viruses"]
DARK_SIM = "#3F7FB0"


def fig1():
    b = pd.read_csv(BENDER)
    b = b[b.sequence.str.len() <= 256]
    fig = plt.figure(figsize=(W, 7.9))
    rows = []

    # (a) sequences per taxon, Viruses held out
    ax = ax_a = fig.add_axes([0.105, 0.775, 0.19, 0.185])
    cnt = b.kingdom.value_counts().reindex(TAXA)
    y = np.arange(len(TAXA))[::-1]
    ax.barh(y, cnt.values, height=0.66, color=[C["random"]] * 5 + [C["sim"]])
    for yi, v, k in zip(y, cnt.values, TAXA):
        ax.text(v + 60, yi, f"{v:,}" + (", held out" if k == "Viruses" else ""), va="center", fontsize=7,
                color=DARK_SIM if k == "Viruses" else C["ink"], fontweight="bold" if k == "Viruses" else "normal")
    ax.set_yticks(y); ax.set_yticklabels(TAXA)
    ax.set_xlim(0, 4300); ax.set_ylim(-0.5, len(TAXA) - 0.15)
    ax.set_xticks([0, 1000, 2000, 3000]); ax.set_xticklabels(["0", "1,000", "2,000", "3,000"])
    ax.set_xlabel("Sequences of up to 256 residues")
    ax.set_title(f"{len(b):,} IDPs from six taxa", fontsize=7.5, pad=3)
    style(ax, "x")
    rows += [{"panel": "a", "taxon": k, "n": int(v)} for k, v in cnt.items()]

    # (b) nu within each taxon, half violins on the rows of panel a
    ax = fig.add_axes([0.335, 0.775, 0.2, 0.185])
    for yi, k in zip(y, TAXA):
        v = b[b.kingdom == k].nu.clip(0.2, 0.8).values
        col = C["sim"] if k == "Viruses" else C["random"]
        vp = ax.violinplot(v, positions=[yi], vert=False, widths=1.5, showextrema=False, points=200)
        body = vp["bodies"][0]
        pth = body.get_paths()[0]
        pth.vertices[:, 1] = np.maximum(pth.vertices[:, 1], yi)          # keep the upper half only
        body.set_facecolor(col); body.set_edgecolor(LINE[col]); body.set_linewidth(0.6); body.set_alpha(1)
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        ax.plot([q1, q3], [yi - 0.12, yi - 0.12], color=LINE[col], lw=1.6, solid_capstyle="butt")
        ax.scatter([med], [yi - 0.12], s=10, color="white", edgecolor=LINE[col], lw=0.8, zorder=4)
        rows.append({"panel": "b", "taxon": k, "nu_q1": q1, "nu_median": med, "nu_q3": q3})
    ax.set_ylim(ax_a.get_ylim()); ax.set_yticks(y); ax.set_yticklabels([])
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0.25, 0.75); ax.set_xticks([0.3, 0.4, 0.5, 0.6, 0.7])
    ax.set_xlabel(NU + " from CALVADOS-2")
    ax.set_title(NU + " within each taxon", fontsize=7.5, pad=3)
    style(ax, "x")
    ax.spines["left"].set_visible(False)

    # (c) what the labels mean: internal scaling of a compact and an expanded ensemble on linear axes, where
    # the labels are fitted (least squares of R_ij = A0 |i - j|^nu over |i - j| > 5), renders inset
    sc = pd.read_csv(f"{SRC}/fig1_scaling_curves.csv")
    bi = b.set_index("UniProt_ID")
    ax = fig.add_axes([0.655, 0.775, 0.265, 0.185])
    ex = [("Q65548", DARK_SIM, "o"), ("A0A0E3Z619", C["sim"], "s")]
    for uid, col, mk in ex:
        g = sc[sc.UniProt_ID == uid]
        dk = LINE.get(col, col)
        ax.plot(g.sep, g.rms_nm, color=tint(col, 0.75), lw=3.2, solid_capstyle="round", zorder=2)
        s_ = np.arange(6, g.sep.max() + 1)
        ax.plot(s_, bi.loc[uid].A0 * s_ ** bi.loc[uid].nu, color=dk, lw=1.0, ls=(0, (3, 1.6)), zorder=3)
        xe, ye = g.sep.max(), bi.loc[uid].A0 * g.sep.max() ** bi.loc[uid].nu
        ax.scatter([xe + 7], [ye], s=16, marker=mk, facecolor=tint(col, 0.6), edgecolor=col, lw=0.6, zorder=4,
                   clip_on=False)
        ax.text(xe + 14, ye, NU + f" {bi.loc[uid].nu:.2f}\nR$_g$ {bi.loc[uid].rg:.1f} nm", fontsize=7, va="center",
                ha="left", color=dk, linespacing=1.15)
        rows.append({"panel": "c", "UniProt_ID": uid, "nu_label": bi.loc[uid].nu, "A0_label": bi.loc[uid].A0})
    ax.set_xlim(0, 150); ax.set_ylim(0, 16)
    ax.set_xticks([0, 50, 100, 150]); ax.set_yticks([0, 5, 10, 15])
    ax.set_xlabel("Sequence separation |i − j|"); ax.set_ylabel("RMS distance R$_{ij}$ (nm)")
    style(ax, None)
    ax.legend(handles=[Line2D([], [], color=tint(C["sim"], 0.75), lw=3.2, label="simulation"),
                       Line2D([], [], color=DARK_SIM, lw=1.0, ls=(0, (3, 1.6)),
                              label="A$_0$|i − j|$^{" + r"\mathit{\nu}" + "}$")],
              loc="upper left", bbox_to_anchor=(0.0, 1.02), fontsize=7, handlelength=2.0, borderaxespad=0.2)
    ims = load_renders(["expanded_A0A0E3Z619", "compact_Q65548"], pad=6)
    for im, (uid, col, mk), box in zip(ims, ex[::-1], ([0.06, 0.40, 0.42, 0.46], [0.56, -0.13, 0.42, 0.46])):
        ai = ax.inset_axes(box)
        show_render(ai, im)
        mx, my = (0.02, 0.88) if uid == "A0A0E3Z619" else (0.22, 0.5)
        ai.scatter([mx], [my], s=18, marker=mk, facecolor=tint(col, 0.6), edgecolor=col, lw=0.6,
                   transform=ai.transAxes, clip_on=False, zorder=5)

    # (d) study design
    ax0 = fig.add_axes([0.0, 0.295, 1.0, 0.37])
    schematic(ax0, k=1.25)

    # (e) experiment, (f) arrangement, (g) folded control
    s = pd.read_csv(SAXS)
    s = s[(s.set == "strict") & (s.n_res <= 256)]
    ax = fig.add_axes([0.09, 0.055, 0.2, 0.2])
    ax.scatter(s.n_res, s.saxs_rg_nm, s=12, facecolor=tint(C["sim"], 0.55), edgecolor=C["sim"], lw=0.6, zorder=3)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.minorticks_off()
    ax.set_xticks([30, 100, 250]); ax.set_xticklabels(["30", "100", "250"])
    ax.set_yticks([1, 2, 5]); ax.set_yticklabels(["1", "2", "5"])
    ax.set_xlabel("Residues"); ax.set_ylabel("SAXS R$_g$ (nm)")
    ax.set_title(f"{len(s)} constructs measured by SAXS", fontsize=7.5, pad=3)
    style(ax, None)

    ev = pd.read_csv(f"{SHUF}/shuffle_eval.csv")
    shq = ev.set_index("UniProt_ID").loc["Q5EM22_global_01"]
    seq_p, seq_s = bi.loc["Q5EM22"].sequence, shq.sequence
    ax = fig.add_axes([0.385, 0.105, 0.22, 0.09])
    charge_strip(ax, seq_p, 1.15); charge_strip(ax, seq_s, 0.0)
    ax.set_xlim(0, len(seq_p)); ax.set_ylim(0, 2.0)
    ax.set_yticks([0.4, 1.55]); ax.set_yticklabels(["shuffle", "parent"])
    ax.set_xticks([1, 50, 100, len(seq_p)]); ax.set_xticklabels(["1", "50", "100", str(len(seq_p))])
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Residue (blue Lys/Arg, coral Asp/Glu)")
    ax.text(1.01, 0.79, "κ " + f"{bi.loc['Q5EM22'].kappa:.2f}, " + NU + f" {shq.wt_nu:.2f}", transform=ax.transAxes,
            va="center", fontsize=7)
    ax.text(1.01, 0.21, "κ " + f"{shq.kappa:.2f}, " + NU + f" {shq.nu:.2f}", transform=ax.transAxes, va="center",
            fontsize=7)
    npar = ev.groupby("parent").filter(lambda g_: len(g_) == 3).parent.nunique()
    ax.set_title(f"{npar} parents, three shuffles each", fontsize=7.5, pad=8)

    at = pd.read_csv(f"{NAS}/ATLAS/ATLAS_bender_format.csv")
    at = at[at.length <= 256]
    ax = fig.add_axes([0.79, 0.055, 0.2, 0.2])
    ax.hist(at.helix_frac + at.strand_frac, bins=np.linspace(0, 1, 26), color=C["random"], lw=0)
    ax.set_xlabel("Helix + strand fraction"); ax.set_ylabel("Proteins")
    ax.set_title(f"{len(at):,} folded proteins (ATLAS)", fontsize=7.5, pad=3)
    style(ax, None)
    pd.DataFrame(rows).to_csv(f"{SRC}/fig1a_taxa.csv", index=False)

    for x, y_, s_ in ((0.0, 0.995, "a"), (0.315, 0.995, "b"), (0.575, 0.995, "c"), (0.0, 0.675, "d"),
                      (0.0, 0.305, "e"), (0.33, 0.305, "f"), (0.71, 0.305, "g")):
        letter(fig, x, y_, s_)
    save(fig, "fig1_overview")


# ─────────────────── Figure 2, the reference tracks experiment, two force fields ───────────────────

SAXS_ARMS = [("KESTREL", "K_kestrel", C["kestrel"], "X"), ("IDP-ESM2-8M, shallow", "E_frozen_shallow", C["esm2"], "o"),
             ("IDP-ESM2-8M, deep", "C_frozen_deep", C["esm2"], "o"), ("IDP-ESM2-150M, deep", "N_idp150_deep", C["esm2_150"], "p"),
             ("ProtT5-XL, deep", "I_prott5_deep", C["prott5"], "D"), ("SeqDance-35M, deep", "G_seqdance_deep", C["seqdance"], "s"),
             ("GeoGraph-2.2M, deep", "L_geograph_deep", C["geograph"], "h")]


def fig2():
    s = pd.read_csv(SAXS)
    s = s[(s.set == "strict") & (s.n_res <= 256)].set_index("traj_id")
    st, n = s.saxs_rg_nm, s.n_res
    pr = pd.concat([pd.read_csv(f).assign(seed=re.search(r"_s(\d+)_saxs", f).group(1))
                    for f in glob.glob(f"{CAL[0]}/preds_L_geograph_deep_s*_saxs_eval_63.csv")])
    per_seed = {k: g.set_index("traj_id").rg_pred.reindex(st.index) for k, g in pr.groupby("seed")}
    geo = pd.concat(per_seed.values(), axis=1).mean(axis=1)
    bio = pd.read_csv(BIOEMU).set_index("traj_id").bioemu_rg_nm.reindex(st.index)
    sets = [("CALVADOS-2 simulations", s.cal_rg_nm, C["sim"], "o", None),
            ("GeoGraph trained on CALVADOS-2", geo, C["geograph"], "h", per_seed),
            ("BioEmu ensembles", bio, C["bioemu"], "^", None)]

    fig = plt.figure(figsize=(W, 7.0))
    rows = []
    for i, (name, p, col, mk, seeds) in enumerate(sets):
        for y0, kind in ((0.735, "rg"), (0.45, "nueff")):
            ax = fig.add_axes([0.1 + i * 0.315, y0, 0.215, 0.215])
            ok = p.notna()
            if kind == "rg":
                x, y = st[ok], p[ok]
                if seeds:
                    mare = np.mean([100 * np.mean(np.abs(q[ok] - x) / x) for q in seeds.values()])
                    r = np.mean([np.corrcoef(x, q[ok])[0, 1] for q in seeds.values()])
                else:
                    mare, r = 100 * np.mean(np.abs(y - x) / x), np.corrcoef(x, y)[0, 1]
                lo, hi = 0.9, 8.5
                ax.set_xscale("log"); ax.set_yscale("log")
                ax.set_xticks([1, 2, 5]); ax.set_xticklabels(["1", "2", "5"])
                ax.set_yticks([1, 2, 5]); ax.set_yticklabels(["1", "2", "5"]); ax.minorticks_off()
                txt = f"error {mare:.1f}%\nr = {r:.2f}"
                ax.set_title(name, fontsize=7.5, pad=3)
                if i == 0:
                    ax.set_ylabel("Simulated or predicted\nR$_g$ (nm)")
                ax.set_xlabel("SAXS R$_g$ (nm)")
            else:
                x, y = nu_eff(st[ok], n[ok]), nu_eff(p[ok], n[ok])
                if seeds:
                    r = np.mean([np.corrcoef(x, nu_eff(q[ok], n[ok]))[0, 1] for q in seeds.values()])
                else:
                    r = np.corrcoef(x, y)[0, 1]
                lo, hi = 0.36, 0.72
                ax.set_xticks([0.4, 0.5, 0.6, 0.7]); ax.set_yticks([0.4, 0.5, 0.6, 0.7])
                txt = f"r = {r:.2f}".replace("-", "−")
                if i == 0:
                    ax.set_ylabel(NU + "$_{eff}$, simulated\nor predicted")
                ax.set_xlabel(NU + "$_{eff}$ from SAXS")
            ax.plot([lo, hi], [lo, hi], color=C["light"], lw=0.8, zorder=1)
            ax.scatter(x, y, s=12, marker=mk, facecolor=tint(col, 0.55), edgecolor=col, linewidths=0.6, zorder=3)
            ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
            style(ax, None)
            ax.text(0.04, 0.96, txt, transform=ax.transAxes, va="top", fontsize=7.5, linespacing=1.2)
            rows.append({"panel": name, "measure": kind, "n": int(ok.sum()), "r": r,
                         "mare_pct": mare if kind == "rg" else np.nan})
    pd.DataFrame(rows).to_csv(f"{SRC}/fig2ab_saxs.csv", index=False)

    # (c) error against SAXS for every ensemble and model, under both force fields
    ax = fig.add_axes([0.215, 0.06, 0.17, 0.25])
    mare = lambda p: 100 * np.mean(np.abs(p - st) / st)
    m_cal, m_rech = mare(s.cal_rg_nm), mare(s.rech_rg_nm)
    items = [("Simulations", [(m_cal, True), (m_rech, False)], C["sim"], "o"),
             ("BioEmu ensembles", [(mare(bio), True)], C["bioemu"], "^")]
    rows = [{"ensemble_or_model": "CALVADOS-2 simulations", "labels": "", "mare_pct": m_cal},
            {"ensemble_or_model": "Mpipi-Recharged simulations", "labels": "", "mare_pct": m_rech},
            {"ensemble_or_model": "BioEmu ensembles", "labels": "", "mare_pct": mare(bio)}]
    for lab, arm, col, mk in SAXS_ARMS:
        vals = []
        for run, filled, fl in ((CAL[0], True, "CALVADOS-2"), (RECH[0], False, "Mpipi-Recharged")):
            fs_ = glob.glob(f"{run}/preds_{arm}_s*_saxs_eval_63.csv")
            v = np.mean([mare(pd.read_csv(f).set_index("traj_id").rg_pred.reindex(st.index)) for f in fs_])
            vals.append((v, filled)); rows.append({"ensemble_or_model": lab, "labels": fl, "mare_pct": v})
        items.append((lab, vals, col, mk))
    yy = np.arange(len(items))[::-1]
    ax.axvspan(m_cal, m_rech, color=tint(C["sim"], 0.25), lw=0, zorder=0)
    for yi, (lab, vals, col, mk) in zip(yy, items):
        if len(vals) == 2:
            ax.plot([vals[0][0], vals[1][0]], [yi, yi], color=C["light"], lw=1.0, zorder=1)
        for v, filled in vals:
            ax.scatter(v, yi, s=26, marker=mk, facecolor=col if filled else "white",
                       edgecolor=C["ink"] if filled else col, lw=0.5 if filled else 1.1, zorder=3)
    ax.axhline(yy[1] - 0.5, color=C["grid"], lw=0.8)
    ax.set_yticks(yy); ax.set_yticklabels([it[0] for it in items], fontsize=7)
    ax.set_ylim(yy[-1] - 0.6, yy[0] + 0.6)
    ax.set_xlim(0, 24); ax.set_xlabel("Error in R$_g$ (%)")
    style(ax, "x")
    ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=5, mfc=C["muted"], mec=C["ink"], mew=0.5,
                              label="CALVADOS-2"),
                       Line2D([], [], ls="", marker="o", ms=5, mfc="white", mec=C["muted"], mew=1.1,
                              label="Mpipi-Recharged")], ncol=2, columnspacing=0.8, fontsize=6.5,
              loc="lower left", bbox_to_anchor=(-0.62, 1.02), borderaxespad=0, handletextpad=0.3)
    pd.DataFrame(rows).to_csv(f"{SRC}/fig2c_saxs_all.csv", index=False)

    # (d) signed error against chain length for the three ensembles of panel a
    ax = fig.add_axes([0.46, 0.06, 0.15, 0.25])
    rows = []
    for name, p, col, mk, _ in sets:
        ok = p.notna()
        e = 100 * (p[ok] - st[ok]) / st[ok]
        ax.scatter(n[ok], e, s=10, marker=mk, facecolor=tint(col, 0.55), edgecolor=col, lw=0.5, zorder=3,
                   label=name.split(" ")[0])
        rows += [{"ensemble": name, "traj_id": k, "n_res": int(n[k]), "signed_error_pct": v} for k, v in e.items()]
    ax.axhline(0, color=C["ink"], lw=0.8, zorder=1)
    ax.set_xscale("log"); ax.minorticks_off(); ax.set_xticks([30, 100, 250]); ax.set_xticklabels(["30", "100", "250"])
    ax.set_xlabel("Residues"); ax.set_ylabel("Error in R$_g$ (%)")
    style(ax, None)
    ax.set_ylim(-60, 75)
    ax.legend(loc="upper left", fontsize=6.5, ncol=1, handletextpad=0.1, borderaxespad=0.2, labelspacing=0.2)
    pd.DataFrame(rows).to_csv(f"{SRC}/fig2d_error_by_length.csv", index=False)

    # (e, f) agreement between the two force fields on Rg and nu
    bc = pd.read_csv(BENDER); br = pd.read_csv(BENDER_RECHARGED)
    mm = bc.merge(br, on="UniProt_ID", suffixes=("_c", "_r"))
    mm = mm[mm.sequence_c.str.len() <= 256]
    for x0, t, lim, lab in ((0.69, "rg", (0.8, 9.0), "R$_g$ (nm)"), (0.865, "nu", (0.2, 0.75), NU)):
        ax = fig.add_axes([x0, 0.06, 0.13, 0.25])
        ax.scatter(mm[t + "_c"], mm[t + "_r"], s=1.5, color=DARK_SIM, alpha=0.3, lw=0, rasterized=True)
        ax.plot(lim, lim, color=C["ink"], lw=0.8)
        ax.text(0.04, 0.96, f"r = {np.corrcoef(mm[t + '_c'], mm[t + '_r'])[0, 1]:.2f}", transform=ax.transAxes,
                va="top", fontsize=7.5)
        ax.set_xlim(lim); ax.set_ylim(lim)
        if t == "rg":
            ax.set_xscale("log"); ax.set_yscale("log"); ax.minorticks_off()
            ax.set_xticks([1, 2, 5]); ax.set_xticklabels(["1", "2", "5"])
            ax.set_yticks([1, 2, 5]); ax.set_yticklabels(["1", "2", "5"])
        else:
            ax.set_xticks([0.3, 0.5, 0.7]); ax.set_yticks([0.3, 0.5, 0.7])
        ax.set_xlabel(lab + ", CALVADOS-2"); ax.set_ylabel(lab + ", Recharged")
        style(ax, None)
    letter(fig, 0.0, 0.995, "a"); letter(fig, 0.0, 0.705, "b"); letter(fig, 0.0, 0.35, "c")
    letter(fig, 0.395, 0.35, "d"); letter(fig, 0.625, 0.35, "e"); letter(fig, 0.805, 0.35, "f")
    save(fig, "fig2_experiment")


# ─────────────────────── Figure 2, ES, pretraining, readout, force fields ───────────────────────

def es_axes(ax, o):
    off = np.linspace(-0.3, 0.3, len(FROZEN))
    for j, (name, sh, dp, col, mk) in enumerate(FROZEN):
        ms, ss = es_seed(o, sh)
        md, sd = es_seed(o, dp)
        for i, t in enumerate(TARGETS):
            x = i + off[j]
            if ms is not None and md is not None:
                ax.plot([x, x], [ms[t], md[t]], color=col, lw=1.4, zorder=2, solid_capstyle="butt")
            if ms is not None:
                ax.errorbar(x, ms[t], yerr=ss[t], fmt="none", ecolor=col, elinewidth=0.6, zorder=2)
                ax.scatter(x, ms[t], s=24, marker=mk, facecolor="white", edgecolor=col, linewidths=1.2, zorder=4)
            if md is not None:
                ax.errorbar(x, md[t], yerr=sd[t], fmt="none", ecolor=col, elinewidth=0.6, zorder=2)
                ax.scatter(x, md[t], s=24, marker=mk, facecolor=col, edgecolor=C["ink"], linewidths=0.5, zorder=5)
    ax.axhline(1, color=C["ink"], lw=0.9, zorder=1)
    ax.set_xticks(range(5)); ax.set_xticklabels([TL[t] for t in TARGETS])
    ax.set_xlim(-0.55, 4.55); ax.set_ylim(0.15, 1.6)
    style(ax)


PARAMS = {"IDP-ESM2-8M": 8e6, "IDP-ESM2-150M": 1.5e8, "ProtT5-XL": 3e9, "SeqDance-35M": 3.5e7,
          "GeoGraph-2.2M": 2.2e6, "ESM2-8M, random weights": 8e6}


def fig3():
    oc, orc = ood(CAL), ood(RECH)
    fig = plt.figure(figsize=(W, 5.7))
    axa = fig.add_axes([0.08, 0.6, 0.42, 0.34]); axb = fig.add_axes([0.55, 0.6, 0.42, 0.34])
    es_axes(axa, oc); es_axes(axb, orc)
    axa.set_ylabel("Evolutionary sufficiency (ES)"); axb.set_yticklabels([])
    axa.set_title("CALVADOS-2 labels", pad=4); axb.set_title("Mpipi-Recharged labels", pad=4)
    h = [Line2D([], [], ls="", marker=mk, ms=5.5, mfc=col, mec=C["ink"], mew=0.5, label=name)
         for name, _, _, col, mk in FROZEN]
    h += [Line2D([], [], ls="", marker="o", ms=5.5, mfc="white", mec=C["muted"], mew=1.2, label="shallow probe"),
          Line2D([], [], ls="", marker="o", ms=5.5, mfc=C["muted"], mec=C["ink"], mew=0.5, label="deep probe"),
          Line2D([], [], color=C["ink"], lw=0.9, label="supervised reference (KESTREL)")]
    fig.legend(handles=h, ncol=5, loc="upper center", bbox_to_anchor=(0.52, 0.505), fontsize=7.5,
               handletextpad=0.3, columnspacing=1.0)

    # (c) pretraining gain over random weights, IDP-ESM2-8M, per property
    ax = fig.add_axes([0.07, 0.08, 0.19, 0.27])
    m = oc.groupby("arm")[TARGETS].mean()
    for (pre, rnd, lab, fc, ec), dx in zip((("E_frozen_shallow", "F_random_shallow", "shallow probe", "white", C["esm2"]),
                                            ("C_frozen_deep", "D_frozen_random", "deep probe", C["esm2"], C["ink"])),
                                           (-0.18, 0.18)):
        ax.bar(np.arange(5) + dx, m.loc[pre] - m.loc[rnd], width=0.34, facecolor=fc, edgecolor=ec, lw=0.9, label=lab)
    ax.set_xticks(range(5)); ax.set_xticklabels([TL[t] for t in TARGETS])
    ax.set_ylabel("Gain from pretraining (R$^2$)"); ax.set_ylim(0, 0.6)
    style(ax); legend_above(ax, ncol=2)

    # (d) readout gain (deep minus shallow) against model size
    ax = fig.add_axes([0.345, 0.08, 0.17, 0.27])
    rows = []
    for name, sh, dp, col, mk in FROZEN:
        for t, filled in (("nu", True), ("a0", False)):
            g = m.loc[dp, t] - m.loc[sh, t]
            ax.scatter(PARAMS[name], g, s=30, marker=mk, facecolor=col if filled else "white",
                       edgecolor=C["ink"] if filled else col, lw=0.5 if filled else 1.1, zorder=3)
            rows.append({"model": name, "target": t, "deep_minus_shallow": g})
    ax.axhline(0, color=C["muted"], lw=0.6)
    ax.set_xscale("log"); ax.set_xlabel("Parameters"); ax.set_ylabel("Deep − shallow probe (R$^2$)")
    ax.set_xticks([1e6, 1e7, 1e8, 1e9]); ax.set_xticklabels(["10$^6$", "10$^7$", "10$^8$", "10$^9$"]); ax.minorticks_off()
    ax.set_ylim(-0.05, 0.35)
    style(ax)
    legend_above(ax, handles=[Line2D([], [], ls="", marker="o", ms=5, mfc=C["muted"], mec=C["ink"], mew=0.5, label=NU),
                              Line2D([], [], ls="", marker="o", ms=5, mfc="white", mec=C["muted"], mew=1.1, label=TL["a0"])],
                 ncol=2)
    pd.DataFrame(rows).to_csv(f"{SRC}/fig2d_readout_gain.csv", index=False)

    # (e) ES against KESTREL and against ESM2-8M trained end to end, every frozen configuration and property
    ax = fig.add_axes([0.6, 0.08, 0.15, 0.27])
    rows_ = []
    ab = pd.concat([pd.read_csv(f) for f in glob.glob(f"{SHUF}/ft_results_shuffle/results_A_*_s*.csv")])
    sc_ref = ab[(ab.split == "ood_viruses") & (ab.arm == "A_scratch")].set_index("seed")[TARGETS]
    for name, sh, dp, col, mk in FROZEN:
        for arm, filled in ((sh, False), (dp, True)):
            k_ = oc[oc.arm == "K_kestrel"].set_index("seed")[TARGETS]
            s_ = sc_ref
            a_ = oc[oc.arm == arm].set_index("seed")[TARGETS]
            if a_.empty:
                continue
            ek, es_ = (a_ / k_.loc[a_.index]).mean(), (a_ / s_.loc[a_.index]).mean()
            ax.scatter(ek, es_, s=14, marker=mk, facecolor=col if filled else "white",
                       edgecolor=C["ink"] if filled else col, lw=0.4 if filled else 0.9, zorder=3)
            rows_ += [{"model": name, "arm": arm, "target": t_, "es_kestrel": ek[t_], "es_esm2_scratch": es_[t_]}
                      for t_ in TARGETS]
    ax.plot([0.15, 1.2], [0.15, 1.2], color=C["ink"], lw=0.8, zorder=1)
    ax.set_xlim(0.15, 1.2); ax.set_ylim(0.15, 1.2); ax.set_xticks([0.25, 0.5, 0.75, 1.0]); ax.set_yticks([0.25, 0.5, 0.75, 1.0])
    ax.set_xlabel("ES against KESTREL"); ax.set_ylabel("ES against ESM2-8M\ntrained end to end")
    style(ax, None)
    pd.DataFrame(rows_).to_csv(f"{SRC}/fig3e_reference_choice.csv", index=False)

    # (f) ES within each taxon, shallow probe on IDP-ESM2-8M against KESTREL (test splits and Viruses)
    ax = fig.add_axes([0.83, 0.08, 0.155, 0.27])
    R_ = f"{SHUF}/ft_results_shuffle"
    def per_taxon(arm):
        out = []
        for seed in (42, 67, 93):
            for sp in ("bender_test", "ood_viruses"):
                p = pd.read_csv(f"{R_}/preds_{arm}_s{seed}_{sp}.csv")
                for k, g in p.groupby("kingdom"):
                    out.append({"seed": seed, "kingdom": k,
                                **{t: r2_score(g[t + "_true"], g[t + "_pred"]) for t in TARGETS}})
        return pd.DataFrame(out).groupby("kingdom")[TARGETS].mean()
    ref_t = per_taxon("K_kestrel").reindex(TAXA)
    es_t = (per_taxon("E_frozen_shallow").reindex(TAXA) / ref_t).where(ref_t >= 0.3)   # ES undefined if reference fails
    cm = matplotlib.colors.LinearSegmentedColormap.from_list("es", ["#C0703C", "#F3CBA9", "#FFFFFF"])
    cm.set_bad(C["grid"])
    ax.imshow(np.ma.masked_invalid(es_t.values.clip(0.3, 1.0)), cmap=cm, vmin=0.3, vmax=1.0, aspect="auto")
    for i in range(len(TAXA)):
        for j in range(len(TARGETS)):
            v = es_t.values[i, j]
            ax.text(j, i, "n.d." if np.isnan(v) else f"{v:.2f}".replace("-", "−"), ha="center", va="center", fontsize=6.3,
                    color=C["muted"] if np.isnan(v) else ("white" if v < 0.55 else C["ink"]))
    ax.set_xticks(range(len(TARGETS))); ax.set_xticklabels([TL[t] for t in TARGETS])
    ax.set_yticks(range(len(TAXA))); ax.set_yticklabels(TAXA, fontsize=7)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title("ES within each taxon", fontsize=7.5, pad=3)
    es_t.assign(**{f"ref_{c}": ref_t[c] for c in TARGETS}).to_csv(f"{SRC}/fig3f_es_taxa.csv")

    rows = []
    for lab, o in (("CALVADOS-2", oc), ("Mpipi-Recharged", orc)):
        for name, sh, dp, _, _ in FROZEN:
            for probe, arm in (("shallow", sh), ("deep", dp)):
                mu, e = es_seed(o, arm)
                if mu is not None:
                    rows.append({"labels": lab, "model": name, "probe": probe, **{f"es_{t}": mu[t] for t in TARGETS},
                                 **{f"sem_{t}": e[t] for t in TARGETS}})
    pd.DataFrame(rows).to_csv(f"{SRC}/fig2_es.csv", index=False)
    letter(fig, 0.0, 0.995, "a"); letter(fig, 0.5, 0.995, "b")
    letter(fig, 0.0, 0.43, "c"); letter(fig, 0.27, 0.43, "d"); letter(fig, 0.525, 0.43, "e"); letter(fig, 0.755, 0.43, "f")
    save(fig, "fig3_es")


# ─────────────────── Figure 3, what the embeddings encode ───────────────────

def fig4():
    lp = pd.read_csv(f"{PROBE}/logp_baseline.csv")
    cd = pd.read_csv(f"{PROBE}/charge_decoding.csv")
    cl = pd.read_csv(f"{PROBE}/charge_from_logp.csv")
    db = pd.read_csv(f"{PROBE}/descriptor_baseline.csv")
    kp = pd.read_csv(f"{PROBE}/kappa_decoding_preds_s42.csv")
    ls_ = pd.read_csv(f"{PROBE}/logp_per_sequence.csv")
    dms = pd.read_csv(f"{NAS}/ProteinGym/idr_dms_llr_spearman.csv")
    fig = plt.figure(figsize=(W, 5.5))
    Y0, H = 0.59, 0.27
    axa = fig.add_axes([0.075, Y0, 0.165, H]); axb = fig.add_axes([0.33, Y0, 0.15, H])
    axc = fig.add_axes([0.56, Y0, 0.16, H]); axd = fig.add_axes([0.855, Y0, 0.135, H])

    ax = axa
    lab = [TL[t] for t in TARGETS] + ["NCPR", "κ"]
    g = lp[lp.model == "gbt"].groupby(["features", "target"]).r2_ood.mean()
    lpv = [g[("logp+length", t)] for t in TARGETS] + \
          [cl[(cl.model == "gbt") & (cl.feature == f)].r2_ood.mean() for f in ("NCPR", "kappa")]
    emb = [g[("IDP-ESM2-8M", t)] for t in TARGETS] + \
          [cd[(cd.representation == "IDP-ESM2-8M") & (cd.feature == f)].r2_ood.mean() for f in ("NCPR", "kappa")]
    y = np.arange(len(lab))[::-1]
    for yi, a, b_ in zip(y, lpv, emb):
        ax.plot([max(a, 0), max(b_, 0)], [yi, yi], color=C["light"], lw=1.2, zorder=1)
    ax.scatter(np.maximum(lpv, 0), y, s=24, marker="D", facecolor="white", edgecolor=C["ink"], lw=0.9, zorder=3,
               label="log p + length")
    ax.scatter(np.maximum(emb, 0), y, s=26, marker="o", facecolor=C["esm2"], edgecolor=C["ink"], lw=0.5, zorder=4,
               label="IDP-ESM2-8M embedding")
    ax.set_yticks(y); ax.set_yticklabels(lab); ax.axhline(1.5, color=C["grid"], lw=0.8)
    ax.set_xlim(-0.03, 1.03); ax.set_xlabel("R$^2$ on Viruses")
    style(ax, "x"); legend_above(ax)

    ax = axb
    feats, flab = ["FCR", "NCPR", "abs_NCPR", "kappa", "SCD"], ["FCR", "NCPR", "|NCPR|", "κ", "SCD"]
    reps = [("IDP-ESM2-8M", "o", C["esm2"]), ("random-init", "v", C["random"]), ("composition", "s", "white")]
    mm = cd.groupby(["representation", "feature"]).r2_ood.mean()
    yy = np.arange(len(feats))[::-1]
    for (rep, mk, fc), dy in zip(reps, (0.2, 0.0, -0.2)):
        ax.scatter([max(mm[(rep, f)], 0) for f in feats], yy + dy, s=22, marker=mk, facecolor=fc, edgecolor=C["ink"],
                   lw=0.6, zorder=3, label={"random-init": "random weights"}.get(rep, rep))
    ax.set_yticks(yy); ax.set_yticklabels(flab)
    ax.set_xlim(-0.03, 1.03); ax.set_xlabel("Linear decoding R$^2$")
    style(ax, "x"); legend_above(ax)

    ax = axc
    sets = [("composition+length", "composition", "#DCEEF8"), ("composition-derived", "+ net charge, FCR", "#A9D2EE"),
            ("descriptors", "+ patterning (κ, SCD, SHD)", "#7DB9E2")]
    d = db[db.model == "gbt"].groupby(["features", "target"]).r2_ood.mean()
    xt = ["rg", "delta", "nu", "a0"]
    for (key, lab_, col), dx in zip(sets, (-0.24, 0, 0.24)):
        ax.bar(np.arange(len(xt)) + dx, [d[(key, t)] for t in xt], width=0.22, color=col, edgecolor="white", lw=0.4,
               label=lab_)
    ax.set_xticks(range(len(xt))); ax.set_xticklabels([TL[t] for t in xt])
    ax.set_ylim(0, 1.0); ax.set_ylabel("R$^2$ on Viruses")
    style(ax); legend_above(ax)

    ax = axd
    names = {"GCN4_YEAST_Staller_2018": "GCN4 AD", "B2L11_HUMAN_Dutta_2010_binding-Mcl-1": "BIM BH3",
             "SYUA_HUMAN_Newberry_2020": "α-synuclein", "TADBP_HUMAN_Bolognesi_2019": "TDP-43 LCD",
             "REV_HV1H2_Fernandes_2016": "HIV Rev", "TAT_HV1BR_Fernandes_2016": "HIV Tat"}
    order = list(names)[::-1]
    for (mod, mk, fc), dy in zip((("IDP-ESM2-8M", "o", C["esm2"]), ("IDP-ESM2-150M", "p", C["esm2_150"]),
                                  ("ESM2-8M", "s", "white")), (0.2, 0, -0.2)):
        sub = dms[dms.model == mod].set_index("assay").spearman
        ax.scatter([sub.get(a_, np.nan) for a_ in order], np.arange(len(order)) + dy, s=22, marker=mk, facecolor=fc,
                   edgecolor=C["ink"], lw=0.6, zorder=3, label=mod)
    ax.axvline(0, color=C["muted"], lw=0.6)
    ax.set_yticks(range(len(order))); ax.set_yticklabels([names[a_] for a_ in order])
    ax.set_xlim(-0.1, 0.42); ax.set_xticks([0, 0.2, 0.4]); ax.set_xlabel("Spearman ρ with fitness")
    style(ax, "x"); legend_above(ax)

    # (e, f) kappa decoded against true kappa, seed 42, viral sequences
    for x0, rep, col, mk, lab_ in ((0.07, "IDP-ESM2-8M", C["esm2"], "o", "IDP-ESM2-8M embedding"),
                                   (0.32, "random-init", C["random"], "v", "Random-weight embedding")):
        ax = fig.add_axes([x0, 0.08, 0.165, 0.27])
        t_, p_ = kp.kappa_true, kp[f"pred_{rep}"]
        ax.scatter(t_, p_, s=5, color=tint(col, 0.75), edgecolor="none", rasterized=True, zorder=2)
        ax.plot([0, 0.8], [0, 0.8], color=C["ink"], lw=0.8, zorder=3)
        r2 = 1 - np.sum((p_ - t_) ** 2) / np.sum((t_ - t_.mean()) ** 2)
        ax.set_title(lab_, fontsize=7.5, pad=3)
        ax.text(0.96, 0.04, f"R$^2$ = {r2:.2f}", transform=ax.transAxes, ha="right", va="bottom", fontsize=7.5)
        ax.set_xlim(0, 0.8); ax.set_ylim(0, 0.8)
        ax.set_xlabel("True κ"); ax.set_ylabel("Decoded κ")
        style(ax, None)

    # (g) nu against the model's own likelihood (mean per residue), viral sequences
    ax = fig.add_axes([0.575, 0.08, 0.165, 0.27])
    bb = pd.read_csv(BENDER)[["sequence", "nu", "kingdom", "kappa"]]
    q = ls_.merge(bb, on=["sequence", "kingdom"])
    q = q[q.kingdom == "Viruses"]
    ax.scatter(-q.mean_nll, q.nu, s=5, color=C["light"], edgecolor="none", rasterized=True)
    rr = np.corrcoef(-q.mean_nll, q.nu)[0, 1]
    ax.text(0.96, 0.04, f"r = {rr:.2f}", transform=ax.transAxes, ha="right", va="bottom", fontsize=7.5)
    ax.set_title("Model's own likelihood", fontsize=7.5, pad=3)
    ax.set_xlabel("log p per residue"); ax.set_ylabel(NU + " (CALVADOS-2)")
    style(ax, None)

    # (h) kappa against the model's own likelihood, viral sequences
    ax = fig.add_axes([0.83, 0.08, 0.165, 0.27])
    qk = q.dropna(subset=["kappa"])
    ax.scatter(-qk.mean_nll, qk.kappa, s=5, color=C["light"], edgecolor="none", rasterized=True)
    rk = np.corrcoef(-qk.mean_nll, qk.kappa)[0, 1]
    ax.text(0.96, 0.96, f"r = {rk:.2f}".replace("-", "−"), transform=ax.transAxes, ha="right", va="top", fontsize=7.5)
    ax.set_title("Likelihood and patterning", fontsize=7.5, pad=3)
    ax.set_xlabel("log p per residue"); ax.set_ylabel("κ")
    style(ax, None)
    qk[["mean_nll", "nu", "kappa"]].to_csv(f"{SRC}/fig4gh_likelihood.csv", index=False)
    pd.DataFrame({"kappa_true": kp.kappa_true, "pred_IDP": kp["pred_IDP-ESM2-8M"], "pred_random": kp["pred_random-init"]}
                 ).to_csv(f"{SRC}/fig3ef_kappa.csv", index=False)

    for x, y_, s_ in ((0.005, 0.995, "a"), (0.26, 0.995, "b"), (0.49, 0.995, "c"), (0.745, 0.995, "d"),
                      (0.005, 0.42, "e"), (0.255, 0.42, "f"), (0.505, 0.42, "g"), (0.76, 0.42, "h")):
        letter(fig, x, y_, s_)
    save(fig, "fig4_encoding")


# ─────────────────────── Figure 4, shuffles ───────────────────────

SHUF_ROWS = [  # label, arm, colour, marker, filled, group
    ("shallow probe", "F_random_shallow", C["random"], "v", False, "Random weights, frozen"),
    ("deep probe", "D_frozen_random", C["random"], "v", True, "Random weights, frozen"),
    ("IDP-ESM2-8M, shallow", "E_frozen_shallow", C["esm2"], "o", False, "Evolutionary, frozen"),
    ("IDP-ESM2-8M, deep", "C_frozen_deep", C["esm2"], "o", True, "Evolutionary, frozen"),
    ("IDP-ESM2-150M, shallow", "O_idp150_shallow", C["esm2_150"], "p", False, "Evolutionary, frozen"),
    ("IDP-ESM2-150M, deep", "N_idp150_deep", C["esm2_150"], "p", True, "Evolutionary, frozen"),
    ("ProtT5-XL, shallow", "J_prott5_shallow", C["prott5"], "D", False, "Evolutionary, frozen"),
    ("ProtT5-XL, deep", "I_prott5_deep", C["prott5"], "D", True, "Evolutionary, frozen"),
    ("KESTREL", "K_kestrel", C["kestrel"], "X", True, "Trained on the labels"),
    ("ESM2-8M from random weights", "A_scratch", C["random"], "P", True, "Trained on the labels"),
    ("ESM2-8M from IDP-ESM2-8M", "B_evo_ft", C["esm2"], "P", True, "Trained on the labels"),
    ("SeqDance-35M, shallow", "H_seqdance_shallow", C["seqdance"], "s", False, "Simulation-pretrained, frozen"),
    ("SeqDance-35M, deep", "G_seqdance_deep", C["seqdance"], "s", True, "Simulation-pretrained, frozen"),
    ("GeoGraph-2.2M, shallow", "M_geograph_shallow", C["geograph"], "h", False, "Simulation-pretrained, frozen"),
    ("GeoGraph-2.2M, deep", "L_geograph_deep", C["geograph"], "h", True, "Simulation-pretrained, frozen"),
]
RUN_OF = {a: f"{SHUF}/ft_results_shuffle" for a in ["A_scratch", "B_evo_ft", "C_frozen_deep", "E_frozen_shallow",
                                                    "G_seqdance_deep", "I_prott5_deep", "K_kestrel", "L_geograph_deep",
                                                    "N_idp150_deep"]}
RUN_OF.update({a: f"{NAS}/ft_results_calvados_extra" for a in ["D_frozen_random", "F_random_shallow", "H_seqdance_shallow",
                                                                "J_prott5_shallow", "M_geograph_shallow", "O_idp150_shallow"]})


def shuffle_pairs(run, arm, seed):
    """Simulated and predicted change in nu (shuffle mean minus wild type) for never-trained parents."""
    ev = pd.read_csv(f"{SHUF}/shuffle_eval.csv").groupby("parent").filter(lambda g: len(g) == 3)
    sh = pd.read_csv(f"{run}/preds_{arm}_s{seed}_shuffle_eval.csv").set_index("UniProt_ID").nu_pred
    wt = pd.concat([pd.read_csv(f"{run}/preds_{arm}_s{seed}_{s}.csv").set_index("UniProt_ID").nu_pred
                    for s in ("ood_viruses", "bender_test")])
    wt = wt[~wt.index.duplicated()]
    e = ev.assign(pred=ev.UniProt_ID.map(sh))
    p = e.groupby("parent").agg(pred=("pred", "mean"), nu=("nu", "mean"), wt_nu=("wt_nu", "first"))
    p["pred_wt"] = p.index.map(wt)
    p = p.dropna()
    return p.nu - p.wt_nu, p.pred - p.pred_wt


def pair_pred(arm, parent="Q5EM22", shuf="Q5EM22_global_01"):
    """Mean over seeds of the predicted nu of a viral parent and one of its shuffles."""
    wt, sh = [], []
    for seed in (42, 67, 93):
        run = RUN_OF[arm]
        sh.append(pd.read_csv(f"{run}/preds_{arm}_s{seed}_shuffle_eval.csv").set_index("UniProt_ID").nu_pred[shuf])
        wt.append(pd.read_csv(f"{run}/preds_{arm}_s{seed}_ood_viruses.csv").set_index("UniProt_ID").nu_pred[parent])
    return np.mean(wt), np.mean(sh)


def fig5():
    ev = pd.read_csv(f"{SHUF}/shuffle_eval.csv").groupby("parent").filter(lambda g: len(g) == 3)
    g = ev.groupby("parent").agg(nu=("nu", "mean"), wnu=("wt_nu", "first"), k=("kappa", "mean"),
                                 wk=("wt_kappa", "first"), scd=("SCD", "mean"), wscd=("wt_SCD", "first"),
                                 seq=("sequence", "first"))
    g["dnu"], g["dk"], g["dscd"] = g.nu - g.wnu, g.k - g.wk, g.scd - g.wscd
    g["fcr"] = g.seq.map(lambda s: sum(c in "DEKR" for c in s) / len(s))
    g_all = g.copy()
    g = g.dropna(subset=["dk"])
    hi = g.fcr >= g.fcr.quantile(0.75)
    sc = pd.concat([pd.read_csv(f"{SHUF}/shuffle_scores_wt_vs_shuffle_per_seed.csv"),
                    pd.read_csv(f"{SHUF}/shuffle_scores_extra_wt_vs_shuffle_per_seed.csv")])
    sc = sc[sc.subset == "held-out wild types"]
    agg = sc.groupby("arm").agg(slope=("slope", "mean"), slope_se=("slope", "sem"), r=("pearson_r", "mean"),
                                r_se=("pearson_r", "sem"))
    fig = plt.figure(figsize=(W, 7.9))

    # (a) the rendered pair: same composition, blocky against mixed charges
    b = pd.read_csv(BENDER).set_index("UniProt_ID")
    shq = ev.set_index("UniProt_ID").loc["Q5EM22_global_01"]
    seq_p, seq_s = b.loc["Q5EM22"].sequence, shq.sequence
    ims = load_renders(["parent_Q5EM22", "shuffle_Q5EM22_global_01"])
    info = [("Parent (Q5EM22)", seq_p, b.loc["Q5EM22"].kappa, shq.wt_nu), ("Shuffle", seq_s, shq.kappa, shq.nu)]
    for k, (im, (name, sq, kap, nu_)) in enumerate(zip(ims, info)):
        ax = fig.add_axes([0.02 + k * 0.27, 0.79, 0.25, 0.18])
        show_render(ax, im)
        ax.text(0.5, 1.0, name, transform=ax.transAxes, ha="center", va="bottom", fontsize=FS, fontweight="bold")
        ax.text(0.5, -0.02, "κ " + f"{kap:.2f},  " + NU + f" {nu_:.2f}", transform=ax.transAxes, ha="center",
                va="top", fontsize=7.5)
    axs = fig.add_axes([0.04, 0.715, 0.5, 0.035])
    charge_strip(axs, seq_p, 1.1); charge_strip(axs, seq_s, 0.0)
    axs.set_xlim(0, len(seq_p)); axs.set_ylim(0, 2.0); axs.set_yticks([0.4, 1.5]); axs.set_yticklabels(["shuffle", "parent"])
    axs.set_xticks([0, 50, 100, len(seq_p)]); axs.set_xticklabels(["1", "50", "100", str(len(seq_p))])
    for sp in ("top", "right", "left"):
        axs.spines[sp].set_visible(False)
    axs.tick_params(axis="y", length=0)
    axs.set_xlabel("Residue (blue Lys/Arg, coral Asp/Glu)", fontsize=7.5, labelpad=1)

    # (b) what each model predicts for this pair
    ax = fig.add_axes([0.73, 0.69, 0.25, 0.27])
    show = [("simulation", None, C["sim"], "o"), ("GeoGraph-2.2M, deep", "L_geograph_deep", C["geograph"], "h"),
            ("SeqDance-35M, deep", "G_seqdance_deep", C["seqdance"], "s"), ("KESTREL", "K_kestrel", C["kestrel"], "X"),
            ("fine-tuned, IDP-ESM2-8M", "B_evo_ft", C["esm2"], "P"), ("IDP-ESM2-8M, deep", "C_frozen_deep", C["esm2"], "o"),
            ("ProtT5-XL, deep", "I_prott5_deep", C["prott5"], "D"), ("random weights, deep", "D_frozen_random", C["random"], "v")]
    rows = []
    for i, (lab_, arm, col, mk) in enumerate(show):
        yv = len(show) - 1 - i
        w0, w1 = (shq.wt_nu, shq.nu) if arm is None else pair_pred(arm)
        ax.annotate("", xy=(w1, yv), xytext=(w0, yv), arrowprops=dict(arrowstyle="-|>", color=col, lw=1.1,
                                                                      shrinkA=3, shrinkB=3, mutation_scale=7))
        ax.scatter([w0], [yv], s=24, marker=mk, facecolor="white", edgecolor=col, lw=1.0, zorder=3)
        ax.scatter([w1], [yv], s=24, marker=mk, facecolor=col, edgecolor=C["ink"], lw=0.5, zorder=4)
        rows.append({"model": lab_, "nu_parent": w0, "nu_shuffle": w1})
    ax.set_yticks(range(len(show))); ax.set_yticklabels([s_[0] for s_ in show][::-1], fontsize=7)
    ax.set_xlim(0.22, 0.6); ax.set_xlabel(NU + ", parent (open) to shuffle (filled)")
    style(ax, "x")
    pd.DataFrame(rows).to_csv(f"{SRC}/fig5b_pair.csv", index=False)

    # (c, d) physics over all parents: change in nu against change in kappa and in SCD
    for x0, col_, lab_ in ((0.075, "dk", "Change in κ"), (0.325, "dscd", "Change in SCD")):
        ax = fig.add_axes([x0, 0.4, 0.17, 0.21])
        ax.scatter(g[col_][~hi], g.dnu[~hi], s=5, color=C["light"], lw=0, zorder=2)
        ax.scatter(g[col_][hi], g.dnu[hi], s=6, color="#3F7FB0", lw=0, zorder=3)
        ax.axhline(0, color=C["grid"], lw=0.8, zorder=1); ax.axvline(0, color=C["grid"], lw=0.8, zorder=1)
        r_all, r_hi = np.corrcoef(g[col_], g.dnu)[0, 1], np.corrcoef(g[col_][hi], g.dnu[hi])[0, 1]
        ax.text(0.97, 0.97, f"all, r = {r_all:.2f}".replace("-", "−"), transform=ax.transAxes,
                ha="right", va="top", fontsize=7, color=C["muted"])
        ax.text(0.97, 0.87, f"most charged, r = {r_hi:.2f}".replace("-", "−"), transform=ax.transAxes,
                ha="right", va="top", fontsize=7, color="#3F7FB0")
        ax.set_ylim(-0.08, 0.42)
        ax.set_xlabel(lab_); ax.set_ylabel("Simulated change in " + NU if col_ == "dk" else "")
        style(ax, None)
    if True:
        ax.set_xlim(-np.abs(g.dscd).quantile(0.995) * 1.05, np.abs(g.dscd).quantile(0.995) * 1.05)

    # (e) distribution of the simulated change over all parents
    ax = fig.add_axes([0.565, 0.4, 0.16, 0.21])
    ax.hist(g_all.dnu, bins=np.linspace(-0.08, 0.34, 43), color=C["sim"], lw=0)
    ax.axvline(0, color=C["ink"], lw=0.8)
    ax.set_xlabel("Simulated change in " + NU); ax.set_ylabel("Parents")
    ax.text(0.97, 0.97, f"{len(g_all)} parents", transform=ax.transAxes,
            ha="right", va="top", fontsize=7, linespacing=1.25)
    style(ax, None)

    # (f) predicted against simulated change, one seed
    ax = fig.add_axes([0.81, 0.4, 0.17, 0.21])
    for arm, col, mk, lab_ in (("C_frozen_deep", C["esm2"], "o", "IDP-ESM2-8M, deep"),
                               ("L_geograph_deep", C["geograph"], "h", "GeoGraph-2.2M, deep")):
        x, yv = shuffle_pairs(f"{SHUF}/ft_results_shuffle", arm, 42)
        ax.scatter(x, yv, s=13, marker=mk, facecolor=tint(col, 0.6), edgecolor=col, lw=0.6, zorder=3, label=lab_)
    lim = [-0.07, 0.12]
    ax.plot(lim, lim, color=C["ink"], lw=0.8, zorder=1)
    ax.axhline(0, color=C["grid"], lw=0.8, zorder=0); ax.axvline(0, color=C["grid"], lw=0.8, zorder=0)
    ax.set_xlim(lim); ax.set_ylim(lim); ax.set_xticks([-0.05, 0, 0.05, 0.1]); ax.set_yticks([-0.05, 0, 0.05, 0.1])
    ax.set_xlabel("Simulated change in " + NU); ax.set_ylabel("Predicted change in " + NU)
    style(ax, None)
    ax.legend(loc="lower right", fontsize=6.5, handletextpad=0.2, borderaxespad=0.1, markerscale=1.1)

    # (g, h) slope and correlation per model
    axb, axc = fig.add_axes([0.355, 0.05, 0.36, 0.28]), fig.add_axes([0.745, 0.05, 0.215, 0.28])
    ys, heads, yv, prev = {}, {}, 0.0, None
    for row in SHUF_ROWS[::-1]:
        if row[5] != prev:
            if prev is not None:
                heads[prev] = yv; yv += 1.25
            prev = row[5]
        ys[row[1]] = yv; yv += 1
    heads[prev] = yv
    for lab_, arm, col, mk, filled, grp in SHUF_ROWS:
        a_, yi = agg.loc[arm], ys[arm]
        for axx, v, e in ((axb, a_.slope, a_.slope_se), (axc, a_.r, a_.r_se)):
            axx.errorbar(v, yi, xerr=e, fmt="none", ecolor=col, elinewidth=0.7, zorder=2)
            axx.scatter(v, yi, s=24, marker=mk, facecolor=col if filled else "white",
                        edgecolor=C["ink"] if filled else col, linewidths=0.5 if filled else 1.1, zorder=3)
    for axx in (axb, axc):
        axx.set_yticks([ys[r_[1]] for r_ in SHUF_ROWS]); axx.set_ylim(-0.7, yv + 0.2); style(axx, "x")
    axb.set_yticklabels([r_[0] for r_ in SHUF_ROWS], fontsize=7); axc.set_yticklabels([])
    from matplotlib.transforms import blended_transform_factory
    tr = blended_transform_factory(axb.transAxes, axb.transData)
    for grp, yh in heads.items():
        axb.text(-0.02, yh - 0.05, grp, transform=tr, ha="right", va="center", fontsize=7, fontweight="bold")
    axb.axvline(1, color=C["ink"], lw=0.8); axb.axvline(0, color=C["muted"], lw=0.5); axc.axvline(0, color=C["muted"], lw=0.5)
    axb.set_xlim(-0.08, 1.12); axc.set_xlim(-0.08, 0.95)
    axb.set_xlabel("Slope, predicted against simulated change"); axc.set_xlabel("Pearson r")
    axb.text(1.0, yv + 0.1, "full change", ha="center", va="bottom", fontsize=7, color=C["muted"])
    agg.to_csv(f"{SRC}/fig5gh_shuffle_scores.csv")
    g[["dk", "dscd", "dnu", "fcr"]].to_csv(f"{SRC}/fig5cde_shuffle_physics.csv")
    letter(fig, 0.005, 0.998, "a"); letter(fig, 0.6, 0.998, "b"); letter(fig, 0.005, 0.645, "c")
    letter(fig, 0.255, 0.645, "d"); letter(fig, 0.5, 0.645, "e"); letter(fig, 0.745, 0.645, "f")
    letter(fig, 0.005, 0.355, "g"); letter(fig, 0.725, 0.355, "h")
    save(fig, "fig5_shuffles")


# ───────────────── Figure 5, readout, label budget, folded proteins, charge ─────────────────

def fig6():
    fig = plt.figure(figsize=(W, 5.8))
    # (a) pooling and head size
    ax = fig.add_axes([0.07, 0.62, 0.2, 0.26])
    po = ood([f"{NAS}/ft_results_pooling_2x2"])
    probes = [("E_frozen_shallow", "mean\nsmall"), ("R_attn_shallow", "attention\nsmall"),
              ("S_mean_deep", "mean\nlarge"), ("C_frozen_deep", "attention\nlarge")]
    for (t, col, lab), dx in zip((("nu", C["prott5"], NU), ("a0", C["esm2"], TL["a0"])), (-0.19, 0.19)):
        ax.bar(np.arange(4) + dx, [po[po.arm == a][t].mean() for a, _ in probes], width=0.36, color=col,
               edgecolor="white", lw=0.4, yerr=[po[po.arm == a][t].sem() for a, _ in probes],
               error_kw=dict(elinewidth=0.6, ecolor=C["ink"]), label=lab)
    ax.set_xticks(range(4)); ax.set_xticklabels([p[1] for p in probes], fontsize=7)
    ax.set_ylim(0, 1.0); ax.set_ylabel("R$^2$ on Viruses")
    ax.text(1.5, -0.27, "pooling, head size", ha="center", fontsize=7.5, color=C["muted"])
    style(ax); legend_above(ax, ncol=2)

    # (b, c) label budget for nu and A0
    n = [890, 2000, 4000, 7408]
    four = ["A_scratch", "B_evo_ft", "C_frozen_deep", "K_kestrel"]
    runs = {890: {"A_scratch": f"{NAS}/ft_results_bender_small_lrsel", "B_evo_ft": f"{NAS}/ft_results_bender_small_lrsel",
                  "C_frozen_deep": f"{NAS}/ft_results_bender_small", "K_kestrel": f"{NAS}/ft_results_bender_small_lrsel"},
            2000: dict.fromkeys(four, f"{NAS}/ft_results_bender_n2000"),
            4000: dict.fromkeys(four, f"{NAS}/ft_results_bender_n4000"),
            7408: {"A_scratch": f"{SHUF}/ft_results_shuffle", "B_evo_ft": f"{SHUF}/ft_results_shuffle",
                   "C_frozen_deep": CAL[0], "K_kestrel": CAL[0]}}
    lines = [("B_evo_ft", "fine-tuned, IDP-ESM2-8M", C["esm2"], "P", "-"),
             ("A_scratch", "trained, random weights", C["random"], "P", "-"),
             ("C_frozen_deep", "frozen, deep probe", C["esm2"], "o", "--"),
             ("K_kestrel", "KESTREL, batch 256", C["kestrel"], "X", "-")]
    rows = []
    k32 = pd.read_csv(f"{NAS}/ft_results_bender_small_k32/all_results.csv")
    for x0, t_ in ((0.37, "nu"), (0.69, "a0")):
        ax = fig.add_axes([x0, 0.62, 0.27, 0.26])
        for arm, lab, col, mk, ls in lines:
            ms, es = [], []
            for k in n:
                d = runs[k][arm]
                o = pd.concat([pd.read_csv(f) for f in glob.glob(f"{d}/results_{arm}_s*.csv")]) \
                    if d.endswith("ft_results_shuffle") else pd.read_csv(f"{d}/all_results.csv")
                v = o[(o.split == "ood_viruses") & (o.arm == arm)][t_]
                ms.append(v.mean()); es.append(v.sem())
                rows.append({"target": t_, "arm": arm, "n_train": k, "r2": v.mean(), "sem": v.sem(), "seeds": len(v)})
            dk = LINE.get(col, col)
            ax.errorbar(n, ms, yerr=es, color=dk, lw=1.2, ls=ls, marker=mk, ms=5.5, mfc=col if ls == "-" else "white",
                        mec=dk, mew=0.7 if ls == "-" else 1.1, elinewidth=0.6, capsize=0, label=lab)
        v = k32[(k32.split == "ood_viruses") & (k32.arm == "K_kestrel")][t_]
        ax.scatter([890], [v.mean()], s=28, marker="X", facecolor="white", edgecolor=C["kestrel"], lw=1.1, zorder=5,
                   label="KESTREL, batch 32")
        ax.set_xscale("log"); ax.set_xticks(n); ax.set_xticklabels(["890", "2,000", "4,000", "7,408"])
        ax.minorticks_off()
        ax.set_ylim(-0.1 if t_ == "a0" else 0, 1.0); ax.set_xlabel("Training sequences")
        ax.set_ylabel(TL[t_] + " R$^2$ on Viruses")
        style(ax)
        if t_ == "nu":
            hh, ll = ax.get_legend_handles_labels()
            order_ = [1, 2, 3, 4, 0]
            fig.legend([hh[k] for k in order_], [ll[k] for k in order_], loc="upper center",
                       bbox_to_anchor=(0.68, 0.985), ncol=3, fontsize=6.5, columnspacing=0.9, handletextpad=0.3)
    pd.DataFrame(rows).to_csv(f"{SRC}/fig6bc_label_budget.csv", index=False)

    # (c) folded against IDP, at matched training size
    ax = fig.add_axes([0.1, 0.09, 0.225, 0.3])
    at = ood([f"{NAS}/ft_results_atlas"]).groupby("arm")[["log_rmsf", "helix_frac", "strand_frac"]].mean()
    sm = ood([f"{NAS}/ft_results_bender_small"]).groupby("arm")[["nu", "a0"]].mean()
    ref = ood([f"{NAS}/ft_results_bender_small_lrsel"]).groupby("arm")[["nu", "a0"]].mean().loc["A_scratch"]
    cats = [("folded", "log_rmsf", "RMSF"), ("folded", "helix_frac", "helix"), ("folded", "strand_frac", "strand"),
            ("idp", "nu", NU), ("idp", "a0", TL["a0"])]
    rows = []
    for (arm, lab, col, mk), dx in zip((("C_frozen_deep", "IDP-ESM2-8M", C["esm2"], "o"),
                                        ("N_idp150_deep", "IDP-ESM2-150M", C["esm2_150"], "p"),
                                        ("I_prott5_deep", "ProtT5-XL", C["prott5"], "D")), (-0.2, 0, 0.2)):
        vals = []
        for kind, t, _ in cats:
            v = (at.loc[arm, t] - at.loc["A_scratch", t]) if kind == "folded" else (sm.loc[arm, t] - ref[t])
            vals.append(v); rows.append({"model": lab, "target": t, "gain": v})
        ax.scatter(np.arange(len(cats)) + dx, vals, s=26, marker=mk, facecolor=col, edgecolor=C["ink"], lw=0.5,
                   zorder=3, label=lab)
    ax.axhline(0, color=C["ink"], lw=0.8); ax.axvline(2.5, color=C["grid"], lw=0.8)
    ax.set_xticks(range(len(cats))); ax.set_xticklabels([c[2] for c in cats])
    ax.text(1, 0.62, "folded", ha="center", fontsize=7, color=C["muted"])
    ax.text(3.5, 0.62, "IDPs", ha="center", fontsize=7, color=C["muted"])
    ax.set_ylim(-0.25, 0.7); ax.set_ylabel("Gain over random-weight\nmodel (R$^2$)")
    style(ax); legend_above(ax, ncol=2, fontsize=6.5, columnspacing=0.6)
    pd.DataFrame(rows).to_csv(f"{SRC}/fig6d_folded_vs_idp.csv", index=False)

    # (e, f) where errors fall: absolute error in nu and A0 by charge fraction, viral sequences
    b = pd.read_csv(BENDER).set_index("UniProt_ID")
    rows = []
    axe, axf = fig.add_axes([0.42, 0.09, 0.125, 0.3]), fig.add_axes([0.64, 0.09, 0.125, 0.3])
    for arm, run, lab, col, mk, filled in (("F_random_shallow", CAL[1], "random weights, shallow", C["random"], "v", False),
                                           ("E_frozen_shallow", CAL[0], "IDP-ESM2-8M, shallow", C["esm2"], "o", False),
                                           ("C_frozen_deep", CAL[0], "IDP-ESM2-8M, deep", C["esm2"], "o", True),
                                           ("K_kestrel", CAL[0], "KESTREL", C["kestrel"], "X", True),
                                           ("L_geograph_deep", CAL[0], "GeoGraph-2.2M, deep", C["geograph"], "h", True)):
        p = pd.concat([pd.read_csv(f) for f in glob.glob(f"{run}/preds_{arm}_s*_ood_viruses.csv")])
        p["fcr"] = p.UniProt_ID.map(b.FCR)
        edges = np.quantile(b[b.kingdom == "Viruses"].FCR, [0, 0.25, 0.5, 0.75, 1.0])
        p["q"] = np.clip(np.searchsorted(edges, p.fcr, side="right") - 1, 0, 3)
        for ax, t_ in ((axe, "nu"), (axf, "a0")):
            m_ = (p[t_ + "_pred"] - p[t_ + "_true"]).abs().groupby(p.q).mean()
            ax.plot(range(4), m_.values, color=col, lw=1.1, ls="-" if filled else "--", marker=mk, ms=5,
                    mfc=col if filled else "white", mec=C["ink"] if filled else col, mew=0.5 if filled else 1.0,
                    label=lab)
            rows += [{"target": t_, "model": lab, "fcr_quarter": int(q_), "mean_abs_err": v_} for q_, v_ in m_.items()]
    for ax, t_ in ((axe, "nu"), (axf, "a0")):
        ax.set_xticks(range(4)); ax.set_xticklabels(["1", "2", "3", "4"])
        ax.set_xlabel("Quarter of FCR"); ax.set_ylabel("Mean abs. error in " + TL[t_])
        ax.set_ylim(0, None)
        style(ax)
    axe.legend(loc="lower left", bbox_to_anchor=(-0.3, 1.03), ncol=2, fontsize=6.3, columnspacing=0.6,
               handletextpad=0.3, borderaxespad=0)
    pd.DataFrame(rows).to_csv(f"{SRC}/fig6ef_error_by_fcr.csv", index=False)

    # (g) shared mistakes: correlation of residuals in nu between models, held-out Viruses (mean over seeds)
    ax = fig.add_axes([0.835, 0.09, 0.16, 0.3])
    res_arms = [("IDP-ESM2-8M, shallow", "E_frozen_shallow", CAL[0]), ("IDP-ESM2-8M, deep", "C_frozen_deep", CAL[0]),
                ("IDP-ESM2-150M, deep", "N_idp150_deep", CAL[0]), ("ProtT5-XL, deep", "I_prott5_deep", CAL[0]),
                ("random weights, deep", "D_frozen_random", CAL[1]), ("KESTREL", "K_kestrel", CAL[0]),
                ("SeqDance-35M, deep", "G_seqdance_deep", CAL[0]), ("GeoGraph-2.2M, deep", "L_geograph_deep", CAL[0])]
    res = {}
    for lab, arm, run in res_arms:
        p = pd.concat([pd.read_csv(f) for f in glob.glob(f"{run}/preds_{arm}_s*_ood_viruses.csv")])
        p = p.groupby("UniProt_ID")[["nu_true", "nu_pred"]].mean()
        res[lab] = p.nu_pred - p.nu_true
    cc = pd.DataFrame(res).dropna().corr()
    cm = matplotlib.colors.LinearSegmentedColormap.from_list("rc", ["#FFFFFF", "#F3CBA9", "#C0703C"])
    ax.imshow(cc.values, cmap=cm, vmin=0, vmax=1)
    for a_ in range(len(cc)):
        for b_ in range(len(cc)):
            v = cc.values[a_, b_]
            ax.text(b_, a_, f"{v:.2f}"[1:] if v < 1 else "1", ha="center", va="center", fontsize=4.8,
                    color="white" if v > 0.75 else C["ink"])
    short = ["8M s", "8M d", "150M d", "T5 d", "rand. d", "KESTREL", "SeqD. d", "GeoG. d"]
    ax.set_xticks(range(len(cc))); ax.set_xticklabels(short, rotation=90, fontsize=5.8)
    ax.set_yticks(range(len(cc))); ax.set_yticklabels(short, fontsize=5.8)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title("Correlation of errors in " + NU, fontsize=7, pad=3)
    cc.to_csv(f"{SRC}/fig6g_residual_correlation.csv")
    letter(fig, 0.0, 0.998, "a"); letter(fig, 0.3, 0.998, "b"); letter(fig, 0.625, 0.998, "c")
    letter(fig, 0.0, 0.5, "d"); letter(fig, 0.355, 0.5, "e"); letter(fig, 0.57, 0.5, "f"); letter(fig, 0.765, 0.5, "g")
    save(fig, "fig6_closing")


if __name__ == "__main__":
    import sys
    which = sys.argv[1:] or ["1", "2", "3", "4", "5", "6"]
    for w in which:
        {"1": fig1, "2": fig2, "3": fig3, "4": fig4, "5": fig5, "6": fig6}[w]()
