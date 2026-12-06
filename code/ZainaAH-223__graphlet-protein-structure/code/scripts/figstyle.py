"""Shared journal-style look for every figure (report, extension and slides).

White background, thin black axes with outward ticks, a plain sans-serif font (Arial or
Helvetica, else Liberation Sans), panel letters, no decoration. Colours: the main method
(normalised ordered graphlets) in blue, raw ordered graphlets in light blue, other feature
sets in greys; each feature set keeps its colour in every figure.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
from matplotlib.transforms import blended_transform_factory

BLUE, LIGHTBLUE = "#3b6fb6", "#9ecae1"
BLACK, DARKGREY, GREY, MIDGREY, LIGHTGREY = "#000000", "#4d4d4d", "#7f7f7f", "#a6a6a6", "#d0d0d0"

SET_COLOR = {"Existing-all": LIGHTGREY, "Graphlet-3-4": MIDGREY, "NormGraphlet-3-4": DARKGREY,
             "OrderedGraphlet-3-4": LIGHTBLUE, "NormOrderedGraphlet-3-4": BLUE, "TM-align": GREY}
SET_LABEL = {"Existing-all": "Network\nstatistics", "Graphlet-3-4": "Graphlets",
             "NormGraphlet-3-4": "Graphlets\n(norm.)", "OrderedGraphlet-3-4": "Ordered\ngraphlets",
             "NormOrderedGraphlet-3-4": "Ordered\ngraphlets\n(norm.)", "TM-align": "TM-align"}
FEATURE_SETS = ["Existing-all", "Graphlet-3-4", "NormGraphlet-3-4", "OrderedGraphlet-3-4",
                "NormOrderedGraphlet-3-4"]
LEVEL_TITLE = {"class": "Same CATH class", "fold": "Same CATH topology",
               "fold_nohomology": "Same topology,\ndifferent superfamily"}


def setup(font_size=10):
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": font_size, "axes.titlesize": font_size + 1, "axes.labelsize": font_size,
        "xtick.labelsize": font_size - 1, "ytick.labelsize": font_size - 1,
        "legend.fontsize": font_size - 1, "legend.frameon": False,
        "axes.linewidth": 0.8, "axes.edgecolor": BLACK, "axes.labelcolor": BLACK,
        "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False,
        "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.width": 0.8, "ytick.major.width": 0.8,
        "xtick.major.size": 3.5, "ytick.major.size": 3.5,
        "lines.linewidth": 1.4, "lines.markersize": 4.5,
        "errorbar.capsize": 3, "figure.facecolor": "white", "savefig.facecolor": "white",
        "savefig.dpi": 300, "savefig.bbox": "tight", "savefig.pad_inches": 0.08})


def letter(ax, text, x=-0.16, y=1.06):
    ax.text(x, y, text, transform=ax.transAxes, fontsize=plt.rcParams["font.size"] + 3,
            fontweight="bold", va="bottom", ha="left")


RANDOM_STYLE = {"color": BLACK, "linestyle": (0, (3, 3)), "linewidth": 0.7}


def random_line(ax, y, label=None):
    """Dashed line at the random baseline (explained in the legend; optional text label)."""
    ax.axhline(y, zorder=0, **RANDOM_STYLE)
    if label:
        ax.text(1.01, y, label, transform=blended_transform_factory(ax.transAxes, ax.transData),
                ha="left", va="center", fontsize=plt.rcParams["font.size"] - 2, clip_on=False)


def random_handle(label="random (fraction of positive pairs)"):
    return Line2D([], [], label=label, **RANDOM_STYLE)


def set_handles(names):
    return [Patch(facecolor=SET_COLOR[n], edgecolor=BLACK, linewidth=0.6,
                  label=SET_LABEL[n].replace("\n", " ")) for n in names]


def bottom_legend(fig, handles, ncol=None, y=-0.02):
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, y),
               ncol=ncol or len(handles), frameon=False, handlelength=1.6, columnspacing=1.4)


def bars(ax, values, colors, labels=None, lo=None, hi=None, width=0.62):
    """Bars with optional CIs; labels=None leaves the x axis bare (use a legend instead)."""
    err = None if lo is None else [[v - l for v, l in zip(values, lo)],
                                   [h - v for v, h in zip(values, hi)]]
    ax.bar(range(len(values)), values, width=width, color=colors, edgecolor=BLACK,
           linewidth=0.6, yerr=err, error_kw={"elinewidth": 0.8, "capthick": 0.8})
    if labels is None:
        ax.set_xticks([])
    else:
        ax.set_xticks(range(len(values)), labels)
    ax.set_xlim(-0.6, len(values) - 0.4)
    ax.yaxis.set_major_locator(MaxNLocator(5))


def save(fig, path):
    fig.savefig(path)
    plt.close(fig)
