"""Shared figure style: thin marks, recessive axes, a fixed categorical order and one sequential hue."""

import matplotlib
import matplotlib.ticker  # noqa: F401  (exposed as plotting.matplotlib.ticker)

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

# Categorical slots, always used in this order.
CAT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
# Sequential blue ramp, light to dark.
SEQ = ["#b6d5f8", "#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96", "#0e3d7e"]
TEXT = "#191919"
TEXT2 = "#666666"
GRID = "#e5e5e5"
REFERENCE = "#191919"  # Reference lines (analytic results, experiment) are drawn in ink, not a series colour.


def setup():
    plt.rcParams.update(
        {
            "figure.dpi": 150,
            "savefig.dpi": 150,
            "savefig.bbox": "tight",
            "font.size": 9,
            "axes.edgecolor": TEXT2,
            "axes.labelcolor": TEXT,
            "axes.linewidth": 0.6,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.color": GRID,
            "grid.linewidth": 0.5,
            "xtick.color": TEXT2,
            "ytick.color": TEXT2,
            "text.color": TEXT,
            "lines.linewidth": 1.6,
            "lines.markersize": 5,
            "legend.frameon": False,
        }
    )
