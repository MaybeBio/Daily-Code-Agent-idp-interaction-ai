"""The infographic sink.

Pipeline shape (every arrow resolved by mloda, not wired here):

    gene_id
      |
      v
    ProteinSequenceFeatureGroup ....... protein_sequence, uniprot_id,
      |                                 protein_name, organism_name,
      |                                 reviewed, uniprot_features
      +--> DomainTrackFeatureGroup .... domain_track          (track, row 0)
      +--> MolPhaseFeaturesFeatureGroup idr_profile (MobiDB consensus),
      |                                 idr_profile_iupred,   (row 1)
      |                                 ncpr_profile,         (row 4)
      |                                 fcr_profile,          (row 5)
      |                                 entropy_profile,      (row 7)
      |                                 plddt_folded_regions, seg_regions,
      |                                 phase_separation_curated
      +--> PScoreFeatureGroup ......... pipi_profile, pipi_edge_mask,
      |                                 pscore_whole           (row 3)
      +--> PlaacFeatureGroup .......... pld_profile            (row 2)
      +--> InteractionsFeatureGroup ... hydrophobicity_profile (row 6)
      +--> ChargePatternFeatureGroup .. kappa_score, omega_score,
      |                                 fcr_score, phase_plot_region (header)
      v
    InfographicFeatureGroup ........... protein_profile_infographic (PNG)

build_figure() is pure (returns a Figure, touches no disk) so tests can
assert on the layout; calculate_feature() saves it.
"""

import re

import matplotlib
import pandas as pd
from mloda.provider import FeatureGroup

matplotlib.use("Agg")  # headless: no display on this machine
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402

from ._output import output_path  # noqa: E402
from .interactions import HYDRO_WINDOW  # noqa: E402
from .molphase_features import ENTROPY_WINDOW, NCPR_WINDOW  # noqa: E402

PIPI_COLOR = "cornflowerblue"
SEG_COLOR = "seagreen"        # entropy curve and its SEG marks

# Order: disorder sets the frame, then the two published phase-separation
# predictors (the drivers), then the charge pair NCPR/FCR read together,
# then hydropathy, then complexity.
TRACE_ROWS = [
    ("idr_profile", "Disorder", "firebrick"),
    ("pld_profile", "PLD\n(PLAAC)", "darkorange"),
    ("pipi_profile", "Pi-Pi\n(PScore)", PIPI_COLOR),
    ("ncpr_profile", f"NCPR\n(w={NCPR_WINDOW})", None),
    ("fcr_profile", f"FCR\n(w={NCPR_WINDOW})", None),
    # Three lines, not two: rotated, "(Kyte-Doolittle, w=21)" on one line is
    # taller than the panel and ran into the label of the row below.
    ("hydrophobicity_profile",
     f"Hydropathy\n(Kyte-Doolittle)\nw={HYDRO_WINDOW}", None),
    ("entropy_profile", f"Entropy\n(Shannon, w={ENTROPY_WINDOW})", SEG_COLOR),
]

# Row index of a profile on the figure (0 is the feature track).
ROW_INDEX = {name: i + 1 for i, (name, _, _) in enumerate(TRACE_ROWS)}

# Diverging bar palettes. Hydropathy deliberately does NOT reuse NCPR's
# blue/red: same colors would imply the same meaning. Oil-vs-water instead.
HYDRO_COLORS = ("darkgoldenrod", "darkcyan")   # hydrophobic, hydrophilic
NCPR_COLORS = ("royalblue", "indianred")       # basic (+), acidic (-)

# FCR counts both signs, so it is never negative and gets a single color:
# purple, i.e. NCPR's blue and red combined. Same mnemonic as the maths.
FCR_COLOR = "rebeccapurple"

# Das & Pappu's region boundaries are FCR isolines, which is what the old
# scatter panel's diagonals were. Drawn here as horizontal thresholds so the
# classification survives per-residue instead of as one whole-protein dot.
FCR_THRESHOLDS = (0.25, 0.35)

# Feature-track lanes: (UniProt feature type, color, y-offset)
LANES = [
    ("Domain", "steelblue"),
    ("Zinc finger", "darkslateblue"),
    ("Region", "darkgoldenrod"),
    ("Compositional bias", "olivedrab"),
]

FOLDED_TYPES = ("Domain", "Zinc finger")

# Background washes carried through every trace row so peaks read as in or out
# of a region. Both were competing with foreground data: the domain wash was
# steelblue, so NCPR's royalblue "basic" bars sat inside a blue field, and the
# two washes were separated only by lightness (steelblue vs gray). Now they
# differ by temperature (cool gray vs warm tan) and neither is a hue any
# profile uses.
DOMAIN_SHADE = ("slategray", 0.10)
# pLDDT is drawn as a rule along the top edge, not a second full-height wash.
# High-pLDDT regions largely coincide with the curated domains, so two
# overlapping washes mixed into a third color that matched neither key.
PLDDT_COLOR = "peru"
PLDDT_RULE_HEIGHT = 0.035   # fraction of the panel height

# SEG regions are reference marks, not a background: as full-height green
# spans under a green curve they read as a gradient and stole the curve's
# contrast in exactly the stretches worth comparing. Drawn as a band on the
# axis floor instead.
SEG_BAND_HEIGHT = 0.06   # fraction of the panel height

# Type scale. The floor used to be 6pt on an 11x14 canvas: legible in print at
# full size, sub-pixel at the fit-to-window zoom the PNG is actually read at.
TRACK_LABEL_SIZE = 7     # white-on-color inside bars, the hardest text here
ANNOTATION_SIZE = 7      # inline sign keys, threshold notes, legend
ABSENCE_SIZE = 9         # "PScore unavailable ..." must not be missable
TICK_SIZE = 8
AXIS_LABEL_SIZE = 9
HEADER_SIZE = 10
CAPTION_SIZE = 7

# Below this many characters an abbreviation carries no information ("B…"),
# so the bar is left unlabelled and its color/lane still identify it.
MIN_TRACK_LABEL_CHARS = 3

# Short forms for the header line; the scatter panel that spelled these out
# in full was replaced by the per-residue FCR panel.
DAS_PAPPU_REGIONS = {
    1: "weak polyampholyte, globule/tadpole",
    2: "boundary",
    3: "strong polyampholyte, coil/hairpin",
    4: "acidic strong polyelectrolyte, swollen coil",
    5: "basic strong polyelectrolyte, swollen coil",
}


class ProfileLengthError(ValueError):
    """A per-residue profile does not match the sequence length."""


def _validate_profiles(row, sequence):
    """Every present per-residue profile must be exactly len(sequence).

    A mismatch used to surface as matplotlib's "x and y must have same
    first dimension" deep inside the plot call; this names the offender.
    """
    n = len(sequence)
    checked = [name for name, _, _ in TRACE_ROWS] + [
        "idr_profile_iupred", "pipi_edge_mask"
    ]
    for name in checked:
        profile = row.get(name)
        if profile is None:
            continue
        if len(profile) != n:
            raise ProfileLengthError(
                f"{name} has {len(profile)} values but the sequence has {n} "
                f"residues ({row.get('uniprot_id')})."
            )


def _display_name(row):
    """What to call this protein in the title.

    A --uniprot run has no gene symbol, so main.py synthesises the gene_id
    "Protein_P35637" to name the output file. That is a filename, and putting
    it in the headline both looked like a machine artifact and repeated the
    accession already on the line below. Prefer the real protein name.
    """
    gene_id = str(row.get("gene_id") or "")
    if gene_id and not gene_id.startswith("Protein_"):
        return gene_id
    return row.get("protein_name") or gene_id or "?"


def _header_text(row):
    curated = row.get("phase_separation_curated")

    def num(value, fmt="{:.3f}"):
        return "undefined" if value is None else fmt.format(value)

    review = "reviewed (Swiss-Prot)" if row.get("reviewed") else "unreviewed (TrEMBL)"
    # The title already carries whichever of gene symbol / protein name we
    # have; repeating it here cost a line and read as a stutter.
    parts = [
        row.get("uniprot_id", "?"), row.get("organism_name", "?"), review,
        f"{len(row['protein_sequence'])} aa",
    ]
    name = row.get("protein_name")
    if name and name != _display_name(row):
        parts.insert(0, name)
    line1 = "  |  ".join(parts)

    region = row.get("phase_plot_region")
    region_text = (
        f"Das-Pappu region {region} ({DAS_PAPPU_REGIONS.get(region, '?')})"
        if region is not None else "Das-Pappu region undefined"
    )
    line2 = (
        f"kappa {num(row.get('kappa_score'))}   "
        f"omega {num(row.get('omega_score'))}   "
        f"FCR {num(row.get('fcr_score'))}   {region_text}"
    )
    line3 = (
        f"PScore (whole protein) {num(row.get('pscore_whole'), '{:.2f}')}   "
        f"curated phase separation: "
        f"{', '.join(curated) if curated else 'not curated'}"
    )
    return line1, line2, line3


def _text_data_width(ax, text, fontsize):
    """Width of `text` in residues, measured on the real renderer.

    The predecessor guessed with a hardcoded 1.8 residues per character. That
    is pure axes geometry, so it is only right at one sequence length: it was
    calibrated near 430 aa, overflowed by 1.2x at FUS's 526 (adjacent
    C-terminal labels overprinted into an unreadable smear) and by 4.3x at
    BRCA1's 1863, while over-truncating short proteins. It also ignored the
    string: at 6pt the axes fit ~240 characters of "Basic and acidic residues"
    but only ~150 of "RRM", because uppercase glyphs are far wider. Measuring
    removes both errors and needs no constant.
    """
    artist = ax.text(0, 0, text, fontsize=fontsize)
    box = artist.get_window_extent(renderer=ax.figure.canvas.get_renderer())
    artist.remove()
    to_data = ax.transData.inverted().transform
    return to_data((box.x1, 0))[0] - to_data((box.x0, 0))[0]


def _fit_label(ax, label, width, fontsize=None):
    """Longest prefix of `label` that fits inside a `width`-residue bar.

    Returns "" when even a single character plus the ellipsis would spill,
    which is the honest outcome for a 3-residue compositional-bias span: no
    label at all beats a label bleeding over its neighbours.
    """
    fontsize = TRACK_LABEL_SIZE if fontsize is None else fontsize
    if _text_data_width(ax, label, fontsize) <= width:
        return label
    # Binary search the prefix length; the ellipsis rides along so the
    # measurement covers what is actually drawn.
    low, high = 0, len(label)
    while low < high:
        mid = (low + high + 1) // 2
        if _text_data_width(ax, label[:mid] + "…", fontsize) <= width:
            low = mid
        else:
            high = mid - 1
    return label[:low] + "…" if low >= MIN_TRACK_LABEL_CHARS else ""


def _residue_span(start, end):
    """(left edge, width) of residues start..end (1-based, inclusive).

    Bars are centred on their residue, so residue i occupies [i-0.5, i+0.5].
    Every span on the figure goes through this so a domain edge lines up with
    the bar of the residue it starts on, not half a residue to its right.
    """
    return start - 0.5, end - start + 1


def _draw_track(ax, track, n_residues):
    ax.set_xlim(0.5, n_residues + 0.5)
    # Inverted so LANES reads top-to-bottom as written. Matplotlib puts index
    # 0 at the bottom, which buried Domain (the structural anchor a reader
    # orients by) under three softer annotation lanes.
    ax.set_ylim(len(LANES), 0)
    ax.set_yticks([i + 0.5 for i in range(len(LANES))])
    ax.set_yticklabels([label for label, _ in LANES], fontsize=TICK_SIZE)
    ax.tick_params(axis="y", length=0)
    # The residue labels belong to the trace rows below; leaving the ticks
    # drew five orphan stubs under the track.
    ax.tick_params(axis="x", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)

    if not track:
        ax.text(0.5, 0.5, "no curated UniProt features", ha="center",
                va="center", transform=ax.transAxes, fontsize=ANNOTATION_SIZE,
                color="gray")
        return

    lane_index = {label: i for i, (label, _) in enumerate(LANES)}
    for span in track:
        i = lane_index.get(span["type"])
        if i is None:
            continue
        color = dict(LANES)[span["type"]]
        left, width = _residue_span(span["start"], span["end"])
        ax.broken_barh([(left, width)], (i + 0.15, 0.7),
                       facecolors=color, alpha=0.75)
        label = _fit_label(ax, span["description"] or span["type"], width)
        if label:
            ax.text(left + width / 2, i + 0.5, label,
                    ha="center", va="center", fontsize=TRACK_LABEL_SIZE,
                    color="white", clip_on=True)


def _mask_spans(mask):
    """Contiguous [start, end] residue runs where `mask` is true (1-based)."""
    spans, start = [], None
    for i, flagged in enumerate(mask, start=1):
        if flagged and start is None:
            start = i
        elif not flagged and start is not None:
            spans.append((start, i - 1))
            start = None
    if start is not None:
        spans.append((start, len(mask)))
    return spans


def _shade_folded(ax, track):
    """Shade folded domains through a trace row, so peaks read as in/out."""
    domain_color, domain_alpha = DOMAIN_SHADE
    for span in track or []:
        if span["type"] in FOLDED_TYPES:
            left, width = _residue_span(span["start"], span["end"])
            ax.axvspan(left, left + width, color=domain_color,
                       alpha=domain_alpha, linewidth=0)


def _rule_plddt(ax, plddt_regions):
    """Mark high-pLDDT regions as a rule along the panel's top edge.

    Called after the panel sets its y-limits, because the rule is positioned
    as a fraction of the final height.
    """
    low, high = ax.get_ylim()
    span = high - low
    for start, end in plddt_regions or []:
        ax.broken_barh(
            [_residue_span(start, end)],
            (high - span * PLDDT_RULE_HEIGHT, span * PLDDT_RULE_HEIGHT),
            facecolors=PLDDT_COLOR, alpha=0.6, linewidth=0,
        )


def _draw_disorder(ax, x, consensus, iupred):
    """MobiDB-lite consensus and IUPred3-long, whichever are available.

    Either source can be down on its own. Each absence is stated on the panel
    and the surviving curve is still drawn: the panel used to print "IUPred3
    shown alone" when MobiDB was down and then draw nothing at all.
    """
    if consensus is None and iupred is None:
        ax.text(0.5, 0.5, "Both disorder sources unavailable", ha="center",
                va="center", transform=ax.transAxes, fontsize=ABSENCE_SIZE,
                color="firebrick")
        return
    if consensus is not None:
        ax.plot(x, consensus, color="firebrick", linewidth=1.2,
                label="MobiDB-lite consensus")
    if iupred is not None:
        ax.plot(x, iupred, color="black", linestyle="--", linewidth=0.9,
                label="IUPred3 long")
    if consensus is not None and iupred is not None:
        ax.fill_between(x, consensus, iupred, color="firebrick", alpha=0.15,
                        linewidth=0)

    missing = ("MobiDB consensus unavailable (IUPred3 shown alone)"
               if consensus is None else
               "IUPred3 unavailable" if iupred is None else None)
    if missing:
        ax.text(0.99, 0.05, missing, ha="right", va="bottom",
                transform=ax.transAxes, fontsize=ANNOTATION_SIZE,
                color="firebrick")

    ax.axhline(0.5, color="gray", linestyle="--", linewidth=0.5)
    ax.set_ylim(-0.05, 1.05)
    # Above the axes: the curves themselves live in the top-right corner for
    # disordered proteins, which is most of them here.
    ax.legend(fontsize=ANNOTATION_SIZE, ncol=2, frameon=False,
              loc="lower right", bbox_to_anchor=(1.0, 1.0))


def _signed_bars(ax, x, profile, positive_color, negative_color):
    """Diverging bars for a signed quantity, colored by sign.

    A line would hide the zero crossing, which is the whole point for both
    hydropathy and net charge: which stretches are above it and which below.
    """
    ax.bar(x, profile, width=1.0,
           color=[positive_color if v > 0 else negative_color for v in profile])
    ax.axhline(0, color="gray", linewidth=0.5)


def _sign_key(ax, positive_label, negative_label, positive_color, negative_color):
    """Tiny inline key so each bar panel says what its two directions mean."""
    ax.text(0.005, 0.94, f"▲ {positive_label}", transform=ax.transAxes,
            fontsize=ANNOTATION_SIZE, color=positive_color, va="top", ha="left")
    ax.text(0.005, 0.06, f"▼ {negative_label}", transform=ax.transAxes,
            fontsize=ANNOTATION_SIZE, color=negative_color, va="bottom",
            ha="left")


def _pad_around_zero(ax, profile):
    """Y-limits that always leave the zero line visible with room either side.

    Kyte-Doolittle on a disordered protein is almost entirely negative, so the
    data range alone pinned zero to the very top of the panel: the reference
    line the diverging bars are read against became the ceiling, and the panel
    read as one solid block rather than as deviation from a baseline.
    """
    low, high = min(min(profile), 0.0), max(max(profile), 0.0)
    pad = (high - low) * 0.12 or 1.0
    ax.set_ylim(low - pad, high + pad)


def build_figure(row):
    """Build the infographic for one row. Pure: no disk, no pyplot state."""
    sequence = row["protein_sequence"]
    _validate_profiles(row, sequence)

    n = len(sequence)
    x = range(1, n + 1)
    track = row.get("domain_track")
    plddt = row.get("plddt_folded_regions")

    # One track plus N shared-x trace rows. Everything on the figure now
    # shares the residue axis; the whole-protein scatter panel was replaced
    # by the per-residue FCR row.
    # 12.5 rather than 14 inches: the type scale went up and the canvas came
    # in, so the smallest text is a larger fraction of the figure and survives
    # the fit-to-window zoom a 2200px-wide PNG is actually read at.
    fig = plt.figure(figsize=(11, 12.5))
    grid = GridSpec(
        1 + len(TRACE_ROWS), 1, figure=fig,
        height_ratios=[0.9] + [1.0] * len(TRACE_ROWS),
        # bottom leaves room for the four caption lines below the x-axis label.
        hspace=0.35, left=0.12, right=0.96, top=0.895, bottom=0.125,
    )

    line1, line2, line3 = _header_text(row)
    fig.suptitle(
        f"Phase-separation profile: {_display_name(row)}\n"
        f"{line1}\n{line2}\n{line3}",
        fontsize=HEADER_SIZE, y=0.985,
    )

    track_ax = fig.add_subplot(grid[0])
    _draw_track(track_ax, track, n)
    # labelbottom, NOT set_xticklabels([]): with sharex the formatter is
    # shared, so blanking labels here would blank the residue axis on every
    # row below.
    track_ax.tick_params(labelbottom=False)

    axes = []
    for i, (name, label, color) in enumerate(TRACE_ROWS):
        ax = fig.add_subplot(grid[i + 1], sharex=track_ax)
        axes.append(ax)
        profile = row.get(name)
        _shade_folded(ax, track)
        ax.set_ylabel(label, fontsize=AXIS_LABEL_SIZE)
        ax.tick_params(labelsize=TICK_SIZE)
        if i < len(TRACE_ROWS) - 1:
            ax.tick_params(labelbottom=False)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)

        # The disorder panel has two sources and draws whichever survived, so
        # it handles its own absences.
        if profile is None and name != "idr_profile":
            ax.text(0.5, 0.5, _absence_reason(name, row), ha="center",
                    va="center", transform=ax.transAxes, fontsize=ABSENCE_SIZE,
                    color="firebrick")
            continue

        if name == "idr_profile":
            _draw_disorder(ax, x, profile, row.get("idr_profile_iupred"))

        elif name == "pipi_profile":
            mask = row.get("pipi_edge_mask") or [False] * n
            # The edges carry PScore's constant filler, not a measurement. A
            # faint line still read as "the curve went flat"; a hatched span
            # with no curve reads as "nothing was measured here", which is
            # what is true.
            interior = [v if not m else None for v, m in zip(profile, mask)]
            ax.plot(x, interior, color=PIPI_COLOR, linewidth=1.2)
            for start, end in _mask_spans(mask):
                left, width = _residue_span(start, end)
                ax.axvspan(left, left + width, facecolor="none",
                           edgecolor="lightgray",
                           hatch="///", linewidth=0, zorder=0)
            # The per-residue curve is the authors' unvalidated extrapolation;
            # the whole-protein score is what they did validate. Drawing it
            # here gives the panel the reference line every other row has, and
            # anchors the untrusted curve to the trusted number.
            whole = row.get("pscore_whole")
            measured = [v for v in interior if v is not None]
            if whole is not None and measured:
                # Headroom so the reference line sits inside the panel rather
                # than becoming its ceiling, the same failure _pad_around_zero
                # fixes for the signed panels.
                low = min(min(measured), whole)
                high = max(max(measured), whole)
                pad = (high - low) * 0.12 or 1.0
                ax.set_ylim(low - pad, high + pad)
            if whole is not None:
                ax.axhline(whole, color="dimgray", linestyle="--", linewidth=0.8)
                # Below the line, not on it: at 0.94 the text sat exactly under
                # the reference line and was struck through by it. Inside the
                # axes, not off the right edge, where it was clipped away.
                # Above the axes, like the disorder legend. Inside, it ran
                # over the hatched filler and was crossed by the curve
                # wherever the per-residue score peaks near the whole score.
                ax.text(
                    1.0, 1.02,
                    f"- - whole-protein PScore {whole:.2f} (validated); "
                    f"the curve is the authors' per-residue extrapolation",
                    transform=ax.transAxes, fontsize=ANNOTATION_SIZE,
                    color="dimgray", va="bottom", ha="right",
                )

        elif name == "pld_profile":
            ax.plot(x, profile, color="darkorange", linewidth=1.2)
            ax.axhline(0.5, color="gray", linestyle="--", linewidth=0.5)
            ax.set_ylim(-0.05, 1.05)

        elif name == "hydrophobicity_profile":
            _signed_bars(ax, x, profile, *HYDRO_COLORS)
            _pad_around_zero(ax, profile)
            _sign_key(ax, "hydrophobic", "hydrophilic", *HYDRO_COLORS)

        elif name == "ncpr_profile":
            _signed_bars(ax, x, profile, *NCPR_COLORS)
            _pad_around_zero(ax, profile)
            _sign_key(ax, "basic (+)", "acidic (−)", *NCPR_COLORS)

        elif name == "fcr_profile":
            # Always >= 0, so a single color rather than a diverging pair.
            ax.bar(x, profile, width=1.0, color=FCR_COLOR)
            ax.set_ylim(0, max(max(profile), FCR_THRESHOLDS[-1]) * 1.1)
            # These two carry the region classification the removed scatter
            # used to show, so they have to survive a glance: dashed and
            # darker, not the faint dotted lines they were.
            for threshold in FCR_THRESHOLDS:
                ax.axhline(threshold, color="dimgray", linestyle="--",
                           linewidth=0.8)
                ax.annotate(f"{threshold}", xy=(1.0, threshold),
                            xycoords=("axes fraction", "data"),
                            xytext=(3, 0), textcoords="offset points",
                            fontsize=ANNOTATION_SIZE, color="dimgray",
                            va="center", ha="left")
            ax.text(0.005, 0.94, "Das-Pappu thresholds",
                    transform=ax.transAxes, fontsize=ANNOTATION_SIZE,
                    color="dimgray", va="top", ha="left")

        elif name == "entropy_profile":
            ax.plot(x, profile, color=SEG_COLOR, linewidth=1.2)
            # Marks on the axis floor, not full-height spans: green-on-green
            # washes cost the curve its contrast exactly where SEG says to
            # look. Nothing is drawn if MobiDB curated no SEG regions.
            seg = row.get("seg_regions") or []
            if seg:
                low, high = min(profile), max(profile)
                pad = (high - low) * 0.12 or 0.1
                ax.set_ylim(low - pad, high + pad)
                floor = low - pad
                height = (high + pad - floor) * SEG_BAND_HEIGHT
                for start, end in seg:
                    ax.broken_barh([_residue_span(start, end)], (floor, height),
                                   facecolors=SEG_COLOR, alpha=0.55,
                                   linewidth=0)
                ax.text(0.005, 0.94, "▄ curated SEG low-complexity",
                        transform=ax.transAxes, fontsize=ANNOTATION_SIZE,
                        color=SEG_COLOR, va="top", ha="left")

        else:
            ax.plot(x, profile, color=color, linewidth=1.2)

        # After the panel has settled its y-limits: the rule hangs off the top.
        _rule_plddt(ax, plddt)

    axes[-1].set_xlabel("Residue position", fontsize=AXIS_LABEL_SIZE)

    # Four short lines, each set well inside the plot width. The predecessor
    # ran one paragraph edge to edge at 6pt, a measure nobody reads.
    caption = "\n".join((
        "NCPR is net charge (cancels); FCR is total charge (never cancels), so "
        "a stretch with NCPR near zero is uncharged only if FCR is low too.",

        "Gray shading marks UniProt folded domains; the rule along each panel's "
        "top edge marks AlphaFold high-pLDDT; the band on the entropy floor is curated SEG.",

        f"Windows truncate at the termini, never zero-pad: NCPR w={NCPR_WINDOW} "
        f"(Das-Pappu convention; even, so 4 before / 5 after), hydropathy "
        f"w={HYDRO_WINDOW}, entropy w={ENTROPY_WINDOW}.",

        "Hatched ends of the Pi-Pi panel are where PScore emits constant filler "
        "rather than a measurement.",
    ))
    fig.text(0.5, 0.012, caption, ha="center", va="bottom",
             fontsize=CAPTION_SIZE, color="dimgray", linespacing=1.6)

    return fig


def _absence_reason(name, row):
    if name == "pipi_profile":
        return "PScore unavailable for this sequence"
    if name == "pld_profile":
        return "PLAAC unavailable for this sequence"
    if name == "hydrophobicity_profile":
        return ("Kyte-Doolittle undefined: sequence contains non-standard "
                "residues")
    return f"{name} unavailable"


class InfographicFeatureGroup(FeatureGroup):
    """
    Renders the phase-separation infographic: a curated feature track and
    seven per-residue rows on one shared residue axis.
    """

    @classmethod
    def match_feature_group_criteria(cls, feature_name: str, *args, **kwargs) -> bool:
        return feature_name == "protein_profile_infographic"

    def input_features(self, options, feature_name):
        from mloda.user import Feature
        return {
            Feature(name="gene_id"),
            Feature(name="protein_sequence"),
            Feature(name="protein_name"),
            Feature(name="organism_name"),
            Feature(name="reviewed"),
            Feature(name="uniprot_id"),
            Feature(name="domain_track"),
            Feature(name="idr_profile"),
            Feature(name="idr_profile_iupred"),
            Feature(name="pipi_profile"),
            Feature(name="pipi_edge_mask"),
            Feature(name="pscore_whole"),
            Feature(name="pld_profile"),
            Feature(name="ncpr_profile"),
            Feature(name="fcr_profile"),
            Feature(name="hydrophobicity_profile"),
            Feature(name="entropy_profile"),
            Feature(name="seg_regions"),
            Feature(name="plddt_folded_regions"),
            Feature(name="phase_separation_curated"),
            Feature(name="kappa_score"),
            Feature(name="omega_score"),
            Feature(name="fcr_score"),
            Feature(name="phase_plot_region"),
        }

    @classmethod
    def calculate_feature(cls, data: pd.DataFrame, features: list) -> pd.DataFrame:
        results = []

        for _, row in data.iterrows():
            fig = build_figure(row)
            # gene_id can be user input; keep the filename filesystem-safe.
            safe_id = re.sub(r"[^A-Za-z0-9._-]", "_", str(row["gene_id"]))
            path = output_path(f"{safe_id}_molphase_profile.png")
            fig.savefig(path, dpi=200)
            plt.close(fig)
            results.append(str(path))

        return pd.Series(results, index=data.index)
