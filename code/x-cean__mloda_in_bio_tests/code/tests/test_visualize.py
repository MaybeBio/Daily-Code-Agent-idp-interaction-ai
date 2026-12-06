"""The figure: profile-length validation (9A) and the absence annotations
that replace the old fabricated curve."""

import matplotlib.pyplot as plt
import pytest

from bio_plugins.visualize import (
    ROW_INDEX,
    ProfileLengthError,
    build_figure,
)

N = 40
SEQ = "MASNDYTQQATQSYGAYPTQPGQGYSQQSSQPYGQQSYSG"[:N]


def _row(**overrides):
    row = {
        "gene_id": "FUS",
        "protein_sequence": SEQ,
        "protein_name": "RNA-binding protein FUS",
        "organism_name": "Homo sapiens",
        "reviewed": True,
        "uniprot_id": "P35637",
        "domain_track": [
            {"type": "Domain", "start": 10, "end": 25, "description": "RRM"},
            {"type": "Region", "start": 1, "end": 9, "description": "Disordered"},
        ],
        "idr_profile": [0.8] * N,
        "idr_profile_iupred": [0.6] * N,
        "pipi_profile": [3.7] * N,
        "pipi_edge_mask": [True] * 5 + [False] * (N - 10) + [True] * 5,
        "pscore_whole": 13.96,
        "pld_profile": [0.9] * N,
        "ncpr_profile": [0.1] * N,
        "fcr_profile": [0.3] * N,
        "hydrophobicity_profile": [-1.0] * N,
        "entropy_profile": [0.7] * N,
        "seg_regions": [[2, 8]],
        "plddt_folded_regions": [[12, 24]],
        "phase_separation_curated": ["phasepro"],
        "kappa_score": 0.1436,
        "omega_score": 0.3999,
        "fcr_score": 0.1673,
        "phase_plot_region": 1,
    }
    row.update(overrides)
    return row


def _close(fig):
    plt.close(fig)


def _panel(fig, profile_name):
    """Axes for a profile, looked up by name so a reorder cannot silently
    point a test at the wrong panel."""
    return fig.axes[ROW_INDEX[profile_name]]


def test_builds_track_and_seven_shared_x_rows():
    """The whole-protein scatter was replaced by the per-residue FCR row, so
    every axes on the figure now shares the residue axis."""
    from bio_plugins.visualize import TRACE_ROWS
    fig = build_figure(_row())
    assert len(fig.axes) == 1 + len(TRACE_ROWS) == 8
    track = fig.axes[0]
    for ax in fig.axes[1:]:
        assert ax.get_shared_x_axes().joined(ax, track)
    _close(fig)


def test_residue_axis_keeps_its_tick_labels():
    """Regression: blanking the track's labels used to blank every shared row,
    leaving the figure with no residue numbers anywhere."""
    fig = build_figure(_row())
    fig.canvas.draw()  # tick labels are not populated until a draw
    bottom_row = fig.axes[-1]  # last trace row
    assert bottom_row.get_xlabel() == "Residue position"
    labels = bottom_row.get_xticklabels()
    assert labels and labels[0].get_visible()
    assert any(t.get_text() for t in labels)
    # ...and the track above it stays unlabelled.
    assert not any(t.get_visible() and t.get_text()
                   for t in fig.axes[0].get_xticklabels())
    _close(fig)


def _row_n(n, **overrides):
    """A row for an n-residue protein; every per-residue profile follows n."""
    row = _row(
        protein_sequence=(SEQ * (n // N + 1))[:n],
        pipi_edge_mask=[True] * 5 + [False] * (n - 10) + [True] * 5,
        **{name: [value] * n for name, value in (
            ("idr_profile", 0.8), ("idr_profile_iupred", 0.6),
            ("pipi_profile", 3.7), ("pld_profile", 0.9),
            ("ncpr_profile", 0.1), ("fcr_profile", 0.3),
            ("hydrophobicity_profile", -1.0), ("entropy_profile", 0.7),
        )},
    )
    row.update(overrides)
    return row


def test_track_labels_never_overflow_their_bar():
    """Regression: label width is axes geometry, so a hardcoded
    residues-per-character constant is only right at one sequence length. The
    old 1.8 overflowed by 1.2x at FUS's 526 aa and 4.3x at BRCA1's 1863, and
    over-truncated short proteins. Check three lengths so neither failure mode
    can come back."""
    from bio_plugins.visualize import TRACK_LABEL_SIZE, _text_data_width
    for n in (40, 526, 1863):
        end = 10 + n // 8
        fig = build_figure(_row_n(n, domain_track=[
            {"type": "Domain", "start": 10, "end": end,
             "description": "A very long domain description"},
        ]))
        fig.canvas.draw()
        track = fig.axes[0]
        width = end - 10 + 1
        drawn = [t.get_text() for t in track.texts if t.get_text()]
        assert drawn, f"n={n}: the bar lost its label entirely"
        measured = _text_data_width(track, drawn[0], TRACK_LABEL_SIZE)
        assert measured <= width, (
            f"n={n}: label {drawn[0]!r} is {measured:.1f} residues wide "
            f"but its bar is only {width}"
        )
        _close(fig)


def test_track_label_keeps_full_text_when_it_fits():
    """A label that fits is drawn whole, not abbreviated on principle."""
    fig = build_figure(_row(domain_track=[
        {"type": "Domain", "start": 10, "end": 14, "description": "RRM"},
    ]))
    assert "RRM" in [t.get_text() for t in fig.axes[0].texts]
    _close(fig)


def test_short_protein_is_not_over_truncated():
    """The other half of the same bug. At n=40 a 5-residue bar spans an eighth
    of the axes, which holds ~27 characters; `int(5 / 1.8)` allowed 2."""
    fig = build_figure(_row(domain_track=[
        {"type": "Domain", "start": 10, "end": 14,
         "description": "A very long domain description"},
    ]))
    drawn = [t.get_text() for t in fig.axes[0].texts if t.get_text()]
    assert drawn and len(drawn[0]) > 20, drawn
    _close(fig)


def test_tiny_span_is_left_unlabelled_rather_than_smeared():
    """One residue of a 526-aa protein holds under half a character, so the
    honest output is no label; the lane and color still identify the span."""
    fig = build_figure(_row_n(526, domain_track=[
        {"type": "Domain", "start": 10, "end": 10, "description": "RRM"},
    ]))
    assert not [t.get_text() for t in fig.axes[0].texts if t.get_text()]
    _close(fig)


def test_length_mismatch_names_the_offender():
    with pytest.raises(ProfileLengthError, match="ncpr_profile has 5 values"):
        build_figure(_row(ncpr_profile=[0.1] * 5))


def test_missing_iupred_is_annotated_not_faked():
    fig = build_figure(_row(idr_profile_iupred=None))
    texts = [t.get_text() for ax in fig.axes for t in ax.texts]
    assert "IUPred3 unavailable" in texts
    _close(fig)


def test_missing_consensus_states_the_reason():
    fig = build_figure(_row(idr_profile=None))
    texts = " ".join(t.get_text() for ax in fig.axes for t in ax.texts)
    assert "MobiDB consensus unavailable" in texts
    _close(fig)


def test_missing_pscore_and_plaac_state_reasons():
    fig = build_figure(_row(pipi_profile=None, pld_profile=None))
    texts = " ".join(t.get_text() for ax in fig.axes for t in ax.texts)
    assert "PScore unavailable" in texts
    assert "PLAAC unavailable" in texts
    _close(fig)


def test_header_carries_identity_and_scores():
    fig = build_figure(_row())
    title = fig._suptitle.get_text()
    for fragment in ["P35637", "Homo sapiens", "reviewed", "40 aa",
                     "0.144", "0.400", "13.96", "phasepro"]:
        assert fragment in title
    _close(fig)


def test_undefined_kappa_renders_undefined_not_minus_one():
    fig = build_figure(_row(kappa_score=None, omega_score=None))
    title = fig._suptitle.get_text()
    assert "undefined" in title and "-1" not in title
    _close(fig)


def test_nonstandard_sequence_header_says_undefined():
    """localCIDER cannot score U/X/B, so the header must say so rather than
    print a sentinel or a stale number."""
    fig = build_figure(_row(kappa_score=None, omega_score=None,
                            fcr_score=None, phase_plot_region=None))
    title = fig._suptitle.get_text()
    assert "Das-Pappu region undefined" in title
    assert title.count("undefined") >= 4
    _close(fig)


def test_panel_order():
    """Disorder frames it, the two LLPS predictors follow, then the charge
    pair read together, then hydropathy, then complexity."""
    from bio_plugins.visualize import TRACE_ROWS
    names = [n for n, _, _ in TRACE_ROWS]
    assert names == [
        "idr_profile", "pld_profile", "pipi_profile",
        "ncpr_profile", "fcr_profile",
        "hydrophobicity_profile", "entropy_profile",
    ]
    # NCPR and FCR must stay adjacent: they are read against each other.
    assert ROW_INDEX["fcr_profile"] == ROW_INDEX["ncpr_profile"] + 1


def test_hydropathy_and_ncpr_render_as_bars_not_lines():
    fig = build_figure(_row())
    hydro_ax = _panel(fig, "hydrophobicity_profile")
    ncpr_ax = _panel(fig, "ncpr_profile")
    for ax in (hydro_ax, ncpr_ax):
        assert ax.containers, "expected a BarContainer"
        assert len(ax.containers[0]) == N
        assert not ax.lines or all(
            len(ln.get_xdata()) == 2 for ln in ax.lines
        ), "only the zero baseline may be a line"
    _close(fig)


def test_signed_bars_are_colored_by_sign():
    from bio_plugins.visualize import HYDRO_COLORS
    import matplotlib.colors as mcolors
    profile = [-2.0] * (N // 2) + [1.5] * (N - N // 2)
    fig = build_figure(_row(hydrophobicity_profile=profile))
    bars = _panel(fig, "hydrophobicity_profile").containers[0]
    hydrophobic = mcolors.to_rgba(HYDRO_COLORS[0])
    hydrophilic = mcolors.to_rgba(HYDRO_COLORS[1])
    assert bars[0].get_facecolor() == hydrophilic   # negative -> water
    assert bars[-1].get_facecolor() == hydrophobic  # positive -> oil
    _close(fig)


def test_bar_panels_carry_a_direction_key():
    fig = build_figure(_row())
    texts = " ".join(
        t.get_text()
        for t in _panel(fig, "hydrophobicity_profile").texts
        + _panel(fig, "ncpr_profile").texts
    )
    for fragment in ["hydrophobic", "hydrophilic", "basic", "acidic"]:
        assert fragment in texts
    _close(fig)


def test_fcr_panel_is_single_color_bars_with_thresholds():
    """FCR is never negative, so it gets one color, not a diverging pair,
    plus the Das-Pappu FCR isolines the removed scatter used to draw."""
    import matplotlib.colors as mcolors
    from bio_plugins.visualize import FCR_COLOR, FCR_THRESHOLDS
    fig = build_figure(_row())
    fcr_ax = _panel(fig, "fcr_profile")
    bars = fcr_ax.containers[0]
    assert len(bars) == N
    expected = mcolors.to_rgba(FCR_COLOR)
    assert all(b.get_facecolor() == expected for b in bars)
    drawn = {round(ln.get_ydata()[0], 3) for ln in fcr_ax.lines}
    assert set(FCR_THRESHOLDS) <= drawn
    assert fcr_ax.get_ylim()[0] == 0
    _close(fig)


def test_fcr_exposes_charge_that_ncpr_cancels():
    """The point of the panel: a charge-balanced stretch reads as zero on
    NCPR but high on FCR, and must not look like an uncharged stretch."""
    balanced = [0.0] * N          # net zero everywhere
    mixed = [0.0] * 20 + [0.6] * 20   # first half uncharged, second half charged
    fig = build_figure(_row(ncpr_profile=balanced, fcr_profile=mixed))
    fcr_bars = _panel(fig, "fcr_profile").containers[0]
    assert fcr_bars[0].get_height() == 0.0
    assert fcr_bars[-1].get_height() == 0.6
    _close(fig)


def test_header_carries_fcr_and_region():
    fig = build_figure(_row())
    title = fig._suptitle.get_text()
    assert "FCR 0.167" in title
    assert "Das-Pappu region 1" in title
    assert "weak polyampholyte" in title
    _close(fig)


def test_missing_consensus_still_draws_iupred():
    """Regression: with MobiDB down the panel said "IUPred3 shown alone" and
    then drew nothing, because the generic absence branch skipped the row."""
    fig = build_figure(_row(idr_profile=None))
    disorder = _panel(fig, "idr_profile")
    curves = [ln for ln in disorder.lines if len(ln.get_xdata()) == N]
    assert [ln.get_label() for ln in curves] == ["IUPred3 long"]
    _close(fig)


def test_nonstandard_hydropathy_states_the_reason():
    fig = build_figure(_row(hydrophobicity_profile=None))
    texts = " ".join(t.get_text()
                     for t in _panel(fig, "hydrophobicity_profile").texts)
    assert "non-standard residues" in texts
    _close(fig)


def test_spans_line_up_with_residue_bars():
    """Bars are centred on their residue, so residue i covers [i-0.5, i+0.5].
    Track bars, domain shading and pLDDT rules must start on the same edge,
    not half a residue to the right of it."""
    fig = build_figure(_row(
        domain_track=[{"type": "Domain", "start": 10, "end": 25,
                       "description": "RRM"}],
        plddt_folded_regions=[[12, 24]],
    ))
    track_bar = fig.axes[0].collections[0].get_paths()[0].get_extents()
    assert (track_bar.x0, track_bar.x1) == (9.5, 25.5)

    ncpr = _panel(fig, "ncpr_profile")
    shade = ncpr.patches[0].get_path().get_extents(ncpr.patches[0].get_patch_transform())
    assert (shade.x0, shade.x1) == (9.5, 25.5)
    first_bar = ncpr.containers[0][9]   # residue 10
    assert first_bar.get_x() == 9.5

    plddt_rule = ncpr.collections[-1].get_paths()[0].get_extents()
    assert (plddt_rule.x0, plddt_rule.x1) == (11.5, 24.5)
    _close(fig)


def test_pscore_reference_label_sits_above_the_data():
    """Inside the axes it was crossed by the curve and ran over the hatched
    filler; above the axes it can collide with neither."""
    fig = build_figure(_row())
    pipi = _panel(fig, "pipi_profile")
    label = next(t for t in pipi.texts if "whole-protein PScore" in t.get_text())
    assert label.get_transform() == pipi.transAxes
    assert label.get_position()[1] > 1.0
    _close(fig)
