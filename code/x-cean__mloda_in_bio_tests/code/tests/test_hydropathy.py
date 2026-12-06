"""Kyte-Doolittle hydropathy (InteractionsFeatureGroup)."""

import pandas as pd
import pytest

from bio_plugins.interactions import HYDRO_WINDOW, InteractionsFeatureGroup


def _run(seq):
    data = pd.DataFrame({"protein_sequence": [seq]})
    return InteractionsFeatureGroup.calculate_feature(data, [])[
        "hydrophobicity_profile"][0]


def test_profile_matches_sequence_length_and_scale():
    seq = "I" * 30 + "R" * 30
    profile = _run(seq)
    assert len(profile) == len(seq)
    assert profile[0] == pytest.approx(4.5)     # pure Ile window
    assert profile[-1] == pytest.approx(-4.5)   # pure Arg window
    assert len(seq) > 2 * HYDRO_WINDOW


def test_nonstandard_residue_skips_rather_than_scoring_zero(capsys):
    """Regression: U was silently scored 0 (kd_scale.get(aa, 0)), a made-up
    value in every window touching it."""
    assert _run("ACDEFGHIKLMNPQRSTVWYU" * 3) is None
    assert "non-standard residues ['U']" in capsys.readouterr().out
