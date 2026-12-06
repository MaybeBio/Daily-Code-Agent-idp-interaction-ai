"""R3: kappa and omega are distinct real localCIDER values, never the old
aliased 0.35 mock; sentinels and non-standard residues degrade explicitly."""

import pandas as pd
import pytest

from bio_plugins.interactions import ChargePatternFeatureGroup

# Charged, blocky test sequence: kappa and omega are well-defined and differ.
SEQ = "MKKRDEDEKRKRDEDEPPGSKKRDEDE"


def _run(seq):
    data = pd.DataFrame({"protein_sequence": [seq]})
    return ChargePatternFeatureGroup.calculate_feature(data, []).iloc[0]


def test_kappa_and_omega_are_distinct_real_values():
    row = _run(SEQ)
    assert row["kappa_score"] != row["omega_score"]  # the old mock aliased them
    assert row["kappa_score"] != 0.35 and row["omega_score"] != 0.35
    assert 0.0 <= row["kappa_score"] <= 1.0
    assert 0.0 <= row["omega_score"] <= 1.0


def test_whole_protein_fcr_and_region_present():
    row = _run(SEQ)
    assert row["phase_plot_region"] in {1, 2, 3, 4, 5}
    # FCR is the total charged fraction: localCIDER must agree with counting.
    assert row["fcr_score"] == pytest.approx(
        sum(SEQ.count(a) for a in "RKDE") / len(SEQ)
    )


def test_chargeless_sequence_stores_none_not_minus_one(capsys):
    row = _run("GGGSSGGGSSGGGSS")
    assert row["kappa_score"] is None
    assert row["omega_score"] is None
    assert "undefined" in capsys.readouterr().out


def test_nonstandard_residue_skips_panel_with_reason(capsys):
    row = _run("MKKRDEDEUKRKR")  # selenocysteine
    assert row["kappa_score"] is None
    assert row["phase_plot_region"] is None
    assert "non-standard residues" in capsys.readouterr().out


def test_provides_the_diagram_features():
    for name in ChargePatternFeatureGroup.PROVIDES:
        assert ChargePatternFeatureGroup.match_feature_group_criteria(name)
