"""R2: the fabricated IDR fallback is gone. One source down degrades loudly
and symmetrically; both down is a hard raise; misaligned data is discarded."""

import pandas as pd
import pytest
import responses

from bio_plugins.molphase_features import MolPhaseFeaturesFeatureGroup

MOBIDB_URL = "https://mobidb.org/api/download"
IUPRED_URL = "https://iupred3.elte.hu/iupred3/long/P00001.json"

SEQ = "MKQRDSGY"  # 8 residues


def _frame():
    return pd.DataFrame({"protein_sequence": [SEQ], "uniprot_id": ["P00001"]})


def _mobidb_body(scores=None, **extra):
    body = dict(extra)
    if scores is not None:
        body["prediction-disorder-mobidb_lite"] = {"scores": scores}
    return body


@responses.activate
def test_both_sources_down_raises_no_fabricated_curve():
    responses.get(MOBIDB_URL, status=503)
    responses.get(IUPRED_URL, status=503)
    with pytest.raises(RuntimeError, match="Both disorder sources"):
        MolPhaseFeaturesFeatureGroup.calculate_feature(_frame(), [])


@responses.activate
def test_iupred_down_degrades_to_consensus_alone(capsys):
    responses.get(MOBIDB_URL, json=_mobidb_body(scores=[0.9] * 8))
    responses.get(IUPRED_URL, status=503)
    out = MolPhaseFeaturesFeatureGroup.calculate_feature(_frame(), [])
    row = out.iloc[0]
    assert row["idr_profile"] == [0.9] * 8
    assert row["idr_profile_iupred"] is None
    assert "IUPred3 unavailable" in capsys.readouterr().out


@responses.activate
def test_mobidb_down_degrades_to_iupred_alone(capsys):
    responses.get(MOBIDB_URL, status=503)
    responses.get(IUPRED_URL, json={"iupred2": [0.2] * 8, "sequence": SEQ})
    out = MolPhaseFeaturesFeatureGroup.calculate_feature(_frame(), [])
    row = out.iloc[0]
    assert row["idr_profile"] is None
    assert row["idr_profile_iupred"] == [0.2] * 8
    assert "MobiDB unavailable" in capsys.readouterr().out


@responses.activate
def test_iupred_echoed_sequence_mismatch_is_discarded():
    responses.get(MOBIDB_URL, json=_mobidb_body(scores=[0.9] * 8))
    responses.get(IUPRED_URL, json={"iupred2": [0.2] * 8, "sequence": "DIFFERENT"})
    out = MolPhaseFeaturesFeatureGroup.calculate_feature(_frame(), [])
    assert out.iloc[0]["idr_profile_iupred"] is None


@responses.activate
def test_misaligned_consensus_is_discarded_not_plotted():
    responses.get(MOBIDB_URL, json=_mobidb_body(scores=[0.9] * 5))  # wrong length
    responses.get(IUPRED_URL, json={"iupred2": [0.2] * 8, "sequence": SEQ})
    out = MolPhaseFeaturesFeatureGroup.calculate_feature(_frame(), [])
    assert out.iloc[0]["idr_profile"] is None
    assert out.iloc[0]["idr_profile_iupred"] == [0.2] * 8


@responses.activate
def test_mobidb_extras_are_carried():
    responses.get(MOBIDB_URL, json=_mobidb_body(
        scores=[0.9] * 8,
        **{
            "prediction-plddt-alphafold": {"regions": [[3, 6]]},
            "prediction-low_complexity-seg": {"regions": [[1, 4]]},
            "curated-phase_separation-phasepro": {"regions": [[1, 8]]},
        },
    ))
    responses.get(IUPRED_URL, json={"iupred2": [0.2] * 8, "sequence": SEQ})
    row = MolPhaseFeaturesFeatureGroup.calculate_feature(_frame(), []).iloc[0]
    assert row["plddt_folded_regions"] == [[3, 6]]
    assert row["seg_regions"] == [[1, 4]]
    assert row["phase_separation_curated"] == ["phasepro"]


@responses.activate
def test_window_profiles_still_length_of_sequence():
    responses.get(MOBIDB_URL, json=_mobidb_body(scores=[0.9] * 8))
    responses.get(IUPRED_URL, json={"iupred2": [0.2] * 8, "sequence": SEQ})
    row = MolPhaseFeaturesFeatureGroup.calculate_feature(_frame(), []).iloc[0]
    for name in ("entropy_profile", "ncpr_profile"):
        assert len(row[name]) == len(SEQ)
    # R4: NCPR at the N-terminus is computed over a truncated window, not
    # zeroed. With window 10 (4 before / 5 after) residue 1's window is
    # SEQ[0:6] = "MKQRDS": K,R positive, D negative -> (2-1)/6.
    assert row["ncpr_profile"][0] == pytest.approx((2 - 1) / 6)


@responses.activate
def test_r5_histidine_never_counts_as_charged():
    his_seq = "MHHHHGGG"  # His-rich, no R/K/D/E
    responses.get(MOBIDB_URL, json=_mobidb_body(scores=[0.9] * 8))
    responses.get(
        "https://iupred3.elte.hu/iupred3/long/P00001.json",
        json={"iupred2": [0.2] * 8, "sequence": his_seq},
    )
    data = pd.DataFrame({"protein_sequence": [his_seq], "uniprot_id": ["P00001"]})
    row = MolPhaseFeaturesFeatureGroup.calculate_feature(data, []).iloc[0]
    assert all(v == 0.0 for v in row["ncpr_profile"])
