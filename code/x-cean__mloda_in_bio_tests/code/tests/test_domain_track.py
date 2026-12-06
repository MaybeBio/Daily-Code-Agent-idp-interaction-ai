import pandas as pd
import responses

from bio_plugins.domain_track import DomainTrackFeatureGroup

MOBIDB_URL = "https://mobidb.org/api/download"


def _uniprot_feature(ftype, start, end, description=""):
    return {
        "type": ftype,
        "location": {"start": {"value": start}, "end": {"value": end}},
        "description": description,
    }


def test_normalize_keeps_lane_types_and_skips_unresolved():
    features = [
        _uniprot_feature("Domain", 285, 371, "RRM"),
        _uniprot_feature("Zinc finger", 422, 453, "RanBP2-type"),
        _uniprot_feature("Region", 1, 286, "Disordered"),
        _uniprot_feature("Compositional bias", 17, 104, "Low complexity"),
        _uniprot_feature("Modified residue", 26, 26, "Phosphoserine"),  # not a lane
        {"type": "Domain", "location": {"start": {}, "end": {"value": 9}}},  # unresolved
    ]
    track = DomainTrackFeatureGroup._normalize(features)
    assert [t["type"] for t in track] == [
        "Domain", "Zinc finger", "Region", "Compositional bias"
    ]
    assert track[0] == {
        "type": "Domain", "start": 285, "end": 371, "description": "RRM"
    }


@responses.activate
def test_pfam_overlap_is_silent_disagreement_warns(capsys):
    responses.get(MOBIDB_URL, json={
        "homology-domain-pfam": {
            "regions": [[287, 365], [100, 150]],
            "regions_ids": ["PF00076", "PF99999"],
            "regions_names": ["RNA recognition motif domain", "Mystery domain"],
        }
    })
    data = pd.DataFrame({
        "uniprot_id": ["P35637"],
        "uniprot_features": [[_uniprot_feature("Domain", 285, 371, "RRM")]],
    })
    out = DomainTrackFeatureGroup.calculate_feature(data, [])

    printed = capsys.readouterr().out
    assert "PF00076" not in printed          # overlaps the RRM: silent
    assert "PF99999" in printed              # no UniProt counterpart: warned
    # Pfam is never drawn: the track carries only UniProt spans.
    assert all(t["type"] == "Domain" for t in out.iloc[0]["domain_track"])


@responses.activate
def test_mobidb_failure_does_not_break_the_track(capsys):
    responses.get(MOBIDB_URL, status=503)
    data = pd.DataFrame({
        "uniprot_id": ["P35637"],
        "uniprot_features": [[_uniprot_feature("Region", 1, 286, "Disordered")]],
    })
    out = DomainTrackFeatureGroup.calculate_feature(data, [])
    assert out.iloc[0]["domain_track"][0]["description"] == "Disordered"


def test_provides_domain_track_only():
    assert DomainTrackFeatureGroup.match_feature_group_criteria("domain_track")
    assert not DomainTrackFeatureGroup.match_feature_group_criteria("uniprot_features")
