"""The shared runner both entry points use: input validation, error
unwrapping, output location and the cache key for sequence-derived results."""

import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
import responses

from bio_plugins._cache import sequence_key
from bio_plugins._http import FetchError, get_json
from pipeline import _root_cause, normalize_accession

REPO = Path(__file__).resolve().parent.parent


@pytest.mark.parametrize("text, expected", [
    ("P35637", "P35637"),
    ("  p35637 ", "P35637"),
    ("A0A023GPI8", "A0A023GPI8"),   # 10-character format
])
def test_accession_is_normalized(text, expected):
    assert normalize_accession(text) == expected


@pytest.mark.parametrize("text", ["FUS", "NOTANACC", "P3563", ""])
def test_non_accession_is_rejected_before_any_request(text):
    with pytest.raises(ValueError, match="not a UniProt accession"):
        normalize_accession(text)


def test_root_cause_unwraps_mlodas_wrapper():
    wrapped = Exception(
        "Traceback (most recent call last): ...",
        "An error occurred: GET https://x failed after 1 attempt(s): HTTP 400"
        "\nFull traceback:\nTraceback ...",
    )
    assert _root_cause(wrapped) == "GET https://x failed after 1 attempt(s): HTTP 400"
    assert _root_cause(ValueError("plain")) == "plain"


@responses.activate
def test_4xx_reports_the_attempts_actually_made():
    """Regression: a 4xx stops after one try but the message said three."""
    responses.add(responses.GET, "https://example.org/x", status=400)
    with pytest.raises(FetchError, match="after 1 attempt"):
        get_json("https://example.org/x")
    assert len(responses.calls) == 1


def test_sequence_key_changes_with_the_sequence():
    """A revised UniProt sequence must not reuse PScore/PLAAC results."""
    assert sequence_key("P35637", "MASN") == sequence_key("P35637", "MASN")
    assert sequence_key("P35637", "MASN") != sequence_key("P35637", "MASD")


def test_sink_writes_into_the_output_dir(tmp_path):
    import bio_plugins._output as _output
    from bio_plugins.visualize import InfographicFeatureGroup
    from tests.test_visualize import _row

    _output.set_output_dir(tmp_path / "figs")
    (tmp_path / "figs").mkdir()
    result = InfographicFeatureGroup.calculate_feature(pd.DataFrame([_row()]), [])
    assert result.iloc[0] == str(tmp_path / "figs" / "FUS_molphase_profile.png")
    assert Path(result.iloc[0]).is_file()


def test_main_rejects_bad_accession_with_a_short_message():
    """Previously an 88-line traceback after three HTTP requests."""
    completed = subprocess.run(
        [sys.executable, "main.py", "--uniprot", "NOTANACC"],
        cwd=REPO, capture_output=True, text=True, timeout=60,
    )
    assert completed.returncode == 2
    assert "not a UniProt accession" in completed.stderr
    assert "Traceback" not in completed.stderr
