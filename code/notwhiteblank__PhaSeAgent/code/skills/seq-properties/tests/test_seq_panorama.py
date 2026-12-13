"""Tests for the seq-properties seq_panorama.py script.

Run under the PhaSePred pixi environment (localcider lives there)::

    pixi run --manifest-path "$PHASEPRED_ROOT/pixi.toml" pytest \
        -q skills/seq-properties/tests/
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "seq_panorama.py"
CHARGED = "EDKREKDKEREKDKERDKEK"


def _run(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True,
        text=True,
    )


def _json(out: str) -> dict:
    return json.loads(out)


def test_panorama_charged_sequence() -> None:
    res = _run("--seq", CHARGED)
    assert res.returncode == 0
    data = _json(res.stdout)
    assert data["ok"] is True
    p = data["panorama"]
    assert p["length"] == 20
    assert p["fcr"] == pytest.approx(1.0)
    assert p["ncpr"] == pytest.approx(0.0)
    assert p["aromatic_fraction"] == pytest.approx(0.0)
    assert p["das_pappu_region"] == 3
    assert p["das_pappu_label"] == "strong polyampholyte"
    assert "kappa" in p and "scd" in p and "omega" in p


def test_panorama_region_in_range() -> None:
    for seq in ["AAAAAA", "EDKEDKEDKEDK", "RRRRKKKK"]:
        res = _run("--seq", seq)
        data = _json(res.stdout)
        assert data["ok"] is True
        assert 1 <= data["panorama"]["das_pappu_region"] <= 5


def test_panorama_fasta_multi() -> None:
    fasta = Path("__tmp_test_pano.fasta")
    fasta.write_text(f">A\nEDKREKDKEREKDKERDKEK\n>B\nEDKEDKEDKEDKEDKEDK\n")
    try:
        res = _run("--input", str(fasta))
        data = _json(res.stdout)
        assert data["ok"] is True
        assert "results" in data
        assert [r["accession"] for r in data["results"]] == ["A", "B"]
    finally:
        fasta.unlink(missing_ok=True)


def test_missing_input() -> None:
    res = _run()
    data = _json(res.stdout)
    assert data["ok"] is False
    assert data["error"]["code"] == "missing_input"


def test_invalid_sequence() -> None:
    res = _run("--seq", "EDKRXB")
    data = _json(res.stdout)
    assert data["ok"] is False
    assert data["error"]["code"] == "invalid_sequence"


def test_md_format() -> None:
    res = _run("--seq", CHARGED, "--format", "md")
    assert res.returncode == 0
    assert "fcr (fraction charged residues)" in res.stdout
    assert "strong polyampholyte" in res.stdout


def test_window_profiles_return_real_values_with_center_coordinates() -> None:
    res = _run("--seq", "EDKRAAA", "--profiles")
    assert res.returncode == 0, res.stdout
    profile = _json(res.stdout)["panorama"]
    assert profile["profile_status"] == "completed"
    assert profile["profile_window_length"] == 5
    assert profile["profile_positions"] == [3, 4, 5]
    assert profile["profiles"]["ncpr"] == pytest.approx([0, 0.2, 0.4])
    assert all(len(values) == 3 for values in profile["profiles"].values())

    res = _run("--seq", "EDKR", "--profiles")
    assert res.returncode == 0, res.stdout
    profile = _json(res.stdout)["panorama"]
    assert profile["length"] == 4
    assert profile["profile_status"] == "sequence_shorter_than_window"
    assert profile["profile_positions"] == []
    assert profile["profiles"] == {}
