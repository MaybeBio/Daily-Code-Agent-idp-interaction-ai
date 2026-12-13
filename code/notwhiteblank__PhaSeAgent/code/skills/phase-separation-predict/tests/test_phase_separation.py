"""Tests for the phase-separation-predict skill scripts (phase_parse, phasepred_api)."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"

WEB_RAW = {
    "data": {
        "entry": "Q08211",
        "entry_name": "DHX9_HUMAN",
        "gene_names": "DHX9 DDX9 LKP NDH2",
        "organism": "Homo sapiens (Human)",
        "status": "reviewed",
        "phasepred": {
            "SaPS-8fea": 0.8258253932,
            "PdPS-8fea": 0.5526310205,
            "SaPS-10fea": 0.9174625278,
            "PdPS-10fea": 0.8891407251,
            "SaPS-8fea_rnk": 0.9706,
            "PdPS-8fea_rnk": 0.7754,
            "SaPS-10fea_rnk": 0.9893,
            "PdPS-10fea_rnk": 0.968,
        },
        "rank": {
            "rank": [0.9679, 0.9844, 0.9971, 0.000049, 0.5278, 0.6845,
                     0.4825, 0.8956, 0.958, 0.9706, 0.7754, 0.9893, 0.968],
            "method": ["catGRANULE", "PLAAC", "PScore", "ESpritz-DisProt",
                       "Hydropathy", "SEG", "Charged residue", "Phos",
                       "DeepPhase", "SaPS-8fea", "PdPS-8fea", "SaPS-10fea",
                       "PdPS-10fea"],
        },
        "tools": {
            "catgranule": {"residue": [1.0, 1.2], "single": 1.43649},
            "plaac": {"NLLR": 0.224},
            "pscore": {"single": 8.96},
            "espritz": {"single": 0.0},
            "hydropathy": {"single": 0.462353},
            "deepcoil": {"single": 0.0},
            "seg": {"single": 0.112598},
            "charge": {"FCR": 0.225197},
            "phos": {"single": 0.044094},
            "deepphase": {"single": 0.99899},
        },
    }
}

LOCAL = {
    "ok": True,
    "source": "local-v0.9.0-retrained",
    "UniprotEntry": "Q08211",
    "phasepred": {
        "SaPS-8fea": 0.9326846,
        "PdPS-8fea": 0.8599175,
        "SaPS-10fea": 0.9588548,
        "PdPS-10fea": 0.8745426,
    },
    "features": {"catGRANULE": 1.4230411, "IDR": 0.0},
    "tools": {},
}


def _run(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPTS / "phase_parse.py"), *args],
        capture_output=True, text=True,
    )


@pytest.fixture()
def web_raw(tmp_path: Path) -> Path:
    p = tmp_path / "web.raw.json"
    p.write_text(json.dumps(WEB_RAW))
    return p


@pytest.fixture()
def local_json(tmp_path: Path) -> Path:
    p = tmp_path / "local.json"
    p.write_text(json.dumps(LOCAL))
    return p


def test_parse_web_json(web_raw: Path) -> None:
    res = _run("--raw", str(web_raw))
    data = json.loads(res.stdout)
    assert data["ok"] is True
    block = data["blocks"][0]
    assert block["source"] == "web-2022-02-11"
    assert block["entry"] == "Q08211"
    assert block["phasepred"]["SaPS-8fea"] == pytest.approx(0.8258253932)
    assert block["rank"]["catGRANULE"] == pytest.approx(0.9679)
    assert block["tools"]["plaac"]["single"] == pytest.approx(0.224)


def test_parse_local_json(local_json: Path) -> None:
    res = _run("--local", str(local_json))
    data = json.loads(res.stdout)
    block = data["blocks"][0]
    assert block["source"] == "local-v0.9.0-retrained"
    assert block["phasepred"]["SaPS-8fea"] == pytest.approx(0.9326846)
    assert block["rank"] is None


def test_aggregate_both(web_raw: Path, local_json: Path) -> None:
    res = _run("--raw", str(web_raw), "--local", str(local_json))
    data = json.loads(res.stdout)
    assert [b["source"] for b in data["blocks"]] == [
        "web-2022-02-11",
        "local-v0.9.0-retrained",
    ]


def test_markdown_report(web_raw: Path) -> None:
    res = _run("--raw", str(web_raw), "--format", "md")
    assert "SaPS (self-assembling, 8-feature)" in res.stdout
    assert "模式内相对排序" in res.stdout


def test_missing_input() -> None:
    res = _run()
    data = json.loads(res.stdout)
    assert data["ok"] is False
    assert data["error"]["code"] == "missing_input"


def test_api_not_found(monkeypatch: pytest.MonkeyPatch, capsys) -> None:
    sys.path.insert(0, str(SCRIPTS))
    import phasepred_api  # noqa: E402

    class _Resp:
        status_code = 404

    def _get(url, timeout=60):
        return _Resp()

    monkeypatch.setattr(phasepred_api.requests, "get", _get)
    out = phasepred_api.fetch_protein("ZZZZZ00000", None)
    assert out == {"ok": False}
    captured = capsys.readouterr()
    assert "not_found" in captured.out
