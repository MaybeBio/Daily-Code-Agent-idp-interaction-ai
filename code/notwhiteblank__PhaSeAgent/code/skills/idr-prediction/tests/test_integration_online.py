import json
import os
import socket
import subprocess
import sys
from pathlib import Path

import pytest

SKILL_DIR = Path(__file__).resolve().parents[1]
SCRIPT = str(SKILL_DIR / "scripts")
REST = str(SKILL_DIR / "scripts" / "rest_request.py")
PARSE = str(SKILL_DIR / "scripts" / "idr_parse.py")


def _online():
    if os.environ.get("IDR_SKIP_ONLINE") == "1":
        return False
    try:
        socket.create_connection(("mobidb.org", 443), timeout=3).close()
        return True
    except OSError:
        return False


pytestmark = pytest.mark.skipif(not _online(), reason="离线或 IDR_SKIP_ONLINE=1(真实网络集成测试)")


def _rest(payload):
    r = subprocess.run([sys.executable, REST], input=json.dumps(payload),
                       capture_output=True, text=True, timeout=120)
    return json.loads(r.stdout)


def _parse(args):
    return subprocess.run([sys.executable, PARSE, *args], capture_output=True, text=True, timeout=120)


def _mobidb(acc, raw_path):
    return _rest({"base_url": "https://mobidb.org", "path": "api/download",
                  "params": {"acc": acc, "format": "json"}, "response_format": "text",
                  "save_raw": True, "raw_output_path": str(raw_path), "timeout_sec": 60})


def test_mobidb_fetch_and_parse(tmp_path):
    raw = tmp_path / "P04637.raw.json"
    out = _mobidb("P04637", raw)
    assert out["ok"] is True and out["status_code"] == 200
    assert raw.stat().st_size > 50000
    r = _parse([str(raw), "--fields", "meta_acc,consensus_mobidb_lite,curated_disorder_disprot"])
    assert r.returncode == 0
    p = json.loads(r.stdout)
    assert p["ok"] is True and p["acc"] == "P04637"
    cons = p["fields"]["consensus_mobidb_lite"]
    assert isinstance(cons["regions"], list) and cons["regions"]
    assert all(isinstance(rg, list) and len(rg) == 2 for rg in cons["regions"])
    assert 0.1 < cons["content_fraction"] < 0.7
    assert p["fields"]["curated_disorder_disprot"]["source_id"] == "DP00086"
    print(f"CONSENSUS={cons['regions']} FRACTION={cons['content_fraction']}")


def test_mobidb_multi_acc_ndjson(tmp_path):
    raw = tmp_path / "multi.ndjson"
    out = _mobidb("P04637,P0DP23", raw)
    assert out["ok"] is True
    lines = [l for l in raw.read_text().splitlines() if l.strip()]
    assert len(lines) == 2
    r = _parse([str(raw), "--acc", "P0DP23", "--fields", "meta_acc,consensus_mobidb_lite"])
    assert r.returncode == 0
    p = json.loads(r.stdout)
    assert p["ok"] is True and p["acc"] == "P0DP23"
    assert p["fields"]["consensus_mobidb_lite"]["regions"] == []
    assert p["warnings"]


def test_mobidb_bad_acc_empty(tmp_path):
    raw = tmp_path / "NOTANACC999.raw.json"
    out = _mobidb("NOTANACC999", raw)
    assert out["ok"] is True and out["status_code"] == 200
    assert raw.stat().st_size == 0
    r = _parse([str(raw), "--fields", "consensus_mobidb_lite"])
    assert r.returncode == 2
    assert json.loads(r.stdout)["error"]["code"] == "empty_input"


def test_afdb_chain(tmp_path):
    meta_raw = tmp_path / "P04637.afdb_metadata.json"
    out = _rest({"base_url": "https://alphafold.ebi.ac.uk", "path": "api/prediction/P04637",
                 "response_format": "json", "save_raw": True, "raw_output_path": str(meta_raw)})
    assert out["ok"] is True
    meta = json.loads(meta_raw.read_text())
    assert isinstance(meta, list)
    canonical = next(e for e in meta if e.get("uniprotAccession") == "P04637")
    path_part = canonical["plddtDocUrl"].replace("https://alphafold.ebi.ac.uk/", "")
    conf_raw = tmp_path / "P04637.afdb_plddt.json"
    out2 = _rest({"base_url": "https://alphafold.ebi.ac.uk", "path": path_part,
                  "response_format": "json", "save_raw": True, "raw_output_path": str(conf_raw)})
    assert out2["ok"] is True
    r = _parse([str(conf_raw), "--fields", "plddt_scores,plddt_regions"])
    p = json.loads(r.stdout)
    s = p["fields"]["plddt_scores"]
    assert len(s["scores"]) > 100 and 0.3 < s["scores"][0] < 0.6
    assert p["fields"]["plddt_regions"]["regions"]
    r2 = _parse([str(meta_raw), "--fields", "afdb_meta", "--acc", "P04637"])
    m = json.loads(r2.stdout)["fields"]["afdb_meta"]
    assert m["entry_id"] == "AF-P04637-F1"
    print(f"AFDB_LATEST_VERSION={m['latest_version']} SCORES_LEN={len(s['scores'])}")


def test_mobidb_vs_afdb_plddt_divergence(tmp_path):
    raw = tmp_path / "P04637.raw.json"
    _mobidb("P04637", raw)
    r1 = _parse([str(raw), "--fields", "plddt_scores"])
    mob = json.loads(r1.stdout)["fields"]["plddt_scores"]["scores"]
    meta_raw = tmp_path / "P04637.afdb_metadata.json"
    _rest({"base_url": "https://alphafold.ebi.ac.uk", "path": "api/prediction/P04637",
           "response_format": "json", "save_raw": True, "raw_output_path": str(meta_raw)})
    meta = json.loads(meta_raw.read_text())
    canonical = next(e for e in meta if e.get("uniprotAccession") == "P04637")
    path_part = canonical["plddtDocUrl"].replace("https://alphafold.ebi.ac.uk/", "")
    conf_raw = tmp_path / "P04637.afdb_plddt.json"
    _rest({"base_url": "https://alphafold.ebi.ac.uk", "path": path_part,
           "response_format": "json", "save_raw": True, "raw_output_path": str(conf_raw)})
    r2 = _parse([str(conf_raw), "--fields", "plddt_scores"])
    afdb = json.loads(r2.stdout)["fields"]["plddt_scores"]["scores"]
    assert len(mob) == len(afdb)
    mean_diff = sum(abs(a - b) for a, b in zip(mob, afdb)) / len(mob)
    print(f"MOBIDB_HEAD={mob[:3]} AFDB_HEAD={afdb[:3]} MEAN_ABS_DIFF={mean_diff:.4f}")
    assert mean_diff < 0.15
