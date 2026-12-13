import json
import subprocess
import sys
from pathlib import Path

import pytest

SKILL_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SKILL_DIR / "scripts"))
import idr_parse

FIXTURES = SKILL_DIR / "tests" / "fixtures"
API_FIXTURE = FIXTURES / "p04637_api.raw.json"
LOCAL_FIXTURE = FIXTURES / "p04637_local.ndjson"
AFDB_CONF_FIXTURE = FIXTURES / "p04637_afdb_confidence.trim40.json"
AFDB_META_FIXTURE = FIXTURES / "p04637_afdb_metadata.synthetic.json"

SCRIPT = str(SKILL_DIR / "scripts" / "idr_parse.py")


def run_cli(*args):
    return subprocess.run([sys.executable, SCRIPT, *args], capture_output=True, text=True)


# ---------- classify_input ----------

def test_classify_mobidb_api():
    kind, data = idr_parse.classify_input(API_FIXTURE.read_text())
    assert kind == "mobidb_api" and data["acc"] == "P04637"


def test_classify_local_ndjson():
    kind, data = idr_parse.classify_input(LOCAL_FIXTURE.read_text())
    assert kind in ("mobidb_local", "mobidb_local_ndjson")


def test_classify_afdb_confidence():
    kind, data = idr_parse.classify_input(AFDB_CONF_FIXTURE.read_text())
    assert kind == "afdb_confidence" and len(data["confidenceScore"]) == 40


def test_classify_afdb_metadata():
    kind, data = idr_parse.classify_input(AFDB_META_FIXTURE.read_text())
    assert kind == "afdb_metadata" and len(data) == 2


# ---------- field extraction ----------

def test_api_consensus_baseline():
    out = idr_parse.extract_fields(json.loads(API_FIXTURE.read_text()), "mobidb_api",
                                   ["consensus_mobidb_lite"], plddt_cutoff=50, min_region_len=1)
    f = out["fields"]["consensus_mobidb_lite"]
    assert f["regions"] == [[50, 96], [282, 325], [351, 393]]
    assert f["content_fraction"] == 0.341
    assert len(f["scores"]) == 393


def test_api_all_eight_predictors():
    names = ["predictor_disembl_hl", "predictor_disembl_rem465", "predictor_espritz_d",
             "predictor_espritz_n", "predictor_espritz_x", "predictor_globplot",
             "predictor_iupred_long", "predictor_iupred_short"]
    out = idr_parse.extract_fields(json.loads(API_FIXTURE.read_text()), "mobidb_api",
                                   names, plddt_cutoff=50, min_region_len=1)
    assert out["warnings"] == []
    assert out["fields"]["predictor_espritz_d"]["regions"] == [[1, 65], [346, 393]]
    for n in names:
        assert isinstance(out["fields"][n]["regions"], list)


def test_curated_and_phase_separation():
    out = idr_parse.extract_fields(json.loads(API_FIXTURE.read_text()), "mobidb_api",
                                   ["curated_disorder_disprot", "curated_phase_separation"],
                                   plddt_cutoff=50, min_region_len=1)
    d = out["fields"]["curated_disorder_disprot"]
    assert d["source_id"] == "DP00086" and d["regions"] == [[1, 93], [291, 312], [361, 393]]
    p = out["fields"]["curated_phase_separation"]
    assert p["source_id"] == "psself430" and p["regions"] == [[1, 393]]


def test_local_api_parity():
    api = json.loads(API_FIXTURE.read_text())
    loc = json.loads(LOCAL_FIXTURE.read_text().strip())
    names = ["consensus_mobidb_lite", "consensus_majority", "predictor_espritz_d",
             "predictor_iupred_long", "low_complexity_seg"]
    a = idr_parse.extract_fields(api, "mobidb_api", names, 50, 1)["fields"]
    l = idr_parse.extract_fields(loc, "mobidb_local", names, 50, 1)["fields"]
    for n in names:
        assert a[n]["regions"] == l[n]["regions"], n


def test_local_missing_curated_warns_not_errors():
    loc = json.loads(LOCAL_FIXTURE.read_text().strip())
    out = idr_parse.extract_fields(loc, "mobidb_local",
                                   ["curated_disorder_merge", "plddt_scores"], 50, 1)
    assert out["fields"]["curated_disorder_merge"]["regions"] == []
    assert out["fields"]["plddt_scores"]["scores"] == []
    assert len(out["warnings"]) >= 2


def test_plddt_regions_afdb_trim40():
    conf = json.loads(AFDB_CONF_FIXTURE.read_text())
    out = idr_parse.extract_fields(conf, "afdb_confidence", ["plddt_regions"], 50, 1)
    assert out["fields"]["plddt_regions"]["regions"] == [[1, 11], [14, 14], [29, 40]]
    out70 = idr_parse.extract_fields(conf, "afdb_confidence", ["plddt_regions"], 70, 1)
    assert out70["fields"]["plddt_regions"]["regions"] == [[1, 19], [26, 40]]
    outm = idr_parse.extract_fields(conf, "afdb_confidence", ["plddt_regions"], 50, 5)
    assert outm["fields"]["plddt_regions"]["regions"] == [[1, 11], [29, 40]]


def test_plddt_scale_normalization():
    conf = json.loads(AFDB_CONF_FIXTURE.read_text())
    out = idr_parse.extract_fields(conf, "afdb_confidence", ["plddt_scores"], 50, 1)
    s = out["fields"]["plddt_scores"]
    assert s["source"] == "afdb" and s["scale"] == "0-1"
    assert s["scores"][:3] == [0.4272, 0.4359, 0.3778]
    api = json.loads(API_FIXTURE.read_text())
    sa = idr_parse.extract_fields(api, "mobidb_api", ["plddt_scores"], 50, 1)["fields"]["plddt_scores"]
    assert sa["source"] == "mobidb" and sa["scores"][:3] == [0.409, 0.424, 0.373]


def test_afdb_meta_canonical_selection():
    meta = json.loads(AFDB_META_FIXTURE.read_text())
    out = idr_parse.extract_fields(meta, "afdb_metadata", ["afdb_meta"], 50, 1, acc="P04637")
    m = out["fields"]["afdb_meta"]
    assert m["entry_id"] == "AF-P04637-F1"          # canonical,非 -9 isoform
    assert m["latest_version"] == 6 and m["global_plddt"] == 75.06


# ---------- edge cases ----------

def test_api_missing_consensus_key_tolerated():
    mini = {"acc": "MINI01", "length": 20,
            "curated-disorder-disprot": {"regions": [[1, 5]], "content_count": 5, "content_fraction": 0.25}}
    out = idr_parse.extract_fields(mini, "mobidb_api", ["consensus_mobidb_lite"], 50, 1)
    f = out["fields"]["consensus_mobidb_lite"]
    assert f["regions"] == [] and f["content_count"] == 0 and f["content_fraction"] is None
    assert len(out["warnings"]) >= 1


def test_ndjson_multi_and_acc_filter(tmp_path):
    p = tmp_path / "multi.ndjson"
    p.write_text(
        '{"acc": "S1", "length": 20, "prediction-disorder-espD": {"regions": [[1, 5]], "content_count": 5, "content_fraction": 0.25}}\n'
        '{"acc": "S2", "length": 15, "prediction-disorder-espD": {"regions": [[2, 4]], "content_count": 3, "content_fraction": 0.2}}\n'
    )
    r = run_cli(str(p), "--acc", "S2", "--fields", "meta_acc")
    assert r.returncode == 0
    out = json.loads(r.stdout)
    assert out["acc"] == "S2" and out["fields"]["meta_acc"] == "S2"
    r2 = run_cli(str(p), "--fields", "meta_acc")
    out2 = json.loads(r2.stdout)
    assert out2["record_count"] == 2 and out2["records"][0]["acc"] == "S1"
    r3 = run_cli(str(p), "--acc", "NOPE", "--fields", "meta_acc")
    assert r3.returncode == 2
    assert json.loads(r3.stdout)["error"]["code"] == "acc_not_found"


def test_subregion_features():
    loc = json.loads(LOCAL_FIXTURE.read_text().strip())
    out = idr_parse.extract_fields(loc, "mobidb_local", ["subregion_features"], 50, 1)
    feats = out["fields"]["subregion_features"]["features"]
    assert len(feats) >= 1
    for name, val in feats.items():
        assert isinstance(val["regions"], list)


def test_unknown_field_exit2():
    r = run_cli(str(API_FIXTURE), "--fields", "nope")
    assert r.returncode == 2
    assert json.loads(r.stdout)["error"]["code"] == "unknown_field"


def test_list_fields():
    r = run_cli("--list-fields")
    out = json.loads(r.stdout)
    assert out["ok"] is True
    assert len(out["fields"]) == len(idr_parse._FIELD_SPECS)
    assert all({"name", "description"} <= set(f) for f in out["fields"])


def test_conflicting_args():
    r = run_cli("--list-fields", "--fields", "meta_acc")
    assert r.returncode == 2
    assert json.loads(r.stdout)["error"]["code"] == "conflicting_args"


def test_missing_file():
    r = run_cli(str(FIXTURES / "does_not_exist.json"), "--fields", "meta_acc")
    assert r.returncode == 2
    assert json.loads(r.stdout)["error"]["code"] == "file_not_found"


def test_empty_input(tmp_path):
    p = tmp_path / "empty.json"
    p.write_text("")
    r = run_cli(str(p), "--fields", "meta_acc")
    assert r.returncode == 2
    err = json.loads(r.stdout)["error"]
    assert err["code"] == "empty_input"
    assert "本地" in err["message"]


def test_invalid_json(tmp_path):
    p = tmp_path / "bad.json"
    p.write_text("{{{")
    r = run_cli(str(p), "--fields", "meta_acc")
    assert r.returncode == 2
    assert json.loads(r.stdout)["error"]["code"] == "invalid_json"


def test_whole_file_mode(tmp_path):
    r = run_cli(str(API_FIXTURE), "--out", str(tmp_path))
    assert r.returncode == 0
    out = json.loads(r.stdout)
    assert out["ok"] is True and out["acc"] == "P04637"
    md = Path(out["md_path"]).read_text()
    assert "# IDR 预测:P04637" in md
    assert "CC BY 4.0" in md
    assert out["summary"]["gene"] == "TP53"
    assert out["summary"]["consensus"]["fraction"] == 0.341


def test_md_fields_mode():
    r = run_cli(str(API_FIXTURE), "--fields", "consensus_mobidb_lite,curated_disorder_disprot",
                "--format", "md")
    assert r.returncode == 0
    assert "| 50 | 96 |" in r.stdout
    assert "DP00086" in r.stdout


def test_unsupported_format():
    r = run_cli(str(API_FIXTURE), "--fields", "meta_acc", "--format", "xml")
    assert r.returncode == 2
    assert json.loads(r.stdout)["error"]["code"] == "unsupported_format"


def test_plddt_regions_from_api_source():
    api = json.loads(API_FIXTURE.read_text())
    out = idr_parse.extract_fields(api, "mobidb_api", ["plddt_regions"], 50, 1)
    f = out["fields"]["plddt_regions"]
    assert f["source"] == "mobidb"
    assert f["regions"] != []
    assert 0.0 <= f["fraction"] <= 1.0
    assert f["cutoff"] == 50
