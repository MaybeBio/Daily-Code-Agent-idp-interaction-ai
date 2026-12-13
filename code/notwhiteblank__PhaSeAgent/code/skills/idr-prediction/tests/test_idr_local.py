import json
import subprocess
import sys
from pathlib import Path

import pytest

SKILL_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SKILL_DIR / "scripts"))
import idr_local

CALMOD = ("MADQLTEEQIAEFKEAFSLFDKDGDGTITTKELGTVMRSLGQNPTEAELQDMINEVDADGNGTIDFPEFLTMM"
          "ARKMKDTDSEEEIREAFRVFDKDGNGYISAAELRHVMTNLGEKLTDEEVDEMIREADIDGDGQVNYEEFVQMMTAK")


def test_read_fasta_multi(tmp_path):
    p = tmp_path / "in.fasta"
    p.write_text(">A\nMKVLA\n>B desc here\n" + CALMOD + "\n")
    recs = idr_local.read_fasta(p.read_text())
    assert [r[0] for r in recs] == ["A", "B"]
    assert recs[1][1] == CALMOD


def test_read_fasta_bare_sequence(tmp_path):
    recs = idr_local.read_fasta("MKVLAKPKESPTSGK\n")
    assert recs == [("query", "MKVLAKPKESPTSGK")]


def test_read_fasta_invalid():
    with pytest.raises(idr_local.LocalError) as e:
        idr_local.read_fasta("")
    assert e.value.code == "bad_fasta"
    with pytest.raises(idr_local.LocalError):
        idr_local.read_fasta(">A\nMKV123XBJZ\n")


def test_probe_order(monkeypatch):
    # 显式 --python 最优先;其次当前解释器依赖齐备;再次缓存 venv
    monkeypatch.setattr(idr_local, "_deps_importable", lambda py: py == "/fake/.venv/bin/python")
    python, mode = idr_local.resolve_python(explicit=None, cache_dir="/fake")
    assert (python, mode) == ("/fake/.venv/bin/python", "cache-venv")
    monkeypatch.setattr(idr_local, "_deps_importable", lambda py: py == sys.executable)
    python, mode = idr_local.resolve_python(explicit=None, cache_dir="/fake")
    assert (python, mode) == (sys.executable, "current-interpreter")
    python, mode = idr_local.resolve_python(explicit="/opt/x/python", cache_dir="/fake")
    assert (python, mode) == ("/opt/x/python", "explicit")


def test_env_not_ready(monkeypatch):
    monkeypatch.setattr(idr_local, "_deps_importable", lambda py: False)
    with pytest.raises(idr_local.LocalError) as e:
        idr_local.resolve_python(explicit=None, cache_dir="/nonexistent-cache")
    assert e.value.code == "env_not_ready"
    assert "setup_env.sh" in e.value.message


def test_source_unavailable(monkeypatch, tmp_path):
    monkeypatch.setattr(idr_local, "_deps_importable", lambda py: True)
    with pytest.raises(idr_local.LocalError) as e:
        idr_local.resolve_source(explicit=None, cache_dir=str(tmp_path))
    assert e.value.code == "source_unavailable"


# ---- 真实冒烟(环境就绪才跑;CI/无环境自动跳过)----
def _env_ready():
    try:
        out = subprocess.run(["bash", str(SKILL_DIR / "scripts/setup_env.sh"), "--check"],
                             capture_output=True, text=True, timeout=60)
        return json.loads(out.stdout).get("ok") is True
    except Exception:
        return False


@pytest.mark.skipif(not _env_ready(), reason="mobidb-lite 环境未就绪(先跑 scripts/setup_env.sh)")
def test_real_smoke_calmod(tmp_path):
    fasta = tmp_path / "calmod.fasta"
    fasta.write_text(">CALMOD_TEST\n" + CALMOD + "\n")
    out = tmp_path / "calmod.ndjson"
    result = subprocess.run(
        [sys.executable, str(SKILL_DIR / "scripts/idr_local.py"), str(fasta),
         "--out", str(out), "--tempdir", str(tmp_path)],
        capture_output=True, text=True, timeout=300)
    payload = json.loads(result.stdout)
    assert payload["ok"] is True and payload["seq_count"] == 1
    rec = json.loads(out.read_text().splitlines()[0])
    assert rec["acc"] == "CALMOD_TEST" and rec["length"] == 149
    assert "prediction-disorder-mobidb_lite" in rec or "prediction-disorder-espD" in rec
