import datetime as dt, os, subprocess
from scripts import archive

class _FakeR:
    def __init__(self, code, out):
        self.returncode = code
        self.stdout = out

def test_threshold_filters_and_sorts():
    scored = [
        {"full_name": "a/b", "score": 3},
        {"full_name": "c/d", "score": 9},
        {"full_name": "e/f", "score": None},
        {"full_name": "g/h", "score": 5},
    ]
    out = archive.threshold(scored, 5)
    assert [r["full_name"] for r in out] == ["c/d", "g/h"]

def test_repo_dir(monkeypatch, tmp_path):
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))
    assert archive.repo_dir("MaybeBio/GhResearcher") == str(tmp_path / "code" / "MaybeBio__GhResearcher")

def test_run_archives_only_threshold(monkeypatch, tmp_path):
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))
    scored = [
        {"full_name": "hi/a", "score": 9, "one_liner": "x", "pushed_at": "t"},
        {"full_name": "lo/b", "score": 2, "one_liner": "y", "pushed_at": "t"},
    ]
    archive.common.dump_json(str(tmp_path / "data" / "scored" / "2026-10-05.json"), scored)
    copy_calls, wiki_calls = [], []
    out = archive.run({"llm": {"min_score": 5}}, "2026-10-05",
                      copy=lambda fn, d: copy_calls.append(fn) or True,
                      wiki=lambda s, fn, d: wiki_calls.append((s, fn)) or True)
    assert [r["full_name"] for r in out] == ["hi/a"]
    assert copy_calls == ["hi/a"]
    assert sorted(s for s, _ in wiki_calls) == ["codewiki", "deepwiki", "zread"]
    saved = archive.common.load_json(str(tmp_path / "data" / "archive" / "2026-10-05.json"))
    assert [r["full_name"] for r in saved] == ["hi/a"]
    assert saved[0]["copy_ok"] is True

def test_run_isolates_clone_failure(monkeypatch, tmp_path):
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))
    archive.common.dump_json(str(tmp_path / "data" / "scored" / "2026-10-05.json"),
                             [{"full_name": "a/b", "score": 8, "one_liner": "x"}])
    out = archive.run({"llm": {"min_score": 5}}, "2026-10-05",
                      copy=lambda fn, d: False, wiki=lambda s, fn, d: "ok")
    assert out[0]["copy_ok"] is False
    assert out[0]["wikis"]["deepwiki"] == "ok"   # wiki 仍继续

def test_run_isolates_wiki_failure(monkeypatch, tmp_path):
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))
    archive.common.dump_json(str(tmp_path / "data" / "scored" / "2026-10-05.json"),
                             [{"full_name": "a/b", "score": 8, "one_liner": "x"}])
    out = archive.run({"llm": {"min_score": 5}}, "2026-10-05",
                      copy=lambda fn, d: True,
                      wiki=lambda s, fn, d: "ok" if s != "zread" else "failed")
    assert out[0]["wikis"] == {"deepwiki": "ok", "codewiki": "ok", "zread": "failed"}

def test_run_overwrites_existing_dir(monkeypatch, tmp_path):
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))
    archive.common.dump_json(str(tmp_path / "data" / "scored" / "2026-10-05.json"),
                             [{"full_name": "a/b", "score": 8, "one_liner": "x"}])
    base = str(tmp_path / "code" / "a__b")
    os.makedirs(os.path.join(base, "code"), exist_ok=True)
    open(os.path.join(base, "code", "stale.txt"), "w").write("old")
    def fake_copy(fn, dest):
        os.makedirs(dest, exist_ok=True)
        open(os.path.join(dest, "fresh.txt"), "w").write("new")
        return True
    def fake_wiki(src, fn, dest):
        os.makedirs(dest, exist_ok=True)
        return True
    archive.run({"llm": {"min_score": 5}}, "2026-10-05", copy=fake_copy, wiki=fake_wiki)
    assert not os.path.exists(os.path.join(base, "code", "stale.txt"))
    assert os.path.exists(os.path.join(base, "code", "fresh.txt"))

def test_run_defaults_min_score_when_absent(monkeypatch, tmp_path):
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))
    archive.common.dump_json(str(tmp_path / "data" / "scored" / "2026-10-05.json"),
                             [{"full_name": "a/b", "score": 4, "one_liner": "x"},
                              {"full_name": "c/d", "score": 6, "one_liner": "y"}])
    out = archive.run({}, "2026-10-05", copy=lambda fn, d: True, wiki=lambda s, fn, d: True)
    assert [r["full_name"] for r in out] == ["c/d"]

def test_run_missing_scored_yields_empty(monkeypatch, tmp_path):
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))
    calls = []
    out = archive.run({"llm": {"min_score": 5}}, "2026-10-05",
                      copy=lambda fn, d: calls.append(fn) or True,
                      wiki=lambda s, fn, d: calls.append(s) or True)
    assert out == [] and calls == []

def test_run_budget_skips_remaining(monkeypatch, tmp_path):
    """墙钟预算到点后剩余仓库标记 skipped 并落盘。"""
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))
    archive.common.dump_json(
        str(tmp_path / "data" / "scored" / "2026-10-05.json"),
        [{"full_name": n, "score": 8, "one_liner": "x"} for n in ("a/b", "c/d", "e/f")])
    ticks = iter([0.0, 0.0, 5.0, 5.0])
    monkeypatch.setattr(archive, "_now", lambda: next(ticks, 5.0))
    copy_calls = []
    out = archive.run({"llm": {"min_score": 5},
                       "archive": {"concurrency": 1, "max_seconds": 2}},
                      "2026-10-05",
                      copy=lambda fn, d: copy_calls.append(fn) or True,
                      wiki=lambda s, fn, d: "ok")
    assert copy_calls == ["a/b"]
    assert len(out) == 3
    assert out[1]["wikis"]["deepwiki"] == "skipped"
    saved = archive.common.load_json(
        str(tmp_path / "data" / "archive" / "2026-10-05.json"))
    assert saved[1]["wikis"]["deepwiki"] == "skipped"


def test_run_checkpoints_partial_results(monkeypatch, tmp_path):
    """跑一半被杀时,已完成的归档记录必须已经落盘。"""
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))
    archive.common.dump_json(
        str(tmp_path / "data" / "scored" / "2026-10-05.json"),
        [{"full_name": n, "score": 8, "one_liner": "x"} for n in ("a/b", "c/d")])
    seen = {}
    def fake_copy(fn, d):
        if fn == "c/d":
            seen["saved"] = archive.common.load_json(
                str(tmp_path / "data" / "archive" / "2026-10-05.json"))
        return True
    archive.run({"llm": {"min_score": 5},
                 "archive": {"concurrency": 1, "checkpoint_every": 1}},
                "2026-10-05", copy=fake_copy, wiki=lambda s, fn, d: "ok")
    assert seen["saved"][0]["copy_ok"] is True
    assert seen["saved"][1]["wikis"]["deepwiki"] == "pending"


def test_run_respects_configured_wiki_sources(monkeypatch, tmp_path):
    """codewiki 实测 99.8% 不可导出,配置里可以关掉它。"""
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))
    archive.common.dump_json(
        str(tmp_path / "data" / "scored" / "2026-10-05.json"),
        [{"full_name": "a/b", "score": 8, "one_liner": "x"}])
    calls = []
    out = archive.run({"llm": {"min_score": 5},
                       "archive": {"wiki_sources": ["zread"]}},
                      "2026-10-05", copy=lambda fn, d: True,
                      wiki=lambda s, fn, d: calls.append(s) or "ok")
    assert calls == ["zread"]
    assert out[0]["wikis"] == {"zread": "ok"}


def test_run_accepts_scalar_wiki_sources(monkeypatch, tmp_path):
    """配置写成 wiki_sources: zread 时不能被当成字符列表。"""
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))
    archive.common.dump_json(
        str(tmp_path / "data" / "scored" / "2026-10-05.json"),
        [{"full_name": "a/b", "score": 8, "one_liner": "x"}])
    calls = []
    out = archive.run({"llm": {"min_score": 5},
                       "archive": {"wiki_sources": "zread"}},
                      "2026-10-05", copy=lambda fn, d: True,
                      wiki=lambda s, fn, d: calls.append(s) or "ok")
    assert calls == ["zread"]
    assert out[0]["wikis"] == {"zread": "ok"}


def test_clone_repo_command(monkeypatch):
    captured = {}
    def fake_run(cmd, **kw):
        captured["cmd"] = cmd
    monkeypatch.setattr(archive.subprocess, "run", fake_run)
    assert archive.clone_repo("a/b", "/dest") is True
    assert captured["cmd"] == ["degit", "a/b", "/dest", "--force"]

def test_clone_repo_strips_only_lfs_gitattributes(monkeypatch, tmp_path):
    dest = tmp_path / "code"
    (dest / "sub").mkdir(parents=True)
    (dest / "sub" / ".gitattributes").write_text("*.eqx filter=lfs diff=lfs merge=lfs -text\n")
    (dest / ".gitattributes").write_text("* text=auto\n")
    monkeypatch.setattr(archive.subprocess, "run", lambda cmd, **kw: None)
    assert archive.clone_repo("a/b", str(dest)) is True
    assert not (dest / "sub" / ".gitattributes").exists()   # LFS 声明被删
    assert (dest / ".gitattributes").exists()               # 普通属性保留

def test_clone_repo_git_fallback_skips_lfs_smudge(monkeypatch, tmp_path):
    seen = {}
    def fail_degit(cmd, **kw):
        if cmd[0] == "degit":
            raise RuntimeError("degit tarball 404")
        seen["env"] = kw.get("env")
    monkeypatch.setattr(archive.subprocess, "run", fail_degit)
    monkeypatch.setattr(archive.time, "sleep", lambda s: None)
    assert archive.clone_repo("a/b", str(tmp_path / "d")) is True
    assert seen["env"]["GIT_LFS_SKIP_SMUDGE"] == "1"

def test_export_wiki_command(monkeypatch):
    captured = []
    monkeypatch.setattr(archive.subprocess, "run",
                        lambda cmd, **kw: captured.append(cmd) or None)
    archive.export_wiki("codewiki", "a/b", "/dest")
    assert captured == [["repowiki-cli", "codewiki", "cp", "a/b", "/dest"]]

def test_wiki_dest_uses_google_code_wiki_for_codewiki(monkeypatch, tmp_path):
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))
    archive.common.dump_json(str(tmp_path / "data" / "scored" / "2026-10-05.json"),
                             [{"full_name": "a/b", "score": 8, "one_liner": "x"}])
    dests = {}
    def fake_copy(fn, dest):
        return True
    def fake_wiki(src, fn, dest):
        dests[src] = dest
        return True
    archive.run({"llm": {"min_score": 5}}, "2026-10-05", copy=fake_copy, wiki=fake_wiki)
    assert dests["deepwiki"].endswith(os.path.join("wikis", "2026-10-05", "deepwiki"))
    assert dests["zread"].endswith(os.path.join("wikis", "2026-10-05", "zread"))
    assert dests["codewiki"].endswith(os.path.join("wikis", "2026-10-05", "google_code_wiki"))

def test_archive_one_reuses_stale_wiki(monkeypatch, tmp_path):
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))
    base = archive.repo_dir("a/b")
    prev = os.path.join(base, "wikis", "2026-09-28", "deepwiki")
    os.makedirs(prev, exist_ok=True)
    open(os.path.join(prev, "llms.txt"), "w").write("old")
    calls = []
    out = archive.archive_one(
        {"full_name": "a/b", "score": 8, "one_liner": "x"},
        copy=lambda fn, d: True,
        wiki=lambda s, fn, d: calls.append(s) or "ok",
        date="2026-10-05",
        stat_date=lambda s, fn: dt.date(2026, 9, 1),   # 过期 → 复用旧快照
        in_week=lambda d: False)
    assert out["wikis"]["deepwiki"] == "reused"
    assert "deepwiki" not in calls
    assert sorted(calls) == ["codewiki", "zread"]
    assert open(os.path.join(prev, "llms.txt")).read() == "old"
    assert not os.path.isdir(os.path.join(base, "wikis", "2026-10-05", "deepwiki"))

def test_archive_one_refreshes_fresh_wiki(monkeypatch, tmp_path):
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))
    base = archive.repo_dir("a/b")
    prev = os.path.join(base, "wikis", "2026-09-28", "deepwiki")
    os.makedirs(prev, exist_ok=True)
    open(os.path.join(prev, "llms.txt"), "w").write("old")
    calls = []
    out = archive.archive_one(
        {"full_name": "a/b", "score": 8, "one_liner": "x"},
        copy=lambda fn, d: True,
        wiki=lambda s, fn, d: calls.append(s) or "ok",
        date="2026-10-05",
        stat_date=lambda s, fn: dt.date(2026, 10, 6),   # 本周 → 重拉新快照
        in_week=lambda d: True)
    assert out["wikis"]["deepwiki"] == "ok"
    assert "deepwiki" in calls
    assert open(os.path.join(prev, "llms.txt")).read() == "old"   # 旧快照仍保留

def test_archive_one_reuses_when_stat_fails_but_dir_exists(monkeypatch, tmp_path):
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))
    base = archive.repo_dir("a/b")
    os.makedirs(os.path.join(base, "wikis", "2026-09-28", "zread"), exist_ok=True)
    calls = []
    out = archive.archive_one(
        {"full_name": "a/b", "score": 8, "one_liner": "x"},
        copy=lambda fn, d: True,
        wiki=lambda s, fn, d: calls.append(s) or "ok",
        date="2026-10-05",
        stat_date=lambda s, fn: None,              # stat 失败 → 保守复用旧快照
        in_week=lambda d: False)
    assert out["wikis"]["zread"] == "reused"
    assert "zread" not in calls

def test_archive_one_cp_when_no_old_dir(monkeypatch, tmp_path):
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))
    calls = []
    out = archive.archive_one(
        {"full_name": "a/b", "score": 8, "one_liner": "x"},
        copy=lambda fn, d: True,
        wiki=lambda s, fn, d: calls.append(s) or "ok",
        date="2026-10-05",
        stat_date=lambda s, fn: dt.date(2026, 9, 1),   # 过期但无旧快照 → 仍要拉
        in_week=lambda d: False)
    assert out["wikis"]["deepwiki"] == "ok"
    assert sorted(calls) == ["codewiki", "deepwiki", "zread"]

def test_run_appends_snapshot_never_deletes_old(monkeypatch, tmp_path):
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))
    for date in ("2026-10-05", "2026-10-12"):
        archive.common.dump_json(str(tmp_path / "data" / "scored" / f"{date}.json"),
                                 [{"full_name": "a/b", "score": 8, "one_liner": "x"}])
    def fake_copy(fn, dest):
        os.makedirs(dest, exist_ok=True)
        return True
    def fake_wiki(src, fn, dest):
        os.makedirs(dest, exist_ok=True)
        open(os.path.join(dest, "page.md"), "w").write(src)
        return True
    archive.run({"llm": {"min_score": 5}}, "2026-10-05", copy=fake_copy, wiki=fake_wiki)
    archive.run({"llm": {"min_score": 5}}, "2026-10-12", copy=fake_copy, wiki=fake_wiki)
    base = archive.repo_dir("a/b")
    assert os.path.isfile(os.path.join(base, "wikis", "2026-10-05", "deepwiki", "page.md"))
    assert os.path.isfile(os.path.join(base, "wikis", "2026-10-12", "deepwiki", "page.md"))

def test_in_week():
    assert archive._in_week(dt.date(2026, 10, 5), "2026-10-08") is True   # 本周一
    assert archive._in_week(dt.date(2026, 10, 11), "2026-10-08") is True  # 本周日
    assert archive._in_week(dt.date(2026, 10, 4), "2026-10-08") is False  # 上周日
    assert archive._in_week(None, "2026-10-08") is False
    assert archive._in_week(dt.date(2026, 10, 5), "bad") is False

def test_stat_date_deepwiki(monkeypatch):
    monkeypatch.setattr(archive.subprocess, "run",
                        lambda cmd, **kw: _FakeR(0, '{"command":"stat","repo":"a/b","data":{"last_modified":"2026-10-01T00:00:00Z"}}'))
    assert archive._stat_date("deepwiki", "a/b") == dt.date(2026, 10, 1)

def test_stat_date_zread_epoch(monkeypatch):
    monkeypatch.setattr(archive.subprocess, "run",
                        lambda cmd, **kw: _FakeR(0, '{"repo":"a/b","command":"stat","data":{"updated_at": 1760000000}}'))
    assert archive._stat_date("zread", "a/b") == dt.datetime.fromtimestamp(1760000000, tz=dt.timezone.utc).date()

def test_stat_date_codewiki_resolves_sha(monkeypatch):
    def fake(cmd, **kw):
        if cmd[0] == "repowiki-cli":
            return _FakeR(0, '{"repo":"a/b","command":"stat","commit":"abc123"}')
        return _FakeR(0, "2026-10-02T03:04:05Z")
    monkeypatch.setattr(archive.subprocess, "run", fake)
    assert archive._stat_date("codewiki", "a/b") == dt.date(2026, 10, 2)

def test_clone_repo_falls_back_to_git_then_gives_up(monkeypatch, capsys):
    calls = []
    def boom(cmd, **kw):
        calls.append(cmd)
        raise RuntimeError("net")
    monkeypatch.setattr(archive.subprocess, "run", boom)
    monkeypatch.setattr(archive.time, "sleep", lambda s: None)
    assert archive.clone_repo("a/b", "/d") is False
    assert len(calls) == 10                             # degit 5 次 + git 回退 5 次
    assert calls[0][0] == "degit" and calls[5][0] == "git"
    assert "[clone failed]" in capsys.readouterr().err  # 不再静默

def test_clone_repo_falls_back_to_git_on_degit_failure(monkeypatch):
    calls = []
    def fail_degit(cmd, **kw):
        calls.append(cmd)
        if cmd[0] == "degit":
            raise RuntimeError("degit tarball 404")
    monkeypatch.setattr(archive.subprocess, "run", fail_degit)
    monkeypatch.setattr(archive.time, "sleep", lambda s: None)
    assert archive.clone_repo("a/b", "/d") is True
    assert calls[-1][:3] == ["git", "clone", "--depth"]

def test_clone_repo_permanent_errors_break_early(monkeypatch):
    calls = []
    def boom(cmd, **kw):
        calls.append(cmd)
        raise subprocess.CalledProcessError(1, cmd, stderr="404 Not Found")
    monkeypatch.setattr(archive.subprocess, "run", boom)
    monkeypatch.setattr(archive.time, "sleep", lambda s: None)
    assert archive.clone_repo("a/b", "/d") is False
    assert len(calls) == 2                              # degit 1 + git 1,永久失败不再重试

def test_clone_repo_retries_then_succeeds(monkeypatch):
    n = {"i": 0}
    def flaky(cmd, **kw):
        n["i"] += 1
        if n["i"] == 1:
            raise RuntimeError("transient")
    monkeypatch.setattr(archive.subprocess, "run", flaky)
    monkeypatch.setattr(archive.time, "sleep", lambda s: None)
    assert archive.clone_repo("a/b", "/d") is True
    assert n["i"] == 2

def test_run_archives_all_keepers_concurrently(monkeypatch, tmp_path):
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))
    scored = [{"full_name": f"o{i}/r", "score": 8, "one_liner": "x"} for i in range(6)]
    archive.common.dump_json(str(tmp_path / "data" / "scored" / "2026-10-05.json"), scored)
    out = archive.run({"llm": {"min_score": 5}, "archive": {"concurrency": 3}}, "2026-10-05",
                      copy=lambda fn, d: True, wiki=lambda s, fn, d: True)
    assert sorted(r["full_name"] for r in out) == sorted(r["full_name"] for r in scored)

def test_run_isolates_raising_archive(monkeypatch, tmp_path):
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))
    archive.common.dump_json(str(tmp_path / "data" / "scored" / "2026-10-05.json"),
                             [{"full_name": "a/b", "score": 8, "one_liner": "x"}])
    def raise_clone(fn, dest):
        raise RuntimeError("boom")
    out = archive.run({"llm": {"min_score": 5}}, "2026-10-05", copy=raise_clone,
                      wiki=lambda s, fn, d: "ok")
    assert out[0]["copy_ok"] is False
    assert out[0]["wikis"] == {"deepwiki": "failed", "codewiki": "failed", "zread": "failed"}

def test_export_wiki_returns_ok(monkeypatch):
    monkeypatch.setattr(archive.subprocess, "run", lambda cmd, **kw: None)
    assert archive.export_wiki("deepwiki", "a/b", "/d") == "ok"

def test_export_wiki_not_indexed(monkeypatch):
    def boom(cmd, **kw):
        raise subprocess.CalledProcessError(1, cmd, stderr="404 not indexed")
    monkeypatch.setattr(archive.subprocess, "run", boom)
    monkeypatch.setattr(archive.time, "sleep", lambda s: None)
    assert archive.export_wiki("deepwiki", "a/b", "/d") == "not_indexed"

def test_export_wiki_transient_failed(monkeypatch):
    def boom(cmd, **kw):
        raise RuntimeError("net")
    monkeypatch.setattr(archive.subprocess, "run", boom)
    monkeypatch.setattr(archive.time, "sleep", lambda s: None)
    assert archive.export_wiki("deepwiki", "a/b", "/d") == "failed"

def test_export_wiki_zread_submits_when_not_indexed(monkeypatch):
    def fake(cmd, **kw):
        if "cp" in cmd:
            raise subprocess.CalledProcessError(1, cmd, stderr="404 not indexed")
        return None  # submit 成功
    monkeypatch.setattr(archive.subprocess, "run", fake)
    monkeypatch.setattr(archive.time, "sleep", lambda s: None)
    monkeypatch.setenv("ZREAD_TOKEN", "tok")
    assert archive.export_wiki("zread", "a/b", "/d") == "submitted"

def test_export_wiki_zread_submit_skipped_without_token(monkeypatch):
    def fake(cmd, **kw):
        if "cp" in cmd:
            raise subprocess.CalledProcessError(1, cmd, stderr="404 not indexed")
        raise AssertionError("submit 不该被调用")
    monkeypatch.setattr(archive.subprocess, "run", fake)
    monkeypatch.setattr(archive.time, "sleep", lambda s: None)
    monkeypatch.delenv("ZREAD_TOKEN", raising=False)
    assert archive.export_wiki("zread", "a/b", "/d") == "not_indexed"

def test_clone_repo_drops_git_dir(monkeypatch, tmp_path):
    dest = tmp_path / "code"
    (dest / ".git").mkdir(parents=True)
    (dest / "a.py").write_text("x")
    monkeypatch.setattr(archive.subprocess, "run", lambda cmd, **kw: None)
    assert archive.clone_repo("a/b", str(dest)) is True
    assert not (dest / ".git").exists() and (dest / "a.py").exists()

def test_select_entries_keeps_source_drops_data():
    entries = [
        {"path": "src/a.py", "size": 100},
        {"path": "data/small.json", "size": 1000},
        {"path": "data/big.json", "size": 400 * 1024},
        {"path": "weights/w.pt", "size": 10 ** 9},
        {"path": "Makefile", "size": 200},
        {"path": "README.md", "size": 5000},
        {"path": "docs/fig.png", "size": 10 ** 6},
        {"path": "vendor/sub", "size": 0, "type": "commit"},
    ]
    keep, omitted = archive.select_entries(entries, "code")
    assert [k["path"] for k in keep] == ["src/a.py", "Makefile", "README.md"]
    reasons = {o["path"]: o["reason"] for o in omitted}
    assert reasons["data/small.json"] == "后缀不在白名单"
    assert reasons["data/big.json"] == "后缀不在白名单"
    assert reasons["weights/w.pt"] == "后缀不在白名单"
    assert reasons["docs/fig.png"] == "后缀不在白名单"
    assert reasons["vendor/sub"] == "子模块未拉取"

def test_select_entries_readme_only():
    entries = [{"path": "README.md", "size": 10},
               {"path": "README_zh.md", "size": 10},
               {"path": "a.py", "size": 10}]
    keep, omitted = archive.select_entries(entries, "readme")
    assert [k["path"] for k in keep] == ["README.md", "README_zh.md"]
    assert all(o["reason"] == "仅保留 README" for o in omitted)

def test_readme_variants_classified_as_readme():
    for p in ("README.md", "readme.txt", "README_zh.md", "README-zh-CN.md",
              "README.ch.md", "ReadMe.MD", "README.rst", "README"):
        assert archive._classify(p) == "readme", p

def test_readme_generator_is_source_not_readme():
    assert archive._classify("readme_generator.py") == "source"

def test_build_names_and_prefixes():
    for p in ("requirements.txt", "requirements-dev.txt", "environment.yml",
              "constraints.txt", "pyproject.toml", "package.json",
              "Cargo.toml", "Makefile", "Dockerfile", "setup.py"):
        assert archive._classify(p) == "build", p

def test_config_extensions_are_build():
    for p in ("config.yaml", "settings.toml", "a.ini", "b.cfg", "c.conf",
              "poetry.lock"):
        assert archive._classify(p) == "build", p

def test_docs_by_name_and_ext():
    for p in ("LICENSE", "LICENSE.txt", "CHANGELOG.txt", "CONTRIBUTING.md",
              "docs/guide.md", "paper.tex", "refs.bib"):
        assert archive._classify(p) == "docs", p

def test_generic_data_files_dropped():
    for p in ("data/a.txt", "run.log", "data.csv", "data.tsv", "data.json",
              "data.xml", "config.json"):
        assert archive._classify(p) is None, p

def test_sparse_pattern_escapes_glob_chars():
    assert archive._sparse_pattern("a/[x].py") == "/a/\\[x\\].py"

def test_rewrite_md_relative_image_and_link():
    md = ("![logo](./figs/logo.svg)\n"
          "[guide](docs/guide.md#intro)\n"
          "![abs](https://x/y.png)\n"
          "[anchor](#top)\n")
    out = archive.rewrite_md(md, "README.md", "o/r")
    assert "https://github.com/o/r/raw/HEAD/figs/logo.svg" in out
    assert "https://github.com/o/r/blob/HEAD/docs/guide.md#intro" in out
    assert "(https://x/y.png)" in out and "(#top)" in out

def test_rewrite_md_nested_and_parent_paths():
    out = archive.rewrite_md("![](../assets/a.png)\n", "docs/sub/guide.md", "o/r")
    assert "https://github.com/o/r/raw/HEAD/docs/assets/a.png" in out
    assert "https://github.com/o/r/raw/HEAD/../../a.png" not in out

def test_rewrite_md_reference_html_and_fence():
    md = ('[id]: ./img/a.png\n'
          '<img src="pics/b.png">\n'
          '<a href="docs/x.md">x</a>\n'
          '```\n'
          '![x](./fenced.png)\n'
          '```\n')
    out = archive.rewrite_md(md, "README.md", "o/r")
    assert "[id]: https://github.com/o/r/raw/HEAD/img/a.png" in out
    assert 'src="https://github.com/o/r/raw/HEAD/pics/b.png"' in out
    assert 'href="https://github.com/o/r/blob/HEAD/docs/x.md"' in out
    assert "https://github.com/o/r/raw/HEAD/fenced.png" not in out

def test_make_copy_dispatch(monkeypatch):
    calls = []
    monkeypatch.setattr(archive, "clone_repo",
                        lambda fn, d: calls.append("full") or True)
    monkeypatch.setattr(archive, "copy_corpus",
                        lambda fn, d, mode, date: calls.append(mode) or True)
    assert archive._make_copy("full", "2026-10-05")("a/b", "/d") is True
    assert archive._make_copy("readme", "2026-10-05")("a/b", "/d") is True
    assert calls == ["full", "readme"]

def test_run_records_copy_mode(monkeypatch, tmp_path):
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))
    archive.common.dump_json(str(tmp_path / "data" / "scored" / "2026-10-05.json"),
                             [{"full_name": "a/b", "score": 8, "one_liner": "x"}])
    out = archive.run({"llm": {"min_score": 5}, "archive": {"repo_copy": "readme"}},
                      "2026-10-05", copy=lambda fn, d: True,
                      wiki=lambda s, fn, d: True)
    assert out[0]["copy"] == "readme"

def test_write_manifest_lists_kept_and_omitted(tmp_path):
    keep = [{"path": "a.py", "size": 100, "class": "source"},
            {"path": "README.md", "size": 200, "class": "readme"}]
    omitted = [{"path": "spec/big.h5", "size": 1024 * 1024,
                "reason": "后缀不在白名单"}]
    archive._write_manifest(str(tmp_path), "o/r", "code", keep, omitted,
                            "abc123def456", "2026-10-05")
    text = (tmp_path / "MANIFEST.md").read_text()
    assert "代码摘录" in text
    assert "`a.py`" not in text and "a.py" not in text.split("## 省略")[0].replace("1 KB", "")
    assert "spec/big.h5" in text
    assert "https://github.com/o/r/raw/HEAD/spec/big.h5" in text
    assert "https://github.com/o/r/commit/abc123def456" in text

def test_rewrite_md_skips_documenter_ref():
    md = "[x](@ref)\n[y](@ref foo)\n"
    assert archive.rewrite_md(md, "docs/a.md", "o/r") == md

def test_select_entries_source_cap_is_2mb():
    entries = [{"path": "big.py", "size": 3 * 1024 * 1024},
               {"path": "ok.py", "size": 1024 * 1024}]
    keep, omitted = archive.select_entries(entries, "code")
    assert [k["path"] for k in keep] == ["ok.py"]
    assert omitted == [{"path": "big.py", "size": 3 * 1024 * 1024,
                        "reason": "超过大小上限"}]

def test_ipynb_and_readme_unlimited():
    entries = [{"path": "nb.ipynb", "size": 8 * 1024 * 1024},
               {"path": "README.md", "size": 10 * 1024 * 1024},
               {"path": "big.py", "size": 3 * 1024 * 1024}]
    keep, omitted = archive.select_entries(entries, "code")
    assert [k["path"] for k in keep] == ["nb.ipynb", "README.md"]
    assert omitted == [{"path": "big.py", "size": 3 * 1024 * 1024,
                        "reason": "超过大小上限"}]

def test_docs_and_build_cap_is_1mb():
    entries = [{"path": "docs/guide.md", "size": 2 * 1024 * 1024},
               {"path": "docs/small.md", "size": 500 * 1024},
               {"path": "config.yaml", "size": 2 * 1024 * 1024},
               {"path": "config-small.yaml", "size": 100 * 1024}]
    keep, omitted = archive.select_entries(entries, "code")
    assert [k["path"] for k in keep] == ["docs/small.md", "config-small.yaml"]
    assert {o["path"] for o in omitted} == {"docs/guide.md", "config.yaml"}

def test_script_and_doc_extensions_whitelisted():
    for p in ("run.pbs", "plot.plt", "notes.rmd", "a.mli", "job.slurm"):
        assert archive._classify(p) is not None

def test_render_tree_nested():
    out = archive._render_tree(["src/a.py", "README.md"])
    assert out.startswith("# 目录树")
    assert "├── src/" in out
    assert "│   └── a.py" in out
    assert "└── README.md" in out

def test_render_tree_empty():
    assert "空仓库" in archive._render_tree([])

def test_render_tree_truncates_to_limit():
    out = archive._render_tree(["a.py", "b.py"], limit=1)
    assert "共 2 个文件,只显示前 1 个" in out
    assert "└── a.py" in out
    assert "b.py" not in out

def test_render_tree_truncated_note():
    assert "已被 tree API 截断" in archive._render_tree(["a.py"], truncated=True)

def test_copy_readme_writes_readme_and_tree(monkeypatch, tmp_path):
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))

    def fake_json(cmd):
        url = cmd[2]
        if url == "repos/o/r/readme":
            return {"name": "README.md",
                    "content": archive.base64.b64encode(
                        b"# Hi\n![x](./a.png)\n").decode(),
                    "size": 10}
        if url == "repos/o/r/git/trees/HEAD?recursive=1":
            return {"tree": [{"path": "src/a.py", "type": "blob", "size": 1},
                             {"path": "README.md", "type": "blob", "size": 1}],
                    "truncated": False}
        raise AssertionError(url)

    monkeypatch.setattr(archive, "_run_json", fake_json)
    monkeypatch.setattr(archive, "_run_text", lambda cmd: "abc123def456")
    base = tmp_path / "code" / "o__r"
    assert archive._copy_readme("o/r", str(base / "code"), "2026-10-05") is True
    readme = (base / "code" / "README.md").read_text()
    assert "https://github.com/o/r/raw/HEAD/a.png" in readme
    tree = (base / "code" / "TREE.md").read_text()
    assert "src/" in tree and "a.py" in tree and "README.md" in tree
    manifest = (base / "MANIFEST.md").read_text()
    assert "TREE.md" in manifest and "abc123def456" in manifest


def test_run_noagent_archives_only_watchlist(monkeypatch, tmp_path):
    monkeypatch.setattr(archive.common, "ROOT", str(tmp_path))
    scored = [
        {"full_name": "wl/a", "score": None, "one_liner": "d", "source": "watchlist", "stars": 5},
        {"full_name": "srch/b", "score": None, "one_liner": "d", "source": "search", "stars": 9},
        {"full_name": "wl/c", "score": None, "one_liner": "d", "source": "watchlist", "stars": 1},
    ]
    archive.common.dump_json(str(tmp_path / "data" / "scored" / "2026-10-05.json"), scored)
    copy_calls = []
    out = archive.run({"llm": {"enabled": False}}, "2026-10-05",
                      copy=lambda fn, d: copy_calls.append(fn) or True,
                      wiki=lambda s, fn, d: True)
    assert [r["full_name"] for r in out] == ["wl/a", "wl/c"]    # watchlist 按 stars 降序
    assert set(copy_calls) == {"wl/a", "wl/c"}                  # 并发下 copy 顺序不保证,只断言集合


# ── wiki 错误分类 / 超时(2026-11 修复) ──────────────────────────────

def test_zread_no_wiki_id_is_not_indexed_and_submits(monkeypatch):
    """zread 未索引时文案是 "no wiki_id for X",必须识别为 not_indexed 并触发 submit。"""
    calls = []

    def fake(cmd, **kw):
        calls.append(cmd)
        if "cp" in cmd:
            raise subprocess.CalledProcessError(1, cmd, stderr="no wiki_id for a/b")
        return None  # submit 成功

    monkeypatch.setattr(archive.subprocess, "run", fake)
    monkeypatch.setattr(archive.time, "sleep", lambda s: None)
    monkeypatch.setenv("ZREAD_TOKEN", "tok")
    assert archive.export_wiki("zread", "a/b", "/d") == "submitted"
    assert [c[1:3] for c in calls] == [["zread", "cp"], ["zread", "submit"]]


def test_codewiki_missing_container_is_not_indexed(monkeypatch):
    """codewiki 未索引文案是 "missing wiki container",应判 not_indexed 且只试一次。"""
    calls = []

    def fake(cmd, **kw):
        calls.append(cmd)
        raise subprocess.CalledProcessError(1, cmd, stderr="missing wiki container")

    monkeypatch.setattr(archive.subprocess, "run", fake)
    monkeypatch.setattr(archive.time, "sleep", lambda s: None)
    assert archive.export_wiki("codewiki", "a/b", "/d") == "not_indexed"
    assert len(calls) == 1          # 永久失败不重试


def test_run_retry_timeout_breaks_immediately(monkeypatch):
    """超时要中止重试,否则 5 次 × 300s 会把 weekly 预算吃光。"""
    calls = []

    def fake(cmd, **kw):
        calls.append(cmd)
        raise subprocess.TimeoutExpired(cmd, kw.get("timeout"))

    monkeypatch.setattr(archive.subprocess, "run", fake)
    monkeypatch.setattr(archive.time, "sleep", lambda s: None)
    ok, err = archive._run_retry(["repowiki-cli", "deepwiki", "cp", "a/b", "/d"],
                                 "wiki:deepwiki", classify=archive._wiki_kind)
    assert ok is False and isinstance(err, subprocess.TimeoutExpired)
    assert len(calls) == 1


def test_run_retry_logs_stdout_stderr(monkeypatch, capsys):
    """日志必须带原始 stderr,而不是只有 'returned non-zero exit status'。"""
    def fake(cmd, **kw):
        raise subprocess.CalledProcessError(1, cmd, stderr="Error: real reason here")

    monkeypatch.setattr(archive.subprocess, "run", fake)
    monkeypatch.setattr(archive.time, "sleep", lambda s: None)
    archive._run_retry(["cmd"], "wiki:deepwiki", classify=archive._wiki_kind)
    err = capsys.readouterr().err
    assert "real reason here" in err
    assert "not-indexed" not in err    # 这条是普通 failed,不是未索引
