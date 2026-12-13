"""Unit tests for phaseagent.cli.main."""

from __future__ import annotations

import contextlib
import io
import json
import os
import sqlite3
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from phaseagent.cli import main as cli_main


class PhaseagentCliMainTest(unittest.TestCase):
    def test_find_project_root_stops_at_home(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            home = tmp_path / "home"
            (home / ".phaseagent").mkdir(parents=True)
            outside = home / "scratch" / "nested"
            outside.mkdir(parents=True)
            self.assertIsNone(cli_main.find_project_root(outside, home=home))

            project = home / "study"
            (project / ".phaseagent").mkdir(parents=True)
            nested = project / "01_data" / "sub"
            nested.mkdir(parents=True)
            self.assertEqual(cli_main.find_project_root(nested, home=home), project)

    def test_init_command_creates_project_json_and_gitignore(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            project = Path(tmp) / "als-study"
            project.mkdir()

            stdout = io.StringIO()
            with contextlib.redirect_stdout(stdout):
                rc = cli_main.main(["init", str(project), "--name", "ALS"])
            self.assertEqual(rc, 0)
            self.assertIn("Initialized PhaSeAgent project", stdout.getvalue())

            project_json = json.loads((project / ".phaseagent" / "project.json").read_text(encoding="utf-8"))
            self.assertTrue(project_json["project_id"].startswith("proj_"))
            self.assertEqual(project_json["name"], "ALS")

            gitignore = (project / ".gitignore").read_text(encoding="utf-8")
            self.assertIn(".phaseagent/traces/", gitignore.splitlines())
            self.assertIn(".phaseagent/state/", gitignore.splitlines())
            self.assertIn(".phaseagent/logs/", gitignore.splitlines())

            # Re-running init preserves project_id and does not duplicate .gitignore entry
            rc2 = cli_main.main(["init", str(project)])
            self.assertEqual(rc2, 0)
            project_json2 = json.loads((project / ".phaseagent" / "project.json").read_text(encoding="utf-8"))
            self.assertEqual(project_json2["project_id"], project_json["project_id"])
            lines = [line.strip() for line in (project / ".gitignore").read_text(encoding="utf-8").splitlines()]
            self.assertEqual(lines.count(".phaseagent/traces/"), 1)
            self.assertEqual(lines.count(".phaseagent/state/"), 1)
            self.assertEqual(lines.count(".phaseagent/logs/"), 1)

    def test_doctor_command_json_respects_env(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            repo_root = Path(__file__).resolve().parents[2]
            pa_home = Path(tmp) / "pa-home"
            pa_home.mkdir()
            stdout = io.StringIO()
            with mock.patch.dict(
                os.environ,
                {"PHASEAGENT_APP_DIR": str(repo_root), "PHASEAGENT_HOME": str(pa_home)},
            ):
                with contextlib.redirect_stdout(stdout):
                    rc = cli_main.main(["doctor", "--json"])
            self.assertEqual(rc, 0)
            report = json.loads(stdout.getvalue())
            self.assertEqual(report["app_dir"], str(repo_root))
            self.assertTrue(report["app_dir_ok"])
            self.assertEqual(report["phaseagent_home"], str(pa_home))
            self.assertGreaterEqual(report["faculty_count"], 1)

    def test_prompt_missing_project_defaults_to_init(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            target_default = tmp_path / "proj-default"
            target_default.mkdir()
            chosen = cli_main._prompt_missing_project(target_default, input_fn=lambda _: "", is_tty=True)
            self.assertEqual(chosen, target_default)
            self.assertTrue((target_default / ".phaseagent" / "project.json").is_file())

            target_temp = tmp_path / "proj-temp"
            target_temp.mkdir()
            chosen_temp = cli_main._prompt_missing_project(target_temp, input_fn=lambda _: "2", is_tty=True)
            self.assertIsNone(chosen_temp)
            self.assertFalse((target_temp / ".phaseagent").exists())

    def test_bin_phaseagent_help(self) -> None:
        repo_root = Path(__file__).resolve().parents[2]
        result = subprocess.run(
            [str(repo_root / "bin" / "phaseagent"), "--help"],
            capture_output=True,
            text=True,
            check=False,
            env={**os.environ, "PYTHONPATH": str(repo_root)},
        )
        self.assertEqual(result.returncode, 0)
        self.assertIn("Usage: phaseagent", result.stdout)
        self.assertNotIn("restart", result.stdout)

    def test_runtime_env_isolates_project_and_scratch_db_and_log(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            pa_home = tmp_path / "pa-home"
            pa_home.mkdir()
            project = tmp_path / "study-01"
            project_id = cli_main.init_project(project)["project_id"]
            nested = project / "experiments" / "sub"
            nested.mkdir(parents=True)

            state = tmp_path / "local-state"
            with mock.patch.dict(os.environ, {"PHASEAGENT_HOME": str(pa_home), "XDG_STATE_HOME": str(state)}, clear=True):
                proj_env = cli_main._build_runtime_env(cwd=nested)
                scratch_env = cli_main._build_runtime_env(scratch=True, cwd=nested)
                moved = project.rename(tmp_path / "renamed")
                moved_env = cli_main._build_runtime_env(cwd=moved)

            state_root = state / "phaseagent"
            self.assertEqual(proj_env["POLYMATH_DB"], str(state_root / "projects" / str(project_id) / "polymath.db"))
            self.assertEqual(proj_env["POLYMATH_DB"], moved_env["POLYMATH_DB"])
            self.assertEqual(proj_env["POLYMATH_LOG_FILE"], str(project / ".phaseagent" / "logs" / "runtime.log"))
            self.assertNotEqual(scratch_env["POLYMATH_DB"], proj_env["POLYMATH_DB"])
            self.assertTrue(Path(scratch_env["POLYMATH_DB"]).is_relative_to(state_root / "scratch"))

    def test_runtime_env_migrates_legacy_wal_without_overwriting_local_history(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project = root / "study"
            cli_main.init_project(project)
            old_db = project / ".phaseagent" / "state" / "polymath.db"
            old_db.parent.mkdir()

            with contextlib.closing(sqlite3.connect(old_db)) as old:
                self.assertEqual(old.execute("PRAGMA journal_mode=WAL").fetchone(), ("wal",))
                old.execute("CREATE TABLE runs (id TEXT)")
                old.execute("INSERT INTO runs VALUES ('previous')")
                old.commit()
                self.assertGreater(Path(f"{old_db}-wal").stat().st_size, 0)
                env = {"XDG_STATE_HOME": str(root / "local"), "PHASEAGENT_HOME": str(root / "pa-home")}
                with mock.patch.dict(os.environ, env, clear=True):
                    new_db = cli_main._build_runtime_env(cwd=project)["POLYMATH_DB"]
                    with contextlib.closing(sqlite3.connect(new_db)) as new:
                        new.execute("INSERT INTO runs VALUES ('new')")
                        new.commit()
                    self.assertEqual(cli_main._build_runtime_env(cwd=project)["POLYMATH_DB"], new_db)
                self.assertEqual(old.execute("SELECT id FROM runs").fetchall(), [("previous",)])
            with contextlib.closing(sqlite3.connect(new_db)) as new:
                self.assertEqual(new.execute("SELECT id FROM runs").fetchall(), [("previous",), ("new",)])

    def test_runtime_env_preserves_proxy_by_default_and_adds_localhost(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            pa_home = Path(tmp) / "pa-home"
            pa_home.mkdir()
            with mock.patch.dict(
                os.environ,
                {
                    "PHASEAGENT_HOME": str(pa_home),
                    "HTTP_PROXY": "http://127.0.0.1:7890",
                    "https_proxy": "http://127.0.0.1:7890",
                    "NO_PROXY": "internal.local",
                },
                clear=True,
            ):
                env = cli_main._build_runtime_env()
            self.assertEqual(env["HTTP_PROXY"], "http://127.0.0.1:7890")
            self.assertEqual(env["https_proxy"], "http://127.0.0.1:7890")
            self.assertEqual(env["NO_PROXY"], "internal.local,127.0.0.1,localhost")
            self.assertEqual(env["no_proxy"], "internal.local,127.0.0.1,localhost")

    def test_runtime_env_no_proxy_via_flag_env_and_config(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            pa_home = Path(tmp) / "pa-home"
            pa_home.mkdir()
            base_env = {
                "PHASEAGENT_HOME": str(pa_home),
                "HTTP_PROXY": "http://127.0.0.1:7890",
                "HTTPS_PROXY": "http://127.0.0.1:7890",
                "ALL_PROXY": "socks5://127.0.0.1:7891",
                "http_proxy": "http://127.0.0.1:7890",
                "https_proxy": "http://127.0.0.1:7890",
                "all_proxy": "socks5://127.0.0.1:7891",
            }
            with mock.patch.dict(os.environ, base_env, clear=True):
                env_flag = cli_main._build_runtime_env(no_proxy=True)
            for key in cli_main.PROXY_ENV_KEYS:
                self.assertNotIn(key, env_flag)
            self.assertEqual(env_flag["PHASEAGENT_NO_PROXY"], "1")

            with mock.patch.dict(os.environ, {**base_env, "PHASEAGENT_NO_PROXY": "1"}, clear=True):
                env_var = cli_main._build_runtime_env()
            for key in cli_main.PROXY_ENV_KEYS:
                self.assertNotIn(key, env_var)

            (pa_home / "config.json").write_text(
                json.dumps({"network": {"disable_proxy": True}}),
                encoding="utf-8",
            )
            with mock.patch.dict(os.environ, base_env, clear=True):
                env_cfg = cli_main._build_runtime_env()
            for key in cli_main.PROXY_ENV_KEYS:
                self.assertNotIn(key, env_cfg)
            self.assertEqual(env_cfg["PHASEAGENT_NO_PROXY"], "1")

    def test_refuses_to_init_home_directory(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fake_home = Path(tmp) / "home"
            fake_home.mkdir()
            stdout = io.StringIO()
            with contextlib.redirect_stdout(stdout):
                chosen = cli_main._prompt_missing_project(fake_home, input_fn=lambda _: "1", is_tty=True, home=fake_home)
            self.assertIsNone(chosen)
            self.assertFalse((fake_home / ".phaseagent").exists())
            self.assertIn("cannot be initialized", stdout.getvalue())

            stderr = io.StringIO()
            with mock.patch("pathlib.Path.home", return_value=fake_home):
                with contextlib.redirect_stderr(stderr):
                    rc = cli_main.main(["init", str(fake_home)])
            self.assertEqual(rc, 1)
            self.assertFalse((fake_home / ".phaseagent").exists())
            self.assertIn("cannot initialize home directory", stderr.getvalue())

    def test_compute_build_id_and_runtime_env(self) -> None:
        repo_root = Path(__file__).resolve().parents[2]
        build_id = cli_main._compute_build_id(repo_root)
        parts = build_id.split("-")
        self.assertEqual(len(parts), 3)
        for part in parts:
            self.assertEqual(len(part), 7)

        with mock.patch.dict(os.environ, {"PHASEAGENT_APP_DIR": str(repo_root)}, clear=True):
            env = cli_main._build_runtime_env()
        self.assertEqual(env.get("POLYMATH_BUILD_ID"), build_id)

    def test_load_dotenv_sets_missing_vars_without_override(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dotenv = Path(tmp) / ".env"
            dotenv.write_text(
                "# comment\n"
                "PHASEAGENT_HOME=/tmp/custom-pa-home\n"
                'export EXTRA_FLAG="hello world"\n',
                encoding="utf-8",
            )
            with mock.patch.dict(os.environ, {}, clear=True):
                cli_main._load_dotenv(dotenv)
                self.assertEqual(os.environ.get("PHASEAGENT_HOME"), "/tmp/custom-pa-home")
                self.assertEqual(os.environ.get("EXTRA_FLAG"), "hello world")

            with mock.patch.dict(os.environ, {"PHASEAGENT_HOME": "/tmp/preset"}, clear=True):
                cli_main._load_dotenv(dotenv)
                self.assertEqual(os.environ.get("PHASEAGENT_HOME"), "/tmp/preset")
                self.assertEqual(os.environ.get("EXTRA_FLAG"), "hello world")

    def test_version_command_and_flag(self) -> None:
        for flag in ("--version", "-V", "version"):
            stdout = io.StringIO()
            with contextlib.redirect_stdout(stdout):
                rc = cli_main.main([flag])
            self.assertEqual(rc, 0)
            self.assertEqual(stdout.getvalue().strip(), f"phaseagent {cli_main.VERSION}")

    def test_resolve_engine_runner_prefers_bundled_binary_without_bun(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            app_dir = Path(tmp) / "pkg"
            (app_dir / "bin").mkdir(parents=True)
            exe_name = ".phaseagent-engine.exe" if os.name == "nt" else ".phaseagent-engine"
            engine_bin = app_dir / "bin" / exe_name
            engine_bin.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
            engine_bin.chmod(0o755)

            with mock.patch("shutil.which", return_value=None):
                with mock.patch.dict(os.environ, {"PHASEAGENT_APP_DIR": str(app_dir)}, clear=False):
                    resolved = cli_main._resolve_engine_runner(app_dir)
                    self.assertIsNotNone(resolved)
                    assert resolved is not None
                    self.assertEqual(resolved[0], [str(engine_bin)])
                    self.assertIsNone(resolved[1])
                    self.assertEqual(resolved[2], "binary")


if __name__ == "__main__":
    unittest.main()
