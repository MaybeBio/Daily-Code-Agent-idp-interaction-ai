"""Unit tests for phaseagent.cli.env_manager using temporary $PHASEAGENT_HOME directories."""

from __future__ import annotations

import contextlib
import io
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from phaseagent.cli import env_manager


class EnvManagerTests(unittest.TestCase):
    def test_default_home_and_override(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            with mock.patch.dict(os.environ, {"HOME": str(tmp_path)}, clear=False):
                os.environ.pop("PHASEAGENT_HOME", None)
                self.assertEqual(
                    env_manager.get_phaseagent_home(),
                    (tmp_path / ".local" / "share" / "phaseagent").resolve(),
                )

            custom = tmp_path / "custom-home"
            with mock.patch.dict(os.environ, {"PHASEAGENT_HOME": str(custom)}, clear=False):
                self.assertEqual(env_manager.get_phaseagent_home(), custom.resolve())

    def test_proxy_policy_inherit_and_disable(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            paths = env_manager.resolve_paths(tmp)
            base_env = {
                "http_proxy": "http://127.0.0.1:7890",
                "HTTPS_PROXY": "http://127.0.0.1:7890",
                "all_proxy": "socks5://127.0.0.1:7891",
                "PATH": os.environ.get("PATH", ""),
            }

            with mock.patch.dict(os.environ, {}, clear=False):
                os.environ.pop("PHASEAGENT_ENV_NO_PROXY", None)
                inherited = env_manager.build_subprocess_env(paths, base_env)
                self.assertEqual(inherited["http_proxy"], "http://127.0.0.1:7890")
                self.assertEqual(inherited["HTTPS_PROXY"], "http://127.0.0.1:7890")
                self.assertEqual(inherited["MAMBA_ROOT_PREFIX"], str(paths.miniforge))
                self.assertEqual(inherited["CONDARC"], str(paths.rc_file))
                self.assertEqual(inherited["PIP_CONFIG_FILE"], os.devnull)

            stripped_env = env_manager.build_subprocess_env(
                paths, {**base_env, "PHASEAGENT_ENV_NO_PROXY": "1"}
            )
            for key in ("http_proxy", "HTTPS_PROXY", "all_proxy"):
                self.assertNotIn(key, stripped_env)

            paths.home.mkdir(parents=True, exist_ok=True)
            paths.config_file.write_text(
                json.dumps({"env_install": {"disable_proxy": True}}), encoding="utf-8"
            )
            stripped_cfg = env_manager.build_subprocess_env(paths, base_env)
            for key in ("http_proxy", "HTTPS_PROXY", "all_proxy"):
                self.assertNotIn(key, stripped_cfg)

    def test_find_project_id_upward_and_tier_priority(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            fake_home = tmp_path / "home"
            proj_root = fake_home / "work" / "als-study"
            nested = proj_root / "01_data" / "sub"
            nested.mkdir(parents=True)
            (proj_root / ".phaseagent").mkdir()
            (proj_root / ".phaseagent" / "project.json").write_text(
                json.dumps({"project_id": "proj_abc123"}), encoding="utf-8"
            )
            outside = fake_home / "other"
            outside.mkdir(parents=True)

            with mock.patch.dict(os.environ, {"HOME": str(fake_home)}, clear=False):
                self.assertEqual(env_manager.find_project_id(nested), "proj_abc123")
                self.assertIsNone(env_manager.find_project_id(outside))

            paths = env_manager.resolve_paths(tmp_path / "pa-home")
            (paths.global_envs / "llps-cpu").mkdir(parents=True)
            tier, prefix = env_manager.resolve_env_prefix(
                paths, "llps-cpu", project_id="proj_abc123"
            )
            self.assertEqual(tier, "global")
            self.assertEqual(prefix, paths.global_envs / "llps-cpu")

            (paths.project_envs_root / "proj_abc123" / "llps-cpu").mkdir(parents=True)
            tier, prefix = env_manager.resolve_env_prefix(
                paths, "llps-cpu", project_id="proj_abc123"
            )
            self.assertEqual(tier, "project")
            self.assertEqual(prefix, paths.project_envs_root / "proj_abc123" / "llps-cpu")

            (paths.scratch_envs / "llps-cpu").mkdir(parents=True)
            tier, prefix = env_manager.resolve_env_prefix(
                paths, "llps-cpu", project_id="proj_abc123"
            )
            self.assertEqual(tier, "scratch")
            self.assertEqual(prefix, paths.scratch_envs / "llps-cpu")

    def test_promote_and_gc_zero_reinstall(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            paths = env_manager.resolve_paths(Path(tmp) / "pa-home")
            scratch_env = paths.scratch_envs / "custom-tool"
            scratch_env.mkdir(parents=True)
            (scratch_env / "marker.txt").write_text("keep-me", encoding="utf-8")

            res = env_manager.promote_env(
                paths, "custom-tool", to_tier="project", project_id="proj_xyz"
            )
            self.assertEqual(res["from_tier"], "scratch")
            self.assertEqual(res["to_tier"], "project")
            self.assertFalse(scratch_env.exists())
            proj_env = paths.project_envs_root / "proj_xyz" / "custom-tool"
            self.assertEqual((proj_env / "marker.txt").read_text(encoding="utf-8"), "keep-me")
            manifest = json.loads((proj_env / ".env-manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["promoted_from"], "scratch")
            self.assertEqual(manifest["tier"], "project")

            res2 = env_manager.promote_env(
                paths, "custom-tool", to_tier="global", project_id="proj_xyz"
            )
            self.assertEqual(res2["from_tier"], "project")
            self.assertEqual(res2["to_tier"], "global")
            self.assertEqual(
                (paths.global_envs / "custom-tool" / "marker.txt").read_text(encoding="utf-8"),
                "keep-me",
            )

            (paths.scratch_envs / "temp-a").mkdir(parents=True)
            (paths.scratch_envs / "temp-b").mkdir(parents=True)
            self.assertEqual(
                env_manager.gc_scratch_envs(paths, name="temp-a", dry_run=True), ["temp-a"]
            )
            self.assertTrue((paths.scratch_envs / "temp-a").is_dir())
            self.assertEqual(env_manager.gc_scratch_envs(paths, name="temp-a"), ["temp-a"])
            self.assertFalse((paths.scratch_envs / "temp-a").exists())
            self.assertTrue((paths.scratch_envs / "temp-b").is_dir())
            self.assertEqual(env_manager.gc_scratch_envs(paths), ["temp-b"])
            self.assertFalse((paths.scratch_envs / "temp-b").exists())

    def test_r_overlay_and_python_overlay(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            paths = env_manager.resolve_paths(Path(tmp) / "pa-home")
            r_lib = env_manager.create_r_overlay(paths.scratch_envs / "r-proj")
            self.assertTrue(r_lib.is_dir())
            self.assertTrue((paths.scratch_envs / "r-proj" / ".env-manifest.md").is_file())

            # Test Python overlay creation with mocked subprocess so it doesn't depend on ensurepip
            fake_base = Path(tmp) / "base-py"
            (fake_base / "bin").mkdir(parents=True)
            (fake_base / "bin" / "python").write_text("#!/bin/sh\n", encoding="utf-8")

            with (
                mock.patch("subprocess.run") as mock_run,
                mock.patch("subprocess.check_output", return_value="numpy==1.26.4\npandas==2.2.0\n"),
            ):
                overlay = env_manager.create_python_overlay(
                    fake_base, paths.scratch_envs / "py-overlay", paths=paths
                )
                self.assertTrue(mock_run.called)
                self.assertIn("--system-site-packages", mock_run.call_args[0][0])
                self.assertEqual(
                    (overlay / "constraints.txt").read_text(encoding="utf-8"),
                    "numpy==1.26.4\npandas==2.2.0\n",
                )
                self.assertTrue((overlay / ".env-manifest.json").is_file())

    def test_cli_status_and_install_dry_run(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            pa_home = Path(tmp) / "pa-home"
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = env_manager.main(["--home", str(pa_home), "status", "--json"])
            self.assertEqual(rc, 0)
            out = json.loads(buf.getvalue())
            self.assertEqual(out["phaseagent_home"], str(pa_home.resolve()))
            names = [item["name"] for item in out["global"]]
            self.assertEqual(
                names,
                [
                    "llps-cpu",
                    "llps-motif",
                    "llps-gpu",
                    "bio-core",
                    "bio-scrna",
                    "bio-bulk-r",
                    "bio-gwas-seq",
                    "bio-chem",
                    "bio-spatial",
                    "bio-phylo-micro",
                ],
            )

            buf2 = io.StringIO()
            with contextlib.redirect_stdout(buf2):
                rc_dry = env_manager.main(["--home", str(pa_home), "install", "llps", "--dry-run"])
            self.assertEqual(rc_dry, 0)
            dry_out = json.loads(buf2.getvalue())
            self.assertEqual([item["name"] for item in dry_out], ["llps-cpu", "llps-motif"])
            self.assertTrue(all(item["dry_run"] is True for item in dry_out))
            self.assertIn("--rc-file", dry_out[0]["command"])

    def test_optional_mirror_settings_unset_by_default(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            pa_home = Path(tmp) / "pa-home"
            paths = env_manager.resolve_paths(pa_home)
            rc_default = env_manager.ensure_isolated_rc_file(paths)
            self.assertNotIn("custom_channels:", rc_default.read_text(encoding="utf-8"))
            env_default = env_manager.build_subprocess_env(paths, {})
            self.assertNotIn("PIP_INDEX_URL", env_default)
            self.assertEqual(env_manager.resolve_miniforge_url(paths, {}), env_manager.MINIFORGE_INSTALLER_URL)

            paths.config_file.write_text(
                json.dumps(
                    {
                        "env_install": {
                            "miniforge_url": "https://mirrors.example.org/Miniforge3.sh",
                            "conda_custom_channels": {
                                "conda-forge": "https://mirrors.example.org/anaconda/cloud",
                            },
                            "pip_index_url": "https://mirrors.example.org/pypi/simple",
                        }
                    }
                ),
                encoding="utf-8",
            )
            rc_mirror = env_manager.ensure_isolated_rc_file(paths)
            rc_text = rc_mirror.read_text(encoding="utf-8")
            self.assertIn("register_envs: false", rc_text)
            self.assertIn("custom_channels:", rc_text)
            self.assertIn("conda-forge: https://mirrors.example.org/anaconda/cloud", rc_text)
            env_mirror = env_manager.build_subprocess_env(paths, {"PHASEPRED_DATA_ROOT": "/wrong/root"})
            self.assertEqual(env_mirror["CONDA_REGISTER_ENVS"], "false")
            self.assertNotIn("PHASEPRED_DATA_ROOT", env_mirror)
            self.assertEqual(env_mirror["XDG_CACHE_HOME"], str(paths.home / "cache"))
            self.assertEqual(env_mirror.get("PIP_INDEX_URL"), "https://mirrors.example.org/pypi/simple")
            self.assertEqual(
                env_manager.resolve_miniforge_url(paths, {}),
                "https://mirrors.example.org/Miniforge3.sh",
            )

    def test_install_pool_cleans_backup_after_probe_success(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            paths = env_manager.resolve_paths(Path(tmp) / "pa-home")
            mamba_bin = paths.miniforge / "bin" / "mamba"
            mamba_bin.parent.mkdir(parents=True)
            mamba_bin.write_text("#!/bin/sh\n", encoding="utf-8")
            mamba_bin.chmod(0o755)
            old_prefix = paths.global_envs / "bio-core"
            old_prefix.mkdir(parents=True)
            (old_prefix / "old.txt").write_text("old", encoding="utf-8")

            def fake_create(cmd, env=None, check=False):
                (paths.global_envs / "bio-core").mkdir(parents=True, exist_ok=True)

            with (
                mock.patch("subprocess.run", side_effect=fake_create),
                mock.patch.object(env_manager, "run_probe", return_value=(True, "ok")),
            ):
                res = env_manager.install_pool(paths, "bio-core")
            self.assertTrue(res["probe_ok"])
            leftovers = [p.name for p in paths.global_envs.iterdir() if p.name.startswith(".bio-core.prev-")]
            self.assertEqual(leftovers, [])


if __name__ == "__main__":
    unittest.main()
