"""Unit tests for phaseagent-customizer, validate_cli, service_cli, and forge_cli."""
from __future__ import annotations

import contextlib
import io
import json
import sys
import tempfile
import unittest
from pathlib import Path

from phaseagent.cli import forge_cli, service_cli, validate_cli

REPO_ROOT = Path(__file__).resolve().parents[2]


class CustomizerSkillTests(unittest.TestCase):
    def test_customizer_skill_is_valid_and_pure(self) -> None:
        skill_dir = REPO_ROOT / "skills" / "phaseagent-customizer"
        skill_md = skill_dir / "SKILL.md"
        self.assertTrue(skill_md.is_file())
        meta, _ = validate_cli.parse_frontmatter(skill_md)
        self.assertEqual(meta.get("name"), "phaseagent-customizer")
        self.assertTrue(isinstance(meta.get("description"), str) and meta["description"].strip())
        self.assertNotIn("faculties", meta)

        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = validate_cli.main([str(skill_dir), "--repo-root", str(REPO_ROOT), "--json"])
        self.assertEqual(rc, 0, buf.getvalue())
        payload = json.loads(buf.getvalue())
        self.assertTrue(payload["ok"])


class ValidateCliTests(unittest.TestCase):
    def _make_workspace(self, tmp: Path) -> tuple[Path, Path]:
        repo = tmp / "repo"
        (repo / "phaseagent" / "faculties").mkdir(parents=True)
        (repo / "phaseagent" / "environments").mkdir(parents=True)
        (repo / "phaseagent" / "phaseagent.jsonc").write_text(
            '{\n  // comment\n  "default_faculty": "condensate-research",\n  "skill_dirs": ["../skills"]\n}\n',
            encoding="utf-8",
        )
        (repo / "phaseagent" / "faculties" / "condensate-research.md").write_text(
            "---\ndescription: Condensate research\n---\n\n# Condensate\n",
            encoding="utf-8",
        )
        (repo / "phaseagent" / "environments" / "catalog.json").write_text(
            json.dumps({"environments": {"llps-cpu": {"conda": ["python=3.11"]}}}),
            encoding="utf-8",
        )
        project = tmp / "project"
        (project / ".phaseagent" / "skills").mkdir(parents=True)
        (project / ".phaseagent" / "project.json").write_text(
            json.dumps(
                {
                    "project_id": "proj_test01",
                    "faculty_overrides": {
                        "condensate-research": {
                            "add_skills": ["demo-skill"],
                            "add_environments": ["llps-cpu"],
                        }
                    },
                }
            ),
            encoding="utf-8",
        )
        return repo, project

    def test_valid_project_and_skill_passes(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            repo, project = self._make_workspace(Path(td))
            skill_dir = project / ".phaseagent" / "skills" / "demo-skill"
            (skill_dir / "references").mkdir(parents=True)
            (skill_dir / "scripts").mkdir(parents=True)
            (skill_dir / "references" / "guide.md").write_text("# Guide\n", encoding="utf-8")
            (skill_dir / "scripts" / "tool.py").write_text(
                "import argparse\np = argparse.ArgumentParser()\np.parse_args()\n",
                encoding="utf-8",
            )
            (skill_dir / "scripts" / "helper.sh").write_text("#!/usr/bin/env bash\necho ok\n", encoding="utf-8")
            (skill_dir / "SKILL.md").write_text(
                "---\nname: demo-skill\ndescription: Demo skill for testing.\n---\n\n"
                "See [guide](references/guide.md) and `scripts/tool.py`.\n",
                encoding="utf-8",
            )

            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = validate_cli.main(
                    ["--repo-root", str(repo), "--project-root", str(project), "--check-help", "--json"]
                )
            self.assertEqual(rc, 0, buf.getvalue())
            self.assertTrue(json.loads(buf.getvalue())["ok"])

    def test_rejects_hardcoded_faculties_broken_link_host_path_and_syntax_error(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            repo, project = self._make_workspace(Path(td))
            skill_dir = project / ".phaseagent" / "skills" / "bad-skill"
            (skill_dir / "scripts").mkdir(parents=True)
            (skill_dir / "scripts" / "broken.py").write_text("def broken(:\n    pass\n", encoding="utf-8")
            (skill_dir / "SKILL.md").write_text(
                "---\nname: bad-skill\ndescription: Bad skill\nfaculties:\n  - condensate-research\n---\n\n"
                "Missing [ref](references/missing.md) and path /mnt/data/alice/conda/envs/old.\n",
                encoding="utf-8",
            )
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = validate_cli.main(
                    [str(skill_dir), "--repo-root", str(repo), "--project-root", str(project), "--json"]
                )
            self.assertEqual(rc, 1)
            errors = {err["code"] for err in json.loads(buf.getvalue())["errors"]}
            self.assertIn("hardcoded-faculties", errors)
            self.assertIn("broken-link", errors)
            self.assertIn("personal-host-path", errors)
            self.assertIn("python-syntax-error", errors)

    def test_rejects_unknown_faculty_and_env_in_project_json(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            repo, project = self._make_workspace(Path(td))
            proj_json = project / ".phaseagent" / "project.json"
            proj_json.write_text(
                json.dumps(
                    {
                        "project_id": "proj_test02",
                        "faculty_overrides": {
                            "nonexistent-faculty": {"add_environments": ["nonexistent-env"]}
                        },
                    }
                ),
                encoding="utf-8",
            )
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = validate_cli.main(
                    [str(proj_json), "--repo-root", str(repo), "--project-root", str(project), "--json"]
                )
            self.assertEqual(rc, 1)
            errors = {err["code"] for err in json.loads(buf.getvalue())["errors"]}
            self.assertIn("unknown-faculty", errors)
            self.assertIn("unknown-environment", errors)


class ServiceCliTests(unittest.TestCase):
    def test_status_reports_all_services(self) -> None:
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = service_cli.main(["status", "--repo-root", str(REPO_ROOT), "--json"])
        self.assertEqual(rc, 0, buf.getvalue())
        services = json.loads(buf.getvalue())["services"]
        names = {item["name"] for item in services}
        self.assertEqual(
            names,
            {"rag-local:embedding", "rag-local:parser", "research-tools", "scholar-rag-mcp"},
        )

    def test_stdio_mcp_start_reports_host_managed(self) -> None:
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = service_cli.main(["start", "research-tools", "--repo-root", str(REPO_ROOT), "--json"])
        self.assertEqual(rc, 0, buf.getvalue())
        self.assertTrue(json.loads(buf.getvalue())["ok"])

    def test_stop_in_temp_repo_when_already_stopped(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            repo = Path(td)
            (repo / "services" / "rag-local").mkdir(parents=True)
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = service_cli.main(["stop", "embedding", "--repo-root", str(repo), "--json"])
            self.assertEqual(rc, 0, buf.getvalue())
            payload = json.loads(buf.getvalue())
            self.assertEqual(payload["services"][0]["status"], "already_stopped")


class ForgeCliTests(unittest.TestCase):
    def test_five_step_pipeline_with_dual_gate_and_promote(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            repo = tmp / "repo"
            (repo / "phaseagent" / "faculties").mkdir(parents=True)
            (repo / "phaseagent" / "environments").mkdir(parents=True)
            (repo / "phaseagent" / "faculties" / "condensate-research.md").write_text(
                "---\ndescription: Condensate research\n---\n\n# Condensate\n",
                encoding="utf-8",
            )
            (repo / "phaseagent" / "environments" / "catalog.json").write_text(
                json.dumps({"environments": {"llps-cpu": {"conda": ["python=3.11"]}}}),
                encoding="utf-8",
            )

            project = tmp / "project"
            (project / ".phaseagent").mkdir(parents=True)
            (project / ".phaseagent" / "project.json").write_text(
                json.dumps({"project_id": "proj_forge01"}),
                encoding="utf-8",
            )

            # 1. survey
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = forge_cli.main(
                    [
                        "survey",
                        "--run",
                        "demo-forge",
                        "--domain",
                        "synthetic-llps",
                        "--env",
                        "llps-cpu",
                        "--project-root",
                        str(project),
                        "--json",
                    ]
                )
            self.assertEqual(rc, 0, buf.getvalue())

            # 2. sandbox-run
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = forge_cli.main(
                    [
                        "sandbox-run",
                        "--run",
                        "demo-forge",
                        "--env",
                        "llps-cpu",
                        "--project-root",
                        str(project),
                        "--json",
                        "--",
                        sys.executable,
                        "-c",
                        "print('baseline ok')",
                    ]
                )
            self.assertEqual(rc, 0, buf.getvalue())

            # 3. assemble
            rules_path = tmp / "rules.json"
            rules_path.write_text(
                json.dumps(
                    {
                        "skills": [
                            {
                                "name": "forged-demo-skill",
                                "description": "Forged skill for synthetic LLPS QC.",
                                "rules": [
                                    {
                                        "topic": "check-units",
                                        "when": "Input trajectory is loaded",
                                        "action": "Verify coordinate units",
                                        "check": "Units match nanometers",
                                        "on_failure": "Convert units before analysis",
                                        "evidence": ["p1"],
                                    }
                                ],
                            }
                        ]
                    }
                ),
                encoding="utf-8",
            )
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = forge_cli.main(
                    [
                        "assemble",
                        "--run",
                        "demo-forge",
                        "--rules",
                        str(rules_path),
                        "--project-root",
                        str(project),
                        "--json",
                    ]
                )
            self.assertEqual(rc, 0, buf.getvalue())

            # 4a. verify fails when review verdict is not supported, blocking promote
            bad_review = tmp / "bad_review.json"
            bad_review.write_text(
                json.dumps(
                    {
                        "skills": {
                            "forged-demo-skill": {
                                "rules": [
                                    {
                                        "topic": "check-units",
                                        "premise": "supported",
                                        "criterion": "revise",
                                        "conclusion": "supported",
                                    }
                                ]
                            }
                        }
                    }
                ),
                encoding="utf-8",
            )
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = forge_cli.main(
                    [
                        "verify",
                        "--run",
                        "demo-forge",
                        "--review",
                        str(bad_review),
                        "--repo-root",
                        str(repo),
                        "--project-root",
                        str(project),
                        "--json",
                    ]
                )
            self.assertEqual(rc, 1, buf.getvalue())

            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = forge_cli.main(
                    [
                        "promote",
                        "--run",
                        "demo-forge",
                        "--layer",
                        "project",
                        "--bind-faculty",
                        "condensate-research",
                        "--repo-root",
                        str(repo),
                        "--project-root",
                        str(project),
                        "--json",
                    ]
                )
            self.assertEqual(rc, 1, buf.getvalue())

            # 4b. verify passes with supported review + exec command
            good_review = tmp / "good_review.json"
            good_review.write_text(
                json.dumps(
                    {
                        "skills": {
                            "forged-demo-skill": {
                                "rules": [
                                    {
                                        "topic": "check-units",
                                        "premise": {"verdict": "supported"},
                                        "criterion": {"verdict": "supported"},
                                        "conclusion": {"verdict": "supported"},
                                    }
                                ]
                            }
                        }
                    }
                ),
                encoding="utf-8",
            )
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = forge_cli.main(
                    [
                        "verify",
                        "--run",
                        "demo-forge",
                        "--review",
                        str(good_review),
                        "--repo-root",
                        str(repo),
                        "--project-root",
                        str(project),
                        "--json",
                        "--",
                        sys.executable,
                        "-c",
                        "print('verify exec ok')",
                    ]
                )
            self.assertEqual(rc, 0, buf.getvalue())

            # 5. promote succeeds and explicitly binds to condensate-research in project.json
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = forge_cli.main(
                    [
                        "promote",
                        "--run",
                        "demo-forge",
                        "--layer",
                        "project",
                        "--bind-faculty",
                        "condensate-research",
                        "--repo-root",
                        str(repo),
                        "--project-root",
                        str(project),
                        "--json",
                    ]
                )
            self.assertEqual(rc, 0, buf.getvalue())
            promoted_skill = project / ".phaseagent" / "skills" / "forged-demo-skill" / "SKILL.md"
            self.assertTrue(promoted_skill.is_file())
            meta, _ = validate_cli.parse_frontmatter(promoted_skill)
            self.assertNotIn("faculties", meta)

            proj_cfg = json.loads((project / ".phaseagent" / "project.json").read_text(encoding="utf-8"))
            self.assertIn(
                "forged-demo-skill",
                proj_cfg["faculty_overrides"]["condensate-research"]["add_skills"],
            )


if __name__ == "__main__":
    unittest.main()
