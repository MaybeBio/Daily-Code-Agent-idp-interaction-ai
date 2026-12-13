"""Core 5-step pipeline for PhaSeAgent Skill Forge."""
from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from phaseagent.cli.validate_cli import (
    ValidationReport,
    collect_known_environments,
    collect_known_faculties,
    find_project_root,
    find_repo_root,
    get_phaseagent_home,
    validate_override_config,
    validate_skill_dir,
)

SLUG_RE = re.compile(r"[a-z0-9]+(?:-[a-z0-9]+)*")
REVIEW_DIMENSIONS = ("premise", "criterion", "conclusion")


def _now_iso() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def _write_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _read_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def resolve_forge_workdir(
    run_id: str,
    workdir: Path | None = None,
    project_root: Path | None = None,
) -> Path:
    """Resolve the isolated workspace for a forge run."""
    if not SLUG_RE.fullmatch(run_id):
        raise ValueError(f"Invalid forge run_id {run_id!r}; expected lowercase slug")
    if workdir is not None:
        return workdir.resolve()
    resolved_project = project_root.resolve() if project_root else find_project_root()
    if resolved_project is not None:
        return resolved_project / ".phaseagent" / "forge" / run_id
    return get_phaseagent_home() / "forge" / run_id


@dataclass
class ForgeRunState:
    """Persistent state of a 5-step forge run."""

    run_id: str
    domain: str = ""
    created_at: str = field(default_factory=_now_iso)
    updated_at: str = field(default_factory=_now_iso)
    steps: dict[str, dict[str, Any]] = field(
        default_factory=lambda: {
            "survey": {"status": "pending"},
            "sandbox-run": {"status": "pending"},
            "assemble": {"status": "pending"},
            "verify": {"status": "pending"},
            "promote": {"status": "pending"},
        }
    )

    @classmethod
    def load(cls, run_dir: Path) -> ForgeRunState:
        state_file = run_dir / "state.json"
        if not state_file.is_file():
            raise FileNotFoundError(f"Forge run state not found: {state_file}")
        raw = _read_json(state_file)
        return cls(
            run_id=raw["run_id"],
            domain=raw.get("domain", ""),
            created_at=raw.get("created_at", _now_iso()),
            updated_at=raw.get("updated_at", _now_iso()),
            steps=raw.get("steps", {}),
        )

    def save(self, run_dir: Path) -> Path:
        self.updated_at = _now_iso()
        path = run_dir / "state.json"
        _write_json(path, asdict(self))
        return path


def survey_step(
    run_dir: Path,
    run_id: str,
    domain: str,
    plan_file: Path | None = None,
    sources_file: Path | None = None,
    environments: list[str] | None = None,
) -> ForgeRunState:
    """Step 1 (survey): Record domain survey, candidate skill split plan, and source catalog."""
    run_dir.mkdir(parents=True, exist_ok=True)
    state = ForgeRunState.load(run_dir) if (run_dir / "state.json").is_file() else ForgeRunState(run_id=run_id)
    state.domain = domain

    survey_dir = run_dir / "survey"
    survey_dir.mkdir(parents=True, exist_ok=True)

    if plan_file is not None:
        plan_data = _read_json(plan_file)
    else:
        plan_data = {
            "domain": domain,
            "environments": environments or [],
            "skills": [],
        }
    plan_dest = survey_dir / "plan.json"
    _write_json(plan_dest, plan_data)

    sources_dest = survey_dir / "sources.json"
    if sources_file is not None:
        _write_json(sources_dest, _read_json(sources_file))
    elif not sources_dest.exists():
        _write_json(sources_dest, [])

    state.steps["survey"] = {
        "status": "completed",
        "completed_at": _now_iso(),
        "domain": domain,
        "plan_path": str(plan_dest),
        "sources_path": str(sources_dest),
        "environments": environments or plan_data.get("environments", []),
    }
    state.save(run_dir)
    return state


def sandbox_run_step(
    run_dir: Path,
    command: list[str] | None = None,
    env_name: str = "temp",
    fixture_files: list[Path] | None = None,
    cwd: Path | None = None,
) -> ForgeRunState:
    """Step 2 (sandbox-run): Run minimal baseline tutorial/command and capture fixtures."""
    state = ForgeRunState.load(run_dir)
    sandbox_dir = run_dir / "sandbox"
    fixtures_dir = sandbox_dir / "fixtures"
    fixtures_dir.mkdir(parents=True, exist_ok=True)

    copied_fixtures: list[str] = []
    for src in fixture_files or []:
        src_path = src.resolve()
        if not src_path.exists():
            raise FileNotFoundError(f"Fixture path not found: {src_path}")
        dest = fixtures_dir / src_path.name
        if src_path.is_dir():
            if dest.exists():
                shutil.rmtree(dest)
            shutil.copytree(src_path, dest)
        else:
            shutil.copy2(src_path, dest)
        copied_fixtures.append(str(dest))

    exec_result: dict[str, Any] = {"command": command or [], "exit_code": 0, "stdout": "", "stderr": ""}
    if command:
        proc = subprocess.run(
            command,
            cwd=str((cwd or fixtures_dir).resolve()),
            capture_output=True,
            text=True,
            timeout=120,
        )
        exec_result = {
            "command": command,
            "exit_code": proc.returncode,
            "stdout": proc.stdout,
            "stderr": proc.stderr,
        }
        (sandbox_dir / "stdout.log").write_text(proc.stdout, encoding="utf-8")
        (sandbox_dir / "stderr.log").write_text(proc.stderr, encoding="utf-8")
        if proc.returncode != 0:
            state.steps["sandbox-run"] = {
                "status": "failed",
                "completed_at": _now_iso(),
                "env_name": env_name,
                "fixtures_dir": str(fixtures_dir),
                "fixtures": copied_fixtures,
                **exec_result,
            }
            state.save(run_dir)
            raise RuntimeError(f"sandbox-run command failed with exit code {proc.returncode}: {proc.stderr.strip()}")

    state.steps["sandbox-run"] = {
        "status": "completed",
        "completed_at": _now_iso(),
        "env_name": env_name,
        "fixtures_dir": str(fixtures_dir),
        "fixtures": copied_fixtures,
        "command": exec_result["command"],
        "exit_code": exec_result["exit_code"],
    }
    state.save(run_dir)
    return state


def _render_skill_from_rules(
    skill_name: str,
    description: str,
    rules: list[dict[str, Any]],
    out_dir: Path,
) -> Path:
    """Render a standard Skill package from distilled decision rules."""
    skill_dir = out_dir / skill_name
    refs_dir = skill_dir / "references"
    refs_dir.mkdir(parents=True, exist_ok=True)

    lines = [
        "---",
        f"name: {skill_name}",
        f"description: {description}",
        "---",
        "",
        f"# {skill_name}",
        "",
        "依据已核对的方法文献与实跑基准整理的决策与质控指南。详细规则与证据索引见 [evidence.md](references/evidence.md)。",
        "",
        "## 核心决策规则",
        "",
    ]
    ref_lines = [
        f"# {skill_name} 证据与判据明细",
        "",
    ]
    for rule in rules:
        topic = rule.get("topic", "rule")
        when = rule.get("when", "")
        action = rule.get("action", "")
        check = rule.get("check", "")
        on_failure = rule.get("on_failure", "")
        evidence = ", ".join(rule.get("evidence", []))
        lines.append(f"### {topic}")
        lines.append(f"- **触发条件**：{when}")
        lines.append(f"- **执行动作**：{action}")
        lines.append(f"- **核查判据**：{check}")
        lines.append(f"- **异常处置**：{on_failure}")
        lines.append("")
        ref_lines.append(f"## {topic}")
        ref_lines.append(f"- **证据来源 ID**：{evidence or '待补充'}")
        ref_lines.append(f"- **判据**：{check}")
        ref_lines.append("")

    (skill_dir / "SKILL.md").write_text("\n".join(lines), encoding="utf-8")
    (refs_dir / "evidence.md").write_text("\n".join(ref_lines), encoding="utf-8")
    return skill_dir


def assemble_step(
    run_dir: Path,
    rules_file: Path | None = None,
    draft_dirs: list[Path] | None = None,
) -> ForgeRunState:
    """Step 3 (assemble): Assemble Skill packages into run_dir/drafts/."""
    state = ForgeRunState.load(run_dir)
    drafts_dir = run_dir / "drafts"
    drafts_dir.mkdir(parents=True, exist_ok=True)

    assembled: list[str] = []
    if draft_dirs:
        for src in draft_dirs:
            src_path = src.resolve()
            if not (src_path / "SKILL.md").is_file():
                raise FileNotFoundError(f"Draft directory missing SKILL.md: {src_path}")
            dest = drafts_dir / src_path.name
            if dest.exists():
                shutil.rmtree(dest)
            shutil.copytree(src_path, dest)
            assembled.append(src_path.name)

    if rules_file is not None:
        raw_rules = _read_json(rules_file)
        if isinstance(raw_rules, dict) and "skills" in raw_rules:
            items = raw_rules["skills"]
        elif isinstance(raw_rules, dict):
            items = [{"name": k, **v} for k, v in raw_rules.items()]
        elif isinstance(raw_rules, list):
            items = raw_rules
        else:
            raise ValueError("Unsupported rules.json structure")
        for item in items:
            skill_name = item["name"]
            desc = item.get("description", f"Skill for {skill_name}")
            rules = item.get("rules", [])
            _render_skill_from_rules(skill_name, desc, rules, drafts_dir)
            if skill_name not in assembled:
                assembled.append(skill_name)

    if not assembled:
        for entry in sorted(drafts_dir.iterdir()):
            if entry.is_dir() and (entry / "SKILL.md").is_file():
                assembled.append(entry.name)

    if not assembled:
        raise ValueError("No skills assembled; provide --rules or --draft-dir")

    state.steps["assemble"] = {
        "status": "completed",
        "completed_at": _now_iso(),
        "drafts_dir": str(drafts_dir),
        "skills": assembled,
    }
    state.save(run_dir)
    return state


def evaluate_review_report(review_data: dict[str, Any], expected_skills: list[str]) -> tuple[bool, list[str]]:
    """Verify independent scientific review verdicts (premise, criterion, conclusion == supported)."""
    issues: list[str] = []
    skills_block = review_data.get("skills")
    if not isinstance(skills_block, dict):
        return False, ["Review report must contain a 'skills' object"]

    for skill_name in expected_skills:
        entry = skills_block.get(skill_name)
        if not isinstance(entry, dict):
            issues.append(f"Missing review entry for skill {skill_name!r}")
            continue
        rules = entry.get("rules")
        if not isinstance(rules, list) or not rules:
            issues.append(f"Skill {skill_name!r} review must contain a non-empty 'rules' list")
            continue
        for idx, rule_review in enumerate(rules):
            if not isinstance(rule_review, dict):
                issues.append(f"Skill {skill_name!r} rule[{idx}] is not an object")
                continue
            for dim in REVIEW_DIMENSIONS:
                dim_val = rule_review.get(dim)
                verdict = dim_val.get("verdict") if isinstance(dim_val, dict) else dim_val
                if verdict != "supported":
                    issues.append(
                        f"Skill {skill_name!r} rule[{idx}] {dim} verdict={verdict!r} (expected 'supported')"
                    )
    return (len(issues) == 0), issues


def verify_step(
    run_dir: Path,
    review_file: Path | None = None,
    exec_command: list[str] | None = None,
    repo_root: Path | None = None,
    project_root: Path | None = None,
) -> tuple[ForgeRunState, bool]:
    """Step 4 (verify): Dual-gate verification (execution + validation gate AND scientific review gate)."""
    state = ForgeRunState.load(run_dir)
    assemble_info = state.steps.get("assemble", {})
    if assemble_info.get("status") != "completed":
        raise RuntimeError("Cannot run verify before assemble completes")

    drafts_dir = Path(assemble_info["drafts_dir"])
    skills: list[str] = assemble_info.get("skills", [])
    resolved_repo = (repo_root or find_repo_root()).resolve()
    resolved_project = project_root.resolve() if project_root else find_project_root()
    pa_home = get_phaseagent_home()
    known_envs = collect_known_environments(resolved_repo, resolved_project, pa_home)

    # Gate 1: Deterministic validation + execution gate.
    val_report = ValidationReport()
    for skill_name in skills:
        validate_skill_dir(drafts_dir / skill_name, val_report, known_envs, check_help=True)

    exec_passed = val_report.ok
    exec_details: dict[str, Any] = {
        "validation_ok": val_report.ok,
        "validation_errors": [i.message for i in val_report.issues if i.severity == "error"],
        "exec_command": exec_command or [],
        "exec_exit_code": 0,
    }
    if exec_command:
        sandbox_info = state.steps.get("sandbox-run", {})
        fixtures_dir = Path(sandbox_info.get("fixtures_dir", run_dir))
        proc = subprocess.run(
            exec_command,
            cwd=str(fixtures_dir),
            capture_output=True,
            text=True,
            timeout=120,
        )
        exec_details["exec_exit_code"] = proc.returncode
        exec_details["exec_stdout"] = proc.stdout
        exec_details["exec_stderr"] = proc.stderr
        if proc.returncode != 0:
            exec_passed = False

    # Gate 2: Independent scientific review gate.
    review_passed = False
    review_issues: list[str] = []
    review_path_str = ""
    if review_file is not None:
        review_path_str = str(review_file.resolve())
        if not review_file.is_file():
            review_issues.append(f"Review file not found: {review_file}")
        else:
            review_data = _read_json(review_file)
            review_passed, review_issues = evaluate_review_report(review_data, skills)
    else:
        review_issues.append("Independent scientific review report (--review) is required")

    both_passed = exec_passed and review_passed
    state.steps["verify"] = {
        "status": "completed" if both_passed else "failed",
        "completed_at": _now_iso(),
        "execution_gate": {"passed": exec_passed, **exec_details},
        "review_gate": {
            "passed": review_passed,
            "report_path": review_path_str,
            "issues": review_issues,
        },
    }
    state.save(run_dir)
    return state, both_passed


def promote_step(
    run_dir: Path,
    layer: str = "project",
    bind_faculties: list[str] | None = None,
    repo_root: Path | None = None,
    project_root: Path | None = None,
) -> ForgeRunState:
    """Step 5 (promote): Re-validate and promote verified skills into project or global layer."""
    if layer not in ("project", "global"):
        raise ValueError(f"Unsupported promote layer {layer!r}; expected 'project' or 'global'")

    state = ForgeRunState.load(run_dir)
    verify_info = state.steps.get("verify", {})
    if verify_info.get("status") != "completed":
        raise RuntimeError("Cannot promote: dual-gate verify has not passed")
    if not verify_info.get("execution_gate", {}).get("passed") or not verify_info.get("review_gate", {}).get("passed"):
        raise RuntimeError("Cannot promote: both execution_gate and review_gate must pass")

    resolved_repo = (repo_root or find_repo_root()).resolve()
    resolved_project = project_root.resolve() if project_root else find_project_root()
    pa_home = get_phaseagent_home()

    if layer == "project":
        if resolved_project is None:
            raise RuntimeError("Cannot promote to project layer: no .phaseagent/ project root found")
        target_skills_root = resolved_project / ".phaseagent" / "skills"
        target_config_path = resolved_project / ".phaseagent" / "project.json"
    else:
        target_skills_root = pa_home / "skills"
        target_config_path = pa_home / "config.json"

    drafts_dir = Path(state.steps["assemble"]["drafts_dir"])
    skills: list[str] = state.steps["assemble"]["skills"]
    known_envs = collect_known_environments(resolved_repo, resolved_project, pa_home)
    known_faculties = collect_known_faculties(resolved_repo, resolved_project, pa_home)

    # Re-run validate_cli checks right before promotion.
    pre_promote_report = ValidationReport()
    for skill_name in skills:
        validate_skill_dir(drafts_dir / skill_name, pre_promote_report, known_envs, check_help=True)
    if not pre_promote_report.ok:
        msgs = "; ".join(i.message for i in pre_promote_report.issues if i.severity == "error")
        raise RuntimeError(f"Pre-promote validation failed: {msgs}")

    target_skills_root.mkdir(parents=True, exist_ok=True)
    promoted_paths: list[str] = []
    for skill_name in skills:
        src = drafts_dir / skill_name
        dest = target_skills_root / skill_name
        if dest.exists():
            shutil.rmtree(dest)
        shutil.copytree(src, dest)
        promoted_paths.append(str(dest))

    if bind_faculties:
        for faculty in bind_faculties:
            if known_faculties and faculty not in known_faculties:
                raise ValueError(f"Cannot bind to unknown faculty {faculty!r}")
        if target_config_path.is_file():
            cfg = _read_json(target_config_path)
        else:
            cfg = {"project_id": f"proj_{run_dir.name}"} if layer == "project" else {}
        overrides = cfg.setdefault("faculty_overrides", {})
        for faculty in bind_faculties:
            entry = overrides.setdefault(faculty, {})
            existing = list(entry.get("add_skills", []))
            for skill_name in skills:
                if skill_name not in existing:
                    existing.append(skill_name)
            entry["add_skills"] = existing
        _write_json(target_config_path, cfg)

        cfg_report = ValidationReport()
        validate_override_config(
            target_config_path,
            cfg_report,
            known_faculties,
            known_envs,
            require_project_id=(layer == "project"),
        )
        if not cfg_report.ok:
            msgs = "; ".join(i.message for i in cfg_report.issues if i.severity == "error")
            raise RuntimeError(f"Updated config validation failed: {msgs}")

    state.steps["promote"] = {
        "status": "completed",
        "completed_at": _now_iso(),
        "layer": layer,
        "promoted_skills": skills,
        "promoted_paths": promoted_paths,
        "bound_faculties": bind_faculties or [],
        "config_path": str(target_config_path) if bind_faculties else None,
    }
    state.save(run_dir)
    return state
