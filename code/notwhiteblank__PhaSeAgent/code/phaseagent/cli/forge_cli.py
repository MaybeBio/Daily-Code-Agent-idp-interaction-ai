"""CLI entry point for `phaseagent forge` (isolated 5-step Skill Forge pipeline)."""
from __future__ import annotations

import argparse
import json
from dataclasses import asdict
from pathlib import Path
from typing import Any

from phaseagent.forge.pipeline import (
    ForgeRunState,
    assemble_step,
    promote_step,
    resolve_forge_workdir,
    sandbox_run_step,
    survey_step,
    verify_step,
)


def _emit(payload: dict[str, Any], as_json: bool, text_lines: list[str]) -> None:
    if as_json:
        print(json.dumps(payload, ensure_ascii=False, indent=2))
    else:
        for line in text_lines:
            print(line)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="phaseagent forge",
        description="Build and verify new Skill packages through the 5-step forge pipeline.",
    )
    sub = parser.add_subparsers(dest="step", required=True)

    def add_common(p: argparse.ArgumentParser) -> None:
        p.add_argument("--run", required=True, help="Forge run ID (lowercase slug).")
        p.add_argument("--workdir", type=Path, default=None, help="Explicit forge run directory.")
        p.add_argument("--project-root", type=Path, default=None, help="Explicit project root directory.")
        p.add_argument("--json", action="store_true", help="Emit JSON output.")

    p_survey = sub.add_parser("survey", help="Step 1: Domain survey and candidate skill split plan.")
    add_common(p_survey)
    p_survey.add_argument("--domain", required=True, help="Target scientific domain or workflow.")
    p_survey.add_argument("--plan", type=Path, default=None, help="Candidate skill split plan JSON.")
    p_survey.add_argument("--sources", type=Path, default=None, help="Source catalog JSON.")
    p_survey.add_argument("--env", action="append", default=[], help="Candidate environment name.")

    p_sandbox = sub.add_parser("sandbox-run", help="Step 2: Run baseline tutorial/command and capture fixtures.")
    add_common(p_sandbox)
    p_sandbox.add_argument("--env", default="temp", help="Target environment name (default: temp).")
    p_sandbox.add_argument("--fixture", type=Path, action="append", default=[], help="Baseline fixture file or dir.")
    p_sandbox.add_argument("command", nargs="*", help="Baseline command to execute (use `--` before command).")

    p_assemble = sub.add_parser("assemble", help="Step 3: Assemble draft Skill packages.")
    add_common(p_assemble)
    p_assemble.add_argument("--rules", type=Path, default=None, help="Distilled rules JSON to render into skills.")
    p_assemble.add_argument("--draft-dir", type=Path, action="append", default=[], help="Pre-assembled skill directory.")

    p_verify = sub.add_parser("verify", help="Step 4: Dual-gate verification (execution + scientific review).")
    add_common(p_verify)
    p_verify.add_argument("--review", type=Path, default=None, help="Independent scientific review report JSON.")
    p_verify.add_argument("--repo-root", type=Path, default=None, help="Explicit repository root.")
    p_verify.add_argument("exec_cmd", nargs="*", help="Execution verification command (use `--` before command).")

    p_promote = sub.add_parser("promote", help="Step 5: Validate and promote verified skills.")
    add_common(p_promote)
    p_promote.add_argument("--layer", choices=["project", "global"], default="project", help="Target layer.")
    p_promote.add_argument("--bind-faculty", action="append", default=[], help="Explicitly bind skill to Faculty.")
    p_promote.add_argument("--repo-root", type=Path, default=None, help="Explicit repository root.")

    p_status = sub.add_parser("status", help="Inspect current forge run state.")
    add_common(p_status)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    run_dir = resolve_forge_workdir(args.run, workdir=args.workdir, project_root=args.project_root)

    try:
        if args.step == "survey":
            state = survey_step(
                run_dir=run_dir,
                run_id=args.run,
                domain=args.domain,
                plan_file=args.plan,
                sources_file=args.sources,
                environments=args.env,
            )
            _emit(
                {"ok": True, "run_dir": str(run_dir), "state": asdict(state)},
                args.json,
                [f"forge survey completed: run={args.run} dir={run_dir}"],
            )
            return 0

        if args.step == "sandbox-run":
            state = sandbox_run_step(
                run_dir=run_dir,
                command=args.command or None,
                env_name=args.env,
                fixture_files=args.fixture,
            )
            _emit(
                {"ok": True, "run_dir": str(run_dir), "state": asdict(state)},
                args.json,
                [f"forge sandbox-run completed: run={args.run} env={args.env}"],
            )
            return 0

        if args.step == "assemble":
            state = assemble_step(
                run_dir=run_dir,
                rules_file=args.rules,
                draft_dirs=args.draft_dir,
            )
            skills = state.steps["assemble"]["skills"]
            _emit(
                {"ok": True, "run_dir": str(run_dir), "state": asdict(state)},
                args.json,
                [f"forge assemble completed: skills={skills}"],
            )
            return 0

        if args.step == "verify":
            state, passed = verify_step(
                run_dir=run_dir,
                review_file=args.review,
                exec_command=args.exec_cmd,
                repo_root=args.repo_root,
                project_root=args.project_root,
            )
            verify_info = state.steps["verify"]
            lines = [
                f"forge verify {'PASSED' if passed else 'FAILED'}: "
                f"execution_gate={verify_info['execution_gate']['passed']} "
                f"review_gate={verify_info['review_gate']['passed']}"
            ]
            for err in verify_info["execution_gate"].get("validation_errors", []):
                lines.append(f"  [execution] {err}")
            for issue in verify_info["review_gate"].get("issues", []):
                lines.append(f"  [review] {issue}")
            _emit({"ok": passed, "run_dir": str(run_dir), "state": asdict(state)}, args.json, lines)
            return 0 if passed else 1

        if args.step == "promote":
            state = promote_step(
                run_dir=run_dir,
                layer=args.layer,
                bind_faculties=args.bind_faculty,
                repo_root=args.repo_root,
                project_root=args.project_root,
            )
            promote_info = state.steps["promote"]
            _emit(
                {"ok": True, "run_dir": str(run_dir), "state": asdict(state)},
                args.json,
                [
                    f"forge promote completed: layer={promote_info['layer']} "
                    f"skills={promote_info['promoted_skills']} bound={promote_info['bound_faculties']}"
                ],
            )
            return 0

        if args.step == "status":
            state = ForgeRunState.load(run_dir)
            lines = [f"forge run={state.run_id} domain={state.domain!r} dir={run_dir}"]
            for step_name, info in state.steps.items():
                lines.append(f"  {step_name}: {info.get('status', 'unknown')}")
            _emit({"ok": True, "run_dir": str(run_dir), "state": asdict(state)}, args.json, lines)
            return 0

    except (FileNotFoundError, RuntimeError, ValueError) as exc:
        _emit({"ok": False, "error": str(exc)}, args.json, [f"Error: {exc}"])
        return 1

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
