"""Deterministic validator for PhaSeAgent configs, faculties, and skills."""
from __future__ import annotations

import argparse
import json
import os
import py_compile
import re
import subprocess
import sys
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any
from urllib.parse import unquote

try:
    import yaml  # type: ignore[import-untyped]
except ModuleNotFoundError:  # pragma: no cover - fallback when system Python lacks PyYAML
    yaml = None  # type: ignore[assignment]

# Patterns that indicate hardcoded personal host paths rather than portable placeholders.
PERSONAL_HOST_PATH_PATTERNS = (
    re.compile(r"/mnt/data/[^/\s]+/conda/envs/"),
    re.compile(r"/home/[a-zA-Z0-9._-]+/"),
    re.compile(r"/Users/[a-zA-Z0-9._-]+/"),
)

MARKDOWN_LINK_RE = re.compile(r"!?\[[^\]]*\]\(([^)\s]+)(?:\s+\"[^\"]*\")?\)")
BACKTICK_PATH_RE = re.compile(r"`((?:references|scripts)/[^`\s]+)`")
FRONTMATTER_RE = re.compile(r"\A---\s*\n(.*?)\n---\s*(?:\n|$)", re.DOTALL)

FACULTY_OVERRIDE_LIST_KEYS = (
    "add_skills",
    "remove_skills",
    "add_environments",
    "remove_environments",
)


@dataclass
class ValidationIssue:
    """Single validation error or warning."""

    severity: str  # "error" | "warning"
    target: str
    code: str
    message: str


@dataclass
class ValidationReport:
    """Aggregated validation results."""

    issues: list[ValidationIssue] = field(default_factory=list)
    checked_targets: list[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not any(item.severity == "error" for item in self.issues)

    def add_error(self, target: Path | str, code: str, message: str) -> None:
        self.issues.append(ValidationIssue("error", str(target), code, message))

    def add_warning(self, target: Path | str, code: str, message: str) -> None:
        self.issues.append(ValidationIssue("warning", str(target), code, message))

    def to_dict(self) -> dict[str, Any]:
        return {
            "ok": self.ok,
            "checked_targets": self.checked_targets,
            "errors": [asdict(i) for i in self.issues if i.severity == "error"],
            "warnings": [asdict(i) for i in self.issues if i.severity == "warning"],
        }


def strip_jsonc_comments(text: str) -> str:
    """Strip // line comments and /* ... */ block comments while preserving string literals."""
    out: list[str] = []
    i = 0
    n = len(text)
    in_string = False
    escape = False
    while i < n:
        ch = text[i]
        if in_string:
            out.append(ch)
            if escape:
                escape = False
            elif ch == "\\":
                escape = True
            elif ch == '"':
                in_string = False
            i += 1
            continue
        if ch == '"':
            in_string = True
            out.append(ch)
            i += 1
            continue
        if ch == "/" and i + 1 < n and text[i + 1] == "/":
            i += 2
            while i < n and text[i] != "\n":
                i += 1
            continue
        if ch == "/" and i + 1 < n and text[i + 1] == "*":
            i += 2
            while i + 1 < n and not (text[i] == "*" and text[i + 1] == "/"):
                if text[i] == "\n":
                    out.append("\n")
                i += 1
            i += 2
            continue
        out.append(ch)
        i += 1
    return "".join(out)


def parse_jsonc(path: Path) -> Any:
    """Parse a JSON or JSONC file."""
    raw = path.read_text(encoding="utf-8")
    return json.loads(strip_jsonc_comments(raw))


def _fallback_parse_yaml_mapping(raw: str) -> dict[str, Any]:
    """Minimal stdlib YAML mapping parser for Markdown frontmatter when PyYAML is absent."""
    result: dict[str, Any] = {}
    lines = raw.splitlines()
    idx = 0
    while idx < len(lines):
        line = lines[idx]
        stripped = line.strip()
        idx += 1
        if not stripped or stripped.startswith("#"):
            continue
        if ":" not in line or line[:1].isspace():
            raise ValueError(f"Unsupported YAML frontmatter line: {line}")
        key, rest = line.split(":", 1)
        key = key.strip()
        val = rest.strip()
        if not key:
            raise ValueError("Empty key in YAML frontmatter")
        if val in {">", "|", ">-", "|-"}:
            block: list[str] = []
            while idx < len(lines) and (not lines[idx].strip() or lines[idx][:1].isspace()):
                block.append(lines[idx].strip())
                idx += 1
            sep = " " if val.startswith(">") else "\n"
            result[key] = sep.join(part for part in block if part).strip()
        elif not val:
            items: list[str] = []
            while idx < len(lines):
                nxt = lines[idx]
                nxt_strip = nxt.strip()
                if not nxt_strip or nxt_strip.startswith("#"):
                    idx += 1
                    continue
                if nxt.lstrip().startswith("- "):
                    item = nxt.lstrip()[2:].strip().strip("'\"")
                    items.append(item)
                    idx += 1
                    continue
                break
            result[key] = items if items else ""
        elif val.startswith("[") and val.endswith("]"):
            inner = val[1:-1].strip()
            result[key] = [part.strip().strip("'\"") for part in inner.split(",") if part.strip()] if inner else []
        elif val.lower() in {"true", "false"}:
            result[key] = val.lower() == "true"
        elif len(val) >= 2 and val[0] == val[-1] and val[0] in {"'", '"'}:
            result[key] = val[1:-1]
        else:
            result[key] = val
    return result


def parse_frontmatter(path: Path) -> tuple[dict[str, Any], str]:
    """Parse YAML frontmatter from a Markdown file and return (metadata, body)."""
    text = path.read_text(encoding="utf-8")
    match = FRONTMATTER_RE.match(text)
    if not match:
        raise ValueError("Missing or malformed YAML frontmatter (--- ... ---)")
    if yaml is not None:
        try:
            data = yaml.safe_load(match.group(1))
        except yaml.YAMLError as exc:
            raise ValueError(str(exc)) from exc
    else:
        data = _fallback_parse_yaml_mapping(match.group(1))
    if data is None:
        data = {}
    if not isinstance(data, dict):
        raise ValueError("YAML frontmatter must be a mapping")
    return data, text[match.end():]


def find_repo_root(start: Path | None = None) -> Path:
    """Locate PhaSeAgent repository root containing phaseagent/phaseagent.jsonc."""
    cur = (start or Path.cwd()).resolve()
    for candidate in (cur, *cur.parents):
        if (candidate / "phaseagent" / "phaseagent.jsonc").is_file():
            return candidate
    return Path(__file__).resolve().parents[2]


def find_project_root(start: Path | None = None) -> Path | None:
    """Walk upward from start to find a directory containing .phaseagent/."""
    cur = (start or Path.cwd()).resolve()
    home = Path.home().resolve()
    for candidate in (cur, *cur.parents):
        if (candidate / ".phaseagent").is_dir():
            return candidate
        if candidate == home:
            break
    return None


def get_phaseagent_home() -> Path:
    """Resolve PHASEAGENT_HOME using the standard default."""
    override = os.environ.get("PHASEAGENT_HOME", "").strip()
    if override:
        return Path(override).expanduser().resolve()
    return (Path.home() / ".local" / "share" / "phaseagent").resolve()


def collect_known_faculties(
    repo_root: Path,
    project_root: Path | None = None,
    phaseagent_home: Path | None = None,
) -> set[str]:
    """Collect valid Faculty names from official, user-global, and project layers."""
    names: set[str] = set()
    dirs = [repo_root / "phaseagent" / "faculties"]
    if phaseagent_home:
        dirs.append(phaseagent_home / "faculties")
    if project_root:
        dirs.append(project_root / ".phaseagent" / "faculties")
    for directory in dirs:
        if directory.is_dir():
            for md in directory.glob("*.md"):
                names.add(md.stem)
    return names


def collect_known_environments(
    repo_root: Path,
    project_root: Path | None = None,
    phaseagent_home: Path | None = None,
) -> set[str]:
    """Collect valid environment names from catalogs, project.json, and config.json."""
    names: set[str] = set()
    catalog_candidates = [
        repo_root / "phaseagent" / "environments" / "catalog.json",
    ]
    for catalog in catalog_candidates:
        if catalog.is_file():
            try:
                data = json.loads(catalog.read_text(encoding="utf-8"))
                envs = data.get("environments")
                if isinstance(envs, dict):
                    names.update(str(k) for k in envs.keys())
            except (OSError, json.JSONDecodeError):
                pass
    config_candidates: list[Path] = []
    if phaseagent_home:
        config_candidates.append(phaseagent_home / "config.json")
    if project_root:
        config_candidates.append(project_root / ".phaseagent" / "project.json")
    for cfg in config_candidates:
        if cfg.is_file():
            try:
                data = json.loads(cfg.read_text(encoding="utf-8"))
                envs = data.get("environments")
                if isinstance(envs, dict):
                    names.update(str(k) for k in envs.keys())
            except (OSError, json.JSONDecodeError):
                pass
    return names


def check_personal_host_paths(
    path: Path,
    text: str,
    report: ValidationReport,
) -> None:
    """Flag hardcoded personal host paths inside a file."""
    for lineno, line in enumerate(text.splitlines(), start=1):
        for pattern in PERSONAL_HOST_PATH_PATTERNS:
            match = pattern.search(line)
            if match:
                report.add_error(
                    path,
                    "personal-host-path",
                    f"Line {lineno}: hardcoded personal host path {match.group(0)!r} is not allowed",
                )


def validate_phaseagent_jsonc(
    path: Path,
    report: ValidationReport,
    known_faculties: set[str],
) -> None:
    """Validate phaseagent.jsonc schema and referenced default_faculty."""
    report.checked_targets.append(str(path))
    try:
        data = parse_jsonc(path)
    except (OSError, json.JSONDecodeError) as exc:
        report.add_error(path, "invalid-jsonc", f"Failed to parse JSONC: {exc}")
        return
    if not isinstance(data, dict):
        report.add_error(path, "invalid-schema", "phaseagent.jsonc root must be an object")
        return
    default_faculty = data.get("default_faculty")
    if not isinstance(default_faculty, str) or not default_faculty.strip():
        report.add_error(path, "missing-default-faculty", "default_faculty must be a non-empty string")
    elif known_faculties and default_faculty not in known_faculties:
        report.add_error(
            path,
            "unknown-faculty",
            f"default_faculty {default_faculty!r} does not exist in known faculties",
        )
    skill_dirs = data.get("skill_dirs")
    if skill_dirs is not None and (
        not isinstance(skill_dirs, list) or not all(isinstance(d, str) for d in skill_dirs)
    ):
        report.add_error(path, "invalid-skill-dirs", "skill_dirs must be a list of strings")
    check_personal_host_paths(path, path.read_text(encoding="utf-8"), report)


def validate_override_config(
    path: Path,
    report: ValidationReport,
    known_faculties: set[str],
    known_envs: set[str],
    require_project_id: bool = False,
) -> None:
    """Validate .phaseagent/project.json or $PHASEAGENT_HOME/config.json."""
    report.checked_targets.append(str(path))
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        report.add_error(path, "invalid-json", f"Failed to parse JSON: {exc}")
        return
    if not isinstance(data, dict):
        report.add_error(path, "invalid-schema", "Config root must be a JSON object")
        return
    if require_project_id:
        pid = data.get("project_id")
        if not isinstance(pid, str) or not pid.strip():
            report.add_error(path, "missing-project-id", "project.json must define a non-empty project_id")

    local_envs = set(known_envs)
    if isinstance(data.get("environments"), dict):
        local_envs.update(str(k) for k in data["environments"].keys())

    overrides = data.get("faculty_overrides")
    if overrides is not None:
        if not isinstance(overrides, dict):
            report.add_error(path, "invalid-faculty-overrides", "faculty_overrides must be an object")
        else:
            for faculty_name, spec in overrides.items():
                if known_faculties and faculty_name not in known_faculties:
                    report.add_error(
                        path,
                        "unknown-faculty",
                        f"faculty_overrides references unknown faculty {faculty_name!r}",
                    )
                if not isinstance(spec, dict):
                    report.add_error(
                        path,
                        "invalid-override-entry",
                        f"faculty_overrides[{faculty_name!r}] must be an object",
                    )
                    continue
                for key in FACULTY_OVERRIDE_LIST_KEYS:
                    val = spec.get(key)
                    if val is None:
                        continue
                    if not isinstance(val, list) or not all(isinstance(x, str) and x.strip() for x in val):
                        report.add_error(
                            path,
                            "invalid-override-list",
                            f"faculty_overrides[{faculty_name!r}].{key} must be a list of non-empty strings",
                        )
                        continue
                    if key in ("add_environments", "remove_environments") and local_envs:
                        for env_name in val:
                            if env_name not in local_envs:
                                report.add_error(
                                    path,
                                    "unknown-environment",
                                    f"faculty_overrides[{faculty_name!r}].{key} references unknown env {env_name!r}",
                                )
    check_personal_host_paths(path, path.read_text(encoding="utf-8"), report)


def validate_faculty_file(
    path: Path,
    report: ValidationReport,
    known_envs: set[str],
) -> None:
    """Validate a faculties/*.md file."""
    report.checked_targets.append(str(path))
    try:
        meta, _ = parse_frontmatter(path)
    except (OSError, ValueError) as exc:
        report.add_error(path, "invalid-frontmatter", str(exc))
        return
    desc = meta.get("description")
    if not isinstance(desc, str) or not desc.strip():
        report.add_error(path, "missing-description", "Faculty frontmatter must have a non-empty description")
    env_refs: list[str] = []
    if isinstance(meta.get("environments"), list):
        env_refs.extend(str(e) for e in meta["environments"])
    if isinstance(meta.get("env"), str):
        env_refs.append(meta["env"])
    if known_envs:
        for env_name in env_refs:
            if env_name not in known_envs:
                report.add_error(path, "unknown-environment", f"Unknown environment {env_name!r}")
    check_personal_host_paths(path, path.read_text(encoding="utf-8"), report)


def _check_skill_links(skill_dir: Path, md_file: Path, body: str, report: ValidationReport) -> None:
    skill_root = skill_dir.resolve()
    candidates: list[str] = []
    for match in MARKDOWN_LINK_RE.finditer(body):
        raw_target = match.group(1).strip()
        if not raw_target or raw_target.startswith(("#", "http://", "https://", "mailto:")):
            continue
        candidates.append(unquote(raw_target.split("#", 1)[0]))
    for match in BACKTICK_PATH_RE.finditer(body):
        candidates.append(match.group(1))

    for rel in candidates:
        if not rel or any(tok in rel for tok in ("*", "<", ">", "{", "}", "$")):
            continue
        # Only enforce existence for references/ and scripts/ paths or relative links inside skill_dir.
        is_ref_or_script = rel.startswith(("references/", "scripts/"))
        resolved = (md_file.parent / rel).resolve()
        if is_ref_or_script:
            resolved_from_skill = (skill_root / rel).resolve()
            if resolved_from_skill.exists():
                resolved = resolved_from_skill
        try:
            resolved.relative_to(skill_root)
        except ValueError:
            report.add_error(
                md_file,
                "escaped-link",
                f"Link {rel!r} escapes skill directory {skill_dir}",
            )
            continue
        if is_ref_or_script and not resolved.exists():
            report.add_error(
                md_file,
                "broken-link",
                f"Referenced path {rel!r} does not exist inside {skill_dir}",
            )
        elif not resolved.exists():
            report.add_warning(
                md_file,
                "broken-link",
                f"Relative link {rel!r} does not exist inside {skill_dir}",
            )


def _validate_skill_scripts(skill_dir: Path, report: ValidationReport, check_help: bool) -> None:
    scripts_dir = skill_dir / "scripts"
    if not scripts_dir.is_dir():
        return
    for script in sorted(scripts_dir.rglob("*")):
        if not script.is_file():
            continue
        if script.suffix == ".py":
            try:
                py_compile.compile(str(script), doraise=True)
            except py_compile.PyCompileError as exc:
                report.add_error(script, "python-syntax-error", f"py_compile failed: {exc.msg}")
                continue
            if check_help:
                proc = subprocess.run(
                    [sys.executable, str(script), "--help"],
                    cwd=str(skill_dir),
                    capture_output=True,
                    text=True,
                    timeout=10,
                )
                if proc.returncode != 0:
                    report.add_warning(
                        script,
                        "help-check-failed",
                        f"`--help` exited with {proc.returncode}: {proc.stderr.strip()[:200]}",
                    )
        elif script.suffix == ".sh":
            proc = subprocess.run(
                ["bash", "-n", str(script)],
                capture_output=True,
                text=True,
                timeout=10,
            )
            if proc.returncode != 0:
                report.add_error(
                    script,
                    "shell-syntax-error",
                    f"`bash -n` failed: {proc.stderr.strip()[:200]}",
                )


def validate_skill_dir(
    skill_dir: Path,
    report: ValidationReport,
    known_envs: set[str],
    check_help: bool = False,
) -> None:
    """Validate a single skill directory containing SKILL.md."""
    skill_md = skill_dir / "SKILL.md"
    report.checked_targets.append(str(skill_md))
    if not skill_md.is_file():
        report.add_error(skill_dir, "missing-skill-md", "Skill directory is missing SKILL.md")
        return
    try:
        meta, body = parse_frontmatter(skill_md)
    except (OSError, ValueError) as exc:
        report.add_error(skill_md, "invalid-frontmatter", str(exc))
        return

    name = meta.get("name")
    if not isinstance(name, str) or not name.strip():
        report.add_error(skill_md, "missing-name", "SKILL.md frontmatter must define a non-empty name")
    desc = meta.get("description")
    if not isinstance(desc, str) or not desc.strip():
        report.add_error(skill_md, "missing-description", "SKILL.md frontmatter must define a non-empty description")
    if "faculties" in meta:
        report.add_error(
            skill_md,
            "hardcoded-faculties",
            "SKILL.md must not hardcode `faculties:` in frontmatter; bind via project.json/config.json",
        )

    declared_envs: list[str] = []
    if isinstance(meta.get("env"), str):
        declared_envs.append(meta["env"])
    if isinstance(meta.get("environments"), list):
        declared_envs.extend(str(e) for e in meta["environments"])
    metadata_block = meta.get("metadata")
    if isinstance(metadata_block, dict):
        if isinstance(metadata_block.get("env"), str):
            declared_envs.append(metadata_block["env"])
        if isinstance(metadata_block.get("environments"), list):
            declared_envs.extend(str(e) for e in metadata_block["environments"])
    if known_envs:
        for env_name in declared_envs:
            if env_name not in known_envs:
                report.add_error(skill_md, "unknown-environment", f"Unknown environment {env_name!r}")

    check_personal_host_paths(skill_md, skill_md.read_text(encoding="utf-8"), report)
    _check_skill_links(skill_dir, skill_md, body, report)

    refs_dir = skill_dir / "references"
    if refs_dir.is_dir():
        for ref_md in sorted(refs_dir.rglob("*.md")):
            ref_text = ref_md.read_text(encoding="utf-8")
            check_personal_host_paths(ref_md, ref_text, report)
            _check_skill_links(skill_dir, ref_md, ref_text, report)

    _validate_skill_scripts(skill_dir, report, check_help=check_help)


def validate_targets(
    targets: list[Path] | None = None,
    project_root: Path | None = None,
    repo_root: Path | None = None,
    check_help: bool = False,
) -> ValidationReport:
    """Run validation over explicit targets or discovered workspace/project artifacts."""
    resolved_repo = (repo_root or find_repo_root(project_root)).resolve()
    resolved_project = project_root.resolve() if project_root else find_project_root()
    pa_home = get_phaseagent_home()

    known_faculties = collect_known_faculties(resolved_repo, resolved_project, pa_home)
    known_envs = collect_known_environments(resolved_repo, resolved_project, pa_home)
    report = ValidationReport()

    if targets:
        for raw_target in targets:
            target = raw_target.resolve()
            if target.is_dir():
                if (target / "SKILL.md").is_file() or target.parent.name == "skills":
                    validate_skill_dir(target, report, known_envs, check_help=check_help)
                else:
                    report.add_error(target, "unsupported-target", f"Unsupported directory target: {target}")
            elif target.is_file():
                if target.name == "phaseagent.jsonc":
                    validate_phaseagent_jsonc(target, report, known_faculties)
                elif target.name == "project.json":
                    validate_override_config(target, report, known_faculties, known_envs, require_project_id=True)
                elif target.name == "config.json":
                    validate_override_config(target, report, known_faculties, known_envs, require_project_id=False)
                elif target.name == "SKILL.md":
                    validate_skill_dir(target.parent, report, known_envs, check_help=check_help)
                elif target.parent.name == "faculties" and target.suffix == ".md":
                    validate_faculty_file(target, report, known_envs)
                else:
                    report.add_error(target, "unsupported-target", f"Unsupported file target: {target}")
            else:
                report.add_error(target, "missing-target", f"Target does not exist: {target}")
        return report

    main_cfg = resolved_repo / "phaseagent" / "phaseagent.jsonc"
    if main_cfg.is_file():
        validate_phaseagent_jsonc(main_cfg, report, known_faculties)

    if resolved_project:
        proj_cfg = resolved_project / ".phaseagent" / "project.json"
        if proj_cfg.is_file():
            validate_override_config(proj_cfg, report, known_faculties, known_envs, require_project_id=True)
        proj_faculties = resolved_project / ".phaseagent" / "faculties"
        if proj_faculties.is_dir():
            for md in sorted(proj_faculties.glob("*.md")):
                validate_faculty_file(md, report, known_envs)
        proj_skills = resolved_project / ".phaseagent" / "skills"
        if proj_skills.is_dir():
            for sdir in sorted(proj_skills.iterdir()):
                if sdir.is_dir():
                    validate_skill_dir(sdir, report, known_envs, check_help=check_help)

    official_faculties = resolved_repo / "phaseagent" / "faculties"
    if official_faculties.is_dir():
        for md in sorted(official_faculties.glob("*.md")):
            validate_faculty_file(md, report, known_envs)

    official_skills = resolved_repo / "skills"
    if official_skills.is_dir():
        for sdir in sorted(official_skills.iterdir()):
            if not sdir.is_dir() or sdir.name in {"bioSkills", ".git", "__pycache__", ".pytest_cache"}:
                continue
            if (sdir / "SKILL.md").is_file():
                validate_skill_dir(sdir, report, known_envs, check_help=check_help)

    return report


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="phaseagent validate", description="Validate PhaSeAgent configs, faculties, and skills.")
    parser.add_argument("targets", nargs="*", help="Optional files or skill directories to validate.")
    parser.add_argument("--project-root", type=Path, default=None, help="Explicit project root directory.")
    parser.add_argument("--repo-root", type=Path, default=None, help="Explicit PhaSeAgent repository root.")
    parser.add_argument("--check-help", action="store_true", help="Run `--help` on Python scripts inside validated skills.")
    parser.add_argument("--strict", action="store_true", help="Treat warnings as failures.")
    parser.add_argument("--json", action="store_true", help="Emit machine-readable JSON output.")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    targets = [Path(t) for t in args.targets] if args.targets else None
    report = validate_targets(
        targets=targets,
        project_root=args.project_root,
        repo_root=args.repo_root,
        check_help=args.check_help,
    )
    failed = not report.ok or (args.strict and bool(report.issues))
    if args.json:
        payload = report.to_dict()
        payload["ok"] = not failed
        print(json.dumps(payload, ensure_ascii=False, indent=2))
    else:
        for issue in report.issues:
            print(f"[{issue.severity.upper()}] {issue.target} ({issue.code}): {issue.message}")
        summary = f"Checked {len(report.checked_targets)} target(s): "
        err_count = sum(1 for i in report.issues if i.severity == "error")
        warn_count = sum(1 for i in report.issues if i.severity == "warning")
        print(f"{summary}{err_count} error(s), {warn_count} warning(s).")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
