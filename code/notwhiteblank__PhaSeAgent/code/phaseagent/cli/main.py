"""Unified PhaSeAgent CLI entrypoint."""

from __future__ import annotations

import argparse
import hashlib
import importlib
import json
import os
import platform
import re
import shlex
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import time
import uuid
from collections.abc import Callable, Sequence
from pathlib import Path

VERSION = "0.1.0"

SUBCOMMAND_MODULES: dict[str, str] = {
    "env": "phaseagent.cli.env_manager",
    "datalake": "phaseagent.cli.datalake_cli",
    "trace": "phaseagent.cli.trace_cli",
    "validate": "phaseagent.cli.validate_cli",
    "service": "phaseagent.cli.service_cli",
    "forge": "phaseagent.cli.forge_cli",
}

PROXY_ENV_KEYS: tuple[str, ...] = (
    "HTTP_PROXY",
    "HTTPS_PROXY",
    "ALL_PROXY",
    "http_proxy",
    "https_proxy",
    "all_proxy",
)
LOCAL_NO_PROXY_ENTRIES: tuple[str, ...] = ("127.0.0.1", "localhost")
_TRUTHY_ENV_VALUES = frozenset({"1", "true", "yes", "on"})


def get_app_dir() -> Path:
    env_dir = os.environ.get("PHASEAGENT_APP_DIR")
    if env_dir:
        return Path(env_dir).expanduser().resolve()
    return Path(__file__).resolve().parents[2]


def get_phaseagent_home() -> Path:
    env_home = os.environ.get("PHASEAGENT_HOME")
    if env_home:
        return Path(env_home).expanduser().resolve()
    return (Path.home() / ".local" / "share" / "phaseagent").resolve()


def find_project_root(start: Path | None = None, home: Path | None = None) -> Path | None:
    """Walk upward from start looking for .phaseagent/, stopping at $HOME or mount boundary."""
    resolved_home = (home or Path.home()).resolve()
    current = (start or Path.cwd()).resolve()
    try:
        start_dev = current.stat().st_dev
    except OSError:
        start_dev = None

    while True:
        if current == resolved_home:
            return None
        try:
            current_stat = current.stat()
        except OSError:
            return None
        if start_dev is not None and current_stat.st_dev != start_dev:
            return None

        if (current / ".phaseagent").is_dir():
            return current

        parent = current.parent
        if parent == current:
            return None
        try:
            if parent.stat().st_dev != current_stat.st_dev:
                return None
        except OSError:
            return None
        current = parent


PROJECT_GITIGNORE_ENTRIES: tuple[tuple[str, str], ...] = (
    (".phaseagent/traces/", ".phaseagent/traces"),
    (".phaseagent/state/", ".phaseagent/state"),
    (".phaseagent/logs/", ".phaseagent/logs"),
)


def ensure_gitignore_traces(project_root: Path) -> None:
    gitignore = project_root / ".gitignore"
    existing_text = gitignore.read_text(encoding="utf-8") if gitignore.exists() else ""
    lines = {line.strip() for line in existing_text.splitlines()}
    missing = [canonical for canonical, bare in PROJECT_GITIGNORE_ENTRIES if canonical not in lines and bare not in lines]
    if not missing:
        return
    prefix = "" if (not existing_text or existing_text.endswith("\n")) else "\n"
    gitignore.write_text(f"{existing_text}{prefix}" + "\n".join(missing) + "\n", encoding="utf-8")


def init_project(project_root: Path | None = None, name: str | None = None) -> dict[str, object]:
    root = (project_root or Path.cwd()).resolve()
    dot_dir = root / ".phaseagent"
    dot_dir.mkdir(parents=True, exist_ok=True)
    project_json = dot_dir / "project.json"
    if project_json.exists():
        data = json.loads(project_json.read_text(encoding="utf-8"))
        ensure_gitignore_traces(root)
        return {
            "project_id": data.get("project_id", ""),
            "project_root": str(root),
            "created": False,
        }

    project_id = f"proj_{uuid.uuid4().hex[:8]}"
    payload = {
        "project_id": project_id,
        "name": name or root.name,
        "faculty_overrides": {},
    }
    project_json.write_text(f"{json.dumps(payload, indent=2, ensure_ascii=False)}\n", encoding="utf-8")
    ensure_gitignore_traces(root)
    return {
        "project_id": project_id,
        "project_root": str(root),
        "created": True,
    }


def _cmd_init(argv: Sequence[str]) -> int:
    parser = argparse.ArgumentParser(prog="phaseagent init", description="Initialize current directory as a PhaSeAgent project root")
    parser.add_argument("path", nargs="?", default=".", help="Target directory (default: current directory)")
    parser.add_argument("--name", default=None, help="Optional human-readable project name")
    args = parser.parse_args(argv)
    target = Path(args.path).expanduser().resolve()
    if target == Path.home().resolve():
        print(
            f"Error: cannot initialize home directory ({target}) as a PhaSeAgent project root. "
            "Please cd into a dedicated study directory first.",
            file=sys.stderr,
        )
        return 1
    result = init_project(target, name=args.name)
    status = "Initialized" if result["created"] else "Already initialized"
    print(f"{status} PhaSeAgent project at {result['project_root']} (project_id={result['project_id']})")
    return 0


def _platform_package_candidates() -> list[str]:
    if sys.platform == "darwin":
        plat = "darwin"
    elif sys.platform == "win32":
        plat = "windows"
    else:
        plat = "linux"

    machine = platform.machine().lower()
    if machine in {"x86_64", "amd64"}:
        arch = "x64"
    elif machine in {"aarch64", "arm64"}:
        arch = "arm64"
    else:
        arch = machine

    base = f"phaseagent-{plat}-{arch}"
    if arch != "x64":
        return [f"{base}-musl", base] if plat == "linux" and Path("/etc/alpine-release").is_file() else [base]

    supports_avx2 = False
    if plat == "linux":
        try:
            supports_avx2 = bool(
                re.search(r"(^|\s)avx2(\s|$)", Path("/proc/cpuinfo").read_text(encoding="utf-8"), re.IGNORECASE)
            )
        except OSError:
            supports_avx2 = False
    elif plat == "darwin":
        try:
            probe = subprocess.run(
                ["sysctl", "-n", "hw.optional.avx2_0"],
                capture_output=True,
                text=True,
                timeout=2,
                check=False,
            )
            supports_avx2 = probe.returncode == 0 and probe.stdout.strip() == "1"
        except (OSError, subprocess.SubprocessError):
            supports_avx2 = False

    if plat == "linux" and Path("/etc/alpine-release").is_file():
        return (
            [f"{base}-musl", f"{base}-baseline-musl", base, f"{base}-baseline"]
            if supports_avx2
            else [f"{base}-baseline-musl", f"{base}-musl", f"{base}-baseline", base]
        )
    return [base, f"{base}-baseline"] if supports_avx2 else [f"{base}-baseline", base]


def _resolve_engine_runner(app_dir: Path | None = None) -> tuple[list[str], Path | None, str] | None:
    resolved_app = (app_dir or get_app_dir()).resolve()
    exe_suffix = ".exe" if sys.platform == "win32" else ""

    explicit = os.environ.get("PHASEAGENT_ENGINE_BIN", "").strip()
    if explicit:
        explicit_path = Path(explicit).expanduser().resolve()
        if explicit_path.is_file() and os.access(explicit_path, os.X_OK):
            return ([str(explicit_path)], None, "binary")

    prefer_source = os.environ.get("PHASEAGENT_PREFER_BUN_SOURCE", "").strip().lower() in _TRUTHY_ENV_VALUES
    cli_dir = resolved_app / "polymath" / "packages" / "cli"
    bun_bin = shutil.which("bun")
    if prefer_source and bun_bin and (cli_dir / "src" / "index.ts").is_file():
        return ([bun_bin, "run", "src/index.ts"], cli_dir, "bun-source")

    for name in (f".phaseagent-engine{exe_suffix}", f"phaseagent-engine{exe_suffix}"):
        bundled = resolved_app / "bin" / name
        if bundled.is_file() and os.access(bundled, os.X_OK):
            return ([str(bundled)], None, "binary")

    pkg_candidates = _platform_package_candidates()
    current = resolved_app
    while True:
        modules_dir = current / "node_modules"
        if modules_dir.is_dir():
            for pkg_name in pkg_candidates:
                candidate = modules_dir / pkg_name / "bin" / f"phaseagent-engine{exe_suffix}"
                if candidate.is_file() and os.access(candidate, os.X_OK):
                    return ([str(candidate)], None, "binary")
        if current.parent == current:
            break
        current = current.parent

    if bun_bin and (cli_dir / "src" / "index.ts").is_file():
        return ([bun_bin, "run", "src/index.ts"], cli_dir, "bun-source")
    return None


def collect_doctor_report(cwd: Path | None = None) -> dict[str, object]:
    app_dir = get_app_dir()
    home_dir = get_phaseagent_home()
    working_dir = (cwd or Path.cwd()).resolve()
    project_root = find_project_root(working_dir)
    faculties_dir = app_dir / "phaseagent" / "faculties"
    faculty_count = len(list(faculties_dir.glob("*.md"))) if faculties_dir.is_dir() else 0
    mamba_bin = home_dir / "miniforge" / "bin" / "mamba"
    bun_bin = shutil.which("bun")
    engine = _resolve_engine_runner(app_dir)
    cred_keys = [
        key
        for key in ("OPENAI_API_KEY", "ANTHROPIC_API_KEY", "DASHSCOPE_API_KEY", "GEMINI_API_KEY", "DEEPSEEK_API_KEY")
        if os.environ.get(key)
    ]
    libraries_ok = (app_dir / "phaseagent" / "libraries" / "phasearticle.json").is_file()
    return {
        "version": VERSION,
        "app_dir": str(app_dir),
        "app_dir_ok": (app_dir / "phaseagent" / "phaseagent.jsonc").is_file(),
        "phaseagent_home": str(home_dir),
        "miniforge_ok": mamba_bin.is_file(),
        "engine_ok": engine is not None,
        "engine_mode": engine[2] if engine else None,
        "engine_path": engine[0][0] if engine else None,
        "bun_ok": bun_bin is not None,
        "bun_path": bun_bin,
        "faculty_count": faculty_count,
        "project_root": str(project_root) if project_root else None,
        "libraries_ok": libraries_ok,
        "configured_api_keys": cred_keys,
    }


def _cmd_doctor(argv: Sequence[str]) -> int:
    parser = argparse.ArgumentParser(prog="phaseagent doctor", description="Check PhaSeAgent runtime readiness")
    parser.add_argument("--json", action="store_true", help="Print JSON diagnostics")
    parser.add_argument("--live", action="store_true", help="Run a real PhaSeArticle retrieval check")
    args = parser.parse_args(argv)
    report = collect_doctor_report()
    live_ok = True
    if args.live:
        from phaseagent.cli.service_cli import probe_phasearticle

        live = probe_phasearticle(get_app_dir())
        report["phasearticle_search"] = live
        live_ok = live["ok"]
    if args.json:
        print(json.dumps(report, indent=2, ensure_ascii=False))
        return 0 if live_ok else 1
    print(f"PhaSeAgent version : {report['version']}")
    print(f"PHASEAGENT_APP_DIR : {report['app_dir']} ({'ok' if report['app_dir_ok'] else 'missing phaseagent.jsonc'})")
    print(f"PHASEAGENT_HOME    : {report['phaseagent_home']}")
    print(f"Miniforge (mamba)  : {'ready' if report['miniforge_ok'] else 'not installed (run phaseagent env install)'}")
    engine_desc = f"{report['engine_path']} ({report['engine_mode']})" if report["engine_ok"] else "missing"
    print(f"Engine runtime     : {engine_desc}")
    print(f"Built-in faculties : {report['faculty_count']}")
    print(f"Project root       : {report['project_root'] or 'none (outside project)'}")
    print(f"Libraries config   : {'ok' if report['libraries_ok'] else 'missing'}")
    keys = report["configured_api_keys"]
    print(f"API keys in env    : {', '.join(keys) if isinstance(keys, list) and keys else 'none detected in env'}")
    if args.live:
        print(f"PhaSeArticle search: {live}")
    return 0 if live_ok else 1


def _load_user_config() -> dict[str, object]:
    config_path = get_phaseagent_home() / "config.json"
    if not config_path.is_file():
        return {}
    try:
        data = json.loads(config_path.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except (OSError, json.JSONDecodeError):
        return {}


def _should_disable_proxy(cli_no_proxy: bool = False) -> bool:
    if cli_no_proxy:
        return True
    env_flag = os.environ.get("PHASEAGENT_NO_PROXY", "").strip().lower()
    if env_flag in _TRUTHY_ENV_VALUES:
        return True
    user_cfg = _load_user_config()
    network_cfg = user_cfg.get("network")
    if isinstance(network_cfg, dict) and network_cfg.get("disable_proxy") is True:
        return True
    return False


def _merge_no_proxy(existing: str | None) -> str:
    entries = [item.strip() for item in (existing or "").split(",") if item.strip()]
    for host in LOCAL_NO_PROXY_ENTRIES:
        if host not in entries:
            entries.append(host)
    return ",".join(entries)


def _git_short_rev(repo_dir: Path) -> str:
    git_entry = repo_dir / ".git"
    if git_entry.is_file():
        try:
            text = git_entry.read_text(encoding="utf-8").strip()
            if text.startswith("gitdir:"):
                git_dir = (repo_dir / text.split(":", 1)[1].strip()).resolve()
            else:
                return ""
        except OSError:
            return ""
    elif git_entry.is_dir():
        git_dir = git_entry
    else:
        return ""

    head_path = git_dir / "HEAD"
    try:
        head = head_path.read_text(encoding="utf-8").strip()
    except OSError:
        return ""

    if head.startswith("ref:"):
        ref_name = head.split(":", 1)[1].strip()
        ref_file = git_dir / ref_name
        try:
            if ref_file.is_file():
                return ref_file.read_text(encoding="utf-8").strip()[:7]
        except OSError:
            pass
        packed_refs = git_dir / "packed-refs"
        try:
            if packed_refs.is_file():
                for line in packed_refs.read_text(encoding="utf-8").splitlines():
                    if not line or line.startswith("#") or line.startswith("^"):
                        continue
                    parts = line.split()
                    if len(parts) == 2 and parts[1] == ref_name:
                        return parts[0][:7]
        except OSError:
            pass
        return ""
    return head[:7] if len(head) >= 7 else ""


def _compute_build_id(app_dir: Path) -> str:
    revs = [
        rev
        for rev in (
            _git_short_rev(app_dir),
            _git_short_rev(app_dir / "polymath"),
            _git_short_rev(app_dir / "skills"),
        )
        if rev
    ]
    return "-".join(revs)


def _host_state_dir(env: dict[str, str]) -> Path:
    xdg_state = Path(env.get("XDG_STATE_HOME") or Path.home() / ".local" / "state")
    if not xdg_state.is_absolute():
        raise ValueError("XDG_STATE_HOME must be an absolute path on a local filesystem")
    return (xdg_state / "phaseagent").resolve()


def _project_database(project_root: Path, state_dir: Path) -> Path:
    project_file = project_root / ".phaseagent" / "project.json"
    if project_file.is_file():
        project = json.loads(project_file.read_text(encoding="utf-8"))
        project_id = project.get("project_id") if isinstance(project, dict) else None
        if not isinstance(project_id, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", project_id):
            raise ValueError(f"Invalid project_id in {project_file}")
    else:
        project_id = f"legacy-{hashlib.sha256(os.fsencode(project_root)).hexdigest()}"
    database = state_dir / "projects" / project_id / "polymath.db"
    legacy = project_root / ".phaseagent" / "state" / "polymath.db"
    if legacy.is_file() and not database.exists():
        _copy_legacy_database(legacy, database)
    return database


def _copy_legacy_database(source: Path, destination: Path) -> None:
    import fcntl
    from contextlib import closing

    destination.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
    with destination.with_suffix(".migration.lock").open("ab") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if destination.exists():
            return
        with tempfile.TemporaryDirectory(prefix=".sqlite-migration-", dir=destination.parent) as work:
            directory = Path(work)
            staged = directory / destination.name
            backup_input = f"{source.as_uri()}?mode=ro"
            if source.stat().st_dev != destination.parent.stat().st_dev:
                snapshot = directory / "legacy.db"
                _stage_sqlite_files(source, snapshot)
                backup_input = f"{snapshot.as_uri()}?mode=rw"
            deadline = time.monotonic() + 15

            def check_timeout(_status: int, _remaining: int, _total: int) -> None:
                if time.monotonic() >= deadline:
                    raise TimeoutError(f"Timed out backing up {source}")

            try:
                with closing(sqlite3.connect(backup_input, uri=True)) as old:
                    with closing(sqlite3.connect(staged)) as new:
                        old.backup(new, pages=256, progress=check_timeout, sleep=0.1)
                        new.execute("PRAGMA journal_mode=DELETE")
            except sqlite3.Error as error:
                raise OSError(f"Cannot migrate session database {source}: {error}") from error
            staged.replace(destination)


def _stage_sqlite_files(source: Path, snapshot: Path) -> None:
    def signatures() -> dict[str, tuple[int, int, int, int, int]]:
        result = {}
        for suffix in ("", "-wal", "-journal"):
            try:
                stat = Path(f"{source}{suffix}").stat()
            except FileNotFoundError:
                if not suffix:
                    raise
                continue
            result[suffix] = (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)
        return result

    before = signatures()
    for suffix in before:
        shutil.copyfile(f"{source}{suffix}", f"{snapshot}{suffix}")
    if before != signatures():
        raise OSError(f"Session database changed while copying {source}; close the old PhaSeAgent process and retry")


def _build_runtime_env(
    no_proxy: bool = False,
    *,
    scratch: bool = False,
    cwd: Path | None = None,
) -> dict[str, str]:
    env = dict(os.environ)
    app_dir = get_app_dir()
    home_dir = get_phaseagent_home()
    working_dir = (cwd or Path.cwd()).resolve()
    env["PHASEAGENT_APP_DIR"] = str(app_dir)
    env["PHASEAGENT_HOME"] = str(home_dir)
    from phaseagent.cli.service_cli import phasearticle_environment

    env.update(phasearticle_environment(app_dir, env))
    env.setdefault("PHASEAGENT_CWD", str(working_dir))
    build_id = _compute_build_id(app_dir)
    if build_id:
        env.setdefault("POLYMATH_BUILD_ID", build_id)

    state_dir = _host_state_dir(env)
    env["PHASEAGENT_RUNTIME_STATE_DIR"] = str(state_dir)
    project_root = None if scratch else find_project_root(working_dir)
    if project_root is not None:
        ensure_gitignore_traces(project_root)
        runtime_root = project_root / ".phaseagent"
        isolated = (runtime_root / "isolated-round").is_file()
        if isolated or "POLYMATH_DB" not in env:
            env["POLYMATH_DB"] = str(_project_database(project_root, state_dir))
    else:
        run_id = f"run_{uuid.uuid4().hex[:12]}"
        runtime_root = home_dir / "scratch-state" / run_id
        env.setdefault("POLYMATH_DB", str(state_dir / "scratch" / run_id / "polymath.db"))
    env.setdefault("POLYMATH_LOG_FILE", str(runtime_root / "logs" / "runtime.log"))

    merged_no_proxy = _merge_no_proxy(env.get("NO_PROXY") or env.get("no_proxy"))
    env["NO_PROXY"] = merged_no_proxy
    env["no_proxy"] = merged_no_proxy

    if _should_disable_proxy(no_proxy):
        for key in PROXY_ENV_KEYS:
            env.pop(key, None)
        env["PHASEAGENT_NO_PROXY"] = "1"
    return env


def _initialize_round(project_root: Path, tag: str, upstream: Sequence[Path] = ()) -> Path:
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,63}", tag):
        raise ValueError("Round tags must use 1–64 letters, digits, underscores or hyphens")
    rounds = project_root / ".phaseagent" / "rounds"
    if rounds.is_symlink() or rounds.parent.is_symlink():
        raise ValueError("The round directory must stay inside the current project")
    inputs = project_root / "inputs"
    if inputs.is_symlink() or any(item.is_symlink() or not (item.is_dir() or item.is_file()) for item in inputs.rglob("*")):
        raise ValueError("Isolated rounds require regular files and directories in inputs/")
    rounds.mkdir(parents=True, exist_ok=True)
    target = rounds / tag
    target.mkdir()
    try:
        init_project(target, name=f"{project_root.name} / {tag}")
        stage = target / "inputs"
        if inputs.is_dir():
            shutil.copytree(inputs, stage, symlinks=True)
            if any(item.is_symlink() for item in stage.rglob("*")):
                raise ValueError("A symlink appeared in inputs/ while creating the round")
        else:
            stage.mkdir()
        for manifest_path in upstream:
            _stage_upstream_manifest(manifest_path.resolve(strict=True), stage / "upstream")
        (target / ".phaseagent" / "isolated-round").touch()
    except (OSError, TypeError, ValueError):
        shutil.rmtree(target)
        raise
    return target


def _stage_upstream_manifest(manifest_path: Path, destination: Path) -> None:
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if not isinstance(manifest, dict) or manifest.get("accepted") is not True:
        raise ValueError("An upstream manifest must declare accepted: true")
    run_id = manifest.get("run_id")
    if not isinstance(run_id, str) or not re.fullmatch(r"ses_[A-Za-z0-9_-]+", run_id):
        raise ValueError("The upstream manifest requires a session run_id")
    project = find_project_root(manifest_path.parent)
    if project is None:
        raise ValueError("The upstream manifest must be inside its source project")
    run = json.loads((project / ".phaseagent" / "traces" / run_id / "run.json").read_text(encoding="utf-8"))
    if run.get("rootSessionID") != run_id or run.get("status") != "completed":
        raise ValueError(f"Upstream run {run_id} has no completed root trace")
    files = manifest.get("files")
    if not isinstance(files, list) or not files:
        raise ValueError("The upstream manifest requires a nonempty files list")
    target = destination / run_id
    target.mkdir(parents=True)
    seen: set[Path] = set()
    for item in files:
        if not isinstance(item, dict) or not isinstance(item.get("path"), str) or not isinstance(item.get("sha256"), str):
            raise TypeError("Each upstream file requires path and sha256 strings")
        relative = Path(item["path"])
        if relative.is_absolute() or ".." in relative.parts or not relative.parts or relative in seen or relative == Path("accepted-manifest.json"):
            raise ValueError(f"Invalid or duplicate upstream path: {relative}")
        seen.add(relative)
        source = manifest_path.parent / relative
        if source.resolve(strict=True) != source or not source.is_file():
            raise ValueError(f"Upstream artifact is not a regular file: {relative}")
        copied = target / relative
        copied.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, copied)
        digest = hashlib.sha256()
        with copied.open("rb") as stream:
            for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(chunk)
        if digest.hexdigest() != item["sha256"].lower():
            raise ValueError(f"Upstream artifact hash mismatch: {relative}")
    (target / "accepted-manifest.json").write_text(
        json.dumps({"run_id": run_id, "accepted": True, "files": files}, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )


def _round_runtime(
    engine_cmd: Sequence[str], runtime_dir: Path, working_dir: Path, *, no_proxy: bool
) -> dict[str, str]:
    env = _build_runtime_env(no_proxy=no_proxy, cwd=working_dir)
    project_root = find_project_root(working_dir)
    if project_root is None or not (project_root / ".phaseagent" / "isolated-round").is_file():
        return env
    previous_project = project_root.parent.parent.parent
    if project_root.parent.name != "rounds" or not (previous_project / ".phaseagent" / "project.json").is_file():
        raise ValueError("The isolated round no longer has its original project")
    env.update(
        PHASEAGENT_CWD=str(working_dir),
        PHASEAGENT_ISOLATED_ROUND=str(project_root),
        POLYMATH_LOG_FILE=str(project_root / ".phaseagent" / "logs" / "runtime.log"),
    )
    visible = project_root / ".phaseagent" / "project.json"
    hidden = previous_project / ".phaseagent" / "project.json"
    app_private = get_app_dir() / "phaseagent" / "cli" / "main.py"
    inputs = shlex.quote(str(project_root / "inputs"))
    command = (
        f"test -r {shlex.quote(str(visible))} && test -r {inputs} && ! test -w {inputs}"
        f" && ! test -e {shlex.quote(str(hidden))} && ! test -e {shlex.quote(str(app_private))}"
    )
    subprocess.run(
        [
            *engine_cmd,
            "debug",
            "isolation",
            "--project-root",
            str(project_root),
            "--visible",
            str(visible),
            "--hidden",
            str(hidden),
            "--app-private",
            str(app_private),
            "--command",
            command,
        ],
        cwd=runtime_dir,
        env=env,
        check=True,
        timeout=20,
    )
    return env


def _cmd_run(argv: Sequence[str]) -> int:
    parser = argparse.ArgumentParser(prog="phaseagent run", add_help=False)
    parser.add_argument("--no-proxy", action="store_true")
    parser.add_argument("--isolated", action="store_true")
    parser.add_argument("--biomnibench", type=Path, metavar="INSTRUCTION")
    known, rest = parser.parse_known_args(argv)
    app_dir = get_app_dir()
    engine = _resolve_engine_runner(app_dir)
    if engine is None:
        print(
            "Error: PhaSeAgent CLI engine binary not found (and 'bun' with polymath source is unavailable).",
            file=sys.stderr,
        )
        return 1
    engine_cmd, engine_cwd, _ = engine
    working_dir = Path.cwd()
    exec_cwd = engine_cwd or working_dir
    forwarded = ["--isolated", *rest] if known.isolated else list(rest)
    try:
        if known.biomnibench:
            if known.isolated:
                parser.error("--biomnibench uses the isolated workspace provisioned by Harbor")
            instruction = known.biomnibench.read_text(encoding="utf-8")
            if not instruction.strip():
                raise ValueError("The BiomniBench instruction file is empty")
            init_project(working_dir)
            forwarded = [*rest, "--full-auto", "--json", "--", instruction]
        env = (
            _build_runtime_env(no_proxy=known.no_proxy, scratch=True)
            if known.isolated
            else _round_runtime(engine_cmd, exec_cwd, working_dir, no_proxy=known.no_proxy)
        )
    except (OSError, TypeError, ValueError, subprocess.SubprocessError) as error:
        print(f"PhaSeAgent launch failed: {error}", file=sys.stderr)
        return 1
    cmd = [*engine_cmd, "run", *forwarded]
    if known.biomnibench:
        result = subprocess.run(cmd, cwd=exec_cwd, env=env, capture_output=True, text=True, check=False)
        sys.stderr.write(result.stderr)
        if result.returncode:
            sys.stderr.write(result.stdout)
            return result.returncode
        try:
            session_id = json.loads(result.stdout)["sessionID"]
            if not re.fullmatch(r"ses_[A-Za-z0-9_-]+", session_id):
                raise ValueError("Unexpected session ID from the benchmark run")
        except (KeyError, TypeError, ValueError) as error:
            print(f"Cannot identify the benchmark trace: {error}", file=sys.stderr)
            return 1
        from phaseagent.cli.trace_cli import export_biomnibench

        return export_biomnibench(working_dir / ".phaseagent" / "traces" / session_id, working_dir)
    return subprocess.call(cmd, cwd=str(exec_cwd), env=env)


def _prompt_missing_project(
    cwd: Path,
    input_fn: Callable[[str], str] = input,
    is_tty: bool | None = None,
    home: Path | None = None,
) -> Path | None:
    resolved_cwd = cwd.resolve()
    resolved_home = (home or Path.home()).resolve()
    if resolved_cwd == resolved_home:
        print(
            f"Note: {resolved_cwd} is your home directory and cannot be initialized as a PhaSeAgent project root. "
            "Running in temporary mode (cd into a dedicated study directory to create a project)."
        )
        return None
    interactive = sys.stdin.isatty() if is_tty is None else is_tty
    if not interactive:
        return None
    print(f"No .phaseagent/ project root found for {cwd}.")
    print("  [1] Initialize current directory as new project root (default)")
    print("  [2] Run in temporary mode without creating .phaseagent/")
    choice = input_fn("Select [1/2] (Enter for 1): ").strip()
    if choice in ("", "1"):
        result = init_project(cwd)
        print(f"Initialized project root at {result['project_root']} (project_id={result['project_id']})")
        return cwd
    return None


def _cmd_tui(argv: Sequence[str]) -> int:
    parser = argparse.ArgumentParser(prog="phaseagent", add_help=False)
    parser.add_argument("--faculty", default=None)
    parser.add_argument("--scratch", action="store_true")
    parser.add_argument("--new-round", metavar="TAG")
    parser.add_argument("--upstream-manifest", type=Path, action="append", default=[])
    parser.add_argument("--tag", default=None)
    parser.add_argument("-s", "--session", default=None)
    parser.add_argument("--sandbox", default=None)
    parser.add_argument("--auto", action="store_true")
    parser.add_argument("--full-auto", action="store_true")
    parser.add_argument("--no-proxy", action="store_true")
    parser.add_argument("-V", "--version", action="store_true")
    parser.add_argument("-h", "--help", action="store_true")
    known, rest = parser.parse_known_args(argv)

    if known.version:
        print(f"phaseagent {VERSION}")
        return 0

    if known.help:
        print("Usage: phaseagent [command] [options]")
        print("\nCommands:")
        print("  (default)    Start interactive PhaSeAgent TUI")
        print("  init         Initialize current directory as a project root")
        print("  doctor       Check runtime, credentials, libraries, and environments")
        print("  run          Run a non-interactive task")
        print("  env          Manage Conda/Miniforge environments")
        print("  datalake     Manage Biomni-style local reference data lake")
        print("  trace        Inspect or export run traces")
        print("  validate     Validate custom skills, faculties, and project config")
        print("  service      Manage local RAG/MinerU/MCP services")
        print("  forge        Build and verify new domain skills")
        print("\nTUI options:")
        print("  --faculty <name>   Start directly with a specific faculty")
        print("  --scratch          Run in an isolated temporary scratch directory")
        print("  --new-round TAG    Create an isolated round from the project's inputs")
        print("  --upstream-manifest PATH  Add an accepted, hash-checked upstream manifest to a new round")
        print("  --tag <label>      Tag this run for trace comparison")
        print("  -s, --session <id> Resume an existing session by ID")
        print("  --sandbox <mode>   Permission mode: read-only | default | auto | auto-full | full-access")
        print("  --auto             Automatically review uncertain operations")
        print("  --full-auto        Unattended full auto mode (never pause for permissions or questions)")
        print("  --no-proxy         Bypass HTTP/HTTPS/ALL proxy env vars on startup")
        print("  -V, --version      Print PhaSeAgent version and exit")
        return 0

    working_dir = Path.cwd()
    if known.upstream_manifest and not known.new_round:
        parser.error("--upstream-manifest requires --new-round")
    if known.new_round and (
        known.scratch or known.session or known.full_auto or known.sandbox in {"auto-full", "full-access"}
    ):
        parser.error("--new-round starts a new interactive session with the sandbox enabled")
    if not known.scratch and find_project_root(working_dir) is None:
        if known.new_round:
            parser.error("--new-round requires an existing project")
        if not sys.stdin.isatty():
            print("No project root found. Use phaseagent init or phaseagent --scratch.", file=sys.stderr)
            return 1
        known.scratch = _prompt_missing_project(Path.cwd()) is None

    app_dir = get_app_dir()
    engine = _resolve_engine_runner(app_dir)
    if engine is None:
        print(
            "Error: PhaSeAgent CLI engine binary not found (and 'bun' with polymath source is unavailable).",
            file=sys.stderr,
        )
        return 1
    engine_cmd, engine_cwd, _ = engine
    forwarded: list[str] = []
    if known.faculty:
        forwarded.extend(["--faculty", known.faculty])
    if known.scratch:
        forwarded.append("--scratch")
    if known.tag:
        forwarded.extend(["--tag", known.tag])
    if known.session:
        forwarded.extend(["--session", known.session])
    if known.sandbox:
        forwarded.extend(["--sandbox", known.sandbox])
    if known.auto:
        forwarded.append("--auto")
    if known.full_auto:
        forwarded.append("--full-auto")
    forwarded.extend(rest)

    cmd = [*engine_cmd, *forwarded]
    try:
        if known.new_round:
            project_root = find_project_root(working_dir)
            assert project_root is not None
            if (project_root / ".phaseagent" / "isolated-round").is_file():
                parser.error("Start the new round from its original project directory")
            working_dir = _initialize_round(project_root, known.new_round, known.upstream_manifest)
        exec_cwd = engine_cwd or working_dir
        env = (
            _build_runtime_env(no_proxy=known.no_proxy, scratch=True)
            if known.scratch
            else _round_runtime(engine_cmd, exec_cwd, working_dir, no_proxy=known.no_proxy)
        )
    except (OSError, TypeError, ValueError, subprocess.SubprocessError) as error:
        print(f"PhaSeAgent launch failed: {error}", file=sys.stderr)
        return 1
    return subprocess.call(cmd, cwd=str(exec_cwd), env=env)


def _load_dotenv(dotenv_path: Path) -> None:
    """Load KEY=VALUE pairs from dotenv_path into os.environ without overriding existing vars."""
    try:
        if not dotenv_path.is_file():
            return
        lines = dotenv_path.read_text(encoding="utf-8").splitlines()
    except OSError:
        return
    for raw_line in lines:
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("export "):
            line = line[len("export ") :].strip()
        if "=" not in line:
            continue
        key, value = line.split("=", 1)
        key = key.strip()
        value = value.strip()
        if not key:
            continue
        if len(value) >= 2 and value[0] == value[-1] and value[0] in ('"', "'"):
            value = value[1:-1]
        os.environ.setdefault(key, value)


def main(argv: Sequence[str] | None = None) -> int:
    _load_dotenv(get_app_dir() / ".env")
    os.environ.setdefault("PHASEAGENT_HOME", str(get_phaseagent_home()))
    args = list(sys.argv[1:] if argv is None else argv)
    if not args:
        return _cmd_tui([])

    head, tail = args[0], args[1:]
    if head in ("--version", "-V", "version"):
        print(f"phaseagent {VERSION}")
        return 0
    if head == "init":
        return _cmd_init(tail)
    if head == "doctor":
        return _cmd_doctor(tail)
    if head == "run":
        return _cmd_run(tail)

    if head in SUBCOMMAND_MODULES:
        module_name = SUBCOMMAND_MODULES[head]
        try:
            mod = importlib.import_module(module_name)
        except ModuleNotFoundError as exc:
            print(f"Subcommand '{head}' is not available ({exc}).", file=sys.stderr)
            return 1
        return int(mod.main(tail))

    return _cmd_tui(args)


if __name__ == "__main__":
    raise SystemExit(main())
