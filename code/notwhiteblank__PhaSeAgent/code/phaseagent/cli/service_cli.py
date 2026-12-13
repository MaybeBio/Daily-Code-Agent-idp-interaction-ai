"""Unified inspection and lifecycle management for PhaSeAgent supporting services."""
from __future__ import annotations

import argparse
import asyncio
import fcntl
import json
import os
import shutil
import signal
import socket
import subprocess
import time
from pathlib import Path
from typing import Any

from phaseagent.cli.validate_cli import find_repo_root


def parse_dotenv(path: Path) -> dict[str, str]:
    """Parse key=value pairs from a .env file without mutating os.environ."""
    values: dict[str, str] = {}
    if not path.is_file():
        return values
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("export "):
            line = line[7:].strip()
        if "=" not in line:
            continue
        key, val = line.split("=", 1)
        key = key.strip()
        val = val.strip()
        if len(val) >= 2 and val[0] == val[-1] and val[0] in {"'", '"'}:
            val = val[1:-1]
        if key:
            values[key] = val
    return values


def resolve_service_env(service_dir: Path) -> dict[str, str]:
    """Merge service .env (falling back to env.example / .env.example) with os.environ."""
    merged: dict[str, str] = {}
    for example_name in ("env.example", ".env.example"):
        example = service_dir / example_name
        if example.is_file():
            merged.update(parse_dotenv(example))
            break
    dotenv = service_dir / ".env"
    if dotenv.is_file():
        merged.update(parse_dotenv(dotenv))
    for key, val in os.environ.items():
        if val != "":
            merged[key] = val
    return merged


def resolve_path(value: str, base: Path) -> Path:
    """Resolve relative paths against base without expanding arbitrary host locations."""
    candidate = Path(value).expanduser()
    if candidate.is_absolute():
        return candidate
    return (base / candidate).resolve()


def proc_identity(pid: int) -> str | None:
    """Return process start-time token from /proc/<pid>/stat if alive and not zombie."""
    try:
        fields = Path(f"/proc/{pid}/stat").read_text(encoding="utf-8").rsplit(") ", 1)[1].split()
        return fields[19] if fields[0] != "Z" else None
    except (FileNotFoundError, ProcessLookupError, IndexError, OSError):
        return None


def is_managed_running(record: dict[str, Any] | None) -> bool:
    """Check whether a recorded PID is still alive with the same start-time identity."""
    if not record or not record.get("identity") or not isinstance(record.get("pid"), int):
        return False
    return proc_identity(record["pid"]) == record["identity"]


def is_port_listening(port: int, host: str = "127.0.0.1") -> bool:
    """Check whether TCP port is accepting connections."""
    try:
        with socket.create_connection((host, port), timeout=1.0):
            return True
    except OSError:
        return False


def _rag_local_definitions(repo_root: Path) -> dict[str, dict[str, Any]]:
    directory = repo_root / "services" / "rag-local"
    runtime = directory / ".runtime"
    env = resolve_service_env(directory)
    model_root = resolve_path(env.get("RAG_MODEL_ROOT", "../PhaSeAgent_storage/models"), repo_root)
    spike = repo_root / "scholar-rag-mcp" / "spike"
    embed_port = int(env.get("RAG_EMBED_PORT", "8102"))
    parse_port = int(env.get("RAG_PARSE_PORT", "8010"))
    qwen_python = env.get("RAG_QWEN_PYTHON") or str(repo_root.parent / "PhaSeAgent" / ".venv" / "bin" / "python")
    mineru_cmd = env.get("RAG_MINERU_COMMAND") or str(spike / ".pixi" / "envs" / "mineru" / "bin" / "mineru-api")
    return {
        "embedding": {
            "kind": "daemon",
            "service_dir": str(directory),
            "runtime_dir": runtime,
            "port": embed_port,
            "command": [
                qwen_python,
                str(directory / "qwen_embedding_service.py"),
                "--model",
                str(model_root / "Qwen" / "Qwen3-VL-Embedding-2B"),
                "--port",
                str(embed_port),
            ],
            "env": {
                "CUDA_VISIBLE_DEVICES": env.get("RAG_EMBED_GPU", "1"),
                "HF_HUB_OFFLINE": "1",
            },
            "cwd": str(repo_root),
            "model_dir": model_root / "Qwen" / "Qwen3-VL-Embedding-2B",
        },
        "parser": {
            "kind": "daemon",
            "service_dir": str(directory),
            "runtime_dir": runtime,
            "port": parse_port,
            "command": [
                mineru_cmd,
                "--host",
                "127.0.0.1",
                "--port",
                str(parse_port),
            ],
            "env": {
                "CUDA_VISIBLE_DEVICES": env.get("RAG_PARSE_GPU", "2"),
                "MINERU_MODEL_SOURCE": "local",
                "MINERU_API_OUTPUT_ROOT": str(runtime / "parser-output"),
            },
            "cwd": str(spike),
            "model_dir": None,
        },
    }


def _read_runtime_record(runtime_dir: Path, name: str) -> dict[str, Any] | None:
    path = runtime_dir / f"{name}.json"
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None


def _write_runtime_record(path: Path, record: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(record, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def inspect_rag_local(repo_root: Path, names: list[str] | None = None) -> list[dict[str, Any]]:
    """Inspect status of rag-local daemon services (embedding and parser)."""
    defs = _rag_local_definitions(repo_root)
    selected = names or ["embedding", "parser"]
    results: list[dict[str, Any]] = []
    for name in selected:
        cfg = defs[name]
        runtime: Path = cfg["runtime_dir"]
        record = _read_runtime_record(runtime, name)
        owned = is_managed_running(record)
        reachable = is_port_listening(cfg["port"])
        exe = cfg["command"][0]
        exe_ok = os.access(exe, os.X_OK)
        model_dir: Path | None = cfg["model_dir"]
        model_ok = model_dir.is_dir() if model_dir is not None else None
        results.append(
            {
                "name": f"rag-local:{name}",
                "kind": "daemon",
                "running": owned,
                "pid": record.get("pid") if owned and record else None,
                "port": cfg["port"],
                "reachable": reachable,
                "executable": exe,
                "executable_ready": exe_ok,
                "model_dir": str(model_dir) if model_dir is not None else None,
                "model_ready": model_ok,
                "log_path": str(runtime / f"{name}.log"),
            }
        )
    return results


def inspect_research_tools(repo_root: Path) -> dict[str, Any]:
    """Inspect readiness of services/research-tools/ (stdio MCP + browser)."""
    directory = repo_root / "services" / "research-tools"
    env = resolve_service_env(directory)
    mcp_bin = directory / ".venv" / "bin" / "research-tools-mcp"
    py_bin = directory / ".venv" / "bin" / "python"
    browser_mjs = directory / "browser.mjs"
    browsers_dir = resolve_path(
        env.get("PLAYWRIGHT_BROWSERS_PATH", str(directory / ".cache" / "browsers")),
        directory,
    )
    data_dir_raw = env.get("RESEARCH_TOOLS_DATA_DIR", "").strip()
    data_dir = resolve_path(data_dir_raw, repo_root) if data_dir_raw else None
    node_bin = shutil.which("node")
    ready = directory.is_dir() and (mcp_bin.is_file() or py_bin.is_file())
    return {
        "name": "research-tools",
        "kind": "stdio-mcp",
        "directory_exists": directory.is_dir(),
        "ready": ready,
        "mcp_bin": str(mcp_bin),
        "mcp_bin_exists": os.access(mcp_bin, os.X_OK),
        "python_bin": str(py_bin),
        "python_bin_exists": os.access(py_bin, os.X_OK),
        "browser_script_exists": browser_mjs.is_file(),
        "node_available": node_bin is not None,
        "browsers_dir": str(browsers_dir),
        "browsers_cached": browsers_dir.is_dir() and any(browsers_dir.iterdir()) if browsers_dir.is_dir() else False,
        "data_dir": str(data_dir) if data_dir else None,
        "data_dir_exists": data_dir.is_dir() if data_dir else None,
        "mineru_api_url": env.get("RESEARCH_TOOLS_MINERU_API_URL") or None,
    }


def inspect_scholar_rag(repo_root: Path) -> dict[str, Any]:
    """Inspect readiness of scholar-rag-mcp/ (stdio MCP + Qdrant storage)."""
    directory = repo_root / "scholar-rag-mcp"
    env = resolve_service_env(directory)
    cli_bin = shutil.which("scholar-rag-mcp")
    pixi_bin = directory / ".pixi" / "envs" / "default" / "bin" / "scholar-rag-mcp"
    resolved_bin = cli_bin or (str(pixi_bin) if os.access(pixi_bin, os.X_OK) else None)

    data_dir_raw = env.get("SCHOLAR_RAG_DATA_DIR", "").strip()
    data_dir = resolve_path(data_dir_raw, repo_root) if data_dir_raw else None
    qdrant_dir_raw = env.get("SCHOLAR_RAG_QDRANT_STORAGE_DIR", "").strip()
    qdrant_dir = resolve_path(qdrant_dir_raw, repo_root) if qdrant_dir_raw else None
    qdrant_bin_raw = env.get("SCHOLAR_RAG_QDRANT_BIN", "").strip()
    qdrant_bin = resolve_path(qdrant_bin_raw, repo_root) if qdrant_bin_raw else None

    return {
        "name": "scholar-rag-mcp",
        "kind": "stdio-mcp",
        "directory_exists": directory.is_dir(),
        "ready": directory.is_dir() and (resolved_bin is not None or (directory / "pyproject.toml").is_file()),
        "binary": resolved_bin,
        "binary_executable": bool(resolved_bin),
        "data_dir": str(data_dir) if data_dir else None,
        "data_dir_exists": data_dir.is_dir() if data_dir else None,
        "qdrant_storage_dir": str(qdrant_dir) if qdrant_dir else None,
        "qdrant_storage_exists": qdrant_dir.is_dir() if qdrant_dir else None,
        "qdrant_bin": str(qdrant_bin) if qdrant_bin else None,
        "qdrant_bin_executable": os.access(qdrant_bin, os.X_OK) if qdrant_bin else None,
        "mineru_provider": env.get("SCHOLAR_RAG_MINERU_PROVIDER") or None,
        "mineru_api_url": env.get("SCHOLAR_RAG_MINERU_API_URL") or None,
        "embed_base_url": env.get("SCHOLAR_RAG_EMBED_BASE_URL") or None,
    }


def phasearticle_environment(repo_root: Path, env: dict[str, str]) -> dict[str, str]:
    config_path = repo_root / "phaseagent" / "libraries" / "phasearticle.json"
    if not config_path.is_file():
        return {}
    config = json.loads(config_path.read_text(encoding="utf-8"))
    libraries = {name: str(resolve_path(location, repo_root)) for name, location in config["libraries"].items()}
    if not env.get("SCHOLAR_RAG_LEGACY_LIBRARIES") and not all(Path(p).is_dir() for p in libraries.values()):
        return {}
    rag_local = resolve_service_env(repo_root / "services" / "rag-local")
    defaults = {
        "SCHOLAR_RAG_LEGACY_LIBRARIES": json.dumps(libraries),
        "SCHOLAR_RAG_LEGACY_EMBEDDING_ADAPTER": config["embedding_adapter"],
        "SCHOLAR_RAG_EMBED_MODEL": config["embedding_model"],
        "SCHOLAR_RAG_EMBED_BASE_URL": f"http://127.0.0.1:{int(rag_local.get('RAG_EMBED_PORT', '8102'))}/v1",
    }
    return {key: value for key, value in defaults.items() if not env.get(key)}


def probe_phasearticle(repo_root: Path) -> dict[str, Any]:
    env = dict(os.environ)
    env.update(phasearticle_environment(repo_root, env))
    if not env.get("SCHOLAR_RAG_LEGACY_LIBRARIES"):
        return {"ok": False, "detail": "PhaSeArticle libraries are not configured or are missing"}
    executable = inspect_scholar_rag(repo_root)["binary"]
    if executable is None:
        return {"ok": False, "detail": "scholar-rag-mcp is not installed"}

    async def search() -> int:
        proc = await asyncio.create_subprocess_exec(
            executable, cwd=repo_root, env=env, stdin=asyncio.subprocess.PIPE, stdout=asyncio.subprocess.PIPE,
        )
        assert proc.stdin is not None and proc.stdout is not None

        async def send(message: dict[str, Any]) -> None:
            proc.stdin.write((json.dumps({"jsonrpc": "2.0", **message}) + "\n").encode())
            await proc.stdin.drain()

        async def response(request_id: int) -> dict[str, Any]:
            while line := await proc.stdout.readline():
                message = json.loads(line)
                if message.get("id") != request_id:
                    continue
                if "error" in message:
                    raise RuntimeError(message["error"]["message"])
                return message["result"]
            raise RuntimeError("scholar-rag-mcp closed stdout before replying")

        try:
            await send({"id": 1, "method": "initialize", "params": {
                "protocolVersion": "2024-11-05", "capabilities": {},
                "clientInfo": {"name": "phaseagent-doctor", "version": "1"},
            }})
            await response(1)
            await send({"method": "notifications/initialized"})
            await send({"id": 2, "method": "tools/call", "params": {"name": "search_chunks", "arguments": {
                "kb": "phasearticle-paragraph", "query": "liquid-liquid phase separation", "top_k": 1,
            }}})
            result = await response(2)
            contents = result.get("content", [])
            if result.get("isError"):
                raise RuntimeError(contents[0].get("text", "MCP tool returned an error") if contents else "MCP tool returned an error")
            payload = result.get("structuredContent") or json.loads(contents[0]["text"])
            if "error_code" in payload or "error" in payload:
                raise RuntimeError(f"{payload.get('error_code', 'error')}: {payload.get('message', payload.get('error'))}")
            chunks = payload.get("chunks", [])
            if not chunks:
                raise RuntimeError("PhaSeArticle search returned no passages")
            return len(chunks)
        finally:
            if proc.returncode is None:
                proc.kill()
            await proc.wait()

    try:
        count = asyncio.run(asyncio.wait_for(search(), timeout=60))
    except TimeoutError:
        return {"ok": False, "detail": "Timed out after 60 seconds waiting for the Scholar RAG MCP response"}
    except (OSError, RuntimeError, ValueError, KeyError, IndexError) as error:
        return {"ok": False, "detail": f"{type(error).__name__}: {error}"}
    return {"ok": True, "passages": count}


def manage_rag_local(repo_root: Path, action: str, targets: list[str]) -> list[dict[str, Any]]:
    """Start or stop rag-local daemon services with flock and PID identity checks."""
    defs = _rag_local_definitions(repo_root)
    runtime = repo_root / "services" / "rag-local" / ".runtime"
    runtime.mkdir(parents=True, exist_ok=True)
    results: list[dict[str, Any]] = []

    with open(runtime / ".manager.lock", "a", encoding="utf-8") as lock_file:
        fcntl.flock(lock_file, fcntl.LOCK_EX)
        if action == "start":
            for name in targets:
                cfg = defs[name]
                if is_managed_running(_read_runtime_record(runtime, name)):
                    continue
                if is_port_listening(cfg["port"]):
                    raise RuntimeError(
                        f"{name} port 127.0.0.1:{cfg['port']} is already occupied; reuse or change port"
                    )
                exe = cfg["command"][0]
                if not os.access(exe, os.X_OK):
                    raise RuntimeError(f"Missing executable for {name}: {exe}")
                model_dir = cfg.get("model_dir")
                if model_dir is not None and not model_dir.is_dir():
                    raise RuntimeError(f"Missing model directory for {name}: {model_dir}")
            gpu = subprocess.run(["nvidia-smi", "-L"], capture_output=True, text=True)
            if gpu.returncode != 0:
                raise RuntimeError(
                    "NVIDIA driver/GPU is unavailable; local model services cannot start."
                )

        for name in targets:
            record = _read_runtime_record(runtime, name)
            if action == "stop":
                if not is_managed_running(record):
                    results.append({"name": f"rag-local:{name}", "status": "already_stopped"})
                    continue
                assert record is not None
                os.killpg(record["pid"], signal.SIGTERM)
                deadline = time.monotonic() + 10.0
                while is_managed_running(record) and time.monotonic() < deadline:
                    time.sleep(0.1)
                if is_managed_running(record):
                    os.killpg(record["pid"], signal.SIGKILL)
                results.append({"name": f"rag-local:{name}", "status": "stopped", "pid": record["pid"]})
                continue

            if is_managed_running(record):
                assert record is not None
                results.append({"name": f"rag-local:{name}", "status": "already_running", "pid": record["pid"]})
                continue

            cfg = defs[name]
            env = dict(os.environ, **cfg["env"])
            libs = Path(cfg["command"][0]).resolve().parent.parent / "lib"
            if libs.is_dir():
                existing_ld = env.get("LD_LIBRARY_PATH", "")
                env["LD_LIBRARY_PATH"] = f"{libs}:{existing_ld}" if existing_ld else str(libs)
            with open(runtime / f"{name}.log", "ab") as log_file:
                child = subprocess.Popen(
                    cfg["command"],
                    cwd=cfg["cwd"],
                    env=env,
                    stdin=subprocess.DEVNULL,
                    stdout=log_file,
                    stderr=log_file,
                    start_new_session=True,
                )
            new_record = {
                "pid": child.pid,
                "identity": proc_identity(child.pid),
                "port": cfg["port"],
                "command": cfg["command"],
            }
            _write_runtime_record(runtime / f"{name}.json", new_record)
            results.append(
                {
                    "name": f"rag-local:{name}",
                    "status": "launched",
                    "pid": child.pid,
                    "port": cfg["port"],
                    "log_path": str(runtime / f"{name}.log"),
                }
            )
    return results


def _expand_targets(target: str) -> tuple[list[str], bool, bool]:
    if target == "all":
        return (["embedding", "parser"], True, True)
    if target == "rag-local":
        return (["embedding", "parser"], False, False)
    if target in ("embedding", "parser"):
        return ([target], False, False)
    if target == "research-tools":
        return ([], True, False)
    if target in ("scholar-rag", "scholar-rag-mcp"):
        return ([], False, True)
    raise ValueError(f"Unknown service target: {target}")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="phaseagent service",
        description="Inspect and manage PhaSeAgent supporting services.",
    )
    parser.add_argument("action", choices=["status", "start", "stop"])
    parser.add_argument(
        "target",
        nargs="?",
        default="all",
        choices=["all", "rag-local", "embedding", "parser", "research-tools", "scholar-rag", "scholar-rag-mcp"],
        help="Target service (default: all).",
    )
    parser.add_argument("--repo-root", type=Path, default=None, help="Explicit PhaSeAgent repository root.")
    parser.add_argument("--json", action="store_true", help="Emit JSON output.")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    repo_root = (args.repo_root or find_repo_root()).resolve()
    rag_targets, include_rt, include_scholar = _expand_targets(args.target)

    if args.action == "status":
        payload: dict[str, Any] = {"services": []}
        if rag_targets:
            payload["services"].extend(inspect_rag_local(repo_root, rag_targets))
        if include_rt:
            payload["services"].append(inspect_research_tools(repo_root))
        if include_scholar:
            payload["services"].append(inspect_scholar_rag(repo_root))
        if args.json:
            print(json.dumps(payload, ensure_ascii=False, indent=2))
        else:
            for item in payload["services"]:
                if item["kind"] == "daemon":
                    state = f"running pid={item['pid']}" if item["running"] else "stopped"
                    port_state = "reachable" if item["reachable"] else "offline"
                    print(
                        f"{item['name']}: {state}; 127.0.0.1:{item['port']} {port_state}; "
                        f"exe_ready={item['executable_ready']}"
                    )
                else:
                    print(f"{item['name']} ({item['kind']}): ready={item['ready']}")
        return 0

    if not rag_targets and (include_rt or include_scholar):
        msg = "stdio MCP services (research-tools, scholar-rag-mcp) are spawned on demand by the MCP host."
        if args.json:
            print(json.dumps({"ok": True, "message": msg, "services": []}, ensure_ascii=False, indent=2))
        else:
            print(msg)
        return 0

    try:
        actions = manage_rag_local(repo_root, args.action, rag_targets)
    except RuntimeError as exc:
        if args.json:
            print(json.dumps({"ok": False, "error": str(exc)}, ensure_ascii=False, indent=2))
        else:
            print(f"Error: {exc}")
        return 1

    if args.json:
        print(json.dumps({"ok": True, "services": actions}, ensure_ascii=False, indent=2))
    else:
        for item in actions:
            extra = f" pid={item['pid']}" if "pid" in item else ""
            print(f"{item['name']}: {item['status']}{extra}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
