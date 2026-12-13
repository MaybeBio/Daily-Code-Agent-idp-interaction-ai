"""PhaSeAgent trace CLI: list, view, export, and compare archived runs."""

from __future__ import annotations

import argparse
from datetime import datetime
import hashlib
import http.server
import json
import os
from pathlib import Path
import re
import sys
import urllib.parse
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
OBSERVER_STATIC = Path(__file__).resolve().with_name("trace_static")

SECRET_KEY_RE = re.compile(
    r"^(authorization|password|api[_-]?key|access[_-]?token|refresh[_-]?token|secret|credential|auth[_-]?token)$",
    re.I,
)
SECRET_TEXT_RE = re.compile(
    r"\bBearer\s+[\w.\-/+=]+|\bsk-[A-Za-z0-9_-]{12,}|\bAIza[0-9A-Za-z\-_]{20,}|\bghp_[0-9A-Za-z]{20,}|\bxox[baprs]-[0-9A-Za-z-]{10,}",
    re.I,
)
SECRET_ASSIGN_RE = re.compile(
    r"(?<![A-Z0-9_])((?:[A-Z0-9_]*(?:API_KEY|ACCESS_TOKEN|REFRESH_TOKEN|SECRET|PASSWORD|TOKEN))\s*[=:]\s*)[^\s\"',}]+",
    re.I,
)
HOME_PREFIX_RE = re.compile(r"/(?:home|Users)/[^/\s\"':,;]+")
MNT_DATA_PREFIX_RE = re.compile(r"/mnt/data/[^/\s\"':,;]+")


def default_phaseagent_home() -> Path:
    env_home = os.environ.get("PHASEAGENT_HOME")
    if env_home:
        return Path(env_home).expanduser().resolve()
    return (Path.home() / ".local" / "share" / "phaseagent").resolve()


def find_project_root(start: Path | None = None) -> Path | None:
    current = (start or Path.cwd()).resolve()
    home = Path.home().resolve()
    while True:
        if (current / ".phaseagent").is_dir():
            return current
        if current == home or current.parent == current:
            return None
        if os.path.ismount(current):
            return None
        current = current.parent


def resolve_trace_dirs(
    *,
    base_dir: Path | None = None,
    scratch: bool = False,
    phaseagent_home: Path | None = None,
) -> list[Path]:
    home = (phaseagent_home or default_phaseagent_home()).resolve()
    if base_dir is not None:
        resolved = base_dir.resolve()
        if (resolved / ".phaseagent" / "traces").is_dir():
            return [resolved / ".phaseagent" / "traces"]
        if (resolved / "traces").is_dir():
            return [resolved / "traces"]
        return [resolved]
    if scratch:
        return [home / "scratch-runs"]
    dirs: list[Path] = []
    project_root = find_project_root()
    if project_root is not None:
        dirs.append(project_root / ".phaseagent" / "traces")
    scratch_dir = home / "scratch-runs"
    if scratch_dir.is_dir():
        dirs.append(scratch_dir)
    return dirs


def find_run_dir(
    run_id: str,
    *,
    base_dir: Path | None = None,
    scratch: bool = False,
    phaseagent_home: Path | None = None,
) -> Path | None:
    candidate = Path(run_id)
    if candidate.is_dir() and ((candidate / "run.json").exists() or (candidate / "snapshot.json").exists()):
        return candidate.resolve()
    for root in resolve_trace_dirs(base_dir=base_dir, scratch=scratch, phaseagent_home=phaseagent_home):
        target = root / run_id
        if target.is_dir():
            return target.resolve()
    return None


def sanitize_text(text: str, *, extra_prefixes: tuple[str, ...] = ()) -> str:
    result = SECRET_TEXT_RE.sub("[REDACTED]", text)
    result = SECRET_ASSIGN_RE.sub(r"\1[REDACTED]", result)
    phaseagent_home = str(default_phaseagent_home())
    if phaseagent_home:
        result = result.replace(phaseagent_home, "<PHASEAGENT_HOME>")
    for prefix in extra_prefixes:
        if prefix:
            result = result.replace(prefix, "<PREFIX>")
    user_home = str(Path.home().resolve())
    if user_home and user_home != "/":
        result = result.replace(user_home, "<HOME>")
    result = HOME_PREFIX_RE.sub("<HOME>", result)
    result = MNT_DATA_PREFIX_RE.sub("<DATA_HOME>", result)
    return result


def sanitize_value(value: Any, *, extra_prefixes: tuple[str, ...] = ()) -> Any:
    if isinstance(value, dict):
        return {
            k: "[REDACTED]" if SECRET_KEY_RE.match(str(k)) else sanitize_value(v, extra_prefixes=extra_prefixes)
            for k, v in value.items()
        }
    if isinstance(value, list):
        return [sanitize_value(item, extra_prefixes=extra_prefixes) for item in value]
    if isinstance(value, str):
        return sanitize_text(value, extra_prefixes=extra_prefixes)
    return value


def _read_json(path: Path, default: Any = None) -> Any:
    if not path.is_file():
        return default
    return json.loads(path.read_text(encoding="utf-8"))


def _read_events_jsonl(run_dir: Path) -> list[dict[str, Any]]:
    candidates = [run_dir / "events.jsonl", run_dir / "trace" / "events.jsonl"]
    events_path = next((p for p in candidates if p.is_file()), None)
    if events_path is None:
        return []
    records: list[dict[str, Any]] = []
    with events_path.open("r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if '.delta"' in line:
                try:
                    probe = json.loads(line)
                except json.JSONDecodeError:
                    records.append({"type": "raw.line", "raw": line})
                    continue
                if isinstance(probe, dict) and str(probe.get("type", "")).endswith(".delta"):
                    continue
                records.append(probe)
                continue
            try:
                records.append(json.loads(line))
            except json.JSONDecodeError:
                records.append({"type": "raw.line", "raw": line})
    return records


def _extract_skill_name(tool_name: str, tool_input: Any) -> str | None:
    if not isinstance(tool_input, dict):
        return None
    if tool_name == "skill":
        for key in ("name", "skill"):
            val = tool_input.get(key)
            if isinstance(val, str) and val.strip():
                return val.strip()
    if tool_name == "read":
        file_path = tool_input.get("filePath") or tool_input.get("path")
        if isinstance(file_path, str) and file_path.endswith("/SKILL.md"):
            parts = Path(file_path).parts
            if len(parts) >= 2:
                return parts[-2]
    return None


def _collect_runtime_log_alerts(run_dir: Path, run_meta: dict[str, Any]) -> list[dict[str, str]]:
    candidates: list[Path] = []
    project_root = run_meta.get("projectRoot")
    if isinstance(project_root, str) and project_root:
        candidates.append(Path(project_root) / ".phaseagent" / "logs" / "runtime.log")
    if run_dir.parent.name == "traces":
        candidates.append(run_dir.parent.parent / "logs" / "runtime.log")
    log_file = next((p for p in candidates if p.is_file()), None)
    if log_file is None:
        return []

    started_ms = int(run_meta.get("startedAt") or 0)
    ended_ms = int(run_meta.get("completedAt") or run_meta.get("updatedAt") or 0)
    alerts: list[dict[str, str]] = []
    try:
        with log_file.open("r", encoding="utf-8", errors="replace") as handle:
            for raw_line in handle:
                line = raw_line.strip()
                if "level=Error" not in line:
                    continue
                in_window = True
                if line.startswith("timestamp=") and started_ms > 0:
                    ts_token = line.split(" ", 1)[0].partition("=")[2]
                    try:
                        parsed_ms = int(datetime.fromisoformat(ts_token.replace("Z", "+00:00")).timestamp() * 1000)
                        upper = (ended_ms + 10_000) if ended_ms > 0 else (parsed_ms + 1)
                        in_window = (started_ms - 10_000) <= parsed_ms <= upper
                    except ValueError:
                        in_window = True
                if in_window:
                    alerts.append({"level": "error", "message": f"后端运行错误日志: {line[:400]}"})
                    if len(alerts) >= 20:
                        break
    except OSError:
        return []
    return alerts


def load_run(run_dir: Path, *, include_events: bool = True) -> dict[str, Any]:
    run_meta = _read_json(run_dir / "run.json", {}) or {}
    snapshot = _read_json(run_dir / "snapshot.json", {}) or {}
    events = _read_events_jsonl(run_dir) if include_events else []
    if not run_meta and isinstance(snapshot.get("run"), dict):
        run_meta = snapshot["run"]
    if "run" not in snapshot:
        snapshot["run"] = run_meta
    return {"run_dir": run_dir, "run": run_meta, "snapshot": snapshot, "events": events}


def _normalize_for_observer(loaded: dict[str, Any]) -> dict[str, Any]:
    snap = dict(loaded["snapshot"])
    run = dict(loaded["run"])
    raw_events: list[dict[str, Any]] = list(loaded.get("events") or [])
    root_sid = run.get("rootSessionID") or run.get("id") or "root"
    run.setdefault("id", loaded["run_dir"].name)
    run.setdefault("title", run.get("tag") or run["id"])
    run.setdefault("rootSessionID", root_sid)
    run.setdefault("initialFaculty", "research-coordinator")
    run.setdefault("prompt", "")
    run.setdefault("status", "completed")

    sessions_by_id: dict[str, dict[str, Any]] = {
        str(s["id"]): dict(s) for s in snap.get("sessions", []) if isinstance(s, dict) and s.get("id")
    }
    sessions_by_id.setdefault(root_sid, {"id": root_sid, "faculty": run["initialFaculty"]})

    reasoning_by_id: dict[str, dict[str, Any]] = {
        str(r.get("id", f"cot_{idx}")): dict(r)
        for idx, r in enumerate(snap.get("reasoning", []))
        if isinstance(r, dict)
    }
    tools_by_key: dict[str, dict[str, Any]] = {}
    for idx, t in enumerate(snap.get("toolCalls", [])):
        if isinstance(t, dict):
            key = json.dumps([t.get("sessionID", root_sid), t.get("messageID") or "", t.get("callID", f"call_{idx}")])
            tools_by_key[key] = dict(t)

    perms_by_id: dict[str, dict[str, Any]] = {
        str(p.get("requestID", f"perm_{idx}")): dict(p)
        for idx, p in enumerate(snap.get("permissions", []))
        if isinstance(p, dict)
    }

    extra_timeline: list[dict[str, Any]] = []
    switches: list[dict[str, Any]] = list(snap.get("switches", []))
    skills: list[dict[str, Any]] = list(snap.get("skills", []))
    seen_skills: set[str] = {str(s.get("name")) for s in skills if isinstance(s, dict) and s.get("name")}
    alerts: list[dict[str, Any]] = list(snap.get("alerts", []))
    input_tokens = 0
    output_tokens = 0
    reasoning_tokens = 0
    max_ts = int(snap.get("updatedAt") or run.get("updatedAt") or 0)

    for ev in raw_events:
        if not isinstance(ev, dict):
            continue
        ev_type = str(ev.get("type", ""))
        sid = str(ev.get("sessionID") or root_sid)
        ts = int(ev.get("timestamp") or 0)
        if ts > max_ts:
            max_ts = ts
        data = ev.get("data") if isinstance(ev.get("data"), dict) else {}
        info = data.get("info") if isinstance(data.get("info"), dict) else {}
        node = sessions_by_id.setdefault(sid, {"id": sid})

        if ev_type in ("session.created", "session.updated"):
            for field in ("parentID", "agent", "faculty", "title"):
                val = info.get(field) or data.get(field)
                if isinstance(val, str) and val:
                    node[field] = val
        elif ev_type == "session.next.faculty.selected":
            fac = data.get("faculty")
            if isinstance(fac, str) and fac:
                prev_fac = node.get("faculty")
                node["faculty"] = fac
                if prev_fac and prev_fac != fac:
                    switches.append({"sessionID": sid, "from": prev_fac, "to": fac, "timestamp": ts})
                    extra_timeline.append(
                        {
                            "id": ev.get("id") or f"fac_{ts}_{sid}",
                            "kind": "faculty",
                            "label": f"切换 Faculty → {fac}",
                            "summary": f"{prev_fac} → {fac}",
                            "faculty": fac,
                            "sessionID": sid,
                            "timestamp": ts,
                            "status": "selected",
                            "raw": ev,
                        }
                    )
        elif ev_type == "session.next.handoff.completed":
            fac = node.get("faculty") or run["initialFaculty"]
            extra_timeline.append(
                {
                    "id": ev.get("id") or f"handoff_{ts}_{sid}",
                    "kind": "faculty",
                    "label": f"Faculty 交接生效 ({fac})",
                    "summary": str(data.get("handoffID") or ""),
                    "faculty": fac,
                    "sessionID": sid,
                    "timestamp": ts,
                    "status": "completed",
                    "raw": ev,
                }
            )
        elif ev_type == "session.next.handoff.failed":
            msg = str(data.get("message") or "Faculty handoff failed")
            alerts.append({"level": "error", "message": f"[{sid[-8:]}] 领域切换失败: {msg}"})
            extra_timeline.append(
                {
                    "id": ev.get("id") or f"handoff_err_{ts}_{sid}",
                    "kind": "error",
                    "label": "Faculty 交接失败",
                    "summary": msg,
                    "faculty": node.get("faculty") or run["initialFaculty"],
                    "sessionID": sid,
                    "timestamp": ts,
                    "status": "error",
                    "anomaly": True,
                    "raw": ev,
                }
            )
        elif ev_type == "session.next.prompt.admitted":
            prompt_obj = data.get("prompt") if isinstance(data.get("prompt"), dict) else {}
            prompt_text = str(prompt_obj.get("text") or "")
            prompt_fac = prompt_obj.get("faculty")
            if isinstance(prompt_fac, str) and prompt_fac:
                node.setdefault("faculty", prompt_fac)
            if sid == root_sid and prompt_text and not run.get("prompt"):
                run["prompt"] = prompt_text
            model_obj = prompt_obj.get("model") if isinstance(prompt_obj.get("model"), dict) else {}
            if sid == root_sid and model_obj.get("id") and not run.get("model"):
                prov = model_obj.get("providerID")
                run["model"] = f"{prov}/{model_obj['id']}" if prov else str(model_obj["id"])
            if prompt_text:
                extra_timeline.append(
                    {
                        "id": str(data.get("messageID") or ev.get("id") or f"user_{ts}"),
                        "kind": "user",
                        "label": "用户输入" if sid == root_sid else "子智能体任务指令",
                        "summary": prompt_text,
                        "faculty": node.get("faculty") or run["initialFaculty"],
                        "sessionID": sid,
                        "timestamp": ts,
                        "status": "completed",
                        "raw": ev,
                    }
                )
        elif ev_type == "question.v2.replied":
            answers = data.get("answers")
            extra_timeline.append(
                {
                    "id": ev.get("id") or f"qreply_{ts}",
                    "kind": "user",
                    "label": "交互澄清回复",
                    "summary": json.dumps(answers, ensure_ascii=False) if answers is not None else "",
                    "faculty": node.get("faculty") or run["initialFaculty"],
                    "sessionID": sid,
                    "timestamp": ts,
                    "status": "resolved",
                    "raw": ev,
                }
            )
        elif ev_type in ("session.next.reasoning.ended", "session.next.reasoning.partial"):
            rid = str(data.get("reasoningID") or "default")
            mid = str(data.get("assistantMessageID") or "")
            rec_id = json.dumps([sid, mid, rid])
            text = str(data.get("text") or "")
            if rec_id not in reasoning_by_id or ev_type.endswith(".ended"):
                reasoning_by_id[rec_id] = {
                    "id": rec_id,
                    "sessionID": sid,
                    "messageID": mid or None,
                    "text": text,
                    "timestamp": ts,
                    "partial": ev_type.endswith(".partial"),
                }
        elif ev_type in ("session.next.text.ended", "session.next.text.partial"):
            text = str(data.get("text") or "")
            is_partial = ev_type.endswith(".partial")
            if text:
                extra_timeline.append(
                    {
                        "id": ev.get("id") or f"txt_{ts}_{sid}",
                        "kind": "assistant",
                        "label": "助手回复 (未闭合中断残余)" if is_partial else ("协调者回复" if sid == root_sid else "专业子智能体汇报"),
                        "summary": text,
                        "faculty": node.get("faculty") or run["initialFaculty"],
                        "sessionID": sid,
                        "timestamp": ts,
                        "status": "error" if is_partial else "completed",
                        "anomaly": is_partial,
                        "raw": ev,
                    }
                )
        elif ev_type == "session.next.tool.called":
            cid = str(data.get("callID") or f"call_{ts}")
            mid = str(data.get("assistantMessageID") or "")
            key = json.dumps([sid, mid, cid])
            inp = data.get("input") if isinstance(data.get("input"), dict) else data.get("input")
            tools_by_key.setdefault(
                key,
                {
                    "callID": cid,
                    "sessionID": sid,
                    "messageID": mid or None,
                    "tool": str(data.get("tool") or "unknown"),
                    "workdir": inp.get("workdir") if isinstance(inp, dict) else None,
                    "env": inp.get("env") if isinstance(inp, dict) else None,
                    "input": inp,
                    "startedAt": ts,
                },
            )
        elif ev_type in ("session.next.tool.success", "session.next.tool.failed"):
            cid = str(data.get("callID") or "")
            mid = str(data.get("assistantMessageID") or "")
            key = json.dumps([sid, mid, cid])
            existing = tools_by_key.setdefault(
                key,
                {"callID": cid, "sessionID": sid, "messageID": mid or None, "tool": "unknown", "startedAt": ts},
            )
            structured = data.get("structured") if isinstance(data.get("structured"), dict) else {}
            if existing.get("output") is None:
                existing["output"] = data.get("result") if data.get("result") is not None else data.get("content")
            if data.get("error") is not None and not existing.get("error"):
                existing["error"] = json.dumps(data.get("error"), ensure_ascii=False)
            if isinstance(structured.get("exit"), int):
                existing["exitCode"] = structured["exit"]
            existing["completedAt"] = ts
        elif ev_type == "session.next.tool.input.partial":
            cid = str(data.get("callID") or "partial")
            extra_timeline.append(
                {
                    "id": ev.get("id") or f"tool_partial_{ts}",
                    "kind": "error",
                    "label": f"工具参数流中断 ({cid})",
                    "summary": str(data.get("text") or ""),
                    "faculty": node.get("faculty") or run["initialFaculty"],
                    "sessionID": sid,
                    "timestamp": ts,
                    "status": "error",
                    "anomaly": True,
                    "raw": ev,
                }
            )
        elif ev_type == "session.next.step.ended":
            tok = data.get("tokens") if isinstance(data.get("tokens"), dict) else {}
            input_tokens += int(tok.get("input") or 0)
            output_tokens += int(tok.get("output") or 0)
            reasoning_tokens += int(tok.get("reasoning") or 0)
            finish_reason = str(data.get("finish") or "stop")
            extra_timeline.append(
                {
                    "id": ev.get("id") or f"step_{ts}_{sid}",
                    "kind": "model",
                    "label": "模型轮次结束",
                    "summary": f"finish={finish_reason} in={tok.get('input', 0)} out={tok.get('output', 0)} cot={tok.get('reasoning', 0)}",
                    "faculty": node.get("faculty") or run["initialFaculty"],
                    "sessionID": sid,
                    "timestamp": ts,
                    "status": finish_reason if finish_reason in ("stop", "tool-calls") else "completed",
                    "raw": ev,
                }
            )
        elif ev_type == "session.next.step.failed":
            err_obj = data.get("error")
            err_msg = err_obj.get("message") if isinstance(err_obj, dict) else str(err_obj or "Step failed")
            alerts.append({"level": "error", "message": f"[{sid[-8:]}] 模型步骤中断/报错: {err_msg}"})
            extra_timeline.append(
                {
                    "id": ev.get("id") or f"step_err_{ts}_{sid}",
                    "kind": "error",
                    "label": "模型步骤异常中断",
                    "summary": str(err_msg),
                    "faculty": node.get("faculty") or run["initialFaculty"],
                    "sessionID": sid,
                    "timestamp": ts,
                    "status": "error",
                    "anomaly": True,
                    "raw": ev,
                }
            )
        elif ev_type in ("permission.v2.decided", "permission.v2.asked"):
            req_id = str(data.get("requestID") or data.get("id") or f"perm_{ts}")
            perms_by_id.setdefault(
                req_id,
                {
                    "requestID": req_id,
                    "sessionID": sid,
                    "action": str(data.get("action") or ""),
                    "resources": [r for r in (data.get("resources") or []) if isinstance(r, str)],
                    "effect": data.get("effect") if data.get("effect") in ("allow", "deny") else "ask",
                    "reason": data.get("reason"),
                    "mode": data.get("mode"),
                    "timestamp": ts,
                },
            )
        elif ev_type == "permission.v2.replied":
            req_id = str(data.get("requestID") or "")
            reply = data.get("reply")
            if req_id in perms_by_id and reply in ("once", "always", "reject"):
                perms_by_id[req_id]["effect"] = "deny" if reply == "reject" else "allow"
                perms_by_id[req_id]["reply"] = reply
                perms_by_id[req_id]["timestamp"] = ts

    def faculty_of(session_id: str) -> str:
        info_node = sessions_by_id.get(session_id) or {}
        return str(info_node.get("faculty") or info_node.get("agent") or run.get("initialFaculty") or "research-coordinator")

    reasoning_list = sorted(reasoning_by_id.values(), key=lambda r: int(r.get("timestamp") or 0))
    tools_list = sorted(tools_by_key.values(), key=lambda t: int(t.get("startedAt") or t.get("completedAt") or 0))
    perms_list = sorted(perms_by_id.values(), key=lambda p: int(p.get("timestamp") or 0))

    if "events" in snap and isinstance(snap["events"], list) and snap["events"]:
        normalized_events = snap["events"]
    else:
        normalized_events = list(extra_timeline)
        for idx, rec in enumerate(reasoning_list, start=1):
            sid = str(rec.get("sessionID") or root_sid)
            is_partial = bool(rec.get("partial"))
            normalized_events.append(
                {
                    "id": rec.get("id", f"cot_{idx}"),
                    "kind": "model",
                    "label": "模型推理 (CoT · 未闭合中断残余)" if is_partial else "模型推理 (CoT)",
                    "summary": rec.get("text", ""),
                    "faculty": faculty_of(sid),
                    "sessionID": sid,
                    "timestamp": rec.get("timestamp", 0),
                    "status": "error" if is_partial else "completed",
                    "anomaly": is_partial,
                    "raw": {"type": "session.next.reasoning", "data": rec},
                }
            )
        for idx, tool in enumerate(tools_list, start=1):
            sid = str(tool.get("sessionID") or root_sid)
            t_name = str(tool.get("tool", "tool"))
            skill_name = _extract_skill_name(t_name, tool.get("input"))
            if skill_name and skill_name not in seen_skills:
                seen_skills.add(skill_name)
                skills.append({"name": skill_name, "sessionID": sid})
            has_error = bool(tool.get("error")) or (tool.get("exitCode") not in (None, 0))
            normalized_events.append(
                {
                    "id": tool.get("callID", f"tool_{idx}"),
                    "kind": "skill" if skill_name else "tool",
                    "label": f"Skill: {skill_name}" if skill_name else t_name,
                    "summary": f"workdir={tool.get('workdir') or ''} env={tool.get('env') or 'default'}".strip(),
                    "faculty": faculty_of(sid),
                    "sessionID": sid,
                    "timestamp": tool.get("completedAt") or tool.get("startedAt") or 0,
                    "status": "command_error" if tool.get("exitCode") not in (None, 0) else ("error" if tool.get("error") else "success"),
                    "anomaly": has_error,
                    "input": tool.get("input"),
                    "output": tool.get("output") if tool.get("output") is not None else tool.get("error"),
                    "raw": {"type": "tool.completed", "data": tool},
                }
            )
        for idx, perm in enumerate(perms_list, start=1):
            sid = str(perm.get("sessionID") or root_sid)
            effect = perm.get("effect", "ask")
            normalized_events.append(
                {
                    "id": perm.get("requestID", f"perm_{idx}"),
                    "kind": "review",
                    "label": f"权限判定: {perm.get('action', '')}",
                    "summary": perm.get("reason") or f"{effect} ({', '.join(perm.get('resources', []))})",
                    "faculty": faculty_of(sid),
                    "sessionID": sid,
                    "timestamp": perm.get("timestamp", 0),
                    "status": "denied" if effect == "deny" else ("approved" if effect == "allow" else "manual"),
                    "raw": {"type": "permission.v2", "data": perm},
                }
            )
        normalized_events.sort(key=lambda item: int(item.get("timestamp") or 0))
        for seq_idx, item in enumerate(normalized_events, start=1):
            item["seq"] = seq_idx

    alerts.extend(_collect_runtime_log_alerts(loaded["run_dir"], run))

    raw_stats = snap.get("stats", {})
    computed_tool_errors = sum(
        1 for t in tools_list if bool(t.get("error")) or (t.get("exitCode") not in (None, 0))
    )
    stats = {
        "toolCalls": max(int(raw_stats.get("toolCalls", 0)), len(tools_list)),
        "facultySwitches": max(int(raw_stats.get("facultySwitches", 0)), len(switches)),
        "skills": max(int(raw_stats.get("skills", 0)), len(skills)),
        "inputTokens": int(raw_stats.get("inputTokens", 0)) or input_tokens,
        "outputTokens": int(raw_stats.get("outputTokens", 0)) or output_tokens,
        "reasoningTokens": int(raw_stats.get("reasoningTokens", 0)) or reasoning_tokens,
        "cacheReadTokens": raw_stats.get("cacheReadTokens"),
        "cacheWriteTokens": raw_stats.get("cacheWriteTokens"),
        "modelUsage": raw_stats.get("modelUsage", []),
        "toolErrors": max(int(raw_stats.get("toolErrors", 0)), computed_tool_errors),
        "commandErrors": raw_stats.get("commandErrors", 0),
        "pendingRequests": raw_stats.get("pendingRequests", 0),
        "durableEvents": max(int(raw_stats.get("durableEvents", 0)), len(raw_events)),
        "sessions": max(int(raw_stats.get("sessions", 0)), len(sessions_by_id)),
        "displayEvents": len(normalized_events),
    }

    return {
        "run": run,
        "updatedAt": max_ts,
        "executionStatus": "failed" if run.get("status") == "failed" else ("idle" if run.get("status") == "completed" else "running"),
        "scientificStatus": snap.get("scientificStatus", "unreviewed"),
        "sessions": list(sessions_by_id.values()),
        "events": normalized_events,
        "skills": skills,
        "switches": switches,
        "artifacts": snap.get("artifacts", []),
        "artifactContents": snap.get("artifactContents", {}),
        "alerts": alerts,
        "pending": snap.get("pending", {}),
        "stats": stats,
        "reasoning": reasoning_list,
        "toolCalls": tools_list,
        "permissions": perms_list,
    }


def build_sanitized_bundle(loaded: dict[str, Any]) -> dict[str, Any]:
    project_root = loaded["run"].get("projectRoot") or ""
    extra_prefixes = (project_root,) if project_root else ()
    observer_snap = _normalize_for_observer(loaded)
    sanitized_snap = sanitize_value(observer_snap, extra_prefixes=extra_prefixes)
    sanitized_events_lines = [
        json.dumps(sanitize_value(ev, extra_prefixes=extra_prefixes), ensure_ascii=False)
        for ev in loaded["events"]
    ]
    return {
        "snapshot": sanitized_snap,
        "events": "\n".join(sanitized_events_lines) + ("\n" if sanitized_events_lines else ""),
    }


def render_workflow_html(bundles: list[dict[str, Any]]) -> str:
    data_js = (
        "window.TRACE_RUNS="
        + json.dumps(bundles, ensure_ascii=False)
        + ";\nwindow.TRACE_SNAPSHOT=window.TRACE_RUNS.at(-1).snapshot;\n"
        + "window.TRACE_EVENTS=window.TRACE_RUNS.at(-1).events;"
    ).replace("<", "\\u003c")

    index_path = OBSERVER_STATIC / "index.html"
    style_path = OBSERVER_STATIC / "style.css"
    app_path = OBSERVER_STATIC / "app.js"
    if index_path.is_file() and style_path.is_file() and app_path.is_file():
        html = index_path.read_text(encoding="utf-8")
        html = html.replace(
            '<link rel="stylesheet" href="style.css">',
            f"<style>{style_path.read_text(encoding='utf-8')}</style>",
        )
        html = html.replace(
            '<script src="app.js"></script>',
            f"<script>{data_js}\n{app_path.read_text(encoding='utf-8')}</script>",
        )
        return html

    return (
        "<!doctype html><html lang='en'><head><meta charset='utf-8'>"
        "<title>PhaSeAgent Trace</title></head><body>"
        "<h1>PhaSeAgent Trace Export</h1><pre id='out'></pre>"
        f"<script>{data_js}\n"
        "document.getElementById('out').textContent = JSON.stringify(window.TRACE_SNAPSHOT, null, 2);"
        "</script></body></html>"
    )


def render_live_observer_html() -> str:
    index_path = OBSERVER_STATIC / "index.html"
    style_path = OBSERVER_STATIC / "style.css"
    app_path = OBSERVER_STATIC / "app.js"
    if index_path.is_file() and style_path.is_file() and app_path.is_file():
        html = index_path.read_text(encoding="utf-8")
        html = html.replace(
            '<link rel="stylesheet" href="style.css">',
            f"<style>{style_path.read_text(encoding='utf-8')}</style>",
        )
        html = html.replace(
            '<script src="app.js"></script>',
            f"<script>{app_path.read_text(encoding='utf-8')}</script>",
        )
        return html
    return render_workflow_html([{"snapshot": {"run": {"id": "live"}}, "events": ""}])


def cmd_list(args: argparse.Namespace) -> int:
    runs: list[dict[str, Any]] = []
    seen: set[Path] = set()
    for root in resolve_trace_dirs(base_dir=args.dir, scratch=args.scratch):
        if not root.is_dir():
            continue
        for entry in sorted(root.iterdir()):
            if not entry.is_dir() or entry in seen:
                continue
            if not ((entry / "run.json").exists() or (entry / "snapshot.json").exists()):
                continue
            seen.add(entry)
            fast_loaded = load_run(entry, include_events=False)
            run_meta = fast_loaded["run"]
            snap = fast_loaded["snapshot"]
            snap_ts = int(snap.get("updatedAt") or 0)
            run_ts = int(run_meta.get("updatedAt") or 0)
            if snap_ts >= run_ts and snap.get("stats"):
                run = run_meta
                stats = snap["stats"]
                reasoning_count = stats.get("reasoningParts", len(snap.get("reasoning", [])))
            else:
                normalized = _normalize_for_observer(load_run(entry, include_events=True))
                run = normalized["run"]
                stats = normalized["stats"]
                reasoning_count = len(normalized.get("reasoning", []))
            runs.append(
                {
                    "run_id": run.get("id", entry.name),
                    "tag": run.get("tag"),
                    "status": run.get("status", "unknown"),
                    "mode": run.get("mode", "project"),
                    "faculty": run.get("initialFaculty"),
                    "model": run.get("model"),
                    "started_at": run.get("startedAt"),
                    "sessions": stats.get("sessions", len(snap.get("sessions", []))),
                    "tool_calls": stats.get("toolCalls", len(snap.get("toolCalls", []))),
                    "reasoning_parts": reasoning_count,
                    "path": str(entry),
                }
            )
    if args.json:
        print(json.dumps(runs, ensure_ascii=False, indent=2))
        return 0
    if not runs:
        print("No traces found.")
        return 0
    for item in runs:
        tag = f" [{item['tag']}]" if item.get("tag") else ""
        print(
            f"{item['run_id']}{tag}\t{item['status']}\tfaculty={item.get('faculty') or '-'}\t"
            f"sessions={item['sessions']}\ttools={item['tool_calls']}\treasoning={item['reasoning_parts']}"
        )
    return 0


def cmd_view(args: argparse.Namespace) -> int:
    run_dir = find_run_dir(args.run_id, base_dir=args.dir, scratch=args.scratch)
    if run_dir is None:
        print(f"Trace run not found: {args.run_id}", file=sys.stderr)
        return 1
    if args.serve:
        live_html = render_live_observer_html().encode("utf-8")

        class Handler(http.server.BaseHTTPRequestHandler):
            def do_GET(self) -> None:  # noqa: N802
                parsed = urllib.parse.urlparse(self.path)
                if parsed.path in ("/", "/index.html", "/workflow.html"):
                    self.send_response(200)
                    self.send_header("Content-Type", "text/html; charset=utf-8")
                    self.end_headers()
                    self.wfile.write(live_html)
                    return
                if parsed.path == "/api/snapshot":
                    fresh = build_sanitized_bundle(load_run(run_dir))
                    self.send_response(200)
                    self.send_header("Content-Type", "application/json; charset=utf-8")
                    self.end_headers()
                    self.wfile.write(json.dumps(fresh["snapshot"], ensure_ascii=False).encode("utf-8"))
                    return
                if parsed.path == "/api/events":
                    fresh = build_sanitized_bundle(load_run(run_dir))
                    self.send_response(200)
                    self.send_header("Content-Type", "application/x-ndjson; charset=utf-8")
                    self.end_headers()
                    self.wfile.write(fresh["events"].encode("utf-8"))
                    return
                self.send_error(404)

            def log_message(self, format: str, *msg_args: Any) -> None:  # noqa: A002
                return

        server = http.server.ThreadingHTTPServer(("127.0.0.1", args.port), Handler)
        print(f"Serving trace {args.run_id} at http://127.0.0.1:{args.port}")
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            server.server_close()
        return 0

    loaded = load_run(run_dir)
    bundle = build_sanitized_bundle(loaded)

    if args.json:
        print(json.dumps(bundle["snapshot"], ensure_ascii=False, indent=2))
        return 0

    snap = bundle["snapshot"]
    run = snap["run"]
    stats = snap["stats"]
    print(f"Run: {run.get('id')} ({run.get('status')})")
    if run.get("tag"):
        print(f"Tag: {run.get('tag')}")
    print(f"Faculty: {run.get('initialFaculty') or '-'} | Model: {run.get('model') or '-'}")
    print(
        f"Stats: sessions={stats['sessions']} toolCalls={stats['toolCalls']} "
        f"toolErrors={stats['toolErrors']} reasoningTokens={stats['reasoningTokens']} "
        f"inputTokens={stats['inputTokens']} outputTokens={stats['outputTokens']}"
    )
    if snap.get("reasoning"):
        print(f"CoT Reasoning ({len(snap['reasoning'])} parts):")
        for part in snap["reasoning"][:5]:
            preview = str(part.get("text", "")).replace("\n", " ")[:120]
            print(f"  - [{part.get('sessionID')}] {preview}")
    if snap.get("toolCalls"):
        print(f"Tool Calls ({len(snap['toolCalls'])}):")
        for call in snap["toolCalls"][:10]:
            print(f"  - {call.get('tool')} (exit={call.get('exitCode', '-')})")
    return 0


def cmd_export(args: argparse.Namespace) -> int:
    run_dir = find_run_dir(args.run_id, base_dir=args.dir, scratch=args.scratch)
    if run_dir is None:
        print(f"Trace run not found: {args.run_id}", file=sys.stderr)
        return 1
    if getattr(args, "biomnibench", False):
        if args.compare or args.output is None:
            print("BiomniBench export requires --output and a single run", file=sys.stderr)
            return 1
        return export_biomnibench(run_dir, args.output.resolve())
    bundles: list[dict[str, Any]] = []
    if args.compare:
        other_dir = find_run_dir(args.compare, base_dir=args.dir, scratch=args.scratch)
        if other_dir is None:
            print(f"Comparison trace run not found: {args.compare}", file=sys.stderr)
            return 1
        bundles.append(build_sanitized_bundle(load_run(other_dir)))

    primary_bundle = build_sanitized_bundle(load_run(run_dir))
    bundles.append(primary_bundle)

    out_dir = (args.output or run_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    html_path = out_dir / "workflow.html"
    events_path = out_dir / ("events.sanitized.jsonl" if out_dir == run_dir.resolve() else "events.jsonl")
    checksums_path = out_dir / "checksums.json"

    html_path.write_text(render_workflow_html(bundles), encoding="utf-8")
    events_path.write_text(primary_bundle["events"], encoding="utf-8")

    checksums = {
        path.name: hashlib.sha256(path.read_bytes()).hexdigest()
        for path in (html_path, events_path)
    }
    checksums_path.write_text(json.dumps(checksums, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    result = {
        "run_id": args.run_id,
        "output_dir": str(out_dir),
        "workflow_html": str(html_path),
        "events_jsonl": str(events_path),
        "checksums_json": str(checksums_path),
    }
    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2))
    else:
        print(str(html_path))
    return 0


def export_biomnibench(run_dir: Path, output_dir: Path) -> int:
    loaded = load_run(run_dir)
    run = loaded["run"]
    root = run.get("rootSessionID") or run.get("id")
    if run.get("status") != "completed" or not root:
        print("BiomniBench export requires a completed run with a root session", file=sys.stderr)
        return 1
    expected = {name: output_dir / name for name in ("answer.txt", "trace.md")}
    for target in expected.values():
        if target.is_symlink() or (target.exists() and not target.is_file()):
            print(f"Benchmark output is not a regular file: {target}", file=sys.stderr)
            return 1
    existing_answer = expected["answer.txt"]
    root_text: dict[str, list[str]] = {}
    final_message: str | None = None
    for event in loaded["events"]:
        if event.get("sessionID") != root:
            continue
        data = event.get("data", {})
        message_id = data.get("assistantMessageID")
        if not message_id:
            continue
        if event["type"] == "session.next.text.ended" and isinstance(data.get("text"), str):
            root_text.setdefault(message_id, []).append(data["text"])
        if event["type"] == "session.next.step.ended" and data.get("finish") == "stop":
            final_message = message_id
    answer = existing_answer.read_text(encoding="utf-8").strip() if existing_answer.is_file() else ""
    if not answer and final_message is not None:
        answer = "\n\n".join(root_text.get(final_message, [])).strip()
    if not answer:
        print("The root session has no final answer in the archived events", file=sys.stderr)
        return 1
    observer = build_sanitized_bundle(loaded)["snapshot"]
    tools = sorted(observer.get("toolCalls", []), key=lambda call: call.get("startedAt") or 0)
    lines = ["# Analysis trace", "", f"Run ID: {root}", ""]
    for index, call in enumerate(tools, 1):
        lines.append(f"## {index}. {call['tool']} (session {call.get('sessionID', '')})")
        lines.append("")
        for field in ("env", "input", "output", "exitCode", "error"):
            value = call.get(field)
            if value is None:
                continue
            rendered = value if isinstance(value, str) else json.dumps(value, ensure_ascii=False)
            excerpt = rendered[:4000] + ("\n[Excerpt truncated]" if len(rendered) > 4000 else "")
            lines.extend([f"{field}:", "", *(f"    {line}" for line in excerpt.splitlines()), ""])
    safe_answer = sanitize_text(answer, extra_prefixes=(run.get("projectRoot") or "",))
    lines.extend(["## Reported findings", "", safe_answer, ""])
    output_dir.mkdir(parents=True, exist_ok=True)
    for name, content in (("answer.txt", safe_answer + "\n"), ("trace.md", "\n".join(lines))):
        target = expected[name]
        if not target.is_file() or target.stat().st_size == 0:
            target.write_text(content, encoding="utf-8")
    return 0


def cmd_compare(args: argparse.Namespace) -> int:
    dir_a = find_run_dir(args.run_a, base_dir=args.dir, scratch=args.scratch)
    dir_b = find_run_dir(args.run_b, base_dir=args.dir, scratch=args.scratch)
    if dir_a is None:
        print(f"Trace run not found: {args.run_a}", file=sys.stderr)
        return 1
    if dir_b is None:
        print(f"Trace run not found: {args.run_b}", file=sys.stderr)
        return 1

    bundle_a = build_sanitized_bundle(load_run(dir_a))
    bundle_b = build_sanitized_bundle(load_run(dir_b))
    snap_a = bundle_a["snapshot"]
    snap_b = bundle_b["snapshot"]

    def summary(snap: dict[str, Any]) -> dict[str, Any]:
        run = snap["run"]
        stats = snap["stats"]
        started = run.get("startedAt") or 0
        completed = run.get("completedAt") or snap.get("updatedAt") or started
        return {
            "id": run.get("id"),
            "tag": run.get("tag"),
            "status": run.get("status"),
            "model": run.get("model"),
            "faculty": run.get("initialFaculty"),
            "duration_ms": max(0, completed - started),
            "sessions": stats["sessions"],
            "tool_calls": stats["toolCalls"],
            "tool_errors": stats["toolErrors"],
            "reasoning_parts": len(snap.get("reasoning", [])),
            "reasoning_tokens": stats["reasoningTokens"],
            "input_tokens": stats["inputTokens"],
            "output_tokens": stats["outputTokens"],
        }

    sum_a = summary(snap_a)
    sum_b = summary(snap_b)
    diff = {
        "duration_ms": sum_b["duration_ms"] - sum_a["duration_ms"],
        "sessions": sum_b["sessions"] - sum_a["sessions"],
        "tool_calls": sum_b["tool_calls"] - sum_a["tool_calls"],
        "tool_errors": sum_b["tool_errors"] - sum_a["tool_errors"],
        "reasoning_parts": sum_b["reasoning_parts"] - sum_a["reasoning_parts"],
        "reasoning_tokens": sum_b["reasoning_tokens"] - sum_a["reasoning_tokens"],
        "input_tokens": sum_b["input_tokens"] - sum_a["input_tokens"],
        "output_tokens": sum_b["output_tokens"] - sum_a["output_tokens"],
    }
    report: dict[str, Any] = {"run_a": sum_a, "run_b": sum_b, "diff": diff}

    if args.export:
        out_dir = args.export.resolve()
        out_dir.mkdir(parents=True, exist_ok=True)
        html_path = out_dir / "workflow.html"
        html_path.write_text(render_workflow_html([bundle_a, bundle_b]), encoding="utf-8")
        report["workflow_html"] = str(html_path)

    if args.json:
        print(json.dumps(report, ensure_ascii=False, indent=2))
        return 0

    print(f"Compare {sum_a['id']} vs {sum_b['id']}:")
    print(f"  status:         {sum_a['status']} -> {sum_b['status']}")
    print(f"  model:          {sum_a.get('model') or '-'} -> {sum_b.get('model') or '-'}")
    print(f"  duration_ms:    {sum_a['duration_ms']} -> {sum_b['duration_ms']} ({diff['duration_ms']:+d})")
    print(f"  tool_calls:     {sum_a['tool_calls']} -> {sum_b['tool_calls']} ({diff['tool_calls']:+d})")
    print(f"  tool_errors:    {sum_a['tool_errors']} -> {sum_b['tool_errors']} ({diff['tool_errors']:+d})")
    print(f"  reasoning_parts:{sum_a['reasoning_parts']} -> {sum_b['reasoning_parts']} ({diff['reasoning_parts']:+d})")
    print(f"  input_tokens:   {sum_a['input_tokens']} -> {sum_b['input_tokens']} ({diff['input_tokens']:+d})")
    print(f"  output_tokens:  {sum_a['output_tokens']} -> {sum_b['output_tokens']} ({diff['output_tokens']:+d})")
    if "workflow_html" in report:
        print(f"  exported:       {report['workflow_html']}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="phaseagent trace", description="Inspect and export PhaSeAgent run traces.")
    sub = parser.add_subparsers(dest="subcommand", required=True)

    p_list = sub.add_parser("list", help="List archived trace runs.")
    p_list.add_argument("--dir", type=Path, help="Project or traces directory.")
    p_list.add_argument("--scratch", action="store_true", help="List scratch runs from $PHASEAGENT_HOME/scratch-runs.")
    p_list.add_argument("--json", action="store_true", help="Output JSON.")
    p_list.set_defaults(func=cmd_list)

    p_view = sub.add_parser("view", help="View a trace run summary or start local replay server.")
    p_view.add_argument("run_id", help="Run ID or path to trace directory.")
    p_view.add_argument("--dir", type=Path, help="Project or traces directory.")
    p_view.add_argument("--scratch", action="store_true", help="Look in $PHASEAGENT_HOME/scratch-runs.")
    p_view.add_argument("--json", action="store_true", help="Output JSON.")
    p_view.add_argument("--serve", action="store_true", help="Serve interactive workflow.html on localhost.")
    p_view.add_argument("--port", type=int, default=8765, help="Local HTTP port for --serve.")
    p_view.set_defaults(func=cmd_view)

    p_export = sub.add_parser("export", help="Export sanitized self-contained workflow.html + events.jsonl.")
    p_export.add_argument("run_id", help="Run ID or path to trace directory.")
    p_export.add_argument("--dir", type=Path, help="Project or traces directory.")
    p_export.add_argument("--scratch", action="store_true", help="Look in $PHASEAGENT_HOME/scratch-runs.")
    p_export.add_argument("--output", "-o", type=Path, help="Output directory (defaults to trace run directory).")
    p_export.add_argument("--compare", help="Optional baseline run ID to bundle into workflow.html.")
    p_export.add_argument("--biomnibench", action="store_true", help="Export answer.txt and trace.md for BiomniBench-DA.")
    p_export.add_argument("--json", action="store_true", help="Output JSON.")
    p_export.set_defaults(func=cmd_export)

    p_compare = sub.add_parser("compare", help="Compare two trace runs.")
    p_compare.add_argument("run_a", help="Baseline run ID or path.")
    p_compare.add_argument("run_b", help="Target run ID or path.")
    p_compare.add_argument("--dir", type=Path, help="Project or traces directory.")
    p_compare.add_argument("--scratch", action="store_true", help="Look in $PHASEAGENT_HOME/scratch-runs.")
    p_compare.add_argument("--export", type=Path, help="Export combined workflow.html to directory.")
    p_compare.add_argument("--json", action="store_true", help="Output JSON.")
    p_compare.set_defaults(func=cmd_compare)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
