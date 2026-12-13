"""Unit tests for phaseagent.cli.trace_cli."""

from __future__ import annotations

import io
import json
import os
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

from phaseagent.cli import trace_cli


def _create_sample_run(
    root: Path,
    run_id: str,
    *,
    tag: str = "baseline",
    status: str = "completed",
    tool_calls: int = 1,
    tool_errors: int = 0,
    reasoning_text: str = "Thinking about FUS IDR and Bearer sk-secret-1234567890abcdef in /home/alice/project",
) -> Path:
    run_dir = root / run_id
    run_dir.mkdir(parents=True, exist_ok=True)
    run_meta = {
        "id": run_id,
        "tag": tag,
        "title": f"Test Run {run_id}",
        "status": status,
        "mode": "project",
        "projectRoot": "/mnt/data/alice/study-fus",
        "rootSessionID": f"ses_{run_id}",
        "initialFaculty": "research-coordinator",
        "model": "deepseek-reasoner",
        "prompt": "Find LLPS partners for FUS",
        "startedAt": 1000,
        "updatedAt": 5000,
        "completedAt": 5000,
    }
    snapshot = {
        "run": run_meta,
        "updatedAt": 5000,
        "sessions": [
            {
                "id": f"ses_{run_id}",
                "faculty": "research-coordinator",
                "status": "completed",
                "startedAt": 1000,
                "completedAt": 5000,
            }
        ],
        "reasoning": [
            {
                "id": "cot_1",
                "sessionID": f"ses_{run_id}",
                "messageID": "msg_1",
                "text": reasoning_text,
                "tokens": 42,
                "timestamp": 2000,
            }
        ],
        "toolCalls": [
            {
                "callID": f"call_{i}",
                "sessionID": f"ses_{run_id}",
                "tool": "bash",
                "workdir": "/mnt/data/alice/study-fus",
                "env": "llps-core",
                "input": {"command": "OPENAI_API_KEY=sk-test1234567890abcdef python run.py"},
                "output": "ok from /home/alice/data",
                "exitCode": 1 if i < tool_errors else 0,
                "startedAt": 2500 + i,
                "completedAt": 3000 + i,
            }
            for i in range(tool_calls)
        ],
        "permissions": [
            {
                "requestID": "per_1",
                "sessionID": f"ses_{run_id}",
                "action": "bash",
                "resources": ["python run.py"],
                "effect": "allow",
                "reason": "default mode auto-allows in-project operation",
                "mode": "default",
                "timestamp": 2400,
            }
        ],
        "stats": {
            "durableEvents": 3,
            "sessions": 1,
            "toolCalls": tool_calls,
            "toolErrors": tool_errors,
            "reasoningParts": 1,
            "reasoningTokens": 42,
            "inputTokens": 100,
            "outputTokens": 50,
            "permissionAsks": 0,
            "permissionDenies": 0,
        },
    }
    events = [
        {
            "seq": 1,
            "type": "session.next.reasoning.recorded",
            "sessionID": f"ses_{run_id}",
            "timestamp": 2000,
            "data": {"reasoningID": "cot_1", "text": reasoning_text, "api_key": "secret-val"},
        },
        {
            "seq": 2,
            "type": "tool.completed",
            "sessionID": f"ses_{run_id}",
            "timestamp": 3000,
            "data": {"callID": "call_0", "tool": "bash", "authorization": "Bearer abcdef123456"},
        },
    ]
    (run_dir / "run.json").write_text(json.dumps(run_meta), encoding="utf-8")
    (run_dir / "snapshot.json").write_text(json.dumps(snapshot), encoding="utf-8")
    (run_dir / "events.jsonl").write_text("\n".join(json.dumps(e) for e in events) + "\n", encoding="utf-8")
    return run_dir


class TraceCliTests(unittest.TestCase):
    def test_list_and_view_project_traces(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            project_root = Path(tmp) / "study"
            traces_dir = project_root / ".phaseagent" / "traces"
            _create_sample_run(traces_dir, "run-001", tag="exp-v1")

            buf = io.StringIO()
            with redirect_stdout(buf):
                code = trace_cli.main(["list", "--dir", str(project_root), "--json"])
            self.assertEqual(code, 0)
            items = json.loads(buf.getvalue())
            self.assertEqual(len(items), 1)
            self.assertEqual(items[0]["run_id"], "run-001")
            self.assertEqual(items[0]["tag"], "exp-v1")
            self.assertEqual(items[0]["reasoning_parts"], 1)

            view_buf = io.StringIO()
            with redirect_stdout(view_buf):
                code = trace_cli.main(["view", "run-001", "--dir", str(project_root), "--json"])
            self.assertEqual(code, 0)
            viewed = json.loads(view_buf.getvalue())
            self.assertEqual(viewed["run"]["id"], "run-001")
            self.assertEqual(len(viewed["reasoning"]), 1)
            self.assertEqual(len(viewed["toolCalls"]), 1)

    def test_export_sanitizes_secrets_and_paths_while_preserving_cot_and_tool_io(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            project_root = Path(tmp) / "study"
            traces_dir = project_root / ".phaseagent" / "traces"
            _create_sample_run(traces_dir, "run-sec")
            out_dir = Path(tmp) / "exported"

            buf = io.StringIO()
            with redirect_stdout(buf):
                code = trace_cli.main(
                    ["export", "run-sec", "--dir", str(project_root), "--output", str(out_dir), "--json"]
                )
            self.assertEqual(code, 0)
            result = json.loads(buf.getvalue())

            html_text = Path(result["workflow_html"]).read_text(encoding="utf-8")
            events_text = Path(result["events_jsonl"]).read_text(encoding="utf-8")
            checksums = json.loads(Path(result["checksums_json"]).read_text(encoding="utf-8"))

            self.assertIn("workflow.html", checksums)
            self.assertIn("events.jsonl", checksums)

            # Secrets & personal host paths must be stripped
            for sensitive in ("sk-secret-1234567890abcdef", "sk-test1234567890abcdef", "abcdef123456", "secret-val", "/home/alice", "/mnt/data/alice"):
                self.assertNotIn(sensitive, html_text)
                self.assertNotIn(sensitive, events_text)

            # CoT reasoning & tool I/O must be preserved
            self.assertIn("Thinking about FUS IDR", html_text)
            self.assertIn("python run.py", html_text)
            self.assertIn("Thinking about FUS IDR", events_text)

    def test_compare_runs_and_scratch_mode(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            old_home = os.environ.get("PHASEAGENT_HOME")
            os.environ["PHASEAGENT_HOME"] = tmp
            try:
                scratch_dir = Path(tmp) / "scratch-runs"
                _create_sample_run(scratch_dir, "run-a", tag="v1", tool_calls=2, tool_errors=1)
                _create_sample_run(scratch_dir, "run-b", tag="v2", tool_calls=4, tool_errors=0)
                export_dir = Path(tmp) / "compare-out"

                buf = io.StringIO()
                with redirect_stdout(buf):
                    code = trace_cli.main(
                        ["compare", "run-a", "run-b", "--scratch", "--export", str(export_dir), "--json"]
                    )
                self.assertEqual(code, 0)
                report = json.loads(buf.getvalue())
                self.assertEqual(report["diff"]["tool_calls"], 2)
                self.assertEqual(report["diff"]["tool_errors"], -1)
                self.assertTrue((export_dir / "workflow.html").is_file())
            finally:
                if old_home is None:
                    os.environ.pop("PHASEAGENT_HOME", None)
                else:
                    os.environ["PHASEAGENT_HOME"] = old_home

    def test_live_event_only_run_reconstructs_subagent_faculty_partial_cot_and_runtime_alerts(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            project_root = Path(tmp) / "study-live"
            run_dir = project_root / ".phaseagent" / "traces" / "ses_root"
            logs_dir = project_root / ".phaseagent" / "logs"
            run_dir.mkdir(parents=True)
            logs_dir.mkdir(parents=True)

            run_meta = {
                "id": "ses_root",
                "status": "running",
                "mode": "project",
                "projectRoot": str(project_root),
                "rootSessionID": "ses_root",
                "initialFaculty": "research-coordinator",
                "startedAt": 1700000000000,
                "updatedAt": 1700000009000,
            }
            events = [
                {
                    "seq": 1,
                    "type": "session.created",
                    "sessionID": "ses_root",
                    "timestamp": 1700000000100,
                    "data": {"info": {"id": "ses_root", "faculty": "research-coordinator"}},
                },
                {
                    "seq": 2,
                    "type": "session.next.prompt.admitted",
                    "sessionID": "ses_root",
                    "timestamp": 1700000000200,
                    "data": {"messageID": "msg_u1", "prompt": {"text": "Analyze WEE1 LLPS", "faculty": "research-coordinator"}},
                },
                {
                    "seq": 3,
                    "type": "session.next.reasoning.delta",
                    "sessionID": "ses_root",
                    "timestamp": 1700000000300,
                    "data": {"assistantMessageID": "msg_a1", "reasoningID": "r1", "delta": "ignored-fragment"},
                },
                {
                    "seq": 4,
                    "type": "session.created",
                    "sessionID": "ses_child",
                    "timestamp": 1700000001000,
                    "data": {"info": {"id": "ses_child", "parentID": "ses_root", "faculty": "condensate-research"}},
                },
                {
                    "seq": 5,
                    "type": "session.next.tool.called",
                    "sessionID": "ses_child",
                    "timestamp": 1700000002000,
                    "data": {
                        "assistantMessageID": "msg_c1",
                        "callID": "call_skill",
                        "tool": "read",
                        "input": {"filePath": "/skills/idr-prediction/SKILL.md"},
                    },
                },
                {
                    "seq": 6,
                    "type": "session.next.tool.success",
                    "sessionID": "ses_child",
                    "timestamp": 1700000002500,
                    "data": {"assistantMessageID": "msg_c1", "callID": "call_skill", "result": "skill body"},
                },
                {
                    "seq": 7,
                    "type": "session.next.text.ended",
                    "sessionID": "ses_child",
                    "timestamp": 1700000003000,
                    "data": {"assistantMessageID": "msg_c1", "textID": "t1", "text": "Subagent reports N-terminal IDR drives LLPS"},
                },
                {
                    "seq": 8,
                    "type": "session.next.reasoning.partial",
                    "sessionID": "ses_child",
                    "timestamp": 1700000004000,
                    "data": {"assistantMessageID": "msg_c2", "reasoningID": "r_part", "text": "Unfinished reasoning before crash", "partial": True},
                },
                {
                    "seq": 9,
                    "type": "session.next.step.failed",
                    "sessionID": "ses_child",
                    "timestamp": 1700000004100,
                    "data": {"assistantMessageID": "msg_c2", "error": {"message": "Upstream timeout"}},
                },
            ]
            (run_dir / "run.json").write_text(json.dumps(run_meta), encoding="utf-8")
            (run_dir / "events.jsonl").write_text("\n".join(json.dumps(e) for e in events) + "\n", encoding="utf-8")
            (logs_dir / "runtime.log").write_text(
                'timestamp=2023-11-14T22:13:25.000Z level=Error kind=http500 detail="POST /api/session -> 500 boom"\n',
                encoding="utf-8",
            )

            buf = io.StringIO()
            with redirect_stdout(buf):
                code = trace_cli.main(["view", "ses_root", "--dir", str(project_root), "--json"])
            self.assertEqual(code, 0)
            snap = json.loads(buf.getvalue())

            self.assertEqual(snap["run"]["prompt"], "Analyze WEE1 LLPS")
            self.assertEqual(snap["stats"]["sessions"], 2)
            self.assertEqual(snap["stats"]["skills"], 1)
            # Delta fragments must be skipped while partial CoT, subagent conclusion, and faculty attribution are preserved
            summaries = [ev["summary"] for ev in snap["events"]]
            self.assertNotIn("ignored-fragment", summaries)
            self.assertIn("Subagent reports N-terminal IDR drives LLPS", summaries)
            self.assertIn("Unfinished reasoning before crash", summaries)
            child_events = [ev for ev in snap["events"] if ev["sessionID"] == "ses_child"]
            self.assertTrue(all(ev["faculty"] == "condensate-research" for ev in child_events))
            self.assertTrue(any("Upstream timeout" in a["message"] for a in snap["alerts"]))
            self.assertTrue(any("http500" in a["message"] for a in snap["alerts"]))


if __name__ == "__main__":
    unittest.main()
