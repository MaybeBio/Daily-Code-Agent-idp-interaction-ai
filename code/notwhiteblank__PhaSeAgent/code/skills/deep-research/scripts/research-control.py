#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
import uuid
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path


def now():
    return datetime.now(timezone.utc).isoformat()


def write_json(path, value):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(
        json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    temporary.replace(path)


def load_lines(path):
    return [
        json.loads(line)
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]


def event(run, kind, tool, detail, event_id=None, origin="observed"):
    if not (run / "research-state.json").is_file():
        raise ValueError("initialize research-state.json before recording events")
    events = load_lines(run / "tool-events.jsonl")
    event_id = event_id or str(uuid.uuid4())
    prior = next((e for e in events if e.get("event_id") == event_id), None)
    if prior:
        if any(
            prior.get(k) != v
            for k, v in [
                ("kind", kind),
                ("tool", tool),
                ("detail", detail),
                ("origin", origin),
            ]
        ):
            raise ValueError("event_id already exists with different content")
        return prior
    value = {
        "event_id": event_id,
        "timestamp": now(),
        "kind": kind,
        "tool": tool,
        "origin": origin,
        "detail": detail,
    }
    with (run / "tool-events.jsonl").open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(value, ensure_ascii=False) + "\n")
    return value


def timestamp(value):
    parsed = datetime.fromisoformat(value.replace("Z", "+00:00"))
    if parsed.tzinfo is None:
        raise ValueError("timestamp requires timezone")
    return parsed


def stats(run, state=None):
    state = state or json.loads(
        (run / "research-state.json").read_text(encoding="utf-8")
    )
    events = load_lines(run / "tool-events.jsonl")
    unique = {e["event_id"]: e for e in events}
    counts = Counter(e["kind"] for e in unique.values())
    return {
        "event_capture": state.get("event_capture", "partial"),
        "recorded_events": len(unique),
        "recorded_discovery_searches": counts["discovery"],
        "declared_deep_read_versions": len(
            {e["source_id"] for e in state.get("deep_reads", [])}
        ),
        "elapsed_wall_minutes": round(
            (
                datetime.now(timezone.utc) - timestamp(state["started_at"])
            ).total_seconds()
            / 60,
            2,
        ),
        "counts_by_kind": dict(counts),
        "note": "Only recorded events; wall time includes idle time. Deep reads must pass readiness checks.",
    }


def check(run):
    errors = []
    try:
        state = json.loads((run / "research-state.json").read_text(encoding="utf-8"))
        sources = load_lines(run / "sources.jsonl")
        events = load_lines(run / "tool-events.jsonl")
        if not isinstance(state, dict) or state.get("schema_version") != 2:
            raise ValueError("research-state must be schema_version 2 object")
        if not all(isinstance(o, dict) for o in sources + events):
            raise ValueError("source/event lines must be objects")
        usage = stats(run, state)
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as exc:
        return [f"cannot read research state: {exc}"], None

    def require(condition, message):
        if not condition:
            errors.append(message)

    def nonempty(value):
        return isinstance(value, str) and bool(value.strip())

    def objects(value, label):
        if not isinstance(value, list) or not all(isinstance(o, dict) for o in value):
            errors.append(f"{label} must be an array of objects")
            return []
        return value

    source_index = {
        s.get("source_id"): s for s in sources if isinstance(s.get("source_id"), str)
    }
    evidence = {
        f"{s.get('source_id')}:{e.get('evidence_id')}": e
        for s in sources
        for e in s.get("evidence", [])
        if isinstance(e, dict)
    }
    event_index = {}
    for e in events:
        eid = e.get("event_id")
        require(nonempty(eid), "event requires event_id")
        if not isinstance(eid, str):
            continue
        require(eid not in event_index, f"duplicate event_id {eid}")
        require(
            e.get("kind") in {"discovery", "read", "metadata", "fetch", "other"},
            f"{eid}: invalid kind",
        )
        require(e.get("origin") in {"observed", "service"}, f"{eid}: invalid origin")
        require(nonempty(e.get("tool")), f"{eid}: missing tool")
        try:
            timestamp(e["timestamp"])
        except (ValueError, KeyError, TypeError, AttributeError):
            errors.append(f"{eid}: invalid timestamp")
        event_index[eid] = e

    def refs(value, label):
        if not isinstance(value, list) or not all(isinstance(v, str) for v in value):
            errors.append(f"{label}: references must be string array")
            return []
        for v in value:
            require(v in evidence, f"{label}: unknown evidence {v}")
        return value

    def search_events(value, label):
        if not isinstance(value, list) or not all(isinstance(v, str) for v in value):
            errors.append(f"{label}: search event IDs must be string array")
            return []
        for v in value:
            require(
                v in event_index and event_index[v].get("kind") == "discovery",
                f"{label}: missing discovery event {v}",
            )
        return value

    require(nonempty(state.get("question")), "missing research question")
    require(
        state.get("event_capture") in {"partial", "complete"}, "invalid event_capture"
    )
    require(usage["elapsed_wall_minutes"] >= 0, "started_at is in the future")
    budgets = state.get("budgets", {})
    if not isinstance(budgets, dict):
        budgets = {}
    for key in ("discovery_searches", "deep_reads", "wall_minutes"):
        val = budgets.get(key)
        require(
            type(val) in (int, float) and math.isfinite(val) and val > 0,
            f"invalid budget {key}",
        )
    branches = objects(state.get("branches"), "branches")
    claims = objects(state.get("claims"), "claims")
    deep_reads = objects(state.get("deep_reads"), "deep_reads")
    report_path = run / "report.md"
    report_text = (
        " ".join(report_path.read_text(encoding="utf-8").split())
        if report_path.is_file()
        else ""
    )
    branch_index = {}
    required = set()
    for b in branches:
        bid = b.get("branch_id")
        require(nonempty(bid), "branch requires branch_id")
        if not isinstance(bid, str):
            continue
        require(bid not in branch_index, f"duplicate branch_id {bid}")
        branch_index[bid] = b
        require(type(b.get("required")) is bool, f"{bid}: required must be bool")
        if b.get("required") is True:
            required.add(bid)
        require(nonempty(b.get("question")), f"{bid}: missing question")
        require(
            b.get("status") in {"pending", "active", "answered", "blocked"},
            f"{bid}: invalid status",
        )
        supports = refs(b.get("evidence_refs", []), bid)
        negative = search_events(b.get("negative_search_event_ids", []), bid)
        if b.get("status") == "answered":
            require(
                nonempty(b.get("answer")) and bool(supports or negative),
                f"{bid}: answered requires answer and evidence/search records",
            )
        if b.get("status") == "blocked":
            attempts = b.get("alternatives_tried")
            require(
                isinstance(attempts, list)
                and bool(attempts)
                and all(nonempty(a) for a in attempts),
                f"{bid}: blocked requires concrete alternative attempts",
            )
            require(
                nonempty(b.get("remaining_gap")),
                f"{bid}: blocked requires remaining_gap",
            )
    require(bool(required), "at least one required branch is needed")
    seen_claims = set()
    reviewed_branches = set()
    for c in claims:
        cid = c.get("claim_id")
        require(nonempty(cid), "claim requires claim_id")
        if not isinstance(cid, str):
            continue
        require(cid not in seen_claims, f"duplicate claim_id {cid}")
        seen_claims.add(cid)
        require(nonempty(c.get("text")), f"{cid}: missing text")
        bids = c.get("branch_ids")
        if (
            not isinstance(bids, list)
            or not bids
            or not all(isinstance(b, str) for b in bids)
        ):
            errors.append(f"{cid}: branch_ids must be nonempty string array")
            bids = []
        for bid in bids:
            require(bid in branch_index, f"{cid}: unknown branch {bid}")
        supports = refs(c.get("evidence_refs", []), cid)
        level = c.get("support_level")
        require(
            level in {"full_text", "abstract_only", "inference", "search_scope"},
            f"{cid}: invalid support_level",
        )
        disposition = c.get("disposition")
        require(
            disposition in {"asserted", "hypothesis", "omitted"},
            f"{cid}: invalid disposition",
        )
        audit = c.get("audit", {})
        if not isinstance(audit, dict):
            audit = {}
        require(
            audit.get("verdict")
            in {"pending", "supported", "qualified", "unsupported"},
            f"{cid}: invalid audit verdict",
        )
        checked = refs(audit.get("checked_refs", []), f"{cid} audit")
        if disposition == "asserted":
            require(
                " ".join(str(c.get("text", "")).split()) in report_text,
                f"{cid}: reviewed claim text is absent from report",
            )
            require(
                audit.get("verdict") in {"supported", "qualified"},
                f"{cid}: asserted claim has not passed semantic review",
            )
            require(nonempty(audit.get("rationale")), f"{cid}: missing audit rationale")
            require(
                set(supports).issubset(checked),
                f"{cid}: audit did not check all claim evidence",
            )
            if level == "search_scope":
                require(
                    any(
                        branch_index.get(b, {}).get("negative_search_event_ids")
                        for b in bids
                    ),
                    f"{cid}: search_scope requires negative search records",
                )
            else:
                require(bool(supports), f"{cid}: asserted claim requires evidence")
                for ref in supports:
                    context = evidence.get(ref, {}).get("context", {})
                    require(
                        isinstance(context, dict)
                        and all(
                            nonempty(context.get(key))
                            for key in (
                                "object",
                                "design",
                                "task_or_intervention",
                                "comparator",
                                "outcome",
                                "scope",
                            )
                        ),
                        f"{cid}: {ref} requires object/design/task/comparator/outcome/scope context",
                    )
            if level == "full_text":
                require(
                    any(
                        evidence.get(r, {}).get("basis") == "full_text"
                        for r in supports
                    ),
                    f"{cid}: full_text claim has no full_text evidence",
                )
            if audit.get("verdict") in {"supported", "qualified"}:
                reviewed_branches.update(bids)
    deep_ids = set()
    for d in deep_reads:
        sid = d.get("source_id")
        if not isinstance(sid, str):
            errors.append("deep read requires source_id")
            continue
        require(sid not in deep_ids, f"duplicate deep-read version {sid}")
        deep_ids.add(sid)
        require(
            source_index.get(sid, {}).get("content_status") == "full_text",
            f"{sid}: deep read requires full_text source",
        )
        supports = refs(d.get("evidence_refs", []), f"{sid} deep read")
        require(
            bool(supports)
            and all(
                r.startswith(sid + ":")
                and evidence.get(r, {}).get("basis") == "full_text"
                for r in supports
            ),
            f"{sid}: deep read needs its own full_text evidence",
        )
        sections = d.get("sections")
        require(
            isinstance(sections, list)
            and bool(sections)
            and all(nonempty(s) for s in sections),
            f"{sid}: deep read requires actual sections",
        )
    reason = state.get("stop_reason")
    require(
        reason
        in {"sufficient_evidence", "budget_reached", "source_blocked", "user_stopped"},
        "missing/invalid stop_reason",
    )
    require(nonempty(state.get("stop_explanation")), "missing stop_explanation")
    if reason == "sufficient_evidence":
        require(bool(claims), "key conclusions must be recorded in claims")
        for bid in required:
            b = branch_index[bid]
            require(
                b.get("status") == "answered",
                f"{bid}: core branch unfinished; cannot sufficient_evidence",
            )
            require(
                bid in reviewed_branches, f"{bid}: missing reviewed core conclusion"
            )
            counter = b.get("counterevidence", {})
            if not isinstance(counter, dict):
                counter = {}
            require(
                counter.get("status") in {"searched", "not_applicable"}
                and nonempty(counter.get("summary")),
                f"{bid}: counterevidence not addressed",
            )
            if counter.get("status") == "searched":
                require(
                    bool(
                        search_events(
                            counter.get("event_ids", []), f"{bid} counterevidence"
                        )
                    ),
                    f"{bid}: counterevidence search not recorded",
                )
    if reason == "source_blocked":
        require(
            any(branch_index[b].get("status") == "blocked" for b in required),
            "source_blocked requires a blocked core branch",
        )
    if reason == "budget_reached" and not any("invalid budget" in e for e in errors):
        require(
            any(
                [
                    usage["recorded_discovery_searches"]
                    >= budgets["discovery_searches"],
                    len(deep_ids) >= budgets["deep_reads"],
                    usage["elapsed_wall_minutes"] >= budgets["wall_minutes"],
                ]
            ),
            "budget_reached is unsupported by recorded usage",
        )
    return errors, usage


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Research state, observed events, and readiness consistency. No semantic entailment checking."
    )
    sub = parser.add_subparsers(dest="command", required=True)
    init = sub.add_parser("init")
    init.add_argument("run_dir", type=Path)
    init.add_argument("--question", required=True)
    init.add_argument("--searches", type=int, default=20)
    init.add_argument("--deep-reads", type=int, default=10)
    init.add_argument("--minutes", type=float, default=45)
    for name in ("stats", "check"):
        sub.add_parser(name).add_argument("run_dir", type=Path)
    record = sub.add_parser("event")
    record.add_argument("run_dir", type=Path)
    record.add_argument(
        "--kind",
        choices=["discovery", "read", "metadata", "fetch", "other"],
        required=True,
    )
    record.add_argument("--tool", required=True)
    record.add_argument("--detail", default="{}")
    record.add_argument("--event-id")
    record.add_argument("--origin", choices=["observed", "service"], default="observed")
    args = parser.parse_args(argv)
    run = args.run_dir.resolve()
    try:
        if args.command == "init":
            if (
                min(args.searches, args.deep_reads, args.minutes) <= 0
                or not math.isfinite(args.minutes)
                or not args.question.strip()
            ):
                raise ValueError("question and positive finite budgets required")
            run.mkdir(parents=True, exist_ok=False)
            write_json(
                run / "research-state.json",
                {
                    "schema_version": 2,
                    "question": args.question,
                    "started_at": now(),
                    "budgets": {
                        "discovery_searches": args.searches,
                        "deep_reads": args.deep_reads,
                        "wall_minutes": args.minutes,
                    },
                    "event_capture": "partial",
                    "branches": [],
                    "claims": [],
                    "deep_reads": [],
                    "stop_reason": None,
                    "stop_explanation": "",
                },
            )
            (run / "tool-events.jsonl").touch()
            (run / "sources.jsonl").touch()
            templates = Path(__file__).resolve().parent.parent / "templates"
            (run / "research.md").write_text(
                f"研究目录绝对路径: {run}\n\n研究问题: {args.question}\n\n"
                + (templates / "research.md").read_text(encoding="utf-8"),
                encoding="utf-8",
            )
            (run / "report.md").write_text(
                (templates / "report.md").read_text(encoding="utf-8"), encoding="utf-8"
            )
            print(run)
        elif args.command == "event":
            print(
                json.dumps(
                    event(
                        run,
                        args.kind,
                        args.tool,
                        json.loads(args.detail),
                        args.event_id,
                        args.origin,
                    ),
                    ensure_ascii=False,
                )
            )
        elif args.command == "stats":
            print(json.dumps(stats(run), ensure_ascii=False, indent=2))
        else:
            structural = subprocess.run(
                [
                    sys.executable,
                    str(Path(__file__).with_name("validate-research.py")),
                    str(run),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            errors, usage = check(run)
            if structural.returncode:
                errors.insert(0, structural.stderr.strip() or structural.stdout.strip())
            print(
                json.dumps(
                    {
                        "ready": not errors,
                        "errors": errors,
                        "observed_usage": usage,
                        "semantic_support": "requires original-source review",
                    },
                    ensure_ascii=False,
                    indent=2,
                )
            )
            return 1 if errors else 0
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
