import importlib.util
import json
import tempfile
import unittest
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location(
    "research_control", HERE / "research-control.py"
)
rc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rc)


def fixture(run):
    source = json.loads((HERE.parent / "templates" / "source.example.json").read_text())
    state = {
        "schema_version": 2,
        "question": "Does treatment improve outcome under matched controls?",
        "started_at": datetime.now(timezone.utc).isoformat(),
        "budgets": {"discovery_searches": 20, "deep_reads": 10, "wall_minutes": 45},
        "event_capture": "partial",
        "branches": [
            {
                "branch_id": "B1",
                "question": "Matched controlled effect?",
                "required": True,
                "status": "answered",
                "answer": "Conditional evidence in mice",
                "evidence_refs": ["S001:E001"],
                "negative_search_event_ids": [],
                "counterevidence": {
                    "status": "not_applicable",
                    "summary": "This synthetic fixture is a supplied-source evaluation without external search",
                },
            }
        ],
        "claims": [
            {
                "claim_id": "C1",
                "text": "Conditional evidence in mice",
                "branch_ids": ["B1"],
                "evidence_refs": ["S001:E001"],
                "support_level": "full_text",
                "disposition": "asserted",
                "audit": {
                    "verdict": "qualified",
                    "checked_refs": ["S001:E001"],
                    "rationale": "Matched object and conditions, limited to mice",
                },
            }
        ],
        "deep_reads": [
            {
                "source_id": "S001",
                "evidence_refs": ["S001:E001"],
                "sections": ["Methods", "Results"],
            }
        ],
        "stop_reason": "sufficient_evidence",
        "stop_explanation": "Core question answered from supplied text",
    }
    (run / "sources.jsonl").write_text(json.dumps(source) + "\n")
    (run / "tool-events.jsonl").touch()
    (run / "report.md").write_text("Conditional evidence in mice [S001:E001]\n")
    rc.write_json(run / "research-state.json", state)
    return state, source


class ResearchControl(unittest.TestCase):
    def test_valid_conditional_conclusion(self):
        with tempfile.TemporaryDirectory() as temp:
            run = Path(temp)
            fixture(run)
            errors, usage = rc.check(run)
            self.assertEqual(errors, [])
            self.assertEqual(usage["declared_deep_read_versions"], 1)

    def test_unfinished_core_and_unreviewed_claim_prevent_completion(self):
        with tempfile.TemporaryDirectory() as temp:
            run = Path(temp)
            state, _ = fixture(run)
            state["branches"][0]["status"] = "active"
            state["claims"][0]["audit"]["verdict"] = "pending"
            rc.write_json(run / "research-state.json", state)
            errors, _ = rc.check(run)
            self.assertTrue(any("core branch unfinished" in e for e in errors))
            self.assertTrue(any("semantic review" in e for e in errors))

    def test_fake_budget_exhaustion_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            run = Path(temp)
            state, _ = fixture(run)
            state["stop_reason"] = "budget_reached"
            rc.write_json(run / "research-state.json", state)
            self.assertTrue(
                any("unsupported by recorded usage" in e for e in rc.check(run)[0])
            )
            state["budgets"]["discovery_searches"] = 1
            rc.write_json(run / "research-state.json", state)
            rc.event(
                run,
                "discovery",
                "pubmed_search",
                {"query": "opposite result", "status": "failed"},
                "call1",
            )
            self.assertEqual(rc.check(run)[0], [])

    def test_fulltext_claim_and_deep_read_cannot_use_abstract(self):
        with tempfile.TemporaryDirectory() as temp:
            run = Path(temp)
            _, source = fixture(run)
            source["content_status"] = "abstract_only"
            source["evidence"][0]["basis"] = "abstract_only"
            (run / "sources.jsonl").write_text(json.dumps(source) + "\n")
            errors, _ = rc.check(run)
            self.assertTrue(any("no full_text evidence" in e for e in errors))
            self.assertTrue(any("deep read requires full_text" in e for e in errors))

    def test_negative_finding_requires_search_events_not_unrelated_paper(self):
        with tempfile.TemporaryDirectory() as temp:
            run = Path(temp)
            state, _ = fixture(run)
            state["claims"][0].update(support_level="search_scope", evidence_refs=[])
            rc.write_json(run / "research-state.json", state)
            self.assertTrue(
                any("negative search records" in e for e in rc.check(run)[0])
            )
            state["branches"][0]["negative_search_event_ids"] = ["search1"]
            rc.write_json(run / "research-state.json", state)
            self.assertTrue(
                any("missing discovery event" in e for e in rc.check(run)[0])
            )
            rc.event(
                run,
                "discovery",
                "pubmed_search",
                {"query": "entity AND mechanism", "hits": 0},
                "search1",
            )
            self.assertEqual(rc.check(run)[0], [])

    def test_blocked_source_requires_alternatives(self):
        with tempfile.TemporaryDirectory() as temp:
            run = Path(temp)
            state, _ = fixture(run)
            state["stop_reason"] = "source_blocked"
            state["branches"][0].update(
                status="blocked", remaining_gap="Original controls not available"
            )
            rc.write_json(run / "research-state.json", state)
            self.assertTrue(any("alternative attempts" in e for e in rc.check(run)[0]))
            state["branches"][0]["alternatives_tried"] = [
                "PMC 404",
                "author repository unavailable",
            ]
            rc.write_json(run / "research-state.json", state)
            self.assertEqual(rc.check(run)[0], [])

    def test_event_replay_idempotence_and_conflicting_id_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            run = Path(temp)
            fixture(run)
            rc.event(run, "discovery", "pubmed_search", {"query": "target"}, "id1")
            rc.event(run, "discovery", "pubmed_search", {"query": "target"}, "id1")
            self.assertEqual(rc.stats(run)["recorded_discovery_searches"], 1)
            with self.assertRaises(ValueError):
                rc.event(
                    run, "discovery", "pubmed_search", {"query": "different"}, "id1"
                )

    def test_all_asserted_references_must_be_reviewed(self):
        with tempfile.TemporaryDirectory() as temp:
            run = Path(temp)
            state, _ = fixture(run)
            state["claims"][0]["audit"]["checked_refs"] = []
            rc.write_json(run / "research-state.json", state)
            self.assertTrue(any("did not check all" in e for e in rc.check(run)[0]))

    def test_empty_or_malformed_state_never_completes(self):
        with tempfile.TemporaryDirectory() as temp:
            run = Path(temp)
            state, _ = fixture(run)
            state.update(branches=[], claims=[], deep_reads=[])
            rc.write_json(run / "research-state.json", state)
            self.assertTrue(rc.check(run)[0])
            state["branches"] = None
            rc.write_json(run / "research-state.json", state)
            self.assertTrue(rc.check(run)[0])

    def test_init_never_overwrites_existing_task(self):
        with tempfile.TemporaryDirectory() as temp:
            run = Path(temp) / "new"
            self.assertEqual(
                rc.main(["init", str(run), "--question", "Synthetic request"]), 0
            )
            original = (run / "research-state.json").read_bytes()
            self.assertEqual(
                rc.main(["init", str(run), "--question", "Other request"]), 2
            )
            self.assertEqual((run / "research-state.json").read_bytes(), original)

    def test_reviewed_claim_must_match_report_and_preserve_evidence_context(self):
        with tempfile.TemporaryDirectory() as temp:
            run = Path(temp)
            _, source = fixture(run)
            (run / "report.md").write_text("Different conclusion [S001:E001]\n")
            self.assertTrue(any("absent from report" in e for e in rc.check(run)[0]))
            (run / "report.md").write_text("Conditional evidence in mice [S001:E001]\n")
            source["evidence"][0].pop("context")
            (run / "sources.jsonl").write_text(json.dumps(source) + "\n")
            self.assertTrue(
                any("requires object/design" in e for e in rc.check(run)[0])
            )

    def test_honest_blocked_report_without_factual_claims_is_allowed(self):
        with tempfile.TemporaryDirectory() as temp:
            run = Path(temp)
            state, _ = fixture(run)
            state.update(claims=[], deep_reads=[], stop_reason="source_blocked")
            state["branches"][0].update(
                status="blocked",
                evidence_refs=[],
                alternatives_tried=["PMC unavailable", "author version unavailable"],
                remaining_gap="No original evidence",
            )
            rc.write_json(run / "research-state.json", state)
            (run / "sources.jsonl").write_text("")
            (run / "report.md").write_text(
                "No conclusion; necessary sources unavailable.\n"
            )
            self.assertEqual(rc.check(run)[0], [])


if __name__ == "__main__":
    unittest.main()
