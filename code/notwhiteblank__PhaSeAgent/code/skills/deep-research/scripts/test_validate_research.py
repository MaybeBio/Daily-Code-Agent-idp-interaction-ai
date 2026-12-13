#!/usr/bin/env python3
from __future__ import annotations

import contextlib
import copy
import importlib.util
import io
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
SKILL_DIR = HERE.parent
_SPEC = importlib.util.spec_from_file_location("validate_research", HERE / "validate-research.py")
vr = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(vr)


def source_full_text_external() -> dict:
    return {
        "schema_version": 1,
        "source_id": "S001",
        "title": "Synthetic full-text study read externally",
        "identifiers": {"doi": "10.0000/synthetic.0001"},
        "url": "https://example.org/10.0000/synthetic.0001",
        "source_type": "primary_study",
        "publication_status": "published",
        "retrieved_at": "2026-09-30T10:00:00+08:00",
        "access_tool": "arxiv",
        "content_status": "full_text",
        "content_status_basis": "Read Methods and Results sections via sectioned reader",
        "read_scope": ["Abstract", "Methods", "Results"],
        "related_source_ids": [],
        "library": {"status": "not_requested", "content_status": "unknown"},
        "evidence": [
            {
                "evidence_id": "E001",
                "statement": "Reported effect in synthetic full text.",
                "locator": "Results paragraph 1 (tool text page 2, not PDF page)",
                "basis": "full_text",
                "interpretation": "Suggests a mechanism.",
                "limitations": "Synthetic single study.",
            }
        ],
        "notes": "External full text, not ingested.",
    }


def source_abstract_only() -> dict:
    return {
        "schema_version": 1,
        "source_id": "S002",
        "title": "Synthetic abstract-only record",
        "identifiers": {"pmid": "0000002"},
        "url": None,
        "source_type": "primary_study",
        "publication_status": "published",
        "retrieved_at": "2026-09-30T10:05:00Z",
        "access_tool": "pubmed",
        "content_status": "abstract_only",
        "content_status_basis": "Only abstract returned by the tool; no full text entry",
        "read_scope": ["Abstract"],
        "related_source_ids": ["S001"],
        "library": {"status": "not_requested", "content_status": "unknown"},
        "evidence": [
            {
                "evidence_id": "E002",
                "statement": "Abstract-level finding.",
                "locator": "Abstract",
                "basis": "abstract_only",
                "interpretation": "",
                "limitations": "Abstract only.",
            }
        ],
        "notes": "Conclusion limited to abstract.",
    }


def source_library_pending() -> dict:
    return {
        "schema_version": 1,
        "source_id": "S003",
        "title": "Synthetic record with pending ingestion job",
        "identifiers": {"doi": "10.0000/synthetic.0003"},
        "url": "https://example.org/10.0000/synthetic.0003",
        "source_type": "review",
        "publication_status": "published",
        "retrieved_at": "2026-09-30T10:10:00+00:00",
        "access_tool": "scholar-rag_add_document_by_citation",
        "content_status": "abstract_only",
        "content_status_basis": "Metadata imported; full text job still pending",
        "read_scope": ["Abstract"],
        "related_source_ids": [],
        "library": {
            "status": "pending",
            "content_status": "metadata_only",
            "kb": "synthetic-kb",
            "job_id": "JOB0001",
        },
        "evidence": [
            {
                "evidence_id": "E003",
                "statement": "Abstract-level statement for pending record.",
                "locator": "Abstract",
                "basis": "abstract_only",
                "interpretation": "",
                "limitations": "",
            }
        ],
        "notes": "Poll get_job to terminal state before reading.",
    }


def valid_sources() -> list[dict]:
    return [source_full_text_external(), source_abstract_only(), source_library_pending()]


def valid_report() -> str:
    return (
        "# Synthetic report\n\n"
        "## Main conclusions\n\n"
        "1. Full-text finding [S001:E001]\n"
        "2. Abstract finding (abstract only) [S002:E002]\n"
        "3. Pending record note [S003:E003]\n"
    )


def write_run(tmp: str, sources, report: str, research: str = "# Synthetic research log\n", raw_lines=None) -> Path:
    run_dir = Path(tmp) / "run"
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "research.md").write_text(research, encoding="utf-8")
    if raw_lines is not None:
        (run_dir / "sources.jsonl").write_text("\n".join(raw_lines) + "\n", encoding="utf-8")
    else:
        lines = [json.dumps(obj, ensure_ascii=False) for obj in sources]
        (run_dir / "sources.jsonl").write_text("\n".join(lines) + "\n", encoding="utf-8")
    if report is not None:
        (run_dir / "report.md").write_text(report, encoding="utf-8")
    return run_dir


def run_validator(run_dir: Path) -> tuple[int, str]:
    err = io.StringIO()
    out = io.StringIO()
    with contextlib.redirect_stderr(err), contextlib.redirect_stdout(out):
        code = vr.validate_run(run_dir)
    return code, err.getvalue() + out.getvalue()


class PositiveCases(unittest.TestCase):
    def test_copied_installation_validates_from_target_project(self):
        with tempfile.TemporaryDirectory() as tmp:
            project = Path(tmp)
            installed_skill = project / ".polymath" / "skills" / "deep-research"
            shutil.copytree(SKILL_DIR, installed_skill)
            write_run(tmp, valid_sources(), valid_report())
            result = subprocess.run(
                [sys.executable, str(installed_skill / "scripts" / "validate-research.py"), "run"],
                cwd=project, capture_output=True, text=True, timeout=10,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("passed structural validation", result.stdout)

    def test_unread_sources_without_evidence_pass(self):
        for status in ("metadata_only", "unknown"):
            with self.subTest(status=status), tempfile.TemporaryDirectory() as tmp:
                source = source_full_text_external()
                source.update(content_status=status, evidence=[], read_scope=[])
                run_dir = write_run(tmp, [source], "No research evidence available.\n")
                code, output = run_validator(run_dir)
                self.assertEqual(code, 0, output)

    def test_abstract_evidence_on_full_text_source_passes(self):
        source = source_full_text_external()
        source["evidence"][0]["basis"] = "abstract_only"
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = write_run(tmp, [source], "Finding [S001:E001]\n", research="Finding [S001:E001]\n")
            code, output = run_validator(run_dir)
            self.assertEqual(code, 0, output)

    def test_valid_run_passes(self):
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = write_run(tmp, valid_sources(), valid_report())
            code, output = run_validator(run_dir)
            self.assertEqual(code, 0, output)

    def test_example_template_is_valid_single_source(self):
        example = SKILL_DIR / "templates" / "source.example.json"
        obj = json.loads(example.read_text(encoding="utf-8"))
        with tempfile.TemporaryDirectory() as tmp:
            report = "# Report\n\nFinding [S001:E001]\n"
            run_dir = write_run(tmp, [obj], report)
            code, output = run_validator(run_dir)
            self.assertEqual(code, 0, output)

    def test_main_entrypoint_returns_zero(self):
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = write_run(tmp, valid_sources(), valid_report())
            err = io.StringIO()
            out = io.StringIO()
            with contextlib.redirect_stderr(err), contextlib.redirect_stdout(out):
                code = vr.main([str(run_dir)])
            self.assertEqual(code, 0, err.getvalue() + out.getvalue())


class NegativeCases(unittest.TestCase):
    def test_wrong_enum_types_report_errors_without_crashing(self):
        paths = [
            ("source_type",), ("publication_status",), ("content_status",),
            ("library", "status"), ("library", "content_status"), ("evidence", 0, "basis"),
        ]
        for path in paths:
            for value in ([], {}, None, True, 1):
                with self.subTest(path=path, value=value):
                    sources = valid_sources()
                    target = sources[0]
                    for part in path[:-1]:
                        target = target[part]
                    target[path[-1]] = value
                    self.assert_fails(sources, valid_report(), str(path[-1]))

    def test_metadata_or_unknown_sources_cannot_supply_paper_evidence(self):
        for status in ("metadata_only", "unknown"):
            for basis in ("full_text", "abstract_only"):
                with self.subTest(status=status, basis=basis):
                    sources = valid_sources()
                    sources[0]["content_status"] = status
                    sources[0]["evidence"][0]["basis"] = basis
                    self.assert_fails(sources, valid_report(), "inconsistent with source content_status")

    def test_evidence_requires_read_scope(self):
        sources = valid_sources()
        sources[0]["read_scope"] = []
        self.assert_fails(sources, valid_report(), "non-empty read_scope")

    def test_empty_statement_or_locator_rejected(self):
        for field in ("statement", "locator"):
            for value in ("", "  "):
                with self.subTest(field=field, value=value):
                    sources = valid_sources()
                    sources[0]["evidence"][0][field] = value
                    self.assert_fails(sources, valid_report(), f"{field} must be a non-empty string")

    def test_boolean_schema_version_rejected(self):
        sources = valid_sources()
        sources[0]["schema_version"] = True
        self.assert_fails(sources, valid_report(), "schema_version must be integer 1")

    def test_research_log_citation_must_match_owner(self):
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = write_run(tmp, valid_sources(), valid_report(), research="# Log\nWrong [S002:E001]\n")
            code, output = run_validator(run_dir)
            self.assertEqual(code, 1, output)
            self.assertIn("research.md line 2", output)
            self.assertIn("belongs to source 'S001'", output)

    def test_duplicate_diagnostic_preserves_physical_line_number(self):
        good = json.dumps(source_full_text_external())
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = write_run(tmp, None, "Finding [S001:E001]", raw_lines=[good, "", "{invalid", good])
            code, output = run_validator(run_dir)
            self.assertEqual(code, 1, output)
            self.assertIn("sources.jsonl line 4: duplicate source_id", output)

    def test_invalid_utf8_reports_file_error(self):
        for filename in ("sources.jsonl", "research.md", "report.md"):
            with self.subTest(filename=filename), tempfile.TemporaryDirectory() as tmp:
                run_dir = write_run(tmp, valid_sources(), valid_report())
                (run_dir / filename).write_bytes(b"\xff")
                code, output = run_validator(run_dir)
                self.assertEqual(code, 1, output)
                self.assertIn(f"{filename}: cannot read file", output)

    def assert_fails(self, sources, report, needle, raw_lines=None):
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = write_run(tmp, sources, report, raw_lines=raw_lines)
            code, output = run_validator(run_dir)
            self.assertEqual(code, 1, f"expected failure, got 0:\n{output}")
            self.assertIn(needle, output)

    def test_invalid_json_line(self):
        good = json.dumps(valid_sources()[0], ensure_ascii=False)
        self.assert_fails(None, valid_report(), "invalid JSON", raw_lines=[good, "{not json"])

    def test_duplicate_source_id(self):
        sources = valid_sources()
        sources.append(copy.deepcopy(sources[0]))
        self.assert_fails(sources, valid_report(), "duplicate source_id")

    def test_duplicate_evidence_id(self):
        sources = valid_sources()
        sources[1]["evidence"][0]["evidence_id"] = "E001"
        self.assert_fails(sources, valid_report(), "duplicate evidence_id")

    def test_dangling_related_source(self):
        sources = valid_sources()
        sources[0]["related_source_ids"] = ["S999"]
        self.assert_fails(sources, valid_report(), "unknown source_id 'S999'")

    def test_citation_unknown_source(self):
        self.assert_fails(valid_sources(), "Finding [S999:E001]\n", "unknown source 'S999'")

    def test_citation_unknown_evidence(self):
        self.assert_fails(valid_sources(), "Finding [S001:E999]\n", "unknown evidence 'E999'")

    def test_citation_evidence_belongs_to_other_source(self):
        self.assert_fails(valid_sources(), "Finding [S002:E001]\n", "belongs to source 'S001'")

    def test_indexed_missing_doc_id(self):
        sources = valid_sources()
        sources[2]["library"] = {"status": "indexed", "content_status": "full_text", "kb": "synthetic-kb"}
        self.assert_fails(sources, valid_report(), "requires non-empty library.doc_id")

    def test_indexed_missing_kb(self):
        sources = valid_sources()
        sources[2]["library"] = {"status": "indexed", "content_status": "full_text", "doc_id": "DOC1"}
        self.assert_fails(sources, valid_report(), "requires non-empty library.kb")

    def test_pending_missing_job_id(self):
        sources = valid_sources()
        sources[2]["library"] = {"status": "pending", "content_status": "metadata_only", "kb": "synthetic-kb"}
        self.assert_fails(sources, valid_report(), "requires non-empty library.job_id")

    def test_full_text_evidence_on_abstract_only_source(self):
        sources = valid_sources()
        sources[1]["evidence"][0]["basis"] = "full_text"
        self.assert_fails(sources, valid_report(), "inconsistent with source content_status")

    def test_missing_report_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = write_run(tmp, valid_sources(), None)
            code, output = run_validator(run_dir)
            self.assertEqual(code, 1, output)
            self.assertIn("missing required file 'report.md'", output)

    def test_invalid_enum(self):
        sources = valid_sources()
        sources[0]["source_type"] = "not_a_type"
        self.assert_fails(sources, valid_report(), "source_type")

    def test_naive_datetime_rejected(self):
        sources = valid_sources()
        sources[0]["retrieved_at"] = "2026-09-30T10:00:00"
        self.assert_fails(sources, valid_report(), "timezone-aware ISO 8601")

    def test_missing_required_field(self):
        sources = valid_sources()
        del sources[0]["content_status_basis"]
        self.assert_fails(sources, valid_report(), "missing required field 'content_status_basis'")

    def test_schema_version_must_be_one(self):
        sources = valid_sources()
        sources[0]["schema_version"] = 2
        self.assert_fails(sources, valid_report(), "schema_version must be integer 1")


class UsageCases(unittest.TestCase):
    def test_missing_directory_returns_two(self):
        with tempfile.TemporaryDirectory() as tmp:
            code = vr.validate_run(Path(tmp) / "does-not-exist")
            self.assertEqual(code, 2)


if __name__ == "__main__":
    unittest.main(verbosity=2)
