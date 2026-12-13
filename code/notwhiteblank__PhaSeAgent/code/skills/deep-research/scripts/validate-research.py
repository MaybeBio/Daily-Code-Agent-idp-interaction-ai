#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import re
import sys
from datetime import datetime
from pathlib import Path

SOURCE_TYPE_ENUM = {"primary_study", "review", "guideline", "documentation", "other", "unknown"}
PUBLICATION_STATUS_ENUM = {"preprint", "published", "other", "unknown"}
CONTENT_STATUS_ENUM = {"full_text", "abstract_only", "metadata_only", "unknown"}
LIBRARY_STATUS_ENUM = {"not_requested", "pending", "indexed", "failed"}
EVIDENCE_BASIS_ENUM = {"full_text", "abstract_only"}

SOURCE_ID_PATTERN = re.compile(r"^S[0-9A-Za-z_-]+$")
EVIDENCE_ID_PATTERN = re.compile(r"^E[0-9A-Za-z_-]+$")
CITATION_PATTERN = re.compile(r"\[([^\[\]:\s]+):([^\[\]:\s]+)\]")

REQUIRED_SOURCE_FIELDS = (
    "schema_version",
    "source_id",
    "title",
    "identifiers",
    "url",
    "source_type",
    "publication_status",
    "retrieved_at",
    "access_tool",
    "content_status",
    "content_status_basis",
    "read_scope",
    "related_source_ids",
    "library",
    "evidence",
    "notes",
)

REQUIRED_EVIDENCE_FIELDS = (
    "evidence_id",
    "statement",
    "locator",
    "basis",
    "interpretation",
    "limitations",
)


class Reporter:
    def __init__(self) -> None:
        self.errors: list[str] = []

    def error(self, location: str, message: str) -> None:
        self.errors.append(f"{location}: {message}")

    def ok(self) -> bool:
        return not self.errors


def is_nonempty_string(value: object) -> bool:
    return isinstance(value, str) and value.strip() != ""


def parse_iso8601_aware(value: object) -> bool:
    if not isinstance(value, str):
        return False
    text = value.strip()
    if text.endswith("Z"):
        text = text[:-1] + "+00:00"
    try:
        parsed = datetime.fromisoformat(text)
    except ValueError:
        return False
    return parsed.tzinfo is not None


def validate_source(obj: dict, index: int, rep: Reporter) -> None:
    loc = f"sources.jsonl line {index + 1}"

    if not isinstance(obj, dict):
        rep.error(loc, "line is not a JSON object")
        return

    for field in REQUIRED_SOURCE_FIELDS:
        if field not in obj:
            rep.error(loc, f"missing required field '{field}'")

    schema_version = obj.get("schema_version")
    if "schema_version" in obj and not (type(schema_version) is int and schema_version == 1):
        rep.error(loc, f"schema_version must be integer 1, got {schema_version!r}")

    source_id = obj.get("source_id")
    if "source_id" in obj:
        if not is_nonempty_string(source_id):
            rep.error(loc, "source_id must be a non-empty string")
        elif not SOURCE_ID_PATTERN.match(source_id):
            rep.error(loc, f"source_id {source_id!r} must match {SOURCE_ID_PATTERN.pattern}")

    if "title" in obj and not is_nonempty_string(obj.get("title")):
        rep.error(loc, "title must be a non-empty string")

    identifiers = obj.get("identifiers")
    if "identifiers" in obj:
        if not isinstance(identifiers, dict):
            rep.error(loc, "identifiers must be an object")
        else:
            for key, value in identifiers.items():
                if not isinstance(value, str):
                    rep.error(loc, f"identifiers.{key} must be a string, got {type(value).__name__}")

    if "url" in obj:
        url = obj.get("url")
        if url is not None and not isinstance(url, str):
            rep.error(loc, "url must be a string or null")

    source_type = obj.get("source_type")
    if "source_type" in obj and (not isinstance(source_type, str) or source_type not in SOURCE_TYPE_ENUM):
        rep.error(loc, f"source_type {source_type!r} not in {sorted(SOURCE_TYPE_ENUM)}")

    publication_status = obj.get("publication_status")
    if "publication_status" in obj and (not isinstance(publication_status, str) or publication_status not in PUBLICATION_STATUS_ENUM):
        rep.error(loc, f"publication_status {publication_status!r} not in {sorted(PUBLICATION_STATUS_ENUM)}")

    if "retrieved_at" in obj and not parse_iso8601_aware(obj.get("retrieved_at")):
        rep.error(loc, f"retrieved_at {obj.get('retrieved_at')!r} must be timezone-aware ISO 8601")

    if "access_tool" in obj and not isinstance(obj.get("access_tool"), str):
        rep.error(loc, "access_tool must be a string")

    content_status = obj.get("content_status")
    if "content_status" in obj and (not isinstance(content_status, str) or content_status not in CONTENT_STATUS_ENUM):
        rep.error(loc, f"content_status {content_status!r} not in {sorted(CONTENT_STATUS_ENUM)}")

    if "content_status_basis" in obj and not is_nonempty_string(obj.get("content_status_basis")):
        rep.error(loc, "content_status_basis must be a non-empty string describing the judgement basis")

    read_scope = obj.get("read_scope")
    if "read_scope" in obj:
        if not isinstance(read_scope, list) or not all(isinstance(item, str) for item in read_scope):
            rep.error(loc, "read_scope must be an array of strings")

    related = obj.get("related_source_ids")
    if "related_source_ids" in obj:
        if not isinstance(related, list) or not all(isinstance(item, str) for item in related):
            rep.error(loc, "related_source_ids must be an array of strings")

    notes = obj.get("notes")
    if "notes" in obj and not isinstance(notes, str):
        rep.error(loc, "notes must be a string")

    validate_library(obj, loc, rep)
    validate_evidence(obj, loc, rep)


def validate_library(obj: dict, loc: str, rep: Reporter) -> None:
    if "library" not in obj:
        return
    library = obj.get("library")
    if not isinstance(library, dict):
        rep.error(loc, "library must be an object")
        return

    if "status" not in library:
        rep.error(loc, "library.status is required")
    if "content_status" not in library:
        rep.error(loc, "library.content_status is required")

    status = library.get("status")
    if "status" in library and (not isinstance(status, str) or status not in LIBRARY_STATUS_ENUM):
        rep.error(loc, f"library.status {status!r} not in {sorted(LIBRARY_STATUS_ENUM)}")

    lib_content = library.get("content_status")
    if "content_status" in library and (not isinstance(lib_content, str) or lib_content not in CONTENT_STATUS_ENUM):
        rep.error(loc, f"library.content_status {lib_content!r} not in {sorted(CONTENT_STATUS_ENUM)}")

    if status == "indexed":
        if not is_nonempty_string(library.get("kb")):
            rep.error(loc, "library.status 'indexed' requires non-empty library.kb")
        if not is_nonempty_string(library.get("doc_id")):
            rep.error(loc, "library.status 'indexed' requires non-empty library.doc_id")

    if status == "pending":
        if not is_nonempty_string(library.get("job_id")):
            rep.error(loc, "library.status 'pending' requires non-empty library.job_id")


def validate_evidence(obj: dict, loc: str, rep: Reporter) -> None:
    if "evidence" not in obj:
        return
    evidence = obj.get("evidence")
    if not isinstance(evidence, list):
        rep.error(loc, "evidence must be an array")
        return

    content_status = obj.get("content_status")
    if evidence and not obj.get("read_scope"):
        rep.error(loc, "evidence requires a non-empty read_scope")
    for position, item in enumerate(evidence):
        eloc = f"{loc} evidence[{position}]"
        if not isinstance(item, dict):
            rep.error(eloc, "evidence item is not an object")
            continue
        for field in REQUIRED_EVIDENCE_FIELDS:
            if field not in item:
                rep.error(eloc, f"missing required field '{field}'")

        evidence_id = item.get("evidence_id")
        if "evidence_id" in item:
            if not is_nonempty_string(evidence_id):
                rep.error(eloc, "evidence_id must be a non-empty string")
            elif not EVIDENCE_ID_PATTERN.match(evidence_id):
                rep.error(eloc, f"evidence_id {evidence_id!r} must match {EVIDENCE_ID_PATTERN.pattern}")

        if "statement" in item and not is_nonempty_string(item.get("statement")):
            rep.error(eloc, "statement must be a non-empty string")
        if "locator" in item and not is_nonempty_string(item.get("locator")):
            rep.error(eloc, "locator must be a non-empty string")
        if "interpretation" in item and not isinstance(item.get("interpretation"), str):
            rep.error(eloc, "interpretation must be a string (may be empty)")
        if "limitations" in item and not isinstance(item.get("limitations"), str):
            rep.error(eloc, "limitations must be a string (may be empty)")

        basis = item.get("basis")
        if "basis" in item and (not isinstance(basis, str) or basis not in EVIDENCE_BASIS_ENUM):
            rep.error(eloc, f"basis {basis!r} not in {sorted(EVIDENCE_BASIS_ENUM)}")
        if basis == "full_text" and content_status != "full_text":
            rep.error(
                eloc,
                f"basis 'full_text' inconsistent with source content_status {content_status!r}",
            )
        if basis == "abstract_only" and content_status not in ("abstract_only", "full_text"):
            rep.error(
                eloc,
                f"basis 'abstract_only' inconsistent with source content_status {content_status!r}",
            )


def load_sources(path: Path, rep: Reporter) -> list[object]:
    sources: list[object] = []
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeError) as exc:
        rep.error("sources.jsonl", f"cannot read file: {exc}")
        return sources

    for index, raw in enumerate(text.splitlines()):
        if raw.strip() == "":
            sources.append(None)
            continue
        try:
            obj = json.loads(raw)
        except json.JSONDecodeError as exc:
            rep.error(f"sources.jsonl line {index + 1}", f"invalid JSON: {exc.msg}")
            sources.append(None)
            continue
        sources.append(obj)
        validate_source(obj, index, rep)
    return sources


def validate_uniqueness(sources: list[object], rep: Reporter) -> tuple[dict[str, dict], dict[str, str]]:
    source_index: dict[str, dict] = {}
    evidence_owner: dict[str, str] = {}

    for position, obj in enumerate(sources):
        if not isinstance(obj, dict):
            continue
        loc = f"sources.jsonl line {position + 1}"
        source_id = obj.get("source_id")
        if isinstance(source_id, str) and source_id.strip() != "":
            if source_id in source_index:
                rep.error(loc, f"duplicate source_id '{source_id}'")
            else:
                source_index[source_id] = obj

        evidence = obj.get("evidence")
        if isinstance(evidence, list):
            for item in evidence:
                if not isinstance(item, dict):
                    continue
                evidence_id = item.get("evidence_id")
                if not (isinstance(evidence_id, str) and evidence_id.strip() != ""):
                    continue
                if evidence_id in evidence_owner:
                    rep.error(
                        loc,
                        f"duplicate evidence_id '{evidence_id}' (also under source '{evidence_owner[evidence_id]}')",
                    )
                else:
                    evidence_owner[evidence_id] = source_id if isinstance(source_id, str) else ""

    return source_index, evidence_owner


def validate_related(sources: list[object], source_index: dict[str, dict], rep: Reporter) -> None:
    for position, obj in enumerate(sources):
        if not isinstance(obj, dict):
            continue
        loc = f"sources.jsonl line {position + 1}"
        related = obj.get("related_source_ids")
        if not isinstance(related, list):
            continue
        for ref in related:
            if isinstance(ref, str) and ref not in source_index:
                rep.error(loc, f"related_source_ids references unknown source_id '{ref}'")


def validate_citations(
    report_text: str,
    source_index: dict[str, dict],
    evidence_owner: dict[str, str],
    rep: Reporter,
    filename: str,
) -> None:
    for line_number, line in enumerate(report_text.splitlines(), start=1):
        for match in CITATION_PATTERN.finditer(line):
            source_ref, evidence_ref = match.group(1), match.group(2)
            loc = f"{filename} line {line_number}"
            if source_ref not in source_index:
                rep.error(loc, f"citation [{source_ref}:{evidence_ref}] references unknown source '{source_ref}'")
                continue
            if evidence_ref not in evidence_owner:
                rep.error(loc, f"citation [{source_ref}:{evidence_ref}] references unknown evidence '{evidence_ref}'")
                continue
            owner = evidence_owner[evidence_ref]
            if owner != source_ref:
                rep.error(
                    loc,
                    f"citation [{source_ref}:{evidence_ref}] evidence belongs to source '{owner}', not '{source_ref}'",
                )


def validate_run(run_dir: Path) -> int:
    rep = Reporter()

    if not run_dir.is_dir():
        print(f"error: run directory not found: {run_dir}", file=sys.stderr)
        return 2

    research_md = run_dir / "research.md"
    sources_jsonl = run_dir / "sources.jsonl"
    report_md = run_dir / "report.md"

    for required in (research_md, sources_jsonl, report_md):
        if not required.is_file():
            rep.error(run_dir.name, f"missing required file '{required.name}'")

    if rep.errors:
        return finish(rep, run_dir)

    sources = load_sources(sources_jsonl, rep)
    source_index, evidence_owner = validate_uniqueness(sources, rep)
    validate_related(sources, source_index, rep)

    for path in (research_md, report_md):
        try:
            text = path.read_text(encoding="utf-8")
            validate_citations(text, source_index, evidence_owner, rep, path.name)
        except (OSError, UnicodeError) as exc:
            rep.error(path.name, f"cannot read file: {exc}")

    return finish(rep, run_dir)


def finish(rep: Reporter, run_dir: Path) -> int:
    if rep.ok():
        print(f"OK: {run_dir} passed structural validation")
        print("note: structural validity does not prove the sources support the claims; review evidence semantically.")
        return 0
    print(f"FAILED: {run_dir} has {len(rep.errors)} structural error(s):", file=sys.stderr)
    for error in rep.errors:
        print(f"  - {error}", file=sys.stderr)
    return 1


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="validate-research.py",
        description="Validate a deep-research run directory (research.md, sources.jsonl, report.md).",
        epilog=(
            "Checks file presence, JSONL structure/enum/field rules, unique source_id and evidence_id, "
            "related_source_ids targets, research/report [Sxxx:Exxx] citations resolving and belonging to the source, "
            "library indexed->kb+doc_id, pending->job_id, evidence compatible with content status and actual read scope, and "
            "timezone-aware retrieved_at. Offline only: no network, no library writes, no report rewrite, no model. "
            "Passing means structure and citation links are valid, NOT that sources support the claims. "
            "Exit 0 success, 1 contract violation, 2 usage/IO error."
        ),
    )
    parser.add_argument("run_dir", help="path to research/<run-id>")
    args = parser.parse_args(argv)
    return validate_run(Path(args.run_dir))


if __name__ == "__main__":
    raise SystemExit(main())
