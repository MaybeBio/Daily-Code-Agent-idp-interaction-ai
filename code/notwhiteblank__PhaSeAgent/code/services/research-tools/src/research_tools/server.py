from __future__ import annotations

import argparse
import base64
import json
import logging
import os
import uuid
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from mcp.server.fastmcp import FastMCP
from mcp.types import ImageContent, TextContent

from research_tools.access import PaperAccess


def create_server(data_dir, run_root=None, client=None):
    logging.getLogger("httpx").setLevel(logging.WARNING)
    access = PaperAccess(data_dir, client=client)
    permitted_root = Path(
        run_root or os.getenv("RESEARCH_TOOLS_RUN_ROOT", str(Path.cwd()))
    ).resolve()
    server = FastMCP(
        "research-tools",
        instructions="Paper access and bounded reading; no embeddings or library writes. Returned full_text means an article body exists, not that it was read. PDF/HTML status is unknown until actual content review. Use next_cursor to continue truncated reading. Supply the absolute research run_dir to capture this service's calls; other host tools are not captured.",
    )

    def journal(run_dir, tool, kind, detail):
        if run_dir:
            run = Path(run_dir).resolve()
            if (
                not run.is_relative_to(permitted_root)
                or not (run / "research-state.json").is_file()
            ):
                raise ValueError(
                    "run_dir must be initialized and inside RESEARCH_TOOLS_RUN_ROOT"
                )
            path = run / "tool-events.jsonl"
        else:
            path = access.root / "service-events.jsonl"
        value = {
            "event_id": str(uuid.uuid4()),
            "timestamp": datetime.now(timezone.utc).isoformat(),
            "origin": "service",
            "kind": kind,
            "tool": "research-tools_" + tool,
            "detail": detail,
        }
        with path.open("a", encoding="utf-8") as handle:
            handle.write(json.dumps(value, ensure_ascii=False) + "\n")
        return value["event_id"]

    def execute(run_dir, tool, kind, operation, detail):
        if run_dir:
            run = Path(run_dir).resolve()
            if (
                not run.is_relative_to(permitted_root)
                or not (run / "research-state.json").is_file()
            ):
                raise ValueError(
                    "run_dir must be initialized and inside RESEARCH_TOOLS_RUN_ROOT"
                )
        try:
            result = operation()
        except Exception as exc:
            journal(
                run_dir,
                tool,
                kind,
                detail | {"status": "failed", "error_type": type(exc).__name__},
            )
            raise
        record = detail | {"status": result.get("status", "succeeded")}
        for key in (
            "document_id",
            "read_scope",
            "is_truncated",
            "next_cursor",
            "attempts",
        ):
            if key in result:
                record[key] = result[key]
        result["event_id"] = journal(run_dir, tool, kind, record)
        return result

    @server.tool()
    def resolve_paper(identifier: str, run_dir: str | None = None) -> dict[str, Any]:
        """Resolve DOI/PMID/PMCID/arXiv/URL to metadata and alternative full-text locations; does not read papers."""
        return execute(
            run_dir,
            "resolve_paper",
            "metadata",
            lambda: access.resolve_paper(identifier),
            {"identifier": identifier},
        )

    @server.tool()
    def fetch_paper(
        identifier: str, parser: str = "native", run_dir: str | None = None
    ) -> dict[str, Any]:
        """Fetch and cache JATS/PDF/HTML, trying alternative open locations. parser is native or mineru (configured API). No embeddings or knowledge-base writes. Follow with outline/read tools."""
        if parser not in {"native", "mineru"}:
            raise ValueError("parser must be native or mineru")
        return execute(
            run_dir,
            "fetch_paper",
            "fetch",
            lambda: access.fetch_paper(identifier, parser),
            {"identifier": identifier, "parser": parser},
        )

    @server.tool()
    def get_document_outline(
        document_id: str, run_dir: str | None = None
    ) -> dict[str, Any]:
        """List actual section names, start blocks, resource links and extraction warnings; outline is not reading."""
        return execute(
            run_dir,
            "get_document_outline",
            "metadata",
            lambda: access.outline(document_id),
            {"document_id": document_id},
        )

    @server.tool()
    def read_document(
        document_id: str,
        start_block: int = 0,
        start_char: int = 0,
        max_chars: int = 6000,
        section: str | None = None,
        page: int | None = None,
        run_dir: str | None = None,
    ) -> dict[str, Any]:
        """Read bounded text with exact locators. max_chars 1..20000. Continue using both next_cursor fields and the same section/page filters. PDF page is 1-based; block cursor is 0-based. Reading is not automatically counted as a deep-read paper."""
        return execute(
            run_dir,
            "read_document",
            "read",
            lambda: access.read_document(
                document_id, start_block, start_char, max_chars, section, page
            ),
            {
                "document_id": document_id,
                "start_block": start_block,
                "start_char": start_char,
                "max_chars": max_chars,
                "section": section,
                "page": page,
            },
        )

    @server.tool()
    def search_document(
        document_id: str,
        query: str,
        max_hits: int = 10,
        context_chars: int = 300,
        run_dir: str | None = None,
    ) -> dict[str, Any]:
        """Literal, case-insensitive search within a cached document with locators and excerpts; not semantic search. Read surrounding evidence before concluding."""
        return execute(
            run_dir,
            "search_document",
            "read",
            lambda: access.search_document(document_id, query, max_hits, context_chars),
            {"document_id": document_id, "query": query},
        )

    @server.tool(structured_output=False)
    def render_document_page(
        document_id: str, page: int, dpi: int = 120, run_dir: str | None = None
    ) -> list[TextContent | ImageContent]:
        """Render an original 1-based PDF page for inspecting figures/tables. Requires an image-capable host/model; output is not OCR or evidence interpretation."""
        result = execute(
            run_dir,
            "render_document_page",
            "read",
            lambda: {
                "document_id": document_id,
                "image": base64.b64encode(
                    access.render_page(document_id, page, dpi)
                ).decode(),
                "page": page,
            },
            {"document_id": document_id, "page": page, "dpi": dpi},
        )
        return [
            TextContent(
                type="text",
                text=f"{document_id}: original PDF page {page}; event {result['event_id']}",
            ),
            ImageContent(type="image", data=result["image"], mimeType="image/png"),
        ]

    return server


def main():
    parser = argparse.ArgumentParser(
        description="Independent paper access and document reading MCP"
    )
    parser.add_argument(
        "--data-dir",
        default=os.getenv(
            "RESEARCH_TOOLS_DATA_DIR", str(Path.cwd() / ".research-tools")
        ),
    )
    parser.add_argument("--run-root", default=os.getenv("RESEARCH_TOOLS_RUN_ROOT"))
    args = parser.parse_args()
    create_server(args.data_dir, args.run_root).run(transport="stdio")


if __name__ == "__main__":
    main()
