import asyncio
import json
from datetime import timedelta

import httpx
from mcp.shared.memory import create_connected_server_and_client_session
from research_tools.server import create_server


def test_mcp_tools_read_and_record_only_actual_scope(tmp_path):
    run = tmp_path / "run"
    run.mkdir()
    (run / "research-state.json").write_text("{}")
    (run / "tool-events.jsonl").touch()
    body = b"<article><body><sec><title>Results</title><p>Conditional outcome in supplied synthetic text.</p></sec></body></article>"
    http = httpx.Client(
        transport=httpx.MockTransport(
            lambda request: httpx.Response(
                200, content=body, headers={"content-type": "application/xml"}
            )
        )
    )
    server = create_server(tmp_path / "cache", tmp_path, http)

    async def exercise():
        async with create_connected_server_and_client_session(
            server, read_timeout_seconds=timedelta(seconds=5)
        ) as client:
            listed = await client.list_tools()
            assert {t.name for t in listed.tools} == {
                "resolve_paper",
                "fetch_paper",
                "get_document_outline",
                "read_document",
                "search_document",
                "render_document_page",
            }
            fetched = await client.call_tool(
                "fetch_paper",
                {
                    "identifier": "https://example.org/synthetic.xml",
                    "run_dir": str(run),
                },
            )
            assert not fetched.isError
            result = fetched.structuredContent
            read = await client.call_tool(
                "read_document",
                {
                    "document_id": result["document_id"],
                    "max_chars": 8,
                    "run_dir": str(run),
                },
            )
            assert not read.isError
            assert read.structuredContent["is_truncated"]
            assert read.structuredContent["read_scope"]
            refused = await client.call_tool(
                "read_document",
                {"document_id": result["document_id"], "run_dir": str(tmp_path.parent)},
            )
            assert refused.isError

    asyncio.run(exercise())
    events = [
        json.loads(line)
        for line in (run / "tool-events.jsonl").read_text().splitlines()
    ]
    assert [e["kind"] for e in events] == ["fetch", "read"]
    assert events[1]["detail"]["is_truncated"]


def test_mcp_pdf_page_returns_native_image_block(tmp_path):
    import fitz
    from research_tools.access import PaperAccess

    access = PaperAccess(tmp_path / "cache")
    pdf = fitz.open()
    pdf.new_page().insert_text((72, 72), "Synthetic Figure 1")
    doc = access.store_document(
        pdf.tobytes(), "application/pdf", "https://example.org/figure.pdf", {}
    )
    pdf.close()
    server = create_server(tmp_path / "cache", tmp_path)

    async def exercise():
        async with create_connected_server_and_client_session(
            server, read_timeout_seconds=timedelta(seconds=5)
        ) as client:
            result = await client.call_tool(
                "render_document_page", {"document_id": doc["document_id"], "page": 1}
            )
            assert not result.isError
            assert any(
                content.type == "image" and content.mimeType == "image/png"
                for content in result.content
            )

    asyncio.run(exercise())
