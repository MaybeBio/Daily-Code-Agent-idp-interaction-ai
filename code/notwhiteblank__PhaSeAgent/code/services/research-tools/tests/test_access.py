import json

import httpx
import pytest
from research_tools.access import PaperAccess, parse_jats, safe_url


def access(tmp_path, handler):
    return PaperAccess(
        tmp_path,
        httpx.Client(transport=httpx.MockTransport(handler), follow_redirects=True),
        email="",
        openalex_key="",
    )


def jats():
    return b'<article><body><sec><title>Methods</title><p>Control group and treatment group.</p></sec><sec><title>Results</title><p>Marker increased under condition A.</p><fig><label>Figure 1</label><caption><p>A conditional result.</p></caption></fig></sec></body><supplementary-material xmlns:xlink="http://www.w3.org/1999/xlink" xlink:href="supp.pdf"/></article>'


def test_xml_body_sections_figures_and_supplements():
    blocks, links = parse_jats(jats())
    assert [b["section"] for b in blocks] == ["Methods", "Results", "Results"]
    assert "Figure 1" in blocks[-1]["locator"]
    assert links == ["supp.pdf"]
    with pytest.raises(ValueError, match="no article body"):
        parse_jats(b"<article><abstract><p>Only abstract.</p></abstract></article>")


def test_pagination_continues_inside_large_block_without_loss(tmp_path):
    a = access(tmp_path, lambda r: httpx.Response(404))
    doc = a.store_document(jats(), "application/xml", "https://example.org/paper", {})
    blocks = a.document(doc["document_id"])["blocks"]
    expected = "".join(b["text"] for b in blocks)
    cursor = {"start_block": 0, "start_char": 0}
    chunks = []
    while cursor is not None:
        result = a.read_document(doc["document_id"], max_chars=7, **cursor)
        assert result["returned_chars"] <= 7
        chunks.extend(b["text"] for b in result["blocks"])
        cursor = result["next_cursor"]
    assert "".join(chunks) == expected
    assert (
        a.read_document(doc["document_id"], section="Methods")["blocks"][0]["section"]
        == "Methods"
    )
    hit = a.search_document(doc["document_id"], "marker")["hits"][0]
    assert hit["section"] == "Results"
    with pytest.raises(ValueError):
        a.document("../outside")


def test_fetch_tries_open_versions_after_primary_fulltext_failure(tmp_path):
    def handler(request):
        if request.url.path.endswith("/search"):
            return httpx.Response(
                200,
                json={
                    "resultList": {
                        "result": [
                            {
                                "id": "12",
                                "source": "MED",
                                "doi": "10.1234/test",
                                "pmcid": "PMC12",
                                "title": "Synthetic article",
                            }
                        ]
                    }
                },
            )
        if request.url.host == "api.openalex.org":
            return httpx.Response(
                200,
                json={
                    "doi": "https://doi.org/10.1234/test",
                    "best_oa_location": {
                        "is_oa": True,
                        "pdf_url": "https://example.org/open.pdf",
                        "version": "acceptedVersion",
                    },
                },
            )
        if request.url.path.endswith("fullTextXML"):
            return httpx.Response(403)
        if request.url.path.endswith("open.pdf"):
            import fitz

            pdf = fitz.open()
            pdf.new_page().insert_text(
                (72, 72), "Methods: matched controls. Results: conditional effect."
            )
            body = pdf.tobytes()
            pdf.close()
            return httpx.Response(
                200, content=body, headers={"content-type": "application/pdf"}
            )
        return httpx.Response(404)

    a = access(tmp_path, handler)
    result = a.fetch_paper("PMID:12")
    assert result["kind"] == "pdf"
    assert result["content_status"] == "unknown"
    assert result["read_scope"] == []
    assert result["attempts"][0]["http_status"] == 403
    assert result["selected_candidate"]["version"] == "acceptedVersion"
    read = a.read_document(result["document_id"], page=1)
    assert read["blocks"][0]["locator"] == "PDF page 1"
    assert "matched controls" in read["blocks"][0]["text"]
    assert a.render_page(result["document_id"], 1).startswith(b"\x89PNG")


def test_html_fallback_is_not_fulltext_and_citation_pdf_is_followed(tmp_path):
    def handler(request):
        if request.url.path.endswith(".pdf"):
            return httpx.Response(404)
        return httpx.Response(
            200,
            text='<html><meta name="citation_pdf_url" content="paper.pdf"><body><h2>Abstract</h2><p>Summary only.</p><script>hidden()</script></body></html>',
            headers={"content-type": "text/html"},
        )

    a = access(tmp_path, handler)
    result = a.fetch_paper("https://example.org/landing")
    assert result["content_status"] == "unknown"
    assert any(attempt.get("http_status") == 404 for attempt in result["attempts"])
    assert "hidden()" not in json.dumps(a.document(result["document_id"]))


def test_different_doi_is_not_accepted_as_metadata(tmp_path):
    def handler(request):
        if request.url.host == "api.openalex.org":
            return httpx.Response(
                200,
                json={
                    "doi": "https://doi.org/10.9999/wrong",
                    "title": "Wrong article",
                    "locations": [
                        {"is_oa": True, "pdf_url": "https://example.org/wrong.pdf"}
                    ],
                },
            )
        return httpx.Response(200, json={"resultList": {"result": []}})

    result = access(tmp_path, handler).resolve_paper("10.1234/right")
    assert result["title"] is None
    assert not any("wrong.pdf" in c["url"] for c in result["candidates"])
    assert any(
        d["provider"] == "openalex" and d["error_type"] == "ValueError"
        for d in result["diagnostics"]
    )


def test_errors_redact_credentials_and_scan_without_text_is_not_success(tmp_path):
    assert "secret" not in safe_url(
        "https://example.org/api?api_key=secret&email=user@example.org&q=target"
    )
    a = access(tmp_path, lambda r: httpx.Response(403))
    result = a.fetch_paper("https://example.org/blocked")
    assert result["status"] == "source_blocked"
    import fitz

    pdf = fitz.open()
    pdf.new_page()
    scan = a.store_document(
        pdf.tobytes(), "application/pdf", "https://example.org/scan.pdf", {}
    )
    assert scan["requires_ocr"]
    assert scan["content_status"] == "unknown"
    with pytest.raises(ValueError, match="no remaining text"):
        a.read_document(scan["document_id"])
    assert a.render_page(scan["document_id"], 1).startswith(b"\x89PNG")
    pdf.close()


def test_mineru_is_independent_of_embeddings_and_uses_text_locators(tmp_path):
    def handler(request):
        assert request.url.path == "/file_parse"
        assert b"return_md" in request.content
        return httpx.Response(
            200,
            json={
                "results": {
                    "paper": {"md_content": "# Methods\nControls\n# Results\nEffect"}
                }
            },
        )

    a = access(tmp_path, handler)
    a.mineru_url = "https://parser.example.org"
    result = a.store_document(
        b"%PDF synthetic",
        "application/pdf",
        "https://example.org/paper.pdf",
        {},
        parser="mineru",
    )
    read = a.read_document(result["document_id"])
    assert all(b["page"] is None for b in read["blocks"])
    assert "not original PDF page" in read["blocks"][0]["locator"]
