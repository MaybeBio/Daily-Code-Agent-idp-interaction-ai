from __future__ import annotations

import hashlib
import json
import os
import re
import time
import uuid
from datetime import datetime, timezone
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import parse_qsl, quote, urlencode, urljoin, urlparse, urlunparse
from xml.etree import ElementTree as ET

import httpx

MAX_BYTES = 25 * 1024 * 1024
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"


def timestamp():
    return datetime.now(timezone.utc).isoformat()


def safe_url(url):
    parsed = urlparse(url)
    query = [
        (k, v)
        for k, v in parse_qsl(parsed.query)
        if k.lower() not in {"api_key", "apikey", "key", "email", "token"}
    ]
    return urlunparse(
        parsed._replace(netloc=parsed.hostname or "", query=urlencode(query))
    )


def save_json(path, value):
    temporary = path.with_name(path.name + "." + uuid.uuid4().hex + ".tmp")
    temporary.write_text(
        json.dumps(value, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    temporary.replace(path)


def tag(element):
    return element.tag.rsplit("}", 1)[-1]


def text_of(element):
    return " ".join(" ".join(element.itertext()).split())


class ArticleHTML(HTMLParser):
    def __init__(self):
        super().__init__()
        self.blocks = []
        self.links = []
        self.pdfs = []
        self.skip = 0
        self.buffer = []
        self.heading = None
        self.section = "HTML text"

    def flush(self):
        value = " ".join(" ".join(self.buffer).split())
        if value:
            if self.heading:
                self.section = value
            self.blocks.append(
                {
                    "section": self.section,
                    "text": value,
                    "locator": f"HTML block {len(self.blocks) + 1}",
                    "page": None,
                }
            )
        self.buffer = []

    def handle_starttag(self, name, attrs):
        attrs = dict(attrs)
        if name in {"script", "style", "nav", "noscript"}:
            self.skip += 1
        if self.skip:
            return
        if (
            name == "meta"
            and attrs.get("name", "").lower()
            in {"citation_pdf_url", "citation_pdf_link"}
            and attrs.get("content")
        ):
            self.pdfs.append(attrs["content"])
        if name == "a" and attrs.get("href"):
            self.links.append(attrs["href"])
        if name in {"p", "div", "li", "tr", "h1", "h2", "h3", "h4", "figcaption"}:
            self.flush()
            if name.startswith("h") and len(name) == 2:
                self.heading = name

    def handle_endtag(self, name):
        if name in {"script", "style", "nav", "noscript"} and self.skip:
            self.skip -= 1
            return
        if not self.skip and name in {
            "p",
            "div",
            "li",
            "tr",
            "h1",
            "h2",
            "h3",
            "h4",
            "figcaption",
        }:
            self.flush()
            self.heading = None

    def handle_data(self, data):
        if not self.skip:
            self.buffer.append(data)


def parse_jats(content):
    root = ET.fromstring(content)
    body = next((e for e in root.iter() if tag(e) == "body"), None)
    if body is None:
        raise ValueError("XML has no article body; metadata/abstract is not full text")
    blocks = []
    links = []

    def walk(node, section="Body"):
        if tag(node) == "sec":
            title = next((e for e in node if tag(e) == "title"), None)
            if title is not None:
                section = (
                    text_of(title)
                    if section == "Body"
                    else section + " / " + text_of(title)
                )
        if tag(node) in {"p", "fig", "table-wrap"}:
            value = text_of(node)
            if value:
                label = next((text_of(e) for e in node if tag(e) == "label"), "")
                blocks.append(
                    {
                        "section": section,
                        "text": value,
                        "locator": f"JATS {section}; {label or 'paragraph ' + str(len(blocks) + 1)}",
                        "page": None,
                    }
                )
            return
        for child in node:
            walk(child, section)

    walk(body)
    for node in root.iter():
        if tag(node) in {"supplementary-material", "ext-link", "media"}:
            for key, value in node.attrib.items():
                if key.rsplit("}", 1)[-1] == "href":
                    links.append(value)
    if not blocks:
        raise ValueError("XML article body has no readable blocks")
    return blocks, links


def parse_pdf(content):
    import fitz

    blocks = []
    warnings = []
    with fitz.open(stream=content, filetype="pdf") as pdf:
        for n, page in enumerate(pdf, 1):
            value = page.get_text(sort=True).strip()
            blocks.append(
                {
                    "section": f"PDF page {n}",
                    "text": value,
                    "locator": f"PDF page {n}",
                    "page": n,
                }
            )
            if not value:
                warnings.append(
                    f"PDF page {n} has no extracted text; OCR/visual reading required"
                )
    return blocks, warnings


class PaperAccess:
    def __init__(
        self, data_dir, client=None, email=None, openalex_key=None, mineru_url=None
    ):
        self.root = Path(data_dir).resolve()
        self.root.mkdir(parents=True, exist_ok=True)
        self.client = client or httpx.Client(
            timeout=30,
            follow_redirects=True,
            headers={
                "User-Agent": "PolymathResearchTools/0.1 (academic evidence reading)"
            },
        )
        self.email = email if email is not None else os.getenv("UNPAYWALL_EMAIL", "")
        self.openalex_key = (
            openalex_key
            if openalex_key is not None
            else os.getenv("OPENALEX_API_KEY", "")
        )
        self.mineru_url = (
            mineru_url
            if mineru_url is not None
            else os.getenv("RESEARCH_TOOLS_MINERU_API_URL", "")
        )

    def request(self, url, params=None, timeout=30):
        deadline = time.monotonic() + timeout
        with self.client.stream("GET", url, params=params, timeout=timeout) as response:
            response.raise_for_status()
            chunks = []
            size = 0
            for chunk in response.iter_bytes():
                if time.monotonic() > deadline:
                    raise ValueError("response exceeded bounded download duration")
                size += len(chunk)
                if size > MAX_BYTES:
                    raise ValueError("response exceeds 25 MiB read limit")
                chunks.append(chunk)
            return (
                b"".join(chunks),
                response.headers.get("content-type", ""),
                str(response.url),
            )

    def json(self, url, params=None):
        body, _, _ = self.request(url, params)
        return json.loads(body)

    def diagnostic(self, provider, exc):
        value = {"provider": provider, "error_type": type(exc).__name__}
        if isinstance(exc, httpx.HTTPStatusError):
            value["http_status"] = exc.response.status_code
        elif isinstance(exc, (ValueError, ET.ParseError)):
            value["reason"] = str(exc)[:200]
        return value

    def resolve_paper(self, identifier):
        value = identifier.strip()
        ids = {}
        candidates = []
        diagnostics = []
        metadata = {
            "title": None,
            "identifiers": ids,
            "input": value,
            "candidates": candidates,
            "diagnostics": diagnostics,
        }

        def candidate(url, provider, kind, version=None):
            if (
                url
                and urlparse(url).scheme in {"http", "https"}
                and not any(c["url"] == url for c in candidates)
            ):
                candidates.append(
                    {"url": url, "provider": provider, "kind": kind, "version": version}
                )

        doi_match = re.search(r"(10\.\d{4,9}/\S+)", value, re.IGNORECASE)
        arxiv_match = re.fullmatch(
            r"(?:arxiv:|https?://(?:www\.)?arxiv\.org/(?:abs|pdf)/)?((?:\d{4}\.\d{4,5}|[a-z-]+(?:\.[A-Z]{2})?/\d{7})(?:v\d+)?)",
            value.removesuffix(".pdf"),
            re.IGNORECASE,
        )
        if doi_match:
            ids["doi"] = doi_match.group(1)
        elif re.fullmatch(r"PMC\d+", value, re.IGNORECASE):
            ids["pmcid"] = value.upper()
        elif re.fullmatch(r"(?:PMID:)?\d+", value, re.IGNORECASE):
            ids["pmid"] = value.split(":")[-1]
        elif arxiv_match:
            ids["arxiv"] = arxiv_match.group(1)
        elif urlparse(value).scheme in {"https", "http"}:
            candidate(value, "provided_url", "unknown")
        else:
            raise ValueError("expected DOI, PMID, PMCID, arXiv ID or HTTP(S) URL")
        if ids and "arxiv" not in ids:
            query = (
                f'DOI:"{ids["doi"]}"'
                if "doi" in ids
                else f"EXT_ID:{ids['pmid']} AND SRC:MED"
                if "pmid" in ids
                else f"PMCID:{ids['pmcid']}"
            )
            try:
                result = self.json(
                    EPMC + "/search",
                    {
                        "query": query,
                        "format": "json",
                        "resultType": "core",
                        "pageSize": 5,
                    },
                )
                for record in result.get("resultList", {}).get("result", []):
                    if (
                        "doi" in ids
                        and record.get("doi", "").lower() != ids["doi"].lower()
                    ):
                        continue
                    if "pmid" in ids and record.get("id") != ids["pmid"]:
                        continue
                    if (
                        "pmcid" in ids
                        and record.get("pmcid", "").upper() != ids["pmcid"]
                    ):
                        continue
                    metadata["title"] = record.get("title")
                    metadata["abstract"] = record.get("abstractText")
                    for field, key in [("doi", "doi"), ("pmcid", "pmcid")]:
                        if record.get(field):
                            ids[key] = record[field]
                    if record.get("source") == "MED":
                        ids["pmid"] = record["id"]
                    if ids.get("pmcid"):
                        candidate(
                            EPMC + "/" + ids["pmcid"] + "/fullTextXML",
                            "europepmc",
                            "jats",
                        )
                    for link in record.get("fullTextUrlList", {}).get(
                        "fullTextUrl", []
                    ):
                        candidate(
                            link.get("url"),
                            "europepmc_link",
                            "pdf" if link.get("documentStyle") == "pdf" else "html",
                        )
                    break
            except (httpx.HTTPError, ValueError, KeyError, TypeError) as exc:
                diagnostics.append(self.diagnostic("europepmc", exc))
        if "arxiv" in ids:
            candidate(
                "https://arxiv.org/pdf/" + ids["arxiv"], "arxiv", "pdf", ids["arxiv"]
            )
            candidate(
                "https://arxiv.org/html/" + ids["arxiv"], "arxiv", "html", ids["arxiv"]
            )
        if "doi" in ids:
            doi = ids["doi"]
            try:
                params = {"api_key": self.openalex_key} if self.openalex_key else {}
                record = self.json(
                    "https://api.openalex.org/works/https://doi.org/"
                    + quote(doi, safe=""),
                    params,
                )
                if (
                    record.get("doi", "").lower().removeprefix("https://doi.org/")
                    != doi.lower()
                ):
                    raise ValueError("OpenAlex returned a different DOI")
                metadata["title"] = metadata["title"] or record.get("title")
                locations = [record.get("best_oa_location")] + record.get(
                    "locations", []
                )
                for loc in locations:
                    if loc and loc.get("is_oa"):
                        candidate(
                            loc.get("pdf_url"), "openalex", "pdf", loc.get("version")
                        )
                        candidate(
                            loc.get("landing_page_url"),
                            "openalex",
                            "html",
                            loc.get("version"),
                        )
            except (httpx.HTTPError, ValueError, KeyError, TypeError) as exc:
                diagnostics.append(self.diagnostic("openalex", exc))
            if self.email:
                try:
                    record = self.json(
                        "https://api.unpaywall.org/v2/" + quote(doi, safe=""),
                        {"email": self.email},
                    )
                    for loc in [record.get("best_oa_location")] + record.get(
                        "oa_locations", []
                    ):
                        if loc:
                            candidate(
                                loc.get("url_for_pdf"),
                                "unpaywall",
                                "pdf",
                                loc.get("version"),
                            )
                            candidate(
                                loc.get("url_for_landing_page"),
                                "unpaywall",
                                "html",
                                loc.get("version"),
                            )
                except (httpx.HTTPError, ValueError, KeyError, TypeError) as exc:
                    diagnostics.append(self.diagnostic("unpaywall", exc))
            else:
                diagnostics.append(
                    {
                        "provider": "unpaywall",
                        "status": "not_configured",
                        "reason": "UNPAYWALL_EMAIL missing",
                    }
                )
            candidate("https://doi.org/" + doi, "publisher", "html")
        metadata["resolved_at"] = timestamp()
        return metadata

    def store_document(
        self, body, content_type, url, metadata, parser="native", parse_timeout=120
    ):
        doc_id = "D" + hashlib.sha256(body + parser.encode()).hexdigest()[:24]
        folder = self.root / doc_id
        folder.mkdir(exist_ok=True)
        (folder / "original.bin").write_bytes(body)
        warnings = []
        links = []
        status = "unknown"
        kind = "unknown"
        if body.startswith(b"%PDF"):
            kind = "pdf"
            if parser == "mineru":
                if not self.mineru_url:
                    raise ValueError(
                        "MinerU parser requested but RESEARCH_TOOLS_MINERU_API_URL missing"
                    )
                response = self.client.post(
                    self.mineru_url.rstrip("/") + "/file_parse",
                    files={"files": ("paper.pdf", body, "application/pdf")},
                    data={
                        "backend": "pipeline",
                        "lang_list": "en",
                        "parse_method": "auto",
                        "return_md": "true",
                        "formula_enable": "true",
                        "table_enable": "true",
                    },
                    timeout=parse_timeout,
                )
                response.raise_for_status()
                results = response.json().get("results", {})
                record = results.get("paper") or (
                    next(iter(results.values())) if len(results) == 1 else {}
                )
                markdown = next(
                    (
                        record[k]
                        for k in ["md_content", "markdown", "md"]
                        if isinstance(record.get(k), str) and record[k].strip()
                    ),
                    None,
                )
                if not markdown:
                    raise ValueError("MinerU returned no markdown")
                blocks = [
                    {
                        "section": "MinerU Markdown",
                        "text": line,
                        "locator": f"Parsed Markdown line {n}; not original PDF page",
                        "page": None,
                    }
                    for n, line in enumerate(markdown.splitlines(), 1)
                    if line.strip()
                ]
                warnings.append(
                    "MinerU Markdown line locators are not PDF page numbers; verify tables/figures visually"
                )
            else:
                blocks, warnings = parse_pdf(body)
                warnings.append(
                    "Native PDF text can lose table layout; use rendered pages or MinerU for key tables/figures"
                )
        elif (
            "xml" in content_type
            or body.lstrip().startswith(b"<?xml")
            or body.lstrip().startswith(b"<article")
        ):
            kind = "jats"
            blocks, links = parse_jats(body)
            status = "full_text"
        elif "html" in content_type or b"<html" in body[:1000].lower():
            kind = "html"
            parsed = ArticleHTML()
            parsed.feed(body.decode("utf-8", errors="replace"))
            parsed.flush()
            blocks = parsed.blocks
            links = [urljoin(url, link) for link in parsed.links]
            warnings.append(
                "HTML may be a landing page/abstract; assess actual body before recording full_text evidence"
            )
        else:
            raise ValueError("unsupported content; expected article XML, HTML or PDF")
        requires_ocr = not any(b["text"].strip() for b in blocks)
        if requires_ocr and kind != "pdf":
            raise ValueError("no extracted text; use OCR or browser/visual reading")
        record = {
            "document_id": doc_id,
            "url": safe_url(url),
            "metadata": metadata,
            "kind": kind,
            "parser": parser,
            "content_status": status,
            "blocks": blocks,
            "links": links,
            "warnings": warnings,
            "requires_ocr": requires_ocr,
            "retrieved_at": timestamp(),
        }
        save_json(folder / "document.json", record)
        return self.outline(doc_id)

    def fetch_paper(self, identifier, parser="native"):
        deadline = time.monotonic() + 150
        metadata = self.resolve_paper(identifier)
        attempts = []
        html_fallback = None
        queue = sorted(
            metadata["candidates"],
            key=lambda c: {"jats": 0, "pdf": 1, "html": 2}.get(c["kind"], 3),
        )
        seen = set()
        for candidate in queue:
            url = candidate["url"]
            if url in seen:
                continue
            seen.add(url)
            if len(seen) > 12:
                break
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                attempts.append({"status": "fetch_deadline_reached", "seconds": 150})
                break
            try:
                body, content_type, final_url = self.request(
                    url, timeout=min(30, remaining)
                )
                if "html" in content_type:
                    parsed = ArticleHTML()
                    parsed.feed(body.decode("utf-8", errors="replace"))
                    for pdf in parsed.pdfs:
                        queue.append(
                            {
                                "url": urljoin(final_url, pdf),
                                "provider": "publisher_meta",
                                "kind": "pdf",
                            }
                        )
                    if html_fallback is None:
                        html_fallback = (body, content_type, final_url, candidate)
                    attempts.append(
                        {
                            "url": safe_url(url),
                            "provider": candidate["provider"],
                            "status": "html_saved_for_fallback",
                        }
                    )
                    continue
                result = self.store_document(
                    body,
                    content_type,
                    final_url,
                    metadata,
                    parser,
                    parse_timeout=max(1, min(120, deadline - time.monotonic())),
                )
                result["selected_candidate"] = candidate
                attempts.append(
                    {
                        "url": safe_url(url),
                        "provider": candidate["provider"],
                        "status": "retrieved",
                    }
                )
                result["attempts"] = attempts
                result["resolution_diagnostics"] = metadata["diagnostics"]
                return result
            except (
                httpx.HTTPError,
                ValueError,
                ET.ParseError,
                KeyError,
                TypeError,
                RuntimeError,
            ) as exc:
                attempts.append(
                    dict(
                        url=safe_url(url), **self.diagnostic(candidate["provider"], exc)
                    )
                )
        if html_fallback:
            body, content_type, final_url, selected = html_fallback
            try:
                result = self.store_document(body, content_type, final_url, metadata)
                result.update(
                    selected_candidate=selected,
                    attempts=attempts,
                    resolution_diagnostics=metadata["diagnostics"],
                )
                return result
            except (ValueError, RuntimeError) as exc:
                attempts.append(self.diagnostic("html_fallback", exc))
        return {
            "status": "source_blocked",
            "metadata": metadata,
            "attempts": attempts,
            "reason": "No readable full-text resource; try author repository or browser. Failure is not absence of literature.",
        }

    def document(self, document_id):
        if not re.fullmatch(r"D[0-9a-f]{24}", document_id):
            raise ValueError("invalid managed document_id")
        return json.loads(
            (self.root / document_id / "document.json").read_text(encoding="utf-8")
        )

    def outline(self, document_id):
        record = self.document(document_id)
        sections = {}
        for n, b in enumerate(record["blocks"]):
            sections.setdefault(
                b["section"],
                {"section": b["section"], "start_block": n, "blocks": 0, "chars": 0},
            )
            sections[b["section"]]["blocks"] += 1
            sections[b["section"]]["chars"] += len(b["text"])
        return {
            k: record[k]
            for k in [
                "document_id",
                "url",
                "kind",
                "parser",
                "content_status",
                "warnings",
                "retrieved_at",
                "requires_ocr",
            ]
        } | {
            "title": record["metadata"].get("title"),
            "identifiers": record["metadata"].get("identifiers", {}),
            "total_blocks": len(record["blocks"]),
            "sections": list(sections.values()),
            "resource_links": record["links"][:100],
            "read_scope": [],
        }

    def read_document(
        self,
        document_id,
        start_block=0,
        start_char=0,
        max_chars=6000,
        section=None,
        page=None,
    ):
        if (
            start_block < 0
            or start_char < 0
            or not 1 <= max_chars <= 20000
            or (page is not None and page < 1)
        ):
            raise ValueError("invalid cursor, page or max_chars (1..20000)")
        record = self.document(document_id)
        indices = [
            n
            for n, b in enumerate(record["blocks"])
            if (section is None or section.casefold() in b["section"].casefold())
            and (page is None or b["page"] == page)
        ]
        if not indices:
            raise ValueError("no blocks match section/page")
        output = []
        remaining = max_chars
        cursor = None
        for n in indices:
            if n < start_block:
                continue
            block = record["blocks"][n]
            offset = start_char if n == start_block else 0
            if offset > len(block["text"]):
                raise ValueError("start_char exceeds block length")
            text = block["text"][offset : offset + remaining]
            if not text:
                continue
            output.append(
                {k: block[k] for k in ["section", "locator", "page"]}
                | {"block": n, "start_char": offset, "text": text}
            )
            remaining -= len(text)
            if offset + len(text) < len(block["text"]):
                cursor = {"start_block": n, "start_char": offset + len(text)}
                break
            if remaining == 0:
                next_index = next(
                    (i for i in indices if i > n and record["blocks"][i]["text"]), None
                )
                if next_index is not None:
                    cursor = {"start_block": next_index, "start_char": 0}
                break
        if not output:
            raise ValueError("cursor has no remaining text")
        return {
            "document_id": document_id,
            "blocks": output,
            "returned_chars": sum(len(o["text"]) for o in output),
            "is_truncated": cursor is not None,
            "next_cursor": cursor,
            "read_scope": [
                o["locator"]
                + f" chars {o['start_char']}..{o['start_char'] + len(o['text'])}"
                for o in output
            ],
            "content_status": record["content_status"],
            "warnings": record["warnings"],
        }

    def search_document(self, document_id, query, max_hits=10, context_chars=300):
        if (
            not query.strip()
            or not 1 <= max_hits <= 30
            or not 0 <= context_chars <= 1000
        ):
            raise ValueError(
                "nonempty query, max_hits 1..30, context_chars 0..1000 required"
            )
        record = self.document(document_id)
        hits = []
        for n, b in enumerate(record["blocks"]):
            for match in re.finditer(re.escape(query), b["text"], re.IGNORECASE):
                start = max(0, match.start() - context_chars)
                hits.append(
                    {
                        "block": n,
                        "locator": b["locator"],
                        "page": b["page"],
                        "section": b["section"],
                        "start_char": start,
                        "text": b["text"][start : match.end() + context_chars],
                    }
                )
                if len(hits) >= max_hits:
                    return {
                        "document_id": document_id,
                        "hits": hits,
                        "hit_limit_reached": True,
                    }
        return {"document_id": document_id, "hits": hits, "hit_limit_reached": False}

    def render_page(self, document_id, page, dpi=120):
        import fitz

        record = self.document(document_id)
        if record["kind"] != "pdf" or page < 1 or not 72 <= dpi <= 180:
            raise ValueError("PDF page>=1 and dpi 72..180 required")
        with fitz.open(
            stream=(self.root / document_id / "original.bin").read_bytes(),
            filetype="pdf",
        ) as pdf:
            if page > len(pdf):
                raise ValueError("page exceeds PDF page count")
            return pdf[page - 1].get_pixmap(dpi=dpi).tobytes("png")
