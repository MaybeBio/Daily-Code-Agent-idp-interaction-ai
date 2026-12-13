"""Turn public HTML or plain text into addressable evidence passages."""
import json
import re
import shutil
import subprocess
from datetime import datetime, timezone
from hashlib import sha256
from html.parser import HTMLParser
from urllib.parse import urlsplit
from urllib.request import Request, urlopen

MAX_BYTES = 4_000_000


class ArticleText(HTMLParser):
    blocks = frozenset({"h1", "h2", "h3", "h4", "h5", "p", "li", "pre", "dt", "dd", "tr"})
    ignored = frozenset({"script", "style", "noscript", "nav", "footer", "svg", "template"})

    def __init__(self):
        super().__init__()
        self.hidden = 0
        self.section = "Document"
        self.block = None
        self.buffer = []
        self.passages = []

    def handle_starttag(self, tag, attrs):
        if tag in self.ignored:
            self.hidden += 1
        if self.hidden:
            return
        if tag in self.blocks:
            self.flush()
            self.block = tag
        elif tag in {"br", "td", "th"}:
            self.buffer.append(" ")

    def handle_data(self, data):
        if not self.hidden and self.block:
            self.buffer.append(data)

    def handle_endtag(self, tag):
        if tag in self.ignored:
            self.hidden = max(self.hidden - 1, 0)
        if not self.hidden and tag == self.block:
            self.flush()

    def flush(self):
        text = " ".join("".join(self.buffer).split())
        if text and self.block:
            if self.block.startswith("h"):
                self.section = text
            elif len(text) >= 60:
                self.passages.append((self.section, text))
        self.buffer.clear()
        self.block = None


def read_passages(raw, media_type, encoding, *, pdf_pages=None):
    if media_type == "application/pdf" or raw.startswith(b"%PDF-"):
        pdf_to_text = shutil.which("pdftotext")
        if pdf_to_text is None:
            raise ValueError("Install Poppler pdftotext to collect PDF sources")
        first_page = 1
        command = [pdf_to_text]
        if pdf_pages:
            first_page, last_page = pdf_pages
            command.extend(["-f", str(first_page), "-l", str(last_page)])
        try:
            converted = subprocess.run([*command, "-", "-"], input=raw,
                                       capture_output=True, timeout=20, check=True)
        except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
            raise ValueError("Could not extract PDF text") from error
        return [(f"PDF page {page}", " ".join(part.split()))
                for page, text in enumerate(converted.stdout.decode("utf-8").split("\f"), first_page)
                for part in re.split(r"\n\s*\n", text) if len(part.strip()) >= 60]
    text = raw.decode(encoding, errors="replace")
    if media_type in {"text/html", "application/xhtml+xml"}:
        html = ArticleText()
        html.feed(text)
        html.close()
        html.flush()
        return html.passages
    if media_type in {"text/plain", "text/markdown"}:
        return [("Document", " ".join(part.split())) for part in re.split(r"\n\s*\n", text)
                if len(part.strip()) >= 60]
    raise ValueError(f"Unsupported source format: {media_type}. Use HTML, plain text, or PDF.")


def split_text(text, limit=1500):
    while len(text) > limit:
        split = text.rfind(" ", 0, limit)
        split = split if split > 0 else limit
        yield text[:split]
        text = text[split:].lstrip()
    yield text


def archived_entry(row, source):
    if row["catalog_url"] != source["url"]:
        raise ValueError("archive catalog URL differs from the requested source")
    selected = source.get("artifact", row.get("primary"))
    entry = next((item for item in row["files"] if item["path"] == selected), None)
    if entry is None:
        raise ValueError(f"missing archived file: {selected!r}")
    return entry


def archived_input(archive_dir, row, source):
    entry = archived_entry(row, source)
    path = (archive_dir / entry["path"]).resolve()
    if not path.is_relative_to(archive_dir):
        raise ValueError("archive file path leaves the archive directory")
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != entry["sha256"]:
        raise ValueError(f"archive file hash mismatch: {path}")
    return raw, entry["media_type"], entry["encoding"], entry["resolved_url"]


def remote_input(url):
    request = Request(url, headers={"User-Agent": "MD-Skill-Builder/1.0"})
    with urlopen(request, timeout=25) as response:
        raw = response.read(MAX_BYTES + 1)
        media = response.headers.get_content_type()
        encoding = response.headers.get_content_charset("utf-8")
        resolved = response.geturl()
    if len(raw) > MAX_BYTES:
        raise ValueError("Response exceeded the source size limit")
    return raw, media, encoding, resolved


def collect_sources(args, sources, write_json):
    archive_dir = args.archive_dir.resolve() if args.archive_dir else None
    archive = {}
    if archive_dir:
        manifest = json.loads((archive_dir / "manifest.json").read_text(encoding="utf-8"))
        archive = {row["id"]: row for row in manifest["sources"]}
    failed = []
    for key in dict.fromkeys(args.source):
        source = sources[key]
        if not source.get("distill"):
            raise ValueError(f"{key} is cataloged for reference, outside the starter distillation")
        url = source["url"]
        if urlsplit(url).scheme != "https":
            raise ValueError(f"Expected a public HTTPS source: {url}")
        try:
            if archive_dir:
                if key not in archive:
                    raise ValueError("source is not in the archive manifest")
                raw, media_type, encoding, resolved = archived_input(archive_dir, archive[key], source)
            else:
                raw, media_type, encoding, resolved = remote_input(url)
            passages = []
            pages = source.get("pdf_pages")
            if pages and (media_type != "application/pdf" or not 1 <= pages[0] <= pages[1]):
                raise ValueError("pdf_pages must select a forward page range in an archived PDF")
            for heading, text in read_passages(raw, media_type, encoding, pdf_pages=pages):
                for block in split_text(text):
                    index = len(passages) + 1
                    digest = sha256(f"{heading}\n{block}".encode()).hexdigest()[:16]
                    passages.append({"id": f"{key}-f{index:04}-{digest}", "source": key,
                                     "locator": f"{heading} ¶{index}", "text": block})
            if not passages:
                raise ValueError("No usable text blocks")
            write_json(args.out / f"{key}.json", {
                "source": key, "url": url, "resolved_url": resolved,
                "collected_at": datetime.now(timezone.utc).isoformat(),
                "sha256": sha256(raw).hexdigest(), "passages": passages,
            })
            print(f"{key}: {len(passages)} passages")
        except (OSError, ValueError) as error:
            failed.append(f"{key}: {error}")
    if failed:
        raise ValueError("Collection failures: " + "; ".join(failed))
