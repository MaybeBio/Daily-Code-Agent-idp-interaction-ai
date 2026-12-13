"""Keep local copies of the originals in the MD source catalog."""

import base64
import json
import ssl
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from hashlib import sha256
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlsplit
from urllib.request import Request, urlopen

PDFS = {
    "foundations": "https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729",
    "sampling": "https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595",
    "binding-benchmark": "https://livecomsjournal.org/index.php/livecoms/article/download/v4i1e1497/1399/5059",
}
EXTRAS = {
    "alchemical": {"paper-v1.pdf": "https://arxiv.org/pdf/2008.03067"},
    "alchemlyb": {"analysis-tutorial.html": "https://alchemlyb.readthedocs.io/en/latest/tutorial.html"},
    "biobb-cp2k": {
        "QMMM-Tutorial-Handbook.pdf": "https://raw.githubusercontent.com/bioexcel/gromacs-2022-cp2k-tutorial/master/QMMM-Tutorial-Handbook.pdf",
    },
    "bioskills": {
        "skill-writing-reference.md": "https://raw.githubusercontent.com/GPTomics/bioSkills/main/skill_writing_reference.md",
        "multiple-alignment-SKILL.md": "https://raw.githubusercontent.com/GPTomics/bioSkills/main/alignment/multiple-alignment/SKILL.md",
    },
    "lammps-tutorials": {
        "lennard-jones-fluid.html": "https://lammpstutorials.github.io/sphinx/build/html/tutorial1/lennard-jones-fluid.html",
    },
    "livecoms": {
        "best-practices.html": "https://livecomsjournal.org/index.php/livecoms/catalog/category/bestpractices",
    },
    "making-it-rain": {
        "MD_Small_Molecules.ipynb": "https://raw.githubusercontent.com/pablo-arantes/making-it-rain/main/MD_Small_Molecules.ipynb",
    },
    "mda-guide": {"user-guide.html": "https://userguide.mdanalysis.org/stable/"},
    "mdcrow-paper": {"paper.pdf": "https://arxiv.org/pdf/2502.09565v1"},
    "molssi": {"mm-tools-course.html": "https://education.molssi.org/mm-tools/"},
    "openmm-cookbook": {
        "simulation-parameters.ipynb": "https://raw.githubusercontent.com/openmm/openmm-cookbook/main/notebooks/tutorials/simulation_parameters.ipynb",
        "simulation-parameters.html": "https://openmm.github.io/openmm-cookbook/dev/notebooks/tutorials/simulation_parameters.html",
        "project-README.md": "https://raw.githubusercontent.com/openmm/openmm-cookbook/main/README.md",
    },
    "plumed-masterclass": {
        "statistical-errors.html": "https://www.plumed.org/doc-v2.9/user-doc/html/masterclass-21-2.html",
        "umbrella-sampling.html": "https://www.plumed.org/doc-v2.9/user-doc/html/masterclass-21-3.html",
    },
    "teachopencadd": {
        "project-README.md": "https://raw.githubusercontent.com/volkamerlab/teachopencadd/master/README.md",
    },
    "york": {
        "fe-toolkit-paper.pdf": "https://theory.rutgers.edu/resources/pdfs/giese-et-al-2025-fe-toolkit.pdf",
    },
}
MAX_BYTES = 25_000_000


def fetch(url, accept=None, context=None):
    headers = {"User-Agent": "MD-Skill-Builder/1.0"}
    if accept:
        headers["Accept"] = accept
    request = Request(url, headers=headers)
    for attempt in range(2):
        try:
            with urlopen(request, timeout=22, context=context) as response:
                raw = response.read(MAX_BYTES + 1)
                media = response.headers.get_content_type()
                encoding = response.headers.get_content_charset("utf-8")
                resolved = response.geturl()
            break
        except HTTPError as error:
            if error.code not in {408, 429, 500, 502, 503, 504} or attempt:
                raise
        except OSError:
            if attempt:
                raise
    if not raw or len(raw) > MAX_BYTES:
        raise ValueError("empty response or source exceeded the maximum file size")
    return raw, media, encoding, resolved


def media_for(name, raw, reported):
    suffix = Path(name).suffix
    if suffix == ".pdf":
        if not raw.startswith(b"%PDF-"):
            raise ValueError("the response is not a PDF")
        return "application/pdf"
    if suffix == ".ipynb":
        notebook = json.loads(raw)
        if not isinstance(notebook.get("cells"), list) or "nbformat" not in notebook:
            raise ValueError("the response is not a Jupyter notebook")
        return "application/x-ipynb+json"
    if suffix == ".html":
        head = raw[:24000].lower()
        if b"<html" not in head and b"<!doctype html" not in head:
            raise ValueError("the response is not an HTML document")
        if any(bad_title in head for bad_title in (
            b"<title>just a moment", b"<title>request blocked", b"<title>checking your browser",
            b"<title>access denied", b"<title>captcha", b"<title>i am not a robot",
        )):
            raise ValueError("the response is an access challenge")
        if b"recaptcha" in head and len(raw) < 15000:
            raise ValueError("the response is an access challenge")
        return "text/html"
    if reported == "text/html" or raw.lstrip().lower().startswith((b"<html", b"<!doctype html")):
        raise ValueError("received HTML instead of the requested source file")
    return "text/markdown" if suffix == ".md" else "text/plain"


def store_file(out, key, name, url, raw, media, encoding, resolved):
    media = media_for(name, raw, media)
    file = out / key / name
    file.parent.mkdir(parents=True, exist_ok=True)
    temporary = file.with_suffix(file.suffix + ".part")
    temporary.write_bytes(raw)
    temporary.replace(file)
    return {
        "path": file.relative_to(out).as_posix(), "request_url": url,
        "resolved_url": resolved, "media_type": media, "encoding": encoding,
        "bytes": len(raw), "sha256": sha256(raw).hexdigest(),
        "downloaded_at": datetime.now(timezone.utc).isoformat(),
    }


def download_file(out, key, name, url, context):
    return store_file(out, key, name, url, *fetch(url, context=context))


def primary_targets(source):
    key, url = source["id"], source["url"]
    host = urlsplit(url).hostname
    parts = urlsplit(url).path.strip("/").split("/")
    if key in PDFS:
        return [("paper.pdf", PDFS[key]), ("source.html", url)]
    if key == "teachopencadd":
        notebook_url = ("https://raw.githubusercontent.com/volkamerlab/teachopencadd/"
                        "master/teachopencadd/talktorials/T019_md_simulation/talktorial.ipynb")
        return [("talktorial.ipynb", notebook_url), ("source.html", url)]
    if host == "github.com" and len(parts) >= 5 and parts[2] == "blob":
        raw_url = "https://raw.githubusercontent.com/" + "/".join((*parts[:2], *parts[3:]))
        return [(parts[-1], raw_url), ("source.html", url)]
    if host == "github.com" and len(parts) == 2:
        base = f"https://raw.githubusercontent.com/{'/'.join(parts)}/HEAD"
        return [(f"README.{ext}", f"{base}/README.{ext}") for ext in ("md", "rst")] + [
            ("@readme", "https://api.github.com/repos/" + "/".join(parts) + "/readme"),
            ("source.html", url),
        ]
    if urlsplit(url).path.lower().endswith(".pdf") or (host == "arxiv.org" and urlsplit(url).path.startswith("/pdf/")):
        return [("paper.pdf", url)]
    if key == "transport":
        return [("paper.pdf", url)]
    if urlsplit(url).scheme == "http":
        return [("source.html", "https:" + url.removeprefix("http:")), ("source.html", url)]
    return [("source.html", url)]


def archive_source(out, source, context):
    key = source["id"]
    row = {
        "id": key, "title": source["title"], "role": source["role"],
        "catalog_url": source["url"], "distill": source.get("distill", False), "files": [],
    }
    errors = []
    for name, url in primary_targets(source):
        try:
            if name == "@readme":
                raw, _, _, resolved = fetch(url, "application/vnd.github+json", context)
                readme = json.loads(raw)
                body = base64.b64decode(readme["content"], validate=False)
                name = Path(readme["name"]).name
                file = store_file(out, key, name, url, body, "text/plain", "utf-8",
                                  readme.get("download_url") or resolved)
            else:
                file = download_file(out, key, name, url, context)
            row["primary"] = file["path"]
            row["files"].append(file)
            break
        except (OSError, ValueError, KeyError) as error:
            errors.append({"url": url, "error": str(error)})
    if not row["files"]:
        row["primary_errors"] = errors
        return row
    for name, url in EXTRAS.get(key, {}).items():
        try:
            row["files"].append(download_file(out, key, name, url, context))
        except (OSError, ValueError) as error:
            row.setdefault("supplement_errors", []).append({"url": url, "error": str(error)})
    return row


def archive_index(rows):
    downloaded = sum(bool(row.get("primary")) for row in rows)
    files = sum(len(row["files"]) for row in rows)
    lines = [
        "# MD 来源原件", "", f"已归档 {downloaded}/{len(rows)} 项来源，共 {files} 份文件。",
        "", "| 来源 | 本地文件 | 出处 |", "| --- | --- | --- |",
    ]
    for row in rows:
        links = "、".join(f"[{Path(item['path']).name}](<{item['path']}>)" for item in row["files"])
        lines.append(f"| {row['title']} | {links or '下载待完成'} | [原始出处]({row['catalog_url']}) |")
    lines.extend([
        "", "论文优先保存全文 PDF。手册与课程保存原始网页。项目来源保存 README、",
        "对应页面或代表性 Notebook。逐文件下载地址、时间和 SHA-256 见 [manifest.json](manifest.json)。", "",
    ])
    return "\n".join(lines)


def has_original(out, row, source):
    if row.get("catalog_url") != source["url"] or not row.get("primary"):
        return False
    try:
        for item in row["files"]:
            data = (out / item["path"]).read_bytes()
            if sha256(data).hexdigest() != item["sha256"]:
                return False
        return True
    except OSError:
        return False


def archive_sources(args, sources, write_json, write_text):
    keys = list(dict.fromkeys(args.source or sources))
    archive_path = args.out / "manifest.json"
    saved = {}
    if archive_path.is_file():
        existing = json.loads(archive_path.read_text(encoding="utf-8"))
        saved = {row["id"]: row for row in existing["sources"]}
    archive_order = dict.fromkeys((*sources, *saved))
    verified = {key for key in keys if has_original(args.out, saved.get(key, {}), sources[key])}
    pending = keys if args.source else [key for key in keys if key not in verified]
    context = ssl.create_default_context()
    if args.ca_intermediate:
        context.load_verify_locations(cafile=args.ca_intermediate)
    failed = []
    with ThreadPoolExecutor(max_workers=6) as executor:
        jobs = [executor.submit(archive_source, args.out, sources[key], context) for key in pending]
        for job in jobs:
            row = job.result()
            key = row["id"]
            if not row.get("primary"):
                failed.append(key)
                if key in verified:
                    print(f"{key}: refresh failed, retaining verified copy", flush=True)
                    continue
            saved[key] = row
            write_json(archive_path, {"sources": [saved[key] for key in archive_order if key in saved]})
            print(f"{row['id']}: {len(row['files'])} file(s)"
                  + ("" if row.get("primary") else ", missing primary"), flush=True)
    write_text(args.out / "INDEX.md", archive_index([saved[key] for key in archive_order if key in saved]))
    if not pending:
        print(f"Verified local copies for all {len(verified)} catalog entries")
    if failed:
        raise ValueError("Could not download primary files: " + ", ".join(failed))
