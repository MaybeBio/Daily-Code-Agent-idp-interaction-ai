#!/usr/bin/env python3
"""Deterministically unpack papers (PDF/TXT/MD/XML) and supplements (XLSX/CSV/TSV/DOCX/ZIP).

Creates a structured, page- and sheet-indexed text bundle so curation agents can
read every page/sheet without silent omission and verify provenance deterministically.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

SUPPORTED_EXTS = {".pdf", ".xlsx", ".csv", ".tsv", ".docx", ".txt", ".md", ".xml", ".nxml", ".json", ".jsonl"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def safe_doc_id(rel_path: str) -> str:
    slug = re.sub(r"[^A-Za-z0-9._-]+", "_", rel_path).strip("_")
    if len(slug) > 80:
        digest = hashlib.sha1(rel_path.encode("utf-8")).hexdigest()[:8]
        slug = f"{slug[:68]}_{digest}"
    return slug or "doc"


def safe_extract_zip(zip_path: Path, target_dir: Path) -> list[Path]:
    extracted: list[Path] = []
    target_root = target_dir.resolve()
    target_root.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(zip_path) as zf:
        for info in zf.infolist():
            if info.is_dir():
                continue
            dest = (target_root / info.filename).resolve()
            if not str(dest).startswith(str(target_root) + "/") and dest != target_root:
                continue  # skip zip-slip paths
            dest.parent.mkdir(parents=True, exist_ok=True)
            with zf.open(info) as src, dest.open("wb") as dst:
                shutil.copyfileobj(src, dst)
            extracted.append(dest)
    return extracted


def extract_pdf_pages(pdf_path: Path) -> tuple[list[str], str]:
    pdftotext = shutil.which("pdftotext")
    if pdftotext:
        proc = subprocess.run(
            [pdftotext, "-layout", str(pdf_path), "-"],
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=120,
        )
        if proc.returncode == 0:
            raw = proc.stdout
            pages = raw.split("\f")
            if pages and not pages[-1].strip():
                pages = pages[:-1]
            return pages, "pdftotext-layout"
    try:
        from pypdf import PdfReader  # type: ignore

        reader = PdfReader(str(pdf_path))
        return [(p.extract_text() or "") for p in reader.pages], "pypdf"
    except Exception:
        pass
    try:
        import fitz  # type: ignore

        doc = fitz.open(str(pdf_path))
        return [page.get_text("text") for page in doc], "pymupdf"
    except Exception:
        pass
    return [], "unavailable"


def _col_letters_to_index(ref: str) -> int:
    letters = "".join(ch for ch in ref if ch.isalpha()).upper()
    idx = 0
    for ch in letters:
        idx = idx * 26 + (ord(ch) - ord("A") + 1)
    return max(idx - 1, 0)


def extract_xlsx_sheets(xlsx_path: Path) -> tuple[dict[str, list[list[str]]], str]:
    try:
        import openpyxl  # type: ignore

        wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
        out: dict[str, list[list[str]]] = {}
        for name in wb.sheetnames:
            ws = wb[name]
            rows: list[list[str]] = []
            for row in ws.iter_rows(values_only=True):
                vals = ["" if v is None else str(v) for v in row]
                if any(v.strip() for v in vals):
                    rows.append(vals)
            out[name] = rows
        wb.close()
        return out, "openpyxl"
    except Exception:
        pass

    # Pure-stdlib XML fallback for standard .xlsx files
    out = {}
    with zipfile.ZipFile(xlsx_path) as zf:
        shared_strings: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root.iter():
                if si.tag.endswith("}si") or si.tag == "si":
                    text_parts = [t.text or "" for t in si.iter() if t.tag.endswith("}t") or t.tag == "t"]
                    shared_strings.append("".join(text_parts))
        wb_root = ET.fromstring(zf.read("xl/workbook.xml"))
        rels_map: dict[str, str] = {}
        if "xl/_rels/workbook.xml.rels" in zf.namelist():
            rels_root = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
            for rel in rels_root:
                rid = rel.attrib.get("Id", "")
                target = rel.attrib.get("Target", "")
                if rid and target:
                    rels_map[rid] = target.lstrip("/")
        for idx_sheet, sheet in enumerate(
            [e for e in wb_root.iter() if e.tag.endswith("}sheet") or e.tag == "sheet"], 1
        ):
            name = sheet.attrib.get("name", f"Sheet{idx_sheet}")
            rid = ""
            for k, v in sheet.attrib.items():
                if k.endswith("}id") or k == "r:id":
                    rid = v
                    break
            target = rels_map.get(rid, f"worksheets/sheet{idx_sheet}.xml")
            xml_path = target if target.startswith("xl/") else f"xl/{target}"
            if xml_path not in zf.namelist():
                continue
            sroot = ET.fromstring(zf.read(xml_path))
            rows: list[list[str]] = []
            for r_el in sroot.iter():
                if not (r_el.tag.endswith("}row") or r_el.tag == "row"):
                    continue
                row_dict: dict[int, str] = {}
                max_col = -1
                for c_el in r_el:
                    if not (c_el.tag.endswith("}c") or c_el.tag == "c"):
                        continue
                    col_i = _col_letters_to_index(c_el.attrib.get("r", "")) if c_el.attrib.get("r") else max_col + 1
                    ctype = c_el.attrib.get("t", "")
                    val = ""
                    if ctype == "inlineStr":
                        val = "".join(t.text or "" for t in c_el.iter() if t.tag.endswith("}t") or t.tag == "t")
                    else:
                        v_el = next((ch for ch in c_el if ch.tag.endswith("}v") or ch.tag == "v"), None)
                        if v_el is not None and v_el.text is not None:
                            if ctype == "s":
                                try:
                                    val = shared_strings[int(v_el.text)]
                                except Exception:
                                    val = v_el.text
                            else:
                                val = v_el.text
                    row_dict[col_i] = val
                    max_col = max(max_col, col_i)
                if max_col >= 0:
                    vals = [row_dict.get(i, "") for i in range(max_col + 1)]
                    if any(v.strip() for v in vals):
                        rows.append(vals)
            out[name] = rows
    return out, "stdlib-xml"


def extract_docx(docx_path: Path) -> tuple[list[str], list[list[list[str]]]]:
    paragraphs: list[str] = []
    tables: list[list[list[str]]] = []
    with zipfile.ZipFile(docx_path) as zf:
        if "word/document.xml" not in zf.namelist():
            return paragraphs, tables
        root = ET.fromstring(zf.read("word/document.xml"))
        body = next((e for e in root if e.tag.endswith("}body") or e.tag == "body"), root)
        for child in body:
            tag = child.tag.split("}")[-1]
            if tag == "p":
                txt = "".join(t.text or "" for t in child.iter() if t.tag.split("}")[-1] == "t").strip()
                if txt:
                    paragraphs.append(txt)
            elif tag == "tbl":
                tbl_rows: list[list[str]] = []
                for tr in child:
                    if tr.tag.split("}")[-1] != "tr":
                        continue
                    row_cells: list[str] = []
                    for tc in tr:
                        if tc.tag.split("}")[-1] != "tc":
                            continue
                        cell_txt = " ".join(
                            "".join(t.text or "" for t in p.iter() if t.tag.split("}")[-1] == "t").strip()
                            for p in tc
                            if p.tag.split("}")[-1] == "p"
                        ).strip()
                        row_cells.append(cell_txt)
                    if any(c for c in row_cells):
                        tbl_rows.append(row_cells)
                if tbl_rows:
                    tables.append(tbl_rows)
    return paragraphs, tables


def extract_xml_text(xml_path: Path) -> str:
    raw = xml_path.read_text(encoding="utf-8", errors="replace")
    try:
        root = ET.fromstring(raw)
        chunks = [t.strip() for t in root.itertext() if t and t.strip()]
        return "\n".join(chunks)
    except Exception:
        return raw


def discover_files(inputs: list[Path], unpack_zip_root: Path) -> list[tuple[Path, str]]:
    files: list[tuple[Path, str]] = []
    seen: set[Path] = set()

    def walk(p: Path, root: Path) -> None:
        p = p.resolve()
        if p in seen:
            return
        seen.add(p)
        if p.is_dir():
            for child in sorted(p.rglob("*")):
                if child.is_file():
                    walk(child, root)
            return
        ext = p.suffix.lower()
        if ext == ".zip":
            zdir = unpack_zip_root / safe_doc_id(p.name)
            for item in safe_extract_zip(p, zdir):
                walk(item, unpack_zip_root)
            return
        if ext in SUPPORTED_EXTS:
            try:
                rel = str(p.relative_to(root.resolve()))
            except ValueError:
                rel = p.name
            files.append((p, rel))

    for inp in inputs:
        root = inp if inp.is_dir() else inp.parent
        walk(inp, root)
    return files


def write_tsv_rows(path: Path, rows: list[list[str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        for r in rows:
            w.writerow([c.replace("\r", " ").replace("\n", " ") for c in r])


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Unpack academic papers and supplements into an indexed curation bundle.")
    parser.add_argument("--input", required=True, nargs="+", type=Path, help="Input file(s) or directory(ies).")
    parser.add_argument("--out-dir", required=True, type=Path, help="Output bundle directory.")
    args = parser.parse_args(argv)

    out_dir = args.out_dir.resolve()
    pages_root = out_dir / "pages"
    tables_root = out_dir / "tables"
    zips_root = out_dir / "unpacked_zips"
    out_dir.mkdir(parents=True, exist_ok=True)

    discovered = discover_files(args.input, zips_root)
    if not discovered:
        raise SystemExit("No supported paper or supplementary files found in --input.")

    documents: list[dict] = []
    table_manifest_rows: list[dict[str, object]] = []

    for fpath, rel_name in discovered:
        ext = fpath.suffix.lower()
        doc_id = safe_doc_id(rel_name)
        doc_dir = pages_root / doc_id
        doc_dir.mkdir(parents=True, exist_ok=True)
        entry: dict = {
            "doc_id": doc_id,
            "source_file": fpath.name,
            "relative_path": rel_name,
            "absolute_path": str(fpath),
            "extension": ext,
            "bytes": fpath.stat().st_size,
            "sha256": sha256_file(fpath),
            "locators": {},
            "warnings": [],
        }

        if ext == ".pdf":
            pages, engine = extract_pdf_pages(fpath)
            entry["extractor"] = engine
            entry["page_count"] = len(pages)
            nonempty = 0
            for idx, text in enumerate(pages, 1):
                if text.strip():
                    nonempty += 1
                pfile = doc_dir / f"page_{idx:03d}.txt"
                pfile.write_text(text, encoding="utf-8")
                entry["locators"][f"p.{idx}"] = str(pfile.relative_to(out_dir))
            if not pages or nonempty == 0:
                entry["warnings"].append("SCANNED_PDF_TEXT_UNAVAILABLE")

        elif ext == ".xlsx":
            sheets, engine = extract_xlsx_sheets(fpath)
            entry["extractor"] = engine
            entry["sheet_count"] = len(sheets)
            for sname, rows in sheets.items():
                sid = safe_doc_id(sname)
                tfile = tables_root / doc_id / f"{sid}.tsv"
                write_tsv_rows(tfile, rows)
                entry["locators"][sname] = str(tfile.relative_to(out_dir))
                headers = rows[0][:25] if rows else []
                table_manifest_rows.append(
                    {
                        "doc_id": doc_id,
                        "source_file": fpath.name,
                        "locator": sname,
                        "rows": max(len(rows) - 1, 0),
                        "cols": len(headers),
                        "headers_preview": " | ".join(h.strip() for h in headers if h.strip())[:300],
                        "extracted_tsv": str(tfile.relative_to(out_dir)),
                    }
                )

        elif ext in {".csv", ".tsv"}:
            delim = "\t" if ext == ".tsv" else ","
            with fpath.open("r", encoding="utf-8", errors="replace", newline="") as f:
                rows = [list(r) for r in csv.reader(f, delimiter=delim) if any(c.strip() for c in r)]
            tfile = tables_root / doc_id / "table.tsv"
            write_tsv_rows(tfile, rows)
            entry["extractor"] = "csv"
            entry["locators"]["table"] = str(tfile.relative_to(out_dir))
            headers = rows[0][:25] if rows else []
            table_manifest_rows.append(
                {
                    "doc_id": doc_id,
                    "source_file": fpath.name,
                    "locator": "table",
                    "rows": max(len(rows) - 1, 0),
                    "cols": len(headers),
                    "headers_preview": " | ".join(h.strip() for h in headers if h.strip())[:300],
                    "extracted_tsv": str(tfile.relative_to(out_dir)),
                }
            )

        elif ext == ".docx":
            paragraphs, tables = extract_docx(fpath)
            entry["extractor"] = "stdlib-docx"
            pfile = doc_dir / "body.txt"
            pfile.write_text("\n\n".join(paragraphs), encoding="utf-8")
            entry["locators"]["body"] = str(pfile.relative_to(out_dir))
            entry["table_count"] = len(tables)
            for idx, tbl in enumerate(tables, 1):
                tname = f"Table{idx}"
                tfile = tables_root / doc_id / f"{tname}.tsv"
                write_tsv_rows(tfile, tbl)
                entry["locators"][tname] = str(tfile.relative_to(out_dir))
                headers = tbl[0][:25] if tbl else []
                table_manifest_rows.append(
                    {
                        "doc_id": doc_id,
                        "source_file": fpath.name,
                        "locator": tname,
                        "rows": max(len(tbl) - 1, 0),
                        "cols": len(headers),
                        "headers_preview": " | ".join(h.strip() for h in headers if h.strip())[:300],
                        "extracted_tsv": str(tfile.relative_to(out_dir)),
                    }
                )

        else:
            txt = extract_xml_text(fpath) if ext in {".xml", ".nxml"} else fpath.read_text(encoding="utf-8", errors="replace")
            pfile = doc_dir / "fulltext.txt"
            pfile.write_text(txt, encoding="utf-8")
            entry["extractor"] = "xml-text" if ext in {".xml", ".nxml"} else "plain-text"
            entry["locators"]["fulltext"] = str(pfile.relative_to(out_dir))

        documents.append(entry)

    index_path = out_dir / "bundle_index.json"
    index_path.write_text(
        json.dumps(
            {
                "document_count": len(documents),
                "table_count": len(table_manifest_rows),
                "documents": documents,
            },
            indent=2,
            ensure_ascii=False,
        )
        + "\n",
        encoding="utf-8",
    )

    manifest_path = out_dir / "tables_manifest.tsv"
    fieldnames = ["doc_id", "source_file", "locator", "rows", "cols", "headers_preview", "extracted_tsv"]
    with manifest_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        for row in table_manifest_rows:
            w.writerow(row)

    print(
        json.dumps(
            {
                "ok": True,
                "bundle_dir": str(out_dir),
                "documents": len(documents),
                "tables": len(table_manifest_rows),
                "index": str(index_path),
                "tables_manifest": str(manifest_path),
            },
            ensure_ascii=False,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
