#!/usr/bin/env python3
"""Verify bibliographic references against PubMed, CrossRef, and OpenAlex.

Supports Markdown/text reports, PDFs (via pdftotext), TSV/CSV tables (such as
literature_evidence.tsv), and structured JSON/JSONL reference lists. Emits
citation_metadata_audit.tsv and citation_audit_summary.json with per-backend
circuit breakers so network failures never stall the run.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
import ssl
import subprocess
import time
import urllib.error
import urllib.parse
import urllib.request
from difflib import SequenceMatcher
from pathlib import Path

DOI_RE = re.compile(r"\b(10\.\d{4,9}/[-._;()/:A-Za-z0-9]+)\b")
PMID_RE = re.compile(r"\bPMID[:\s#-]*(\d{5,9})\b", re.IGNORECASE)
PMCID_RE = re.compile(r"\b(PMC\d{5,9})\b", re.IGNORECASE)
YEAR_RE = re.compile(r"\b(19[5-9]\d|20[0-3]\d)\b")
USER_AGENT = "PhaSeAgent-CitationVerifier/1.0 (mailto:research@phaseagent.local)"


def _build_ssl_context() -> ssl.SSLContext:
    for candidate in (
        os.environ.get("SSL_CERT_FILE", ""),
        "/etc/ssl/certs/ca-certificates.crt",
        "/etc/pki/tls/certs/ca-bundle.crt",
    ):
        if candidate and Path(candidate).is_file():
            return ssl.create_default_context(cafile=candidate)
    try:
        import certifi  # type: ignore

        return ssl.create_default_context(cafile=certifi.where())
    except Exception:
        return ssl.create_default_context()


_SSL_CTX = _build_ssl_context()


def clean_doi(raw: str) -> str:
    return (raw or "").strip().rstrip(".,;)]}>\"'")


def norm_text(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", " ", (text or "").lower()).strip()


def title_similarity(a: str, b: str) -> float:
    na, nb = norm_text(a), norm_text(b)
    if not na or not nb:
        return 0.0
    if na == nb or na in nb or nb in na:
        return 1.0
    ta, tb = set(na.split()), set(nb.split())
    jacc = len(ta & tb) / max(len(ta | tb), 1)
    seq = SequenceMatcher(None, na, nb).ratio()
    return round(max(jacc, seq), 3)


def first_author_surname(author_str: str) -> str:
    s = (author_str or "").strip()
    if not s:
        return ""
    first = re.split(r"[,;&]|\band\b|\bet al\.?", s, maxsplit=1, flags=re.IGNORECASE)[0].strip()
    parts = [p for p in re.split(r"\s+", first) if p]
    if not parts:
        return ""
    if "," in s.split(";")[0]:
        return norm_text(parts[0])
    return norm_text(parts[-1])


class CircuitBreaker:
    def __init__(self, limit: int = 3) -> None:
        self.limit = limit
        self.failures: dict[str, int] = {}

    def is_open(self, name: str) -> bool:
        return self.failures.get(name, 0) >= self.limit

    def record_ok(self, name: str) -> None:
        self.failures[name] = 0

    def record_fail(self, name: str) -> None:
        self.failures[name] = self.failures.get(name, 0) + 1


def http_get_json(url: str, timeout: float = 15.0) -> tuple[dict | None, str | None]:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=timeout, context=_SSL_CTX) as resp:
            body = resp.read().decode("utf-8", errors="replace")
            return json.loads(body), None
    except urllib.error.HTTPError as exc:
        if exc.code == 404:
            return None, "404"
        return None, f"HTTP_{exc.code}"
    except Exception as exc:
        return None, f"NET_{type(exc).__name__}"


def lookup_pubmed(pmid: str, cb: CircuitBreaker, timeout: float) -> tuple[dict | None, str | None]:
    if cb.is_open("pubmed"):
        return None, "CIRCUIT_OPEN"
    params = {"db": "pubmed", "id": pmid, "retmode": "json"}
    api_key = os.environ.get("NCBI_API_KEY", "").strip()
    if api_key:
        params["api_key"] = api_key
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode(params)
    data, err = http_get_json(url, timeout=timeout)
    if err:
        if err != "404":
            cb.record_fail("pubmed")
        return None, err
    cb.record_ok("pubmed")
    rec = (data or {}).get("result", {}).get(str(pmid))
    if not isinstance(rec, dict) or rec.get("error"):
        return None, "404"
    authors = [a.get("name", "") for a in rec.get("authors", []) if isinstance(a, dict) and a.get("name")]
    doi = ""
    pmcid = ""
    for aid in rec.get("articleids", []):
        if not isinstance(aid, dict):
            continue
        if aid.get("idtype") == "doi" and not doi:
            doi = clean_doi(str(aid.get("value", "")))
        elif aid.get("idtype") == "pmc" and not pmcid:
            pmcid = str(aid.get("value", "")).strip()
    ym = YEAR_RE.search(str(rec.get("pubdate", "")))
    return (
        {
            "source": "pubmed",
            "doi": doi,
            "pmid": str(pmid),
            "pmcid": pmcid,
            "title": str(rec.get("title", "")).rstrip(". "),
            "year": ym.group(1) if ym else "",
            "first_author": authors[0] if authors else "",
            "venue": str(rec.get("source", "")),
            "oa_url": f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/" if pmcid else f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
        },
        None,
    )


def lookup_crossref_doi(doi: str, cb: CircuitBreaker, timeout: float) -> tuple[dict | None, str | None]:
    if cb.is_open("crossref"):
        return None, "CIRCUIT_OPEN"
    url = f"https://api.crossref.org/works/{urllib.parse.quote(doi, safe='')}"
    data, err = http_get_json(url, timeout=timeout)
    if err:
        if err != "404":
            cb.record_fail("crossref")
        return None, err
    cb.record_ok("crossref")
    msg = (data or {}).get("message") or {}
    return _parse_crossref_item(msg), None


def search_crossref(query: str, cb: CircuitBreaker, timeout: float) -> tuple[dict | None, str | None]:
    if cb.is_open("crossref"):
        return None, "CIRCUIT_OPEN"
    params = {"query.bibliographic": query[:300], "rows": "3"}
    url = "https://api.crossref.org/works?" + urllib.parse.urlencode(params)
    data, err = http_get_json(url, timeout=timeout)
    if err:
        if err != "404":
            cb.record_fail("crossref")
        return None, err
    cb.record_ok("crossref")
    items = ((data or {}).get("message") or {}).get("items") or []
    if not items:
        return None, "404"
    best = max((_parse_crossref_item(it) for it in items), key=lambda x: title_similarity(query, x["title"]))
    return best, None


def _parse_crossref_item(msg: dict) -> dict:
    titles = msg.get("title") or []
    title = str(titles[0]) if titles else ""
    authors = msg.get("author") or []
    fa = ""
    if authors and isinstance(authors[0], dict):
        fa = f"{authors[0].get('family', '')} {authors[0].get('given', '')}".strip()
    year = ""
    for k in ("published-print", "published-online", "issued", "created"):
        parts = ((msg.get(k) or {}).get("date-parts") or [[]])[0]
        if parts:
            year = str(parts[0])
            break
    venues = msg.get("container-title") or []
    return {
        "source": "crossref",
        "doi": clean_doi(str(msg.get("DOI", ""))),
        "pmid": "",
        "pmcid": "",
        "title": title.strip(),
        "year": year,
        "first_author": fa,
        "venue": str(venues[0]) if venues else "",
        "oa_url": str(msg.get("URL", "")),
    }


def lookup_openalex(doi: str, query: str, cb: CircuitBreaker, timeout: float) -> tuple[dict | None, str | None]:
    if cb.is_open("openalex"):
        return None, "CIRCUIT_OPEN"
    api_key = os.environ.get("OPENALEX_API_KEY", "").strip()
    params: dict[str, str] = {}
    if api_key:
        params["api_key"] = api_key
    if doi:
        base = f"https://api.openalex.org/works/https://doi.org/{urllib.parse.quote(doi, safe='/')}"
        url = base + ("?" + urllib.parse.urlencode(params) if params else "")
        data, err = http_get_json(url, timeout=timeout)
        if err:
            if err != "404":
                cb.record_fail("openalex")
            return None, err
        cb.record_ok("openalex")
        return _parse_openalex_item(data or {}), None
    params["search"] = query[:250]
    params["per-page"] = "3"
    url = "https://api.openalex.org/works?" + urllib.parse.urlencode(params)
    data, err = http_get_json(url, timeout=timeout)
    if err:
        if err != "404":
            cb.record_fail("openalex")
        return None, err
    cb.record_ok("openalex")
    results = (data or {}).get("results") or []
    if not results:
        return None, "404"
    best = max((_parse_openalex_item(it) for it in results), key=lambda x: title_similarity(query, x["title"]))
    return best, None


def _parse_openalex_item(item: dict) -> dict:
    ids = item.get("ids") or {}
    doi = clean_doi(str(ids.get("doi") or item.get("doi") or "").replace("https://doi.org/", ""))
    pmid = re.sub(r"\D+", "", str(ids.get("pmid") or ""))
    pmcid = str(ids.get("pmcid") or "").replace("https://www.ncbi.nlm.nih.gov/pmc/articles/", "").strip("/")
    auths = item.get("authorships") or []
    fa = ""
    if auths and isinstance(auths[0], dict):
        fa = str(((auths[0].get("author") or {}).get("display_name")) or "")
    oa = item.get("open_access") or {}
    venue = str((((item.get("primary_location") or {}).get("source") or {}).get("display_name")) or "")
    return {
        "source": "openalex",
        "doi": doi,
        "pmid": pmid,
        "pmcid": pmcid,
        "title": str(item.get("title") or "").strip(),
        "year": str(item.get("publication_year") or ""),
        "first_author": fa,
        "venue": venue,
        "oa_url": str(oa.get("oa_url") or ""),
    }


QUOTED_TITLE_RE = re.compile(r'["“]([^"”]{15,220})["”]')
INLINE_AUTHOR_RE = re.compile(r"\(([A-Z][A-Za-z\-]+)(?:\s+(?:et\s+al\.?|&\s+[A-Z][A-Za-z\-]+))?,\s*(?:19|20)\d{2}")
REF_AUTHOR_RE = re.compile(r"^(?:[-*]\s*)?(?:\[\d+\]|\d+\.)\s*([A-Z][A-Za-z\-]+)\s+[A-Z]{1,3}\b")
REF_HEADING_RE = re.compile(r"^#+\s*(?:references|bibliography|参考文献)\b", re.IGNORECASE)


def _extract_hints(line: str) -> tuple[str, str]:
    title_hint = ""
    qm = QUOTED_TITLE_RE.search(line)
    if qm:
        title_hint = qm.group(1).strip()
    author_hint = ""
    am = INLINE_AUTHOR_RE.search(line) or REF_AUTHOR_RE.search(line)
    if am:
        author_hint = am.group(1).strip()
    return title_hint, author_hint


def extract_references_from_text(text: str) -> list[dict]:
    refs: list[dict] = []
    by_key: dict[str, dict] = {}
    idx = 0
    in_ref_section = False

    for line in text.splitlines():
        s = line.strip()
        if not s:
            continue
        if REF_HEADING_RE.match(s):
            in_ref_section = True
            continue
        if s.startswith("#") and not REF_HEADING_RE.match(s):
            in_ref_section = False
            continue

        dois = [clean_doi(m.group(1)) for m in DOI_RE.finditer(s)]
        pmids = [m.group(1) for m in PMID_RE.finditer(s)]
        pmcids = [m.group(1).upper() for m in PMCID_RE.finditer(s)]
        title_hint, author_hint = _extract_hints(s)
        is_ref_line = in_ref_section or bool(re.match(r"^(?:[-*]\s*)?\[\d+\]", s))

        # Parse bibliography title after "(YYYY) " if inside references section
        if is_ref_line and not title_hint:
            tm = re.search(r"\((?:19|20)\d{2}\)\s+([^.]{15,240})\.", s)
            if tm:
                title_hint = tm.group(1).strip()

        def upsert(key: str, doi_val: str, pmid_val: str, pmcid_val: str) -> None:
            nonlocal idx
            if key in by_key:
                rec = by_key[key]
                if not rec["title"] and title_hint:
                    rec["title"] = title_hint
                if not rec["author"] and author_hint:
                    rec["author"] = author_hint
                if not rec["claim_text"] and not is_ref_line:
                    rec["claim_text"] = s[:320]
                if not rec["pmcid"] and pmcid_val:
                    rec["pmcid"] = pmcid_val
                return
            idx += 1
            rec = {
                "ref_id": f"ref-{idx:03d}",
                "raw_citation": s[:320],
                "doi": doi_val,
                "pmid": pmid_val,
                "pmcid": pmcid_val,
                "title": title_hint,
                "author": author_hint,
                "year": (YEAR_RE.search(s).group(1) if YEAR_RE.search(s) else ""),
                "claim_text": "" if is_ref_line else s[:320],
            }
            by_key[key] = rec
            refs.append(rec)

        if dois or pmids:
            for d in dois:
                upsert(
                    f"doi:{d.lower()}",
                    d,
                    pmids[0] if len(dois) == 1 and len(pmids) == 1 else "",
                    pmcids[0] if len(dois) == 1 and pmcids else "",
                )
            for p in pmids:
                if not any(r.get("pmid") == p for r in refs):
                    upsert(f"pmid:{p}", "", p, pmcids[0] if len(pmids) == 1 and pmcids else "")
                else:
                    existing = next(r for r in refs if r.get("pmid") == p)
                    if not existing["title"] and title_hint:
                        existing["title"] = title_hint
                    if not existing["author"] and author_hint:
                        existing["author"] = author_hint
            continue

        # Standalone numbered bibliography lines without DOI/PMID
        if is_ref_line and YEAR_RE.search(s) and len(s) >= 35:
            upsert(f"raw:{norm_text(s)[:80]}", "", "", "")
    return refs


def load_input_references(path: Path) -> list[dict]:
    ext = path.suffix.lower()
    if ext == ".jsonl":
        items = [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
        return [_normalize_ref_dict(it, i) for i, it in enumerate(items, 1)]
    if ext == ".json":
        obj = json.loads(path.read_text(encoding="utf-8"))
        items = obj if isinstance(obj, list) else obj.get("references") or obj.get("items") or []
        return [_normalize_ref_dict(it, i) for i, it in enumerate(items, 1)]
    if ext in {".tsv", ".csv"}:
        delim = "\t" if ext == ".tsv" else ","
        with path.open("r", encoding="utf-8", errors="replace", newline="") as f:
            rows = list(csv.DictReader(f, delimiter=delim))
        refs: list[dict] = []
        seen: set[str] = set()
        for i, r in enumerate(rows, 1):
            norm = _normalize_ref_dict(r, i)
            if not (norm["doi"] or norm["pmid"] or norm["title"] or norm["raw_citation"]):
                continue
            dedup_key = norm["doi"].lower() or norm["pmid"] or norm_text(norm["title"] or norm["raw_citation"])[:80]
            if dedup_key in seen:
                continue
            seen.add(dedup_key)
            refs.append(norm)
        return refs
    if ext == ".pdf":
        pdftotext = shutil.which("pdftotext")
        if not pdftotext:
            raise SystemExit("pdftotext not found; cannot extract references from PDF.")
        proc = subprocess.run([pdftotext, str(path), "-"], capture_output=True, text=True, errors="replace", timeout=120)
        return extract_references_from_text(proc.stdout)
    return extract_references_from_text(path.read_text(encoding="utf-8", errors="replace"))


def _normalize_ref_dict(r: dict, idx: int) -> dict:
    raw_pmid = str(r.get("pmid") or r.get("PMID") or "").strip()
    if raw_pmid.upper() in {"NA", "NAN", "NONE"}:
        raw_pmid = ""
    raw_pmid = re.sub(r"\.0$", "", raw_pmid)
    m_pm = re.search(r"\b(\d{5,9})\b", raw_pmid)
    pmid = m_pm.group(1) if m_pm else ""

    raw_doi = str(r.get("doi") or r.get("DOI") or "").strip()
    if raw_doi.upper() in {"NA", "NAN", "NONE"}:
        raw_doi = ""
    m_doi = DOI_RE.search(raw_doi)
    doi = clean_doi(m_doi.group(1)) if m_doi else ""

    title = str(r.get("title") or r.get("Title") or "").strip()
    if title.upper() in {"NA", "NAN", "NONE"}:
        title = ""
    raw_cit = str(r.get("raw_citation") or r.get("citation") or r.get("reference") or "").strip()
    if not doi and raw_cit:
        md = DOI_RE.search(raw_cit)
        if md:
            doi = clean_doi(md.group(1))
    if not pmid and raw_cit:
        mp = PMID_RE.search(raw_cit)
        if mp:
            pmid = mp.group(1)
    claim = str(r.get("claim_text") or r.get("claim") or r.get("observation") or "").strip()
    if claim.upper() in {"NA", "NAN", "NONE"}:
        claim = ""
    return {
        "ref_id": str(r.get("ref_id") or r.get("id") or f"ref-{idx:03d}"),
        "raw_citation": raw_cit or title or f"PMID:{pmid}" if pmid else (f"DOI:{doi}" if doi else ""),
        "doi": doi,
        "pmid": pmid,
        "pmcid": str(r.get("pmcid") or "").strip(),
        "title": title,
        "author": str(r.get("author") or r.get("first_author") or "").strip(),
        "year": str(r.get("year") or "").strip(),
        "claim_text": claim,
    }


def evaluate_match(ref: dict, hit: dict | None, api_errors: list[str]) -> tuple[str, float, list[str]]:
    if hit is None:
        if api_errors and all(e != "404" for e in api_errors):
            return "API_UNAVAILABLE", 0.0, api_errors
        return "NOT_FOUND", 0.0, ["not_found_in_checked_sources"]

    discrepancies: list[str] = []
    cmp_title = ref["title"] or ref["raw_citation"]
    sim = title_similarity(cmp_title, hit["title"]) if (cmp_title and hit["title"]) else 0.0

    # Check ID match vs metadata consistency
    if ref["doi"] and hit["doi"] and ref["doi"].lower() != hit["doi"].lower():
        discrepancies.append(f"doi_mismatch:{ref['doi']}!={hit['doi']}")
    if ref["title"] and hit["title"] and sim < 0.55:
        discrepancies.append(f"title_mismatch:sim={sim}")
    elif ref["title"] and hit["title"] and sim < 0.80:
        discrepancies.append(f"title_partial:sim={sim}")

    if ref["year"] and hit["year"]:
        try:
            diff = abs(int(ref["year"]) - int(hit["year"]))
            if diff == 1:
                discrepancies.append(f"year_off_by_1:{ref['year']}vs{hit['year']}")
            elif diff > 1:
                discrepancies.append(f"year_mismatch:{ref['year']}vs{hit['year']}")
        except ValueError:
            pass

    if ref["author"] and hit["first_author"]:
        a1 = first_author_surname(ref["author"])
        a2 = first_author_surname(hit["first_author"])
        if a1 and a2 and a1 not in norm_text(hit["first_author"]) and a2 not in norm_text(ref["author"]):
            discrepancies.append(f"author_mismatch:{a1}!={a2}")

    # Query-only matches or 404-DOI fallbacks with weak similarity are NOT_FOUND
    doi_404 = bool(ref["doi"]) and any(e.endswith(":404") for e in api_errors) and hit["doi"].lower() != ref["doi"].lower()
    if (not ref["doi"] and not ref["pmid"]) or doi_404:
        if sim < 0.55:
            reasons = ["doi_not_found_404"] if doi_404 else []
            reasons.append(f"low_search_similarity:{sim}")
            return "NOT_FOUND", sim, reasons

    major = any(d.startswith(("doi_mismatch", "title_mismatch", "year_mismatch", "author_mismatch")) for d in discrepancies)
    if major:
        return "MAJOR_INCONSISTENCY", sim, discrepancies
    if discrepancies:
        return "MINOR_DISCREPANCY", sim, discrepancies
    return "VERIFIED", sim, []


def verify_one(ref: dict, cb: CircuitBreaker, timeout: float, offline: bool) -> dict:
    if offline:
        return {
            "ref_id": ref["ref_id"],
            "input_citation": ref["raw_citation"],
            "input_doi": ref["doi"] or "NA",
            "input_pmid": ref["pmid"] or "NA",
            "status": "API_UNAVAILABLE",
            "matched_source": "offline",
            "matched_doi": "NA",
            "matched_pmid": "NA",
            "matched_pmcid": ref["pmcid"] or "NA",
            "matched_title": "NA",
            "matched_year": "NA",
            "matched_first_author": "NA",
            "matched_venue": "NA",
            "title_similarity": 0.0,
            "discrepancies": "offline_mode",
            "has_verifiable_claim": "TRUE" if bool(ref["claim_text"]) else "FALSE",
            "claim_text": ref["claim_text"] or "NA",
            "oa_url": "NA",
        }

    hit: dict | None = None
    errs: list[str] = []

    if ref["pmid"]:
        hit, err = lookup_pubmed(ref["pmid"], cb, timeout)
        if err:
            errs.append(f"pubmed:{err}")
    if hit is None and ref["doi"]:
        hit, err = lookup_crossref_doi(ref["doi"], cb, timeout)
        if err:
            errs.append(f"crossref:{err}")
    if hit is None and ref["doi"]:
        hit, err = lookup_openalex(ref["doi"], "", cb, timeout)
        if err:
            errs.append(f"openalex:{err}")
    if hit is None and (ref["title"] or ref["raw_citation"]):
        q = ref["title"] or ref["raw_citation"]
        hit, err = search_crossref(q, cb, timeout)
        if err:
            errs.append(f"crossref_search:{err}")
        if hit is None or title_similarity(q, hit["title"]) < 0.70:
            oa_hit, oa_err = lookup_openalex("", q, cb, timeout)
            if oa_err:
                errs.append(f"openalex_search:{oa_err}")
            if oa_hit and (hit is None or title_similarity(q, oa_hit["title"]) > title_similarity(q, hit["title"])):
                hit = oa_hit

    status, sim, disc = evaluate_match(ref, hit, errs)
    return {
        "ref_id": ref["ref_id"],
        "input_citation": ref["raw_citation"].replace("\t", " "),
        "input_doi": ref["doi"] or "NA",
        "input_pmid": ref["pmid"] or "NA",
        "status": status,
        "matched_source": hit["source"] if hit else "none",
        "matched_doi": (hit["doi"] or "NA") if hit else "NA",
        "matched_pmid": (hit["pmid"] or "NA") if hit else "NA",
        "matched_pmcid": (hit["pmcid"] or ref["pmcid"] or "NA") if hit else (ref["pmcid"] or "NA"),
        "matched_title": (hit["title"].replace("\t", " ") or "NA") if hit else "NA",
        "matched_year": (hit["year"] or "NA") if hit else "NA",
        "matched_first_author": (hit["first_author"] or "NA") if hit else "NA",
        "matched_venue": (hit["venue"] or "NA") if hit else "NA",
        "title_similarity": sim,
        "discrepancies": ";".join(disc) if disc else "none",
        "has_verifiable_claim": "TRUE" if bool(ref["claim_text"]) else "FALSE",
        "claim_text": (ref["claim_text"].replace("\t", " ") or "NA"),
        "oa_url": (hit["oa_url"] or "NA") if hit else "NA",
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Verify bibliographic references against PubMed/CrossRef/OpenAlex.")
    parser.add_argument("--input", required=True, type=Path, help="Input file (.md, .txt, .pdf, .tsv, .csv, .json, .jsonl).")
    parser.add_argument("--out-dir", required=True, type=Path, help="Output directory for audit TSV and summary JSON.")
    parser.add_argument("--timeout", type=float, default=15.0, help="Per-request HTTP timeout seconds (default 15).")
    parser.add_argument("--delay", type=float, default=0.15, help="Polite delay between requests in seconds.")
    parser.add_argument("--offline", action="store_true", help="Parse and emit table without remote API requests.")
    args = parser.parse_args(argv)

    refs = load_input_references(args.input.resolve())
    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    cb = CircuitBreaker(limit=3)
    rows: list[dict] = []
    counts: dict[str, int] = {}
    for i, ref in enumerate(refs):
        if i > 0 and not args.offline and args.delay > 0:
            time.sleep(args.delay)
        row = verify_one(ref, cb, args.timeout, args.offline)
        rows.append(row)
        counts[row["status"]] = counts.get(row["status"], 0) + 1

    cols = [
        "ref_id",
        "input_citation",
        "input_doi",
        "input_pmid",
        "status",
        "matched_source",
        "matched_doi",
        "matched_pmid",
        "matched_pmcid",
        "matched_title",
        "matched_year",
        "matched_first_author",
        "matched_venue",
        "title_similarity",
        "discrepancies",
        "has_verifiable_claim",
        "claim_text",
        "oa_url",
    ]
    tsv_path = out_dir / "citation_metadata_audit.tsv"
    with tsv_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    needs_web = [r["ref_id"] for r in rows if r["status"] in {"NOT_FOUND", "MAJOR_INCONSISTENCY"}]
    needs_claim = [
        r["ref_id"]
        for r in rows
        if r["has_verifiable_claim"] == "TRUE" and r["status"] in {"VERIFIED", "MINOR_DISCREPANCY"}
    ]
    summary = {
        "input": str(args.input.resolve()),
        "total_references": len(rows),
        "status_counts": counts,
        "needs_web_search": needs_web,
        "needs_fulltext_claim_check": needs_claim,
        "metadata_audit_tsv": str(tsv_path),
    }
    (out_dir / "citation_audit_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
