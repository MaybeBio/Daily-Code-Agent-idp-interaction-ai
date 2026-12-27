#!/usr/bin/env python3
"""
fetch_structure.py

Retrieves AlphaFold predicted structure files (mmCIF, PDB), Predicted Aligned Error
(PAE) matrices, and API metadata for a specified UniProt Accession ID from the
AlphaFold Protein Structure Database (https://alphafold.ebi.ac.uk).
"""

import argparse
import concurrent.futures
import datetime
import email.utils
import http.client
import json
import math
import os
import pathlib
import re
import ssl
import string
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import zlib
from typing import Any, Dict, FrozenSet, List, NamedTuple, Optional, Tuple

if __package__:
    from ._common import (
        VALID_FORMATS as VALID_FORMATS,
        atomic_write_bytes,
        atomic_write_text,
        configure_stdio,
        is_finite_number,
        is_int,
        non_empty_path,
        positive_int,
        validate_fetch_options,
        validate_positive_timeout,
    )
else:
    _script_dir = str(pathlib.Path(__file__).resolve().parent)
    if _script_dir not in sys.path:
        sys.path.insert(0, _script_dir)
    from _common import (
        VALID_FORMATS as VALID_FORMATS,
        atomic_write_bytes,
        atomic_write_text,
        configure_stdio,
        is_finite_number,
        is_int,
        non_empty_path,
        positive_int,
        validate_fetch_options,
        validate_positive_timeout,
    )

AFDB_API_BASE = "https://alphafold.ebi.ac.uk/api/prediction"
ALLOWED_AFDB_HOSTS = frozenset({"alphafold.ebi.ac.uk"})
MAX_RESPONSE_BYTES = 128 * 1024 * 1024
_READ_CHUNK_BYTES = 64 * 1024
USER_AGENT = "AlphaFoldDatabaseVisualizeSkill/1.0 (Biological Agent Workflow; standard-python)"
UNIPROT_ID_RE = re.compile(r"^[A-Za-z0-9_-]{4,20}$")
SAFE_ENTRY_ID_RE = re.compile(r"^[A-Za-z0-9_.-]+$")
RETRYABLE_HTTP_STATUSES = frozenset({429, 500, 502, 503, 504})
RETRY_AFTER_STATUSES = frozenset({429, 503})


class _ArtifactSpec(NamedTuple):
    key: str
    filename: str
    url: Any
    allowed_formats: Tuple[str, ...]
    missing_mock_warn: Optional[str]
    missing_live_warn: Optional[str]


def _validate_uniprot_id(uniprot_id: str) -> str:
    clean_id = uniprot_id.strip()
    if not UNIPROT_ID_RE.match(clean_id):
        raise ValueError(
            f"Invalid UniProt ID {uniprot_id!r}. Expected 4-20 alphanumeric, '_', or '-' characters."
        )
    return clean_id


def _validate_entry_id(entry_id: str) -> str:
    clean_entry = entry_id.strip()
    if (
        not clean_entry
        or not SAFE_ENTRY_ID_RE.match(clean_entry)
        or ".." in clean_entry
        or clean_entry.startswith(".")
    ):
        raise ValueError(f"Unsafe or invalid AlphaFold entryId: {entry_id!r}")
    return clean_entry


def _safe_output_path(output_dir: pathlib.Path, filename: str) -> pathlib.Path:
    base = output_dir.resolve()
    dest = (base / filename).resolve()
    if os.path.commonpath([str(base), str(dest)]) != str(base) or dest == base:
        raise ValueError(f"Refusing to write outside output directory: {filename!r}")
    return dest


def _parse_retry_after(err: urllib.error.HTTPError, default_delay: float) -> float:
    if not err.headers:
        return default_delay
    raw = err.headers.get("Retry-After")
    if raw is None:
        return default_delay
    text = raw.strip()
    try:
        seconds = float(text)
        if math.isfinite(seconds):
            return max(0.0, min(60.0, seconds))
        return default_delay
    except ValueError:
        pass
    try:
        dt = email.utils.parsedate_to_datetime(text)
        if dt.tzinfo is None:
            dt = dt.replace(tzinfo=datetime.timezone.utc)
        delta = (dt - datetime.datetime.now(datetime.timezone.utc)).total_seconds()
        return max(0.0, min(60.0, delta))
    except (TypeError, ValueError):
        return default_delay


def _validate_afdb_url(url: str, allowed_hosts: FrozenSet[str] = ALLOWED_AFDB_HOSTS) -> str:
    """Ensure a URL is HTTPS on an allowlisted host with no userinfo, control chars, or custom port."""
    if not isinstance(url, str) or not url or any(ch.isspace() or ord(ch) < 32 or ord(ch) == 127 for ch in url):
        raise ValueError(f"Unsupported or unsafe URL (HTTPS on allowlisted host required): {url!r}")
    parsed = urllib.parse.urlparse(url)
    try:
        port = parsed.port
    except ValueError as err:
        raise ValueError(f"Unsupported or unsafe URL (invalid port): {url!r}") from err
    hostname = (parsed.hostname or "").lower()
    if (
        parsed.scheme != "https"
        or not parsed.netloc
        or parsed.username is not None
        or parsed.password is not None
        or port not in (None, 443)
        or hostname not in allowed_hosts
    ):
        raise ValueError(f"Unsupported or unsafe URL (HTTPS on allowlisted host required): {url!r}")
    return url


class _SafeAfdbRedirectHandler(urllib.request.HTTPRedirectHandler):
    """Re-validate every HTTP redirect target and avoid unbounded body reads on 3xx responses."""

    def __init__(self, allowed_hosts: FrozenSet[str] = ALLOWED_AFDB_HOSTS) -> None:
        super().__init__()
        self._allowed_hosts = allowed_hosts

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        try:
            _validate_afdb_url(newurl, allowed_hosts=self._allowed_hosts)
        except ValueError:
            if fp is not None:
                try:
                    fp.close()
                except OSError:
                    pass
            raise
        return super().redirect_request(req, fp, code, msg, headers, newurl)

    def http_error_302(self, req, fp, code, msg, headers):
        if "location" in headers:
            newurl = headers["location"]
        elif "uri" in headers:
            newurl = headers["uri"]
        else:
            return None

        urlparts = urllib.parse.urlparse(newurl)
        if urlparts.scheme not in ("http", "https", "ftp", ""):
            raise urllib.error.HTTPError(
                newurl,
                code,
                f"{msg} - Redirection to url {newurl!r} is not allowed",
                headers,
                fp,
            )

        if not urlparts.path and urlparts.netloc:
            urlparts = urlparts._replace(path="/")
        newurl = urllib.parse.urlunparse(urlparts)
        newurl = urllib.parse.quote(newurl, encoding="iso-8859-1", safe=string.punctuation)
        newurl = urllib.parse.urljoin(req.full_url, newurl)

        new = self.redirect_request(req, fp, code, msg, headers, newurl)
        if new is None:
            return None

        if hasattr(req, "redirect_dict"):
            visited = new.redirect_dict = req.redirect_dict
            if visited.get(newurl, 0) >= self.max_repeats or len(visited) >= self.max_redirections:
                raise urllib.error.HTTPError(req.full_url, code, self.inf_msg + msg, headers, fp)
        else:
            visited = new.redirect_dict = req.redirect_dict = {}
        visited[newurl] = visited.get(newurl, 0) + 1

        # Close redirect responses directly instead of draining unbounded 3xx bodies.
        if fp is not None:
            fp.close()
        return self.parent.open(new, timeout=req.timeout)

    http_error_301 = http_error_303 = http_error_307 = http_error_308 = http_error_302


def _build_afdb_opener(allowed_hosts: FrozenSet[str] = ALLOWED_AFDB_HOSTS) -> urllib.request.OpenerDirector:
    """Build an HTTPS-only OpenerDirector with explicit TLS 1.2+ verification and safe redirects."""
    tls_context = ssl.create_default_context()
    tls_context.minimum_version = ssl.TLSVersion.TLSv1_2
    tls_context.verify_mode = ssl.CERT_REQUIRED
    tls_context.check_hostname = True
    opener = urllib.request.OpenerDirector()
    for handler in (
        urllib.request.ProxyHandler(),
        urllib.request.UnknownHandler(),
        urllib.request.HTTPSHandler(context=tls_context),
        urllib.request.HTTPDefaultErrorHandler(),
        _SafeAfdbRedirectHandler(allowed_hosts),
        urllib.request.HTTPErrorProcessor(),
    ):
        opener.add_handler(handler)
    return opener


def _read_bounded_response(response: Any, max_bytes: int) -> bytes:
    """Read an HTTP response in bounded chunks, capping both raw and gzip-decompressed sizes."""
    headers = getattr(response, "headers", None)
    encoding = headers.get("Content-Encoding", "") if headers else ""
    is_gzip = "gzip" in encoding.lower()

    if not is_gzip:
        chunks: List[bytes] = []
        total = 0
        while True:
            to_read = min(_READ_CHUNK_BYTES, max_bytes - total + 1)
            chunk = response.read(to_read)
            if not chunk:
                break
            total += len(chunk)
            if total > max_bytes:
                raise ValueError(f"HTTP response exceeded maximum allowed size of {max_bytes} bytes.")
            chunks.append(chunk)
        return b"".join(chunks)

    raw_total = 0
    out_total = 0
    out_chunks: List[bytes] = []
    decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
    saw_any = False

    while True:
        to_read = min(_READ_CHUNK_BYTES, max_bytes - raw_total + 1)
        chunk = response.read(to_read)
        if not chunk:
            break
        saw_any = True
        raw_total += len(chunk)
        if raw_total > max_bytes:
            raise ValueError(f"HTTP response exceeded maximum allowed size of {max_bytes} bytes.")

        buf = chunk
        while buf:
            # max_length is always >= 1 because zlib treats 0 as unlimited.
            part = decomp.decompress(buf, max_bytes - out_total + 1)
            if part:
                out_total += len(part)
                if out_total > max_bytes:
                    raise ValueError(
                        f"Decompressed HTTP response exceeded maximum allowed size of {max_bytes} bytes."
                    )
                out_chunks.append(part)
            if decomp.unconsumed_tail:
                raise ValueError(
                    f"Decompressed HTTP response exceeded maximum allowed size of {max_bytes} bytes."
                )
            if decomp.eof:
                buf = decomp.unused_data
                if buf:
                    decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
            else:
                break

    if not saw_any or not decomp.eof:
        raise EOFError("Truncated gzip HTTP response.")
    return b"".join(out_chunks)


def make_request(
    url: str,
    timeout: float = 30,
    max_retries: int = 3,
    max_bytes: int = MAX_RESPONSE_BYTES,
) -> bytes:
    """Execute HTTPS GET request with host allowlist, bounded reads, and exponential backoff."""
    _validate_afdb_url(url)
    timeout = validate_positive_timeout(timeout)
    if not is_int(max_retries) or max_retries < 1:
        raise ValueError(f"max_retries must be >= 1, got {max_retries!r}")
    if not is_int(max_bytes) or max_bytes < 1:
        raise ValueError(f"max_bytes must be >= 1, got {max_bytes!r}")

    opener = _build_afdb_opener()
    delay = 1.0
    for attempt in range(max_retries):
        req = urllib.request.Request(
            url,
            headers={"User-Agent": USER_AGENT, "Accept": "*/*", "Accept-Encoding": "gzip"},
        )
        try:
            with opener.open(req, timeout=timeout) as response:
                return _read_bounded_response(response, max_bytes)
        except urllib.error.HTTPError as err:
            try:
                if err.code == 404:
                    raise FileNotFoundError(f"Resource not found at {url} (HTTP 404).") from err
                if err.code in RETRYABLE_HTTP_STATUSES and attempt < max_retries - 1:
                    sleep_time = _parse_retry_after(err, delay) if err.code in RETRY_AFTER_STATUSES else delay
                    err.close()
                    time.sleep(sleep_time)
                    delay *= 2.0
                    continue
                raise RuntimeError(f"HTTP request failed with status {err.code}: {err.reason}") from err
            finally:
                err.close()
        except (urllib.error.URLError, TimeoutError, http.client.HTTPException, OSError, EOFError, zlib.error) as err:
            if attempt < max_retries - 1:
                time.sleep(delay)
                delay *= 2.0
                continue
            raise RuntimeError(f"Network connection error: {getattr(err, 'reason', err)}") from err
    raise RuntimeError(f"Failed to fetch {url} after {max_retries} attempts.")


def _resolve_mock_metadata_path(sample_dir: pathlib.Path, clean_id: str, raw_id: str) -> pathlib.Path:
    direct = sample_dir / f"AF-{clean_id}-F1-metadata.json"
    if direct.is_file():
        return direct
    if sample_dir.is_dir():
        # Exact token match without glob wildcards to prevent glob injection
        needle = f"-{clean_id}-"
        candidates = sorted(
            p for p in sample_dir.iterdir()
            if p.name.endswith("-metadata.json") and needle in p.name.upper() and p.is_file()
        )
        if candidates:
            return candidates[0]
    raise FileNotFoundError(f"No synthetic mock data found for ID '{raw_id}' in {sample_dir}")


def load_mock_prediction(uniprot_id: str, sample_dir: Optional[pathlib.Path] = None) -> Tuple[List[Dict[str, Any]], Dict[str, bytes]]:
    """Load synthetic fixture data for testing without internet access."""
    if sample_dir is None:
        sample_dir = pathlib.Path(__file__).resolve().parent.parent / "sample_data"

    clean_id = _validate_uniprot_id(uniprot_id).upper()
    meta_path = _resolve_mock_metadata_path(sample_dir, clean_id, uniprot_id)

    meta_data = json.loads(meta_path.read_text(encoding="utf-8-sig"))
    if not isinstance(meta_data, list) or not meta_data or not isinstance(meta_data[0], dict):
        raise ValueError(f"Malformed synthetic metadata in {meta_path}")
    entry_id = _validate_entry_id(str(meta_data[0].get("entryId") or f"AF-{clean_id}-F1"))

    file_bytes: Dict[str, bytes] = {}
    for key, filename in (
        ("pdb", f"{entry_id}-model_v4.pdb"),
        ("cif", f"{entry_id}-model_v4.cif"),
        ("pae", f"{entry_id}-predicted_aligned_error_v4.json"),
    ):
        artifact_path = sample_dir / filename
        if artifact_path.is_file():
            file_bytes[key] = artifact_path.read_bytes()

    return meta_data, file_bytes


def _fetch_metadata_list(
    clean_id: str,
    *,
    is_mock: bool,
    timeout: float,
) -> Tuple[List[Dict[str, Any]], Dict[str, bytes]]:
    if is_mock:
        return load_mock_prediction(clean_id)
    api_url = f"{AFDB_API_BASE}/{urllib.parse.quote(clean_id, safe='')}"
    try:
        raw_json = make_request(api_url, timeout=timeout)
        return json.loads(raw_json.decode("utf-8-sig")), {}
    except FileNotFoundError:
        raise ValueError(
            f"UniProt ID '{clean_id}' was not found in the AlphaFold Database. "
            f"Please verify that this is a valid UniProt accession at https://www.uniprot.org/uniprotkb/{clean_id}."
        )
    except Exception as err:
        raise RuntimeError(f"Failed to query AlphaFold API for '{clean_id}': {err}") from err


def _resolve_sequence_length(primary_entry: Dict[str, Any]) -> int:
    seq_start = primary_entry.get("uniprotStart")
    seq_end = primary_entry.get("uniprotEnd")
    if is_int(seq_start) and is_int(seq_end) and seq_end >= seq_start:
        return seq_end - seq_start + 1
    seq_raw = primary_entry.get("uniprotSequence")
    return len(seq_raw) if isinstance(seq_raw, str) else 0


def _download_live_artifacts(
    live_targets: List[Tuple[str, pathlib.Path, str]],
    timeout: float,
) -> List[Tuple[str, pathlib.Path, bytes]]:
    """Fetch all live artifacts (in parallel when > 1), returning payloads only after all succeed."""
    if not live_targets:
        return []
    if len(live_targets) == 1:
        key, dest, url = live_targets[0]
        return [(key, dest, make_request(url, timeout=timeout))]

    downloaded_payloads: List[Tuple[str, pathlib.Path, bytes]] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=len(live_targets)) as pool:
        futures = [
            (key, dest, pool.submit(make_request, url, timeout=timeout))
            for key, dest, url in live_targets
        ]
        try:
            for key, dest, future in futures:
                downloaded_payloads.append((key, dest, future.result()))
        except BaseException:
            for _, _, fut in futures:
                fut.cancel()
            raise
    return downloaded_payloads


def fetch_alphafold_data(
    uniprot_id: str,
    output_dir: pathlib.Path,
    file_format: str = "both",
    mock: bool = False,
    timeout: float = 30
) -> Dict[str, Any]:
    """
    Fetch metadata, structure file, and PAE matrix for a given UniProt ID.
    """
    clean_id = _validate_uniprot_id(uniprot_id)
    output_dir, timeout = validate_fetch_options(output_dir, file_format, timeout)
    output_dir.mkdir(parents=True, exist_ok=True)

    warnings_list: List[str] = []
    is_mock = bool(mock) or clean_id.upper().startswith("SYNTH")
    metadata_list, mock_files = _fetch_metadata_list(clean_id, is_mock=is_mock, timeout=timeout)

    if not metadata_list or not isinstance(metadata_list, list):
        raise ValueError(f"No AlphaFold predictions available for UniProt ID '{clean_id}'.")

    primary_entry = metadata_list[0]
    if not isinstance(primary_entry, dict):
        raise ValueError(f"Malformed AlphaFold metadata entry for '{clean_id}': expected JSON object.")

    entry_id = _validate_entry_id(str(primary_entry.get("entryId") or f"AF-{clean_id}-F1"))
    uniprot_accession = str(primary_entry.get("uniprotAccession") or clean_id)
    gene = str(primary_entry.get("gene") or "Unknown")
    protein_name = str(primary_entry.get("uniprotDescription") or "Unknown protein")
    organism = str(primary_entry.get("organismScientificName") or "Unknown organism")
    seq_len = _resolve_sequence_length(primary_entry)

    if len(metadata_list) > 1:
        frag_ids = [
            str(e.get("entryId") or "unknown")
            for e in metadata_list
            if isinstance(e, dict)
        ]
        warnings_list.append(
            f"[!] WARNING: Large protein (>2700 residues or fragmented). Found {len(metadata_list)} "
            f"fragments ({', '.join(frag_ids)}). Processing primary fragment '{entry_id}'."
        )

    if clean_id.upper() != uniprot_accession.upper():
        warnings_list.append(
            f"[!] WARNING: Query identifier '{clean_id}' resolved to canonical accession '{uniprot_accession}'."
        )

    metadata_path = _safe_output_path(output_dir, f"{entry_id}-metadata.json")
    artifact_specs = (
        _ArtifactSpec("cif", f"{entry_id}-model.cif", primary_entry.get("cifUrl"), ("cif", "both"), None, None),
        _ArtifactSpec("pdb", f"{entry_id}-model.pdb", primary_entry.get("pdbUrl"), ("pdb", "both"), None, None),
        _ArtifactSpec(
            "pae",
            f"{entry_id}-predicted_aligned_error.json",
            primary_entry.get("paeDocUrl"),
            ("cif", "pdb", "both"),
            "[!] WARNING: No mock PAE file available for this entry.",
            "[!] WARNING: No PAE document URL provided in AlphaFold metadata.",
        ),
    )
    selected_specs = [spec for spec in artifact_specs if file_format in spec.allowed_formats]

    payloads_to_write: List[Tuple[str, pathlib.Path, bytes]] = []
    if is_mock:
        for spec in selected_specs:
            if spec.key in mock_files:
                payloads_to_write.append((spec.key, _safe_output_path(output_dir, spec.filename), mock_files[spec.key]))
            elif spec.missing_mock_warn:
                warnings_list.append(spec.missing_mock_warn)
    else:
        live_targets: List[Tuple[str, pathlib.Path, str]] = []
        for spec in selected_specs:
            if isinstance(spec.url, str) and spec.url:
                live_targets.append((spec.key, _safe_output_path(output_dir, spec.filename), _validate_afdb_url(spec.url)))
            elif spec.missing_live_warn:
                warnings_list.append(spec.missing_live_warn)
        payloads_to_write = _download_live_artifacts(live_targets, timeout=timeout)

    atomic_write_text(metadata_path, json.dumps(metadata_list, indent=2))
    downloaded_files: Dict[str, str] = {"metadata": str(metadata_path)}
    for key, dest, payload in payloads_to_write:
        atomic_write_bytes(dest, payload)
        downloaded_files[key] = str(dest)

    return {
        "entry_id": entry_id,
        "uniprot_accession": uniprot_accession,
        "gene": gene,
        "protein_name": protein_name,
        "organism": organism,
        "sequence_length": seq_len,
        "global_metric_value": primary_entry.get("globalMetricValue"),
        "files": downloaded_files,
        "warnings": warnings_list
    }


def _print_fetch_summary(summary: Dict[str, Any]) -> None:
    print("=" * 72)
    print("AlphaFold Database Retrieval Summary")
    print("=" * 72)
    print(f"Entry ID:           {summary['entry_id']}")
    print(f"UniProt Accession:  {summary['uniprot_accession']}")
    print(f"Gene Symbol:        {summary['gene']}")
    print(f"Protein Name:       {summary['protein_name']}")
    print(f"Organism:           {summary['organism']}")
    print(f"Sequence Length:    {summary['sequence_length']} residues")
    global_metric = summary["global_metric_value"]
    if is_finite_number(global_metric):
        print(f"Global Mean pLDDT:  {global_metric:.2f}")
    print("-" * 72)
    print("Downloaded Files:")
    for key, path_str in summary["files"].items():
        print(f"  - {key.upper():<10}: {path_str}")

    if summary["warnings"]:
        print("-" * 72)
        print("Warnings:")
        for warning in summary["warnings"]:
            print(f"  {warning}")
    print("=" * 72)


def main():
    configure_stdio()
    parser = argparse.ArgumentParser(
        description="Download AlphaFold structure models, PAE matrices, and metadata for a UniProt ID."
    )
    parser.add_argument("uniprot_id", type=str, help="UniProt Accession ID (e.g. P00520, P04637, SYNTH01)")
    parser.add_argument("-o", "--output-dir", type=non_empty_path, required=True, help="Output directory for downloaded files")
    parser.add_argument("--format", choices=["cif", "pdb", "both"], default="both", help="Structure format")
    parser.add_argument("--mock", action="store_true", help="Use local synthetic mock data instead of live network")
    parser.add_argument("--timeout", type=positive_int, default=30, help="Network timeout in seconds")
    parser.add_argument("--json-out", type=non_empty_path, default=None, help="Optional path to write execution summary JSON")

    args = parser.parse_args()

    try:
        summary = fetch_alphafold_data(
            uniprot_id=args.uniprot_id,
            output_dir=args.output_dir,
            file_format=args.format,
            mock=args.mock,
            timeout=args.timeout
        )
        _print_fetch_summary(summary)

        if args.json_out is not None:
            atomic_write_text(args.json_out, json.dumps(summary, indent=2, allow_nan=False))

    except Exception as err:
        print(f"Error: {err}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
