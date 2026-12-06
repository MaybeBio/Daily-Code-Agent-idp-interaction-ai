"""On-disk cache for raw API responses.

A full run costs 5-17s and it is all network; the compute loops are
milliseconds. Caching the raw JSON per (source, accession) makes every run
after the first instant and lets the pipeline iterate offline. The cache
stores exactly what the API returned, before any parsing decisions, so a
parser change never requires a refetch.

Layout: .mloda_cache/<source>/<key>.json next to the repo root (independent
of CWD). The directory is gitignored. cli.py's --refresh flag calls
set_refresh(True) to bypass reads for one run; writes still happen.
"""

import hashlib
import json
import os
import re
from pathlib import Path

from ._http import get_json

CACHE_DIR = Path(__file__).resolve().parent.parent / ".mloda_cache"

_refresh = False


def set_refresh(value: bool) -> None:
    """When True, ignore existing cache entries (still writes fresh ones)."""
    global _refresh
    _refresh = bool(value)


def _safe_key(key: str) -> str:
    # Accessions are alphanumeric, but gene symbols are user input.
    return re.sub(r"[^A-Za-z0-9._-]", "_", key)


def _path(source: str, key: str):
    return CACHE_DIR / _safe_key(source) / (_safe_key(key) + ".json")


def sequence_key(accession: str, sequence: str) -> str:
    """Cache key for results computed FROM a sequence (PScore, PLAAC).

    Keyed by accession alone, a revised UniProt sequence would silently reuse
    scores computed on the old one, and a cache hit skips the letter-by-letter
    alignment check that runs on fresh output. The hash makes a new sequence
    a new key.
    """
    digest = hashlib.sha256(sequence.encode()).hexdigest()[:16]
    return f"{accession}_{digest}"


def cache_read(source: str, key: str):
    """Return the cached value, or None on miss (or when refreshing)."""
    path = _path(source, key)
    if not _refresh and path.is_file():
        with open(path) as fh:
            return json.load(fh)
    return None


def cache_write(source: str, key: str, data) -> None:
    path = _path(source, key)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w") as fh:
        json.dump(data, fh)
    os.replace(tmp, path)


def cached_get_json(source: str, key: str, url: str):
    """get_json(url), cached under (source, key).

    Only successful responses are ever cached (get_json raises otherwise),
    so a cache hit is always a previously valid body.
    """
    data = cache_read(source, key)
    if data is None:
        data = get_json(url)
        cache_write(source, key, data)
    return data
