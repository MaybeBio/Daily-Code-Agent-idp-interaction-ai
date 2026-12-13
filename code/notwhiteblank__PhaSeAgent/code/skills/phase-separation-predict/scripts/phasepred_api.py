#!/usr/bin/env python3
"""PhaSePred web API client (thin wrapper around ``rest_request.py`` transport).

Queries ``http://predict.phasep.pro/api/v1/protein/<ACC>/`` (public read-only,
**HTTP only** — HTTPS port 443 is refused; rate limit ~10 req/s burst 20) and
saves the raw JSON payload. The 2022-02-11 web archive is the sole
benchmark data version; its proteins carry ``phasepred`` (4 scores + rnk),
``rank`` (12 methods), and ``tools`` (per-tool residue/summary) fields.

Usage::

    python3 scripts/phasepred_api.py P04637 --output P04637.raw.json
    python3 scripts/phasepred_api.py P04637,Q08211 --output multi.json

Exit/status contract: prints ``{"ok": ..., "acc": ..., "path": ...}`` to
stdout; a 404 (accession not covered) yields ``{"ok": false, "code":
"not_found"}``, a network failure ``{"ok": false, "code": "network_error"}``.
"""

from __future__ import annotations

import argparse
import json
import sys
import time

try:
    import requests
except ImportError:  # pragma: no cover
    requests = None  # type: ignore[assignment]

BASE_URL = "http://predict.phasep.pro"
API_V1 = f"{BASE_URL}/api/v1"

_MIN_INTERVAL = 0.12  # ~8 req/s, comfortably under the 10 req/s burst-20 limit


def _emit(code: str, message: str, ok: bool) -> None:
    print(json.dumps({"ok": ok, "code": code, "message": message}, ensure_ascii=False))


def fetch_protein(accession: str, output: str | None, timeout: int = 60) -> dict:
    if requests is None:
        _emit("missing_dependency", "`requests` is required in the selected Python environment.", False)
        return {"ok": False}
    url = f"{API_V1}/protein/{accession}/"
    try:
        resp = requests.get(url, timeout=timeout)
    except requests.RequestException as exc:
        _emit("network_error", f"{accession}: {exc}", False)
        return {"ok": False}

    if resp.status_code == 404:
        _emit("not_found", f"{accession}: not covered by the web archive", False)
        return {"ok": False}
    if resp.status_code != 200:
        _emit("http_error", f"{accession}: HTTP {resp.status_code}", False)
        return {"ok": False}

    payload = resp.json()
    path = output or f"{accession}.raw.json"
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, ensure_ascii=False)
    print(json.dumps({"ok": True, "acc": accession, "path": path}, ensure_ascii=False))
    return {"ok": True, "path": path}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("accessions", help="single accession or comma-separated list")
    parser.add_argument("--output", help="output path (single accession only)")
    parser.add_argument("--outdir", help="output directory (multi-accession)")
    args = parser.parse_args()

    accs = [a.strip() for a in args.accessions.split(",") if a.strip()]
    if not accs:
        _emit("missing_input", "Provide at least one accession.", False)
        sys.exit(1)

    results = []
    for acc in accs:
        if len(accs) > 1 and args.outdir:
            out = f"{args.outdir}/{acc}.raw.json"
        else:
            out = args.output
        results.append(fetch_protein(acc, out))
        if len(accs) > 1:
            time.sleep(_MIN_INTERVAL)

    if len(accs) > 1:
        ok = all(r.get("ok") for r in results)
        print(json.dumps({"ok": ok, "results": results}, ensure_ascii=False))


if __name__ == "__main__":
    main()
