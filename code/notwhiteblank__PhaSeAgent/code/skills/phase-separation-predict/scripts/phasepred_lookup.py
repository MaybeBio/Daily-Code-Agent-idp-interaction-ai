#!/usr/bin/env python3
"""Look up PhaSePred scores in the downloaded web archive before scoring.

The 2022-02-11 archive is a large JSON object keyed by UniProt accession.
This script builds a byte-offset index once, then reads only the requested
entries. Missing accessions can be queried through the public web API; local
feature computation remains the fallback.
"""
from __future__ import annotations

import argparse
import contextlib
import csv
import io
import json
import re
import sys
import time
from pathlib import Path

DEFAULT_ARCHIVE = Path(__file__).resolve().parents[3] / "PhaSePred/data/raw/external/phasepred_web"
ORGANISMS = {"human": "human_reviewed.json", "mouse": "mouse_reviewed.json", "yeast": "yeast_reviewed.json"}
SCORE_KEYS = ["SaPS-8fea", "PdPS-8fea", "SaPS-10fea", "PdPS-10fea"]
_KEY_LINE = re.compile(r'^    "([A-Za-z0-9]+)"\s*:\s*\{')


def _index_path(archive_dir: Path, organism: str, cache: Path | None) -> Path:
    root = cache / "phasepred_web_index" if cache else archive_dir / ".index"
    return root / f"{organism}.tsv"


def _build_index(path: Path, index: Path) -> dict[str, tuple[int, int]]:
    rows: list[tuple[str, int, int]] = []
    with path.open("rb") as stream:
        offset = 0
        current = None
        start = 0
        for line in stream:
            if line.startswith(b'    "'):
                match = _KEY_LINE.match(line.decode("utf-8", "ignore"))
                if match:
                    if current is not None:
                        rows.append((current, start, offset))
                    current = match.group(1)
                    start = offset + line.index(b"{")
            offset += len(line)
        if current is not None:
            rows.append((current, start, offset))
    index.parent.mkdir(parents=True, exist_ok=True)
    temp = index.with_suffix(".tmp")
    with temp.open("w", encoding="utf-8") as out:
        for accession, start, end in rows:
            out.write(f"{accession}\t{start}\t{end}\n")
    temp.replace(index)
    return {accession: (start, end) for accession, start, end in rows}


def load_index(archive_dir: Path, organism: str, cache: Path | None = None) -> dict[str, tuple[int, int]]:
    path = archive_dir / ORGANISMS[organism]
    if not path.is_file():
        raise FileNotFoundError(path)
    index = _index_path(archive_dir, organism, cache)
    if index.is_file() and index.stat().st_mtime >= path.stat().st_mtime:
        result = {}
        with index.open(encoding="utf-8") as stream:
            for line in stream:
                accession, start, end = line.rstrip("\n").split("\t")
                result[accession] = (int(start), int(end))
        return result
    return _build_index(path, index)


def _decode_entry(path: Path, start: int, end: int) -> dict:
    with path.open("rb") as stream:
        stream.seek(start)
        raw = stream.read(end - start)
    text = raw.decode("utf-8", "ignore").rstrip().rstrip(",")
    value, _ = json.JSONDecoder().raw_decode(text)
    return value


def _normalize(entry: dict, source: str) -> dict:
    score = entry.get("PhaSePred") or entry.get("phasepred") or {}
    result = {
        "accession": entry.get("accession") or entry.get("Entry") or entry.get("entry"),
        "entry_name": entry.get("Entry name") or entry.get("entry_name"),
        "organism": entry.get("Organism") or entry.get("organism"),
        "sequence": entry.get("Sequence") or entry.get("sequence"),
        "source": source,
        "scores": {key: score.get(key) for key in SCORE_KEYS},
        "rnk": {f"{key}_rnk": score.get(f"{key}_rnk") for key in SCORE_KEYS},
    }
    return result


def _lookup_archive(accession: str, archive_dir: Path, organism: str,
                    index: dict[str, tuple[int, int]]) -> dict | None:
    if accession not in index:
        return None
    path = archive_dir / ORGANISMS[organism]
    start, end = index[accession]
    entry = _decode_entry(path, start, end)
    result = _normalize(entry, "archive-2022-02-11")
    result["accession"] = accession
    return result


def _lookup_web(accession: str, cache: Path | None, timeout: int) -> dict | None:
    try:
        from phasepred_api import fetch_protein
    except ImportError:
        return None
    directory = (cache or Path("cache")) / "phasepred_web"
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / f"{accession}.raw.json"
    output = io.StringIO()
    with contextlib.redirect_stdout(output):
        status = fetch_protein(accession, str(path), timeout=timeout)
    if not status.get("ok"):
        return {"accession": accession, "source": status.get("code", "web_error"),
                "scores": {}, "rnk": {}}
    payload = json.loads(path.read_text())
    data = payload.get("data") if isinstance(payload.get("data"), dict) else payload
    data = dict(data)
    data.setdefault("accession", accession)
    result = _normalize(data, "web-api-2022-02-11")
    result["accession"] = accession
    return result


def lookup_many(accessions: list[str], archive_dir: Path, organism: str,
                cache: Path | None = None, allow_web: bool = True, timeout: int = 60) -> list[dict]:
    index = load_index(archive_dir, organism, cache)
    results = []
    for accession in accessions:
        result = _lookup_archive(accession, archive_dir, organism, index)
        if result is None and allow_web:
            result = _lookup_web(accession, cache, timeout)
            time.sleep(0.12)
        results.append(result or {"accession": accession, "source": "not_found", "scores": {}, "rnk": {}})
    return results


def _fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    current = None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            value = line[1:].split()[0]
            if value.startswith(("sp|", "tr|")):
                value = value.split("|")[1]
            current = value
            records[current] = ""
        elif line.strip() and current is not None:
            records[current] += line.strip().upper()
    return records


def _write(results: list[dict], output: Path | None) -> None:
    fieldnames = ["accession", "source", *SCORE_KEYS, *(f"{key}_rnk" for key in SCORE_KEYS)]
    if output:
        with output.open("w", newline="") as stream:
            _write_rows(stream, results, fieldnames)
    else:
        _write_rows(sys.stdout, results, fieldnames)


def _write_rows(stream, results: list[dict], fieldnames: list[str]) -> None:
    writer = csv.DictWriter(stream, delimiter="\t", fieldnames=fieldnames, extrasaction="ignore")
    writer.writeheader()
    for result in results:
        row = {"accession": result["accession"], "source": result["source"]}
        row.update(result.get("scores", {}))
        row.update(result.get("rnk", {}))
        writer.writerow(row)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--accessions", help="comma-separated accessions")
    parser.add_argument("--fasta", type=Path, help="FASTA file")
    parser.add_argument("--missing-fasta", type=Path, help="write uncovered accessions to this FASTA")
    parser.add_argument("--organism", choices=sorted(ORGANISMS), default="human")
    parser.add_argument("--archive-dir", type=Path)
    parser.add_argument("--resources", type=Path, help="condensate-tools.json; reads phasepred.web_archive")
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--offline", action="store_true", help="archive only; do not call the web API")
    parser.add_argument("--timeout", type=int, default=60)
    args = parser.parse_args()

    sequences = _fasta(args.fasta) if args.fasta else {}
    accessions = [value.strip() for value in (args.accessions or "").split(",") if value.strip()]
    accessions.extend(sequences)
    if not accessions:
        parser.error("provide --accessions or --fasta")
    archive_dir = args.archive_dir or DEFAULT_ARCHIVE
    if args.resources:
        config = json.loads(args.resources.read_text())
        raw_archive = str(config["phasepred"]["web_archive"])
        raw_archive = raw_archive.replace(
            "${PHASEAGENT_HOME}", os.environ.get("PHASEAGENT_HOME", str(Path.home() / ".local" / "share" / "phaseagent"))
        ).replace(
            "${PHASEAGENT_APP_DIR}", os.environ.get("PHASEAGENT_APP_DIR", str(Path(__file__).resolve().parents[3]))
        )
        archive_dir = Path(os.path.expandvars(raw_archive))
    try:
        results = lookup_many(accessions, archive_dir, args.organism, args.cache,
                              allow_web=not args.offline, timeout=args.timeout)
    except (OSError, ValueError) as exc:
        print(json.dumps({"ok": False, "error": str(exc)}, ensure_ascii=False))
        sys.exit(1)
    _write(results, args.out)
    missing = [result for result in results if not any(result.get("scores", {}).values())]
    if args.missing_fasta:
        args.missing_fasta.parent.mkdir(parents=True, exist_ok=True)
        with args.missing_fasta.open("w") as stream:
            for result in missing:
                sequence = sequences.get(result["accession"])
                if sequence:
                    stream.write(f'>{result["accession"]}\n{sequence}\n')
    print(json.dumps({"ok": True, "total": len(results), "missing": len(missing),
                      "missing_fasta": str(args.missing_fasta) if args.missing_fasta else None},
                     ensure_ascii=False))


if __name__ == "__main__":
    main()
