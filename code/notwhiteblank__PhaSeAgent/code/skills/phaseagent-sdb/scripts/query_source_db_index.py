from __future__ import annotations

import argparse
import json
import re
import sqlite3
from dataclasses import dataclass, field
from pathlib import Path


DEFAULT_DB_PATH = Path("storage/db/source_databases/source_db_index.sqlite3")


@dataclass(frozen=True)
class SearchResult:
    record_id: str
    source_database: str
    source_file: str
    source_row: int | None
    entity_type: str
    primary_name: str
    aliases: str
    uniprot_id: str
    gene_name: str
    organism: str
    condensate: str
    llps_role: str
    evidence_type: str
    pmids: str
    description: str
    score: float = 0.0
    raw: dict[str, object] = field(default_factory=dict)


def tokenize_query(query: str) -> list[str]:
    tokens = re.findall(r"[A-Za-z0-9][A-Za-z0-9_-]*", query)
    return [token for token in tokens if len(token) > 1]


def quote_fts_token(token: str) -> str:
    escaped = token.replace('"', '""')
    return f'"{escaped}"'


def build_fts_query(query: str, require_all: bool) -> str:
    tokens = tokenize_query(query)
    if not tokens:
        return quote_fts_token(query.strip())
    operator = " AND " if require_all else " OR "
    return operator.join(quote_fts_token(token) for token in tokens)


def row_to_result(row: sqlite3.Row) -> SearchResult:
    raw_json = row["raw_json"] if "raw_json" in row.keys() else "{}"
    return SearchResult(
        record_id=row["record_id"],
        source_database=row["source_database"],
        source_file=row["source_file"],
        source_row=row["source_row"],
        entity_type=row["entity_type"] or "",
        primary_name=row["primary_name"] or "",
        aliases=row["aliases"] or "",
        uniprot_id=row["uniprot_id"] or "",
        gene_name=row["gene_name"] or "",
        organism=row["organism"] or "",
        condensate=row["condensate"] or "",
        llps_role=row["llps_role"] or "",
        evidence_type=row["evidence_type"] or "",
        pmids=row["pmids"] or "",
        description=row["description"] or "",
        score=float(row["score"]) if "score" in row.keys() and row["score"] is not None else 0.0,
        raw=json.loads(raw_json),
    )


def search_records(
    db_path: Path,
    query: str,
    *,
    source: str | None = None,
    limit: int = 20,
    per_source_limit: int = 3,
) -> list[SearchResult]:
    candidates: list[SearchResult] = []
    seen: set[str] = set()
    with sqlite3.connect(db_path.resolve().as_uri() + "?mode=ro", uri=True) as conn:
        conn.row_factory = sqlite3.Row
        for require_all in (True, False):
            fts_query = build_fts_query(query, require_all=require_all)
            params: list[object] = [fts_query]
            source_clause = ""
            if source:
                source_clause = " AND records.source_database = ?"
                params.append(source)
            params.append(limit * 3)
            rows = conn.execute(
                f"""
                SELECT
                    records.*,
                    bm25(records_fts, 5.0, 4.0, 2.0, 1.5, 1.0) AS score
                FROM records_fts
                JOIN records ON records.record_id = records_fts.record_id
                WHERE records_fts MATCH ?{source_clause}
                ORDER BY score ASC
                LIMIT ?
                """,
                params,
            ).fetchall()
            for row in rows:
                if row["record_id"] in seen:
                    continue
                candidates.append(row_to_result(row))
                seen.add(row["record_id"])
            if len(candidates) >= limit:
                break

    grouped: dict[str, int] = {}
    results: list[SearchResult] = []
    for result in sorted(candidates, key=lambda item: item.score):
        source_count = grouped.get(result.source_database, 0)
        if source_count >= per_source_limit:
            continue
        results.append(result)
        grouped[result.source_database] = source_count + 1
        if len(results) >= limit:
            break
    return results


def show_record(db_path: Path, record_id: str) -> SearchResult | None:
    with sqlite3.connect(db_path.resolve().as_uri() + "?mode=ro", uri=True) as conn:
        conn.row_factory = sqlite3.Row
        row = conn.execute(
            "SELECT records.*, 0.0 AS score FROM records WHERE record_id = ?",
            (record_id,),
        ).fetchone()
    return row_to_result(row) if row else None


def describe_sources(db_path: Path) -> list[sqlite3.Row]:
    with sqlite3.connect(db_path.resolve().as_uri() + "?mode=ro", uri=True) as conn:
        conn.row_factory = sqlite3.Row
        return conn.execute(
            "SELECT source_database, description, record_count FROM sources ORDER BY source_database"
        ).fetchall()


def format_result(result: SearchResult, index: int) -> str:
    description = result.description[:500] + ("..." if len(result.description) > 500 else "")
    lines = [
        f"[{index}] {result.record_id}",
        f"Source: {result.source_database} | Type: {result.entity_type}",
        f"Entity: {result.primary_name or '-'} | Gene: {result.gene_name or '-'} | UniProt: {result.uniprot_id or '-'}",
        f"Organism: {result.organism or '-'}",
        f"Condensate/MLO: {result.condensate or '-'}",
        f"Role/Evidence: {result.llps_role or '-'} / {result.evidence_type or '-'}",
        f"PMIDs: {result.pmids or '-'}",
        f"Summary: {description or '-'}",
        f"Raw: {result.source_file}" + (f" row {result.source_row}" if result.source_row else ""),
    ]
    return "\n".join(lines)


def search_main(args: argparse.Namespace) -> int:
    results = search_records(
        args.db,
        args.query,
        source=args.source,
        limit=args.limit,
        per_source_limit=args.per_source_limit,
    )
    if not results:
        print("No matches.")
        return 1
    for index, result in enumerate(results, start=1):
        print(format_result(result, index))
        print()
    return 0


def show_main(args: argparse.Namespace) -> int:
    result = show_record(args.db, args.record_id)
    if result is None:
        print(f"Record not found: {args.record_id}")
        return 1
    print(format_result(result, 1))
    print("\nRaw JSON:")
    print(json.dumps(result.raw, ensure_ascii=False, indent=2))
    return 0


def describe_main(args: argparse.Namespace) -> int:
    for row in describe_sources(args.db):
        print(f"{row['source_database']} ({row['record_count']} records)")
        print(f"  {row['description']}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Query the source database SQLite index.")
    subparsers = parser.add_subparsers(dest="command", required=True)

    search = subparsers.add_parser("search", help="Search all indexed source databases.")
    search.add_argument("query")
    search.add_argument("--db", type=Path, default=DEFAULT_DB_PATH)
    search.add_argument("--source")
    search.add_argument("--limit", type=int, default=20)
    search.add_argument("--per-source-limit", type=int, default=3)
    search.set_defaults(func=search_main)

    show = subparsers.add_parser("show", help="Show one normalized record and its raw JSON.")
    show.add_argument("record_id")
    show.add_argument("--db", type=Path, default=DEFAULT_DB_PATH)
    show.set_defaults(func=show_main)

    describe = subparsers.add_parser("describe", help="List indexed source databases.")
    describe.add_argument("--db", type=Path, default=DEFAULT_DB_PATH)
    describe.set_defaults(func=describe_main)

    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
