"""Read-only queries over the local PhaSeAgent structured database snapshot."""

from __future__ import annotations

import argparse
import json
import os
import sqlite3
import sys
from dataclasses import asdict
from pathlib import Path
from typing import Any


def _skill_dir() -> Path:
    # scripts/sdb.py -> scripts -> <skill root>
    return Path(__file__).resolve().parent.parent


def _root() -> Path:
    return Path(os.environ.get("PHASEAGENT_APP_DIR") or os.environ.get("PHASEAGENT_ROOT") or _skill_dir().parent.parent)


def _db_path() -> Path:
    env = os.environ.get("PHASEAGENT_SDB")
    if env:
        return Path(env)
    datalake_root = os.environ.get("PHASEAGENT_DATALAKE_ROOT", "").strip()
    if datalake_root:
        for rel in (
            "llps/data/sdb/source_db_index.sqlite3",
            "llps/source_db_index.sqlite3",
            "llps/sdb/source_db_index.sqlite3",
        ):
            cand = Path(datalake_root) / rel
            if cand.exists():
                return cand
    # Portable bundle: DB ships alongside the skill under data/.
    local = _skill_dir() / "data" / "source_db_index.sqlite3"
    if local.exists():
        return local
    project = _skill_dir().parent.parent / "resources/phase-separation/data/sdb/source_db_index.sqlite3"
    if project.exists():
        return project
    return _root() / "resources/phase-separation/data/sdb/source_db_index.sqlite3"


def _import_query() -> Any:
    """Import the source-db query helpers. Prefer the copy vendored next to this
    script (portable bundle); fall back to the PhaSeAgent repo layout."""
    scripts_dir = str(_skill_dir() / "scripts")
    if scripts_dir not in sys.path:
        sys.path.insert(0, scripts_dir)
    try:
        import query_source_db_index as q  # vendored copy
        return q
    except ImportError:
        _ensure_path_for_imports()
        from scripts.source_dbs import query_source_db_index as q  # in-repo layout
        return q


def _ensure_path_for_imports() -> None:
    root = str(_root())
    if root not in sys.path:
        sys.path.insert(0, root)


def _emit(payload: Any, *, as_text: bool = False, text_fn: Any = None) -> None:
    if as_text and text_fn is not None:
        text_fn(payload)
        return
    json.dump(payload, sys.stdout, ensure_ascii=False, indent=2, default=str)
    sys.stdout.write("\n")


def _truncate(text: str, limit: int) -> str:
    if not text or limit <= 0:
        return text or ""
    return text if len(text) <= limit else text[: limit - 1].rstrip() + "…"


# Disease abbreviation ↔ full-name aliases. Source DBs (esp. PhaSeDis) store
# disease names as full Latin/Greek strings ("amyotrophic lateral sclerosis"),
# so FTS5 queries with short forms ("ALS", "AD") return zero. Expanding the
# query on the way in fixes the recall without rebuilding the index.
DISEASE_ALIASES: dict[str, list[str]] = {
    "als":         ["amyotrophic lateral sclerosis", "amyotrophic-lateral-sclerosis"],
    "ad":          ["alzheimer", "alzheimer's", "alzheimers"],
    "alzheimer":   ["alzheimer", "alzheimer's", "alzheimers"],
    "pd":          ["parkinson", "parkinson's", "parkinsons"],
    "parkinson":   ["parkinson", "parkinson's", "parkinsons"],
    "ftd":         ["frontotemporal dementia", "frontotemporal-dementia", "FTLD"],
    "ftld":        ["frontotemporal lobar degeneration", "frontotemporal-lobar-degeneration", "FTD"],
    "hd":          ["huntington", "huntington's", "huntingtons"],
    "huntington":  ["huntington", "huntington's", "huntingtons"],
    "sma":         ["spinal muscular atrophy"],
    "sca":         ["spinocerebellar ataxia"],
    "cjd":         ["creutzfeldt-jakob", "creutzfeldt jakob"],
    "ms":          ["multiple sclerosis"],
    "neurodegeneration": ["neurodegenerative", "neurodegeneration"],
}


def _expand_disease_aliases(query: str) -> str:
    """If the query exactly matches a disease abbreviation, broaden it via
    FTS5 OR-syntax so full-name records in description/biology fields hit."""
    tokens = query.strip().split()
    if not tokens:
        return query
    expanded_parts: list[str] = []
    changed = False
    for tok in tokens:
        key = tok.strip(",.;()[]").lower()
        if key in DISEASE_ALIASES:
            variants = [tok] + DISEASE_ALIASES[key]
            # Wrap each variant in quotes so FTS treats multi-word phrases atomically.
            quoted = [f'"{v}"' if " " in v else v for v in variants]
            expanded_parts.append("(" + " OR ".join(quoted) + ")")
            changed = True
        else:
            expanded_parts.append(tok)
    if not changed:
        return query
    return " ".join(expanded_parts)


def _result_to_dict(r: Any, *, desc_chars: int = 400) -> dict[str, Any]:
    d = asdict(r) if hasattr(r, "__dataclass_fields__") else dict(r)
    d["description"] = _truncate(d.get("description", "") or "", desc_chars)
    # Drop heavy raw payload from default output; users can re-fetch via `get`.
    d.pop("raw", None)
    return d


def cmd_search(args: argparse.Namespace) -> int:
    search_records = _import_query().search_records

    db = _db_path()
    if not db.exists():
        print(f"missing index at {db}", file=sys.stderr)
        return 2
    effective_query = args.query if args.no_alias else _expand_disease_aliases(args.query)
    alias_applied = effective_query != args.query
    results = search_records(
        db,
        effective_query,
        source=args.source,
        limit=args.limit,
        per_source_limit=args.per_source_limit,
    )
    payload = [_result_to_dict(r, desc_chars=args.desc_chars) for r in results]
    if args.text:
        if alias_applied:
            print(f"# disease alias expanded: '{args.query}' → '{effective_query}'")
        for i, r in enumerate(payload, 1):
            print(f"[{i}] {r['record_id']}  ({r['source_database']})")
            print(f"    {r['primary_name'] or '-'}  gene={r['gene_name'] or '-'}  uniprot={r['uniprot_id'] or '-'}")
            if r["condensate"]:
                print(f"    condensate={r['condensate']}  role={r['llps_role']}  evidence={r['evidence_type']}")
            if r["description"]:
                print(f"    {r['description']}")
            print()
    else:
        meta: dict[str, Any] = {"count": len(payload), "query": args.query, "results": payload}
        if alias_applied:
            meta["expanded_query"] = effective_query
        _emit(meta)
    return 0 if payload else 1


def cmd_get(args: argparse.Namespace) -> int:
    show_record = _import_query().show_record

    db = _db_path()
    result = show_record(db, args.record_id)
    if result is None:
        print(f"record not found: {args.record_id}", file=sys.stderr)
        return 1
    d = asdict(result)
    _emit(d)
    return 0


def cmd_by_uniprot(args: argparse.Namespace) -> int:
    db = _db_path()
    if not db.exists():
        print(f"missing index at {db}", file=sys.stderr)
        return 2
    accession = args.accession.strip().upper()
    with sqlite3.connect(db.resolve().as_uri() + "?mode=ro", uri=True) as conn:
        conn.row_factory = sqlite3.Row
        rows = conn.execute(
            """
            SELECT record_id, source_database, primary_name, gene_name, organism,
                   condensate, llps_role, evidence_type, pmids, description, source_file
            FROM records
            WHERE UPPER(uniprot_id) = ?
            ORDER BY source_database
            """,
            (accession,),
        ).fetchall()
    payload = [dict(r) for r in rows]
    for r in payload:
        r["description"] = _truncate(r["description"] or "", args.desc_chars)
    by_db: dict[str, int] = {}
    for r in payload:
        by_db[r["source_database"]] = by_db.get(r["source_database"], 0) + 1
    if args.text:
        if not payload:
            print(f"no records for UniProt {accession}")
        else:
            print(f"UniProt {accession}: {len(payload)} records across {len(by_db)} databases")
            for src, count in sorted(by_db.items()):
                print(f"  {src}: {count}")
            print()
            for i, r in enumerate(payload[: args.limit], 1):
                print(f"[{i}] {r['record_id']}  ({r['source_database']})")
                print(f"    {r['primary_name'] or '-'} | condensate={r['condensate'] or '-'} | role={r['llps_role'] or '-'}")
                if r["description"]:
                    print(f"    {r['description']}")
                print()
    else:
        _emit({
            "accession": accession,
            "total": len(payload),
            "by_database": by_db,
            "records": payload[: args.limit],
        })
    return 0 if payload else 1


def cmd_by_gene(args: argparse.Namespace) -> int:
    db = _db_path()
    gene = args.gene.strip()
    with sqlite3.connect(db.resolve().as_uri() + "?mode=ro", uri=True) as conn:
        conn.row_factory = sqlite3.Row
        params: list[Any] = [gene.upper()]
        org_clause = ""
        if args.organism:
            org_clause = " AND LOWER(organism) LIKE ?"
            params.append(f"%{args.organism.lower()}%")
        rows = conn.execute(
            f"""
            SELECT record_id, source_database, primary_name, gene_name, uniprot_id,
                   organism, condensate, llps_role, evidence_type, pmids, description
            FROM records
            WHERE UPPER(gene_name) = ?{org_clause}
            ORDER BY source_database
            LIMIT ?
            """,
            params + [args.limit],
        ).fetchall()
    payload = [dict(r) for r in rows]
    for r in payload:
        r["description"] = _truncate(r["description"] or "", args.desc_chars)
    _emit({"gene": gene, "organism_filter": args.organism, "count": len(payload), "records": payload})
    return 0 if payload else 1


def cmd_by_condensate(args: argparse.Namespace) -> int:
    db = _db_path()
    name = args.name.strip().lower()
    # Prefer the new condensate_tags column (P2 fix); it aggregates RNAgranuleDB,
    # CDCODE.function and MLOsMetaDB.mlos so coverage matches what baseline SQL
    # would find. Fall back to the old condensate-column LIKE if the migration
    # hasn't been run.
    tag = name.replace(" ", "_")
    with sqlite3.connect(db.resolve().as_uri() + "?mode=ro", uri=True) as conn:
        conn.row_factory = sqlite3.Row
        cols = [r[1] for r in conn.execute("PRAGMA table_info(records)").fetchall()]
        if "condensate_tags" in cols:
            rows = conn.execute(
                """
                SELECT record_id, source_database, primary_name, gene_name, uniprot_id,
                       organism, condensate, llps_role, evidence_type, pmids
                FROM records
                WHERE condensate_tags LIKE ?
                ORDER BY source_database, primary_name
                LIMIT ?
                """,
                (f"%{tag}%", args.limit),
            ).fetchall()
        else:
            name_variants = {name, name.replace(" ", "_"), name.replace("_", " ")}
            clauses = " OR ".join("LOWER(condensate) LIKE ?" for _ in name_variants)
            params: list[Any] = [f"%{v}%" for v in name_variants]
            rows = conn.execute(
                f"""
                SELECT record_id, source_database, primary_name, gene_name, uniprot_id,
                       organism, condensate, llps_role, evidence_type, pmids
                FROM records
                WHERE {clauses}
                ORDER BY source_database, primary_name
                LIMIT ?
                """,
                params + [args.limit],
            ).fetchall()
    payload = [dict(r) for r in rows]
    # Deduplicate by (uniprot_id or primary_name) — the same protein
    # often appears in multiple databases for the same condensate.
    seen: set[str] = set()
    members: list[dict[str, Any]] = []
    for r in payload:
        key = (r["uniprot_id"] or r["primary_name"] or "").upper()
        if key and key in seen:
            continue
        seen.add(key)
        members.append(r)
    if args.text:
        print(f"condensate ~ '{name}': {len(payload)} raw records, {len(members)} unique members")
        for i, r in enumerate(members, 1):
            print(f"  {i:3d}. {r['primary_name'] or '-':30s}  gene={r['gene_name'] or '-':12s}  uniprot={r['uniprot_id'] or '-':10s}  role={r['llps_role'] or '-'}")
    else:
        _emit({
            "condensate_query": name,
            "raw_count": len(payload),
            "unique_count": len(members),
            "members": members,
        })
    return 0 if members else 1


def cmd_list_dbs(args: argparse.Namespace) -> int:
    describe_sources = _import_query().describe_sources

    rows = describe_sources(_db_path())
    payload = [
        {"source_database": r["source_database"], "record_count": r["record_count"], "description": r["description"]}
        for r in rows
    ]
    if args.text:
        for r in payload:
            print(f"{r['source_database']:15s}  {r['record_count']:>7,} records")
            print(f"                 {r['description']}")
    else:
        _emit({"databases": payload, "total_records": sum(r["record_count"] for r in payload)})
    return 0


def cmd_intersect(args: argparse.Namespace) -> int:
    """Cross-database intersection on `uniprot_id`. Group records by UniProt
    accession, then filter on which source DBs they appear in, plus role /
    organism / evidence constraints. The S3 use case ("proteins supported by
    both in vitro and in vivo evidence") boils down to: appear in at least one
    in-vitro library (e.g. llpsdb) AND at least one curated cellular library
    (e.g. drllps/phasepDB), with role=driver/scaffold and organism=human.

    Filters semantics:
      --any-of / --all-of : per-protein DB membership (computed post-group)
      --role / --organism / --condensate : per-protein OR over its records —
        only one record needs to satisfy these for the protein to qualify.
        This avoids dropping proteins whose role is reported by only one
        contributing DB (phasepDB stores 'summary' for many entries while
        drllps stores the real 'Scaffold' label).
    """
    db = _db_path()
    if not db.exists():
        print(f"missing index at {db}", file=sys.stderr)
        return 2
    any_of = [s.strip() for s in (args.any_of or "").split(",") if s.strip()]
    all_of = [s.strip() for s in (args.all_of or "").split(",") if s.strip()]
    role_terms = [r.strip().lower() for r in (args.role or "").split(",") if r.strip()]
    organism_lc = args.organism.lower() if args.organism else None
    condensate_lc = args.condensate.lower() if args.condensate else None
    cond_variants = (
        {condensate_lc, condensate_lc.replace(" ", "_"), condensate_lc.replace("_", " ")}
        if condensate_lc else set()
    )

    with sqlite3.connect(db.resolve().as_uri() + "?mode=ro", uri=True) as conn:
        conn.row_factory = sqlite3.Row
        rows = conn.execute(
            """
            SELECT uniprot_id, source_database, primary_name, gene_name,
                   organism, llps_role, condensate, pmids
            FROM records
            WHERE uniprot_id != ''
            """
        ).fetchall()

    by_protein: dict[str, dict[str, Any]] = {}
    for r in rows:
        u = r["uniprot_id"]
        bucket = by_protein.setdefault(u, {
            "uniprot_id": u, "dbs": set(), "names": set(), "genes": set(),
            "organisms": set(), "roles": set(), "condensates": set(), "pmids": set(),
            "role_matches": False, "organism_matches": False, "condensate_matches": False,
        })
        bucket["dbs"].add(r["source_database"])
        if r["primary_name"]: bucket["names"].add(r["primary_name"])
        if r["gene_name"]:    bucket["genes"].add(r["gene_name"])
        if r["organism"]:     bucket["organisms"].add(r["organism"])
        if r["llps_role"]:    bucket["roles"].add(r["llps_role"])
        if r["condensate"]:   bucket["condensates"].add(r["condensate"])
        for p in (r["pmids"] or "").split(","):
            p = p.strip()
            if p.isdigit():
                bucket["pmids"].add(p)
        if role_terms and any(t in (r["llps_role"] or "").lower() for t in role_terms):
            bucket["role_matches"] = True
        if organism_lc and organism_lc in (r["organism"] or "").lower():
            bucket["organism_matches"] = True
        if cond_variants and any(v in (r["condensate"] or "").lower() for v in cond_variants):
            bucket["condensate_matches"] = True

    matches: list[dict[str, Any]] = []
    for u, b in by_protein.items():
        if any_of and not (b["dbs"] & set(any_of)):
            continue
        if all_of and not set(all_of).issubset(b["dbs"]):
            continue
        if role_terms and not b["role_matches"]:
            continue
        if organism_lc and not b["organism_matches"]:
            continue
        if cond_variants and not b["condensate_matches"]:
            continue
        matches.append({
            "uniprot_id": u,
            "names": sorted(b["names"])[:3],
            "genes": sorted(b["genes"])[:3],
            "organism": sorted(b["organisms"])[0] if b["organisms"] else "",
            "in_databases": sorted(b["dbs"]),
            "db_count": len(b["dbs"]),
            "roles": sorted(b["roles"]),
            "condensates": sorted(b["condensates"])[:5],
            "sample_pmids": sorted(b["pmids"])[:5],
        })
    matches.sort(key=lambda m: (-m["db_count"], m["uniprot_id"]))
    matches = matches[: args.limit]

    if args.text:
        flags = []
        if any_of: flags.append(f"any_of={','.join(any_of)}")
        if all_of: flags.append(f"all_of={','.join(all_of)}")
        if role_terms: flags.append(f"role={','.join(role_terms)}")
        if args.organism: flags.append(f"organism={args.organism}")
        if args.condensate: flags.append(f"condensate={args.condensate}")
        print(f"# intersect: {len(matches)} proteins ({' | '.join(flags) or 'no constraints'})")
        for i, m in enumerate(matches, 1):
            label = m["genes"][0] if m["genes"] else (m["names"][0] if m["names"] else "-")
            print(f"[{i:2d}] {m['uniprot_id']}  {label}  ({m['organism']})")
            print(f"     dbs={','.join(m['in_databases'])}  roles={','.join(m['roles']) or '-'}")
            if m["condensates"]:
                print(f"     condensates={','.join(m['condensates'])}")
            if m["sample_pmids"]:
                print(f"     pmids={','.join(m['sample_pmids'])}")
    else:
        _emit({
            "constraints": {
                "any_of": any_of, "all_of": all_of, "role": role_terms,
                "organism": args.organism, "condensate": args.condensate,
            },
            "count": len(matches),
            "proteins": matches,
        })
    return 0 if matches else 1


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="sdb", description="PhaSeAgent source-database CLI (local databases aggregated)")
    sub = p.add_subparsers(dest="cmd", required=True)
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--text", action="store_true", help="human-readable output (default: JSON)")

    s = sub.add_parser("search", help="full-text search across indexed databases", parents=[common])
    s.add_argument("query")
    s.add_argument("--source", help="restrict to one source DB (e.g. LLPSDB, PhaSepDB)")
    s.add_argument("--limit", type=int, default=15)
    s.add_argument("--per-source-limit", type=int, default=3)
    s.add_argument("--desc-chars", type=int, default=400)
    s.add_argument("--no-alias", action="store_true", help="disable disease abbreviation expansion (ALS → amyotrophic lateral sclerosis, etc.)")
    s.set_defaults(func=cmd_search)

    g = sub.add_parser("get", help="fetch one record by record_id (includes raw JSON)", parents=[common])
    g.add_argument("record_id")
    g.set_defaults(func=cmd_get)

    u = sub.add_parser("by-uniprot", help="aggregate everything across indexed DBs for one UniProt accession", parents=[common])
    u.add_argument("accession")
    u.add_argument("--limit", type=int, default=50)
    u.add_argument("--desc-chars", type=int, default=300)
    u.set_defaults(func=cmd_by_uniprot)

    gn = sub.add_parser("by-gene", help="lookup by gene symbol (use --organism to disambiguate)", parents=[common])
    gn.add_argument("gene")
    gn.add_argument("--organism")
    gn.add_argument("--limit", type=int, default=50)
    gn.add_argument("--desc-chars", type=int, default=300)
    gn.set_defaults(func=cmd_by_gene)

    c = sub.add_parser("by-condensate", help="list unique protein members of a condensate / MLO", parents=[common])
    c.add_argument("name", help="e.g. 'stress granule', 'P-body', 'nucleolus'")
    c.add_argument("--limit", type=int, default=500)
    c.set_defaults(func=cmd_by_condensate)

    ls = sub.add_parser("list-dbs", help="list indexed source databases with record counts", parents=[common])
    ls.set_defaults(func=cmd_list_dbs)

    it = sub.add_parser("intersect", help="cross-database UniProt intersection (e.g. find proteins in BOTH llpsdb AND drllps with role=driver)", parents=[common])
    it.add_argument("--any-of", help="comma-list of source DBs; protein must appear in ≥1 of them (e.g. 'llpsdb,LLPSDB')")
    it.add_argument("--all-of", help="comma-list of source DBs; protein must appear in ALL of them (e.g. 'drllps,phasepDB')")
    it.add_argument("--role", help="comma-list of role substrings (driver, scaffold, client, regulator); case-insensitive")
    it.add_argument("--organism", help="organism substring (e.g. 'Homo sapiens', 'yeast')")
    it.add_argument("--condensate", help="condensate substring (auto handles space/underscore variants)")
    it.add_argument("--limit", type=int, default=50)
    it.set_defaults(func=cmd_intersect)

    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return args.func(args)
    except Exception as exc:
        print(f"error: {type(exc).__name__}: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
