import argparse
import json
import sys
from pathlib import Path

_SPECIES_SUFFIX = " - Homo sapiens (human)"


def _emit_error(code, message):
    print(json.dumps({"ok": False, "error": {"code": code, "message": message}}, ensure_ascii=False))


def _read_lines(path):
    return [line.rstrip("\n") for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def resolve_kegg(query, find_path):
    query_l = query.strip().lower()
    candidates = []
    for line in _read_lines(find_path):
        parts = line.split("\t")
        if len(parts) < 2:
            continue
        gene_id, rest = parts[0], parts[1]
        if not gene_id.startswith("hsa:"):
            continue
        symbols_part, _, description = rest.partition(";")
        symbols = [s.strip() for s in symbols_part.split(",") if s.strip()]
        if not symbols:
            continue
        exact = symbols[0].lower() == query_l
        candidates.append(
            {
                "gene_id": gene_id,
                "symbols": symbols,
                "description": description.strip(),
                "exact": exact,
            }
        )
    candidates.sort(key=lambda c: (not c["exact"], c["gene_id"]))
    return candidates


def parse_kegg_link(link_path):
    pathway_ids = []
    for line in _read_lines(link_path):
        parts = line.split("\t")
        if len(parts) < 2:
            continue
        target = parts[1].strip()
        if target.startswith("path:"):
            target = target[len("path:"):]
        if target and target not in pathway_ids:
            pathway_ids.append(target)
    return sorted(pathway_ids)


def parse_kegg_names(names_path):
    names = {}
    for line in _read_lines(names_path):
        pathway_id, _, name = line.partition("\t")
        pathway_id = pathway_id.strip()
        if not pathway_id:
            continue
        name = name.strip()
        if name.endswith(_SPECIES_SUFFIX):
            name = name[: -len(_SPECIES_SUFFIX)]
        names[pathway_id] = name
    return names


def parse_reactome_pathways(path):
    data = json.loads(path.read_text(encoding="utf-8"))
    if isinstance(data, dict):
        raise ValueError("unexpected Reactome response (expected a JSON array)")
    seen = {}
    for item in data:
        st_id = item.get("stId")
        if not st_id or st_id in seen:
            continue
        seen[st_id] = {
            "st_id": st_id,
            "name": item.get("displayName"),
            "db_id": item.get("dbId"),
            "is_in_disease": bool(item.get("isInDisease")),
            "is_inferred": bool(item.get("isInferred")),
            "max_depth": item.get("maxDepth"),
            "species": item.get("speciesName"),
        }
    entries = sorted(seen.values(), key=lambda e: (e["name"] or "").lower())
    return entries


def parse_reactome_reactions(path):
    data = json.loads(path.read_text(encoding="utf-8"))
    if isinstance(data, dict):
        raise ValueError("unexpected Reactome response (expected a JSON array)")
    seen = {}
    for item in data:
        st_id = item.get("stId")
        if not st_id or st_id in seen:
            continue
        seen[st_id] = {
            "st_id": st_id,
            "name": item.get("displayName"),
            "is_in_disease": bool(item.get("isInDisease")),
        }
    return sorted(seen.values(), key=lambda e: (e["name"] or "").lower())


def _md_table(headers, rows):
    out = ["| " + " | ".join(headers) + " |", "| " + " | ".join("---" for _ in headers) + " |"]
    for row in rows:
        out.append("| " + " | ".join("" if cell is None else str(cell) for cell in row) + " |")
    return "\n".join(out)


def build_result(gene, kegg_gene_id, kegg_pathways, reactome_pathways, reactome_reactions):
    result = {
        "ok": True,
        "gene": gene,
        "kegg": None,
        "reactome": None,
    }
    if kegg_pathways is not None:
        result["kegg"] = {"gene_id": kegg_gene_id, "pathways": kegg_pathways}
    if reactome_pathways is not None:
        result["reactome"] = {"pathways": reactome_pathways}
        if reactome_reactions is not None:
            result["reactome"]["reactions"] = reactome_reactions
    return result


def render_markdown(result):
    parts = [f"# Pathway Annotation: {result['gene']}"]
    kegg = result.get("kegg")
    if kegg is not None:
        header = f"## KEGG Pathways ({len(kegg['pathways'])})"
        if kegg.get("gene_id"):
            header += f" — gene {kegg['gene_id']}"
        rows = [(p["pathway_id"], p["name"]) for p in kegg["pathways"]]
        parts.append(header + ("\n\n" + _md_table(["Pathway ID", "Name"], rows) if rows else "\n\n无数据"))
    reactome = result.get("reactome")
    if reactome is not None:
        pathways = reactome["pathways"]
        rows = [
            (
                p["st_id"],
                p["name"],
                "yes" if p["is_in_disease"] else "",
                "yes" if p["is_inferred"] else "",
            )
            for p in pathways
        ]
        parts.append(
            f"## Reactome Pathways ({len(pathways)})\n\n"
            + (_md_table(["stId", "Name", "Disease", "Inferred"], rows) if rows else "无数据")
        )
        reactions = reactome.get("reactions")
        if reactions is not None:
            rows = [(r["st_id"], r["name"], "yes" if r["is_in_disease"] else "") for r in reactions]
            parts.append(
                f"## Reactome Reactions ({len(reactions)})\n\n"
                + (_md_table(["stId", "Name", "Disease"], rows) if rows else "无数据")
            )
    return "\n\n".join(parts) + "\n"


def build_summary(result):
    summary = {"gene": result["gene"]}
    kegg = result.get("kegg")
    if kegg is not None:
        summary["kegg_gene_id"] = kegg.get("gene_id")
        summary["kegg_pathway_count"] = len(kegg["pathways"])
    reactome = result.get("reactome")
    if reactome is not None:
        summary["reactome_pathway_count"] = len(reactome["pathways"])
        summary["reactome_disease_pathway_count"] = sum(
            1 for p in reactome["pathways"] if p["is_in_disease"]
        )
        if reactome.get("reactions") is not None:
            summary["reactome_reaction_count"] = len(reactome["reactions"])
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(prog="pathway_parse")
    parser.add_argument("--gene")
    parser.add_argument("--resolve-kegg", metavar="FIND_FILE", help="解析 KEGG find/genes 结果")
    parser.add_argument("--kegg-link")
    parser.add_argument("--kegg-names")
    parser.add_argument("--kegg-gene-id")
    parser.add_argument("--reactome-pathways")
    parser.add_argument("--reactome-reactions")
    parser.add_argument("--format", default="json")
    parser.add_argument("--out")
    args = parser.parse_args(argv)

    if args.resolve_kegg:
        if not args.gene:
            _emit_error("missing_gene", "--resolve-kegg 需要 --gene 指定查询符号")
            return 2
        path = Path(args.resolve_kegg)
        if not path.exists():
            _emit_error("file_not_found", f"File not found: {path}")
            return 2
        candidates = resolve_kegg(args.gene, path)
        print(
            json.dumps(
                {"ok": True, "query": args.gene, "candidates": candidates}, ensure_ascii=False
            )
        )
        return 0

    if not (args.kegg_link or args.reactome_pathways):
        _emit_error(
            "no_input",
            "至少提供 --kegg-link 或 --reactome-pathways 之一(解析 KEGG find 用 --resolve-kegg)",
        )
        return 2
    if args.format not in ("json", "md"):
        _emit_error("unsupported_format", f"暂不支持输出格式: {args.format}")
        return 2

    try:
        kegg_pathways = None
        kegg_gene_id = args.kegg_gene_id
        if args.kegg_link:
            link_path = Path(args.kegg_link)
            if not link_path.exists():
                _emit_error("file_not_found", f"File not found: {link_path}")
                return 2
            pathway_ids = parse_kegg_link(link_path)
            names = {}
            if args.kegg_names:
                names_path = Path(args.kegg_names)
                if not names_path.exists():
                    _emit_error("file_not_found", f"File not found: {names_path}")
                    return 2
                names = parse_kegg_names(names_path)
            kegg_pathways = [
                {"pathway_id": pid, "name": names.get(pid)} for pid in pathway_ids
            ]
        reactome_pathways = None
        reactome_reactions = None
        if args.reactome_pathways:
            rp_path = Path(args.reactome_pathways)
            if not rp_path.exists():
                _emit_error("file_not_found", f"File not found: {rp_path}")
                return 2
            reactome_pathways = parse_reactome_pathways(rp_path)
        if args.reactome_reactions:
            rr_path = Path(args.reactome_reactions)
            if not rr_path.exists():
                _emit_error("file_not_found", f"File not found: {rr_path}")
                return 2
            reactome_reactions = parse_reactome_reactions(rr_path)
    except (json.JSONDecodeError, UnicodeDecodeError, OSError) as exc:
        _emit_error("invalid_input", str(exc))
        return 2
    except ValueError as exc:
        _emit_error("invalid_input", str(exc))
        return 2

    result = build_result(
        args.gene, kegg_gene_id, kegg_pathways, reactome_pathways, reactome_reactions
    )

    if args.out:
        if not args.gene:
            _emit_error("missing_gene", "--out 需要 --gene 指定基因名")
            return 2
        out_dir = Path(args.out)
        out_dir.mkdir(parents=True, exist_ok=True)
        md_path = out_dir / f"{args.gene}.md"
        md_path.write_text(render_markdown(result), encoding="utf-8")
        output = {
            "ok": True,
            "gene": args.gene,
            "md_path": str(md_path.resolve()),
            "summary": build_summary(result),
        }
        print(json.dumps(output, ensure_ascii=False))
        return 0

    if args.format == "md":
        sys.stdout.write(render_markdown(result))
        return 0
    print(json.dumps(result, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
