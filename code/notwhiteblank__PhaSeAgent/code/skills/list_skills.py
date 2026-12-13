#!/usr/bin/env python3
"""Recursively collect SKILL.md files and generate a markdown catalog."""

import argparse
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import yaml

SKIP_DIRS = {".git", ".pytest_cache", "__pycache__", "node_modules", ".venv", "venv"}


def find_skill_files(root: Path):
    for path in sorted(root.rglob("SKILL.md")):
        if any(part in SKIP_DIRS for part in path.parts):
            continue
        yield path


def parse_frontmatter(path: Path) -> dict:
    text = path.read_text(encoding="utf-8", errors="replace")
    meta = {}
    if text.startswith("---"):
        parts = text.split("---", 2)
        if len(parts) >= 3:
            try:
                loaded = yaml.safe_load(parts[1])
                if isinstance(loaded, dict):
                    meta = loaded
            except yaml.YAMLError:
                pass
    if not meta.get("name"):
        meta["name"] = path.parent.name
    return meta


def escape_md(text: str) -> str:
    return str(text).replace("|", "\\|").replace("\n", " ").strip()


def build_catalog(root: Path):
    skills = []
    for path in find_skill_files(root):
        meta = parse_frontmatter(path)
        rel_dir = path.parent.relative_to(root)
        parts = rel_dir.parts if str(rel_dir) != "." else (root.name,)
        category = parts[0] if len(parts) > 1 else "(root)"
        skills.append({
            "name": meta.get("name", path.parent.name),
            "description": meta.get("description", ""),
            "path": path.relative_to(root),
            "category": category,
            "subcategory": "/".join(parts[1:-1]) if len(parts) > 2 else (parts[-1] if len(parts) == 2 else ""),
            "meta": meta,
        })
    return skills


def render_markdown(root: Path, skills: list) -> str:
    by_cat = defaultdict(list)
    for s in skills:
        by_cat[s["category"]].append(s)

    lines = [
        "# Skills Catalog",
        "",
        f"> Auto-generated from `{root}` on {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')} — {len(skills)} skills",
        "",
        "## Categories",
        "",
    ]
    for cat in sorted(by_cat):
        anchor = cat.lower().replace(" ", "-").replace("/", "")
        lines.append(f"- [{cat}](#{anchor}) ({len(by_cat[cat])})")
    lines.append("")

    for cat in sorted(by_cat):
        lines += [f"## {cat}", ""]
        by_sub = defaultdict(list)
        for s in by_cat[cat]:
            by_sub[s["subcategory"]].append(s)
        for sub in sorted(by_sub):
            if sub:
                lines += [f"### {sub}", ""]
            lines += ["| Name | Description | Path |", "| --- | --- | --- |"]
            for s in by_sub[sub]:
                lines.append(
                    f"| `{escape_md(s['name'])}` | {escape_md(s['description'])} | `{s['path'].as_posix()}` |"
                )
            lines.append("")
    return "\n".join(lines).rstrip() + "\n"


def main():
    ap = argparse.ArgumentParser(description="Generate a markdown catalog of SKILL.md files")
    ap.add_argument("root", nargs="?", default=".", help="directory to scan recursively (default: current dir)")
    ap.add_argument("-o", "--output", default=None, help="output markdown file (default: stdout)")
    args = ap.parse_args()

    root = Path(args.root).resolve()
    if not root.is_dir():
        print(f"error: {root} is not a directory", file=sys.stderr)
        sys.exit(1)

    md = render_markdown(root, build_catalog(root))
    if args.output:
        Path(args.output).write_text(md, encoding="utf-8")
        print(f"wrote {args.output}", file=sys.stderr)
    else:
        sys.stdout.write(md)


if __name__ == "__main__":
    main()
