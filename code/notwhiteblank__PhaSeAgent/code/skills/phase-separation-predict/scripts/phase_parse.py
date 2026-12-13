#!/usr/bin/env python3
"""Aggregate PhaSePred web-archive and/or local results into one report.

Inputs (any subset)::

    --raw  <web.raw.json>   raw payload from phasepred_api.py (web archive)
    --local <local.json>    user-supplied local JSON (schema in references/field-registry.md)

Output: unified JSON (default) or Markdown. The report states the data
source per block and carries the interpretation notes the phase-separation-predict
skill relays to the user (scores are in-mode relative rankings, not
calibrated probabilities; rnk is a within-species percentile; local vs web
scores are rank-consistent but not identical).
"""

from __future__ import annotations

import argparse
import json
import sys

_SCORE_KEYS = ["SaPS-8fea", "PdPS-8fea", "SaPS-10fea", "PdPS-10fea"]
_SCORE_LABEL = {
    "SaPS-8fea": "SaPS (self-assembling, 8-feature)",
    "PdPS-8fea": "PdPS (partner-dependent, 8-feature)",
    "SaPS-10fea": "SaPS (self-assembling, 10-feature)",
    "PdPS-10fea": "PdPS (partner-dependent, 10-feature)",
}


def _emit_error(code: str, message: str) -> None:
    print(json.dumps({"ok": False, "error": {"code": code, "message": message}}, ensure_ascii=False))


def _unwrap(payload: dict) -> dict:
    data = payload.get("data")
    return data if isinstance(data, dict) else payload


def _parse_web(payload: dict) -> dict:
    data = _unwrap(payload)
    phasepred = data.get("phasepred", {})
    rank = data.get("rank", {})
    methods = rank.get("method", [])
    ranks = rank.get("rank", [])
    rank_map = dict(zip(methods, ranks, strict=False))
    tools = data.get("tools", {})
    tool_summary = {}
    for name, entry in tools.items():
        single = None
        for key in ("single", "NLLR", "FCR", "Phos"):
            if key in entry:
                single = entry[key]
                break
        tool_summary[name] = {"single": single}
    return {
        "source": "web-2022-02-11",
        "entry": data.get("entry"),
        "entry_name": data.get("entry_name"),
        "gene_names": data.get("gene_names"),
        "organism": data.get("organism"),
        "status": data.get("status"),
        "phasepred": {k: phasepred.get(k) for k in _SCORE_KEYS},
        "phasepred_rnk": {f"{k}_rnk": phasepred.get(f"{k}_rnk") for k in _SCORE_KEYS},
        "rank": rank_map,
        "tools": tool_summary,
    }


def _parse_local(payload: dict) -> dict:
    return {
        "source": "local-v0.9.0-retrained",
        "entry": payload.get("UniprotEntry"),
        "phasepred": payload.get("phasepred", {}),
        "features": payload.get("features", {}),
        "tools": payload.get("tools", {}),
        "rank": None,
        "phasepred_rnk": None,
    }


def _render_md(report: dict) -> str:
    lines = ["# PhaSePred 相分离预测报告", ""]
    for block in report["blocks"]:
        src = block["source"]
        lines.append(f"## 数据来源:`{src}`")
        if block.get("entry_name"):
            lines.append(
                f"- 蛋白:`{block.get('entry')}` ({block.get('entry_name')}, "
                f"{block.get('organism')}, {block.get('status')})"
            )
        lines.append("")
        lines.append("| 模式 | 分数 |" + (" 百分位 rnk |" if block.get("phasepred_rnk") else ""))
        lines.append("|--- |--- |" + ("--- |" if block.get("phasepred_rnk") else ""))
        pp = block.get("phasepred", {})
        rnk = block.get("phasepred_rnk") or {}
        for key in _SCORE_KEYS:
            score = pp.get(key)
            score_s = f"{score:.6g}" if isinstance(score, (int, float)) else "—"
            if block.get("phasepred_rnk"):
                r = rnk.get(f"{key}_rnk")
                r_s = f"{r:.4g}" if isinstance(r, (int, float)) else "—"
                lines.append(f"| {_SCORE_LABEL[key]} | {score_s} | {r_s} |")
            else:
                lines.append(f"| {_SCORE_LABEL[key]} | {score_s} |")
        if block.get("rank"):
            lines.append("")
            lines.append("12 方法物种内百分位 rank(web 存档):")
            for method, r in block["rank"].items():
                if isinstance(r, (int, float)):
                    lines.append(f"- {method}: {r:.4g}")
        if block.get("tools"):
            lines.append("")
            lines.append("工具摘要值:")
            for name, entry in block["tools"].items():
                single = entry.get("single")
                if single is not None:
                    lines.append(f"- {name}: {single:.6g}")
        lines.append("")
    lines.append("## 解读")
    lines.extend(
        [
            "- 分数是**模式内相对排序**,不是校准概率;跨模式不可直接比大小。",
            "- `rnk`/`rank` 是**物种内百分位**(0-1,越大越靠前),用于跨蛋白比较。",
            "- 本地重训模型与 web 存档分别记录版本;不假定原始分数、排序或背景分位一致。",
        ]
    )
    return "\n".join(lines) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", help="web raw JSON path")
    parser.add_argument("--local", help="local JSON path")
    parser.add_argument("--format", choices=["json", "md"], default="json")
    parser.add_argument("--output", help="write to file instead of stdout")
    args = parser.parse_args()

    if not args.raw and not args.local:
        _emit_error("missing_input", "Provide --raw and/or --local.")
        sys.exit(1)

    blocks = []
    if args.raw:
        try:
            payload = json.load(open(args.raw, encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            _emit_error("file_not_found", f"--raw: {exc}")
            sys.exit(1)
        blocks.append(_parse_web(payload))
    if args.local:
        try:
            payload = json.load(open(args.local, encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            _emit_error("file_not_found", f"--local: {exc}")
            sys.exit(1)
        blocks.append(_parse_local(payload))

    report = {"ok": True, "blocks": blocks}
    if args.format == "md":
        text = _render_md(report)
    else:
        text = json.dumps(report, ensure_ascii=False, indent=2)

    if args.output:
        with open(args.output, "w", encoding="utf-8") as fh:
            fh.write(text + "\n")
    else:
        print(text)


if __name__ == "__main__":
    main()
