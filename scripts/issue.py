import argparse, csv, os, sys
from datetime import date as _date, timedelta
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from scripts import common  # noqa: E402

# CSV 有独立 url 列;Markdown 表把 url 折进 repo 链接,故两套列。
CSV_COLS = ["repo", "url", "language", "stars", "last_commit", "score", "one_liner"]
CSV_COLS_NOAI = ["repo", "url", "language", "stars", "last_commit"]
MD_COLS = ["repo", "language", "stars", "last_commit", "score", "one_liner"]
MD_COLS_NOAI = ["repo", "language", "stars", "last_commit"]

# GitHub Issue 正文硬上限 65536 字符;留一点余量给标题/换行。
# 526 条高分仓库约 6 万字符,不截断会让 gh issue create 直接报错。
MAX_BODY = 60000


def _cols(enabled, md):
    if md:
        return MD_COLS if enabled else MD_COLS_NOAI
    return CSV_COLS if enabled else CSV_COLS_NOAI


def _cell(r, c):
    if c == "repo":
        return r["full_name"]
    if c == "last_commit":
        return r.get("pushed_at", "")
    return r.get(c, "")


def write_csv(scored, path, enabled=True):
    cols = _cols(enabled, md=False)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(cols)
        for r in scored:
            w.writerow([_cell(r, c) for c in cols])


def _row(r, cols):
    cells = []
    for c in cols:
        if c == "repo":
            cells.append(f"[{r['full_name']}]({r['url']})")
        elif c == "score":
            cells.append(r["score"] if r.get("score") is not None else "-")
        else:
            cells.append(_cell(r, c))
    return "| " + " | ".join(str(x) for x in cells) + " |"


def _section(heading, rows, cols):
    if not rows:
        return []
    out = [f"## {heading}（{len(rows)}）", "",
           "| " + " | ".join(cols) + " |",
           "|" + "---|" * len(cols)]
    out += [_row(r, cols) for r in rows]
    out.append("")
    return out


def build_weekly_issue(scored, cfg, start, end, enabled=True):
    cols = _cols(enabled, md=True)
    # 默认只列高分仓库(与 archive/cards 的 threshold 同口径);显式 show=all 才全列。
    if enabled and str((cfg.get("issue") or {}).get("show", "high")).lower() == "high":
        min_score = int(cfg.get("llm", {}).get("min_score", 5))
        scored = [r for r in scored
                  if r.get("score") is not None and r["score"] >= min_score]
    if enabled:
        rows = sorted(scored, key=lambda r: (r["score"] is not None, r["score"] or 0), reverse=True)
    else:
        rows = sorted(scored, key=lambda r: r.get("stars") or 0, reverse=True)
    title = f"\U0001F50D 每周仓库发现 {end} · {len(rows)} 个"
    head = [f"# {title}", "", f"- 窗口:{start} → {end}", f"- 课题:{cfg.get('topic','')}", ""]
    section = _section("候选仓库", rows, cols)
    text = "\n".join(head + section) + "\n"
    if len(text) > MAX_BODY:
        text = _truncated(head, section, rows, cols)
    return title, text


def _truncated(head, section, rows, cols):
    """按行截断表格,保证正文不超过 GitHub 上限;完整列表看 CSV。"""
    header = section[:4]                      # 标题、空行、表头、分隔行
    note_worst = (f"> 已截断:正文超过 GitHub 65536 字符上限,仅显示前 {len(rows)}/{len(rows)} 条;"
                  f"完整列表见 data/weekly/ 下同日期 CSV。")
    room = MAX_BODY - len("\n".join(head + header)) - len(note_worst) - 4
    kept = []
    for r in rows:
        line = _row(r, cols)
        if len(line) + 1 > room:
            break
        kept.append(line)
        room -= len(line) + 1
    note = (f"> 已截断:正文超过 GitHub 65536 字符上限,仅显示前 {len(kept)}/{len(rows)} 条;"
            f"完整列表见 data/weekly/ 下同日期 CSV。")
    return "\n".join(head + header + kept + ["", note, ""]) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=os.path.join(common.ROOT, "config.yaml"))
    ap.add_argument("--date", default=None)
    ap.add_argument("--issue-body", required=True)
    ap.add_argument("--issue-title", required=True)
    a = ap.parse_args()
    cfg = common.load_config(a.config)
    date = a.date or common.today()
    run_day = _date.fromisoformat(date)
    # 窗口 [run-window_days, run-1],与 search/merge/cards 同源(不含运行当天)。
    start = (run_day - timedelta(days=int(cfg.get("window_days", 7)))).isoformat()
    end = (run_day - timedelta(days=1)).isoformat()
    scored = common.load_json(common.data_dir("scored", f"{date}.json"))
    enabled = bool(cfg.get("llm", {}).get("enabled", True))
    title, body = build_weekly_issue(scored, cfg, start, end, enabled=enabled)
    write_csv(scored, common.data_dir("weekly", f"{date}.csv"), enabled)
    open(a.issue_body, "w", encoding="utf-8").write(body)
    open(a.issue_title, "w", encoding="utf-8").write(title)


if __name__ == "__main__":
    main()
