import argparse, datetime as dt, os, sys, threading, time
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from scripts import common, agent, gh, archive  # noqa: E402
from scripts.agent import load_prompts  # noqa: E402

def card_record(row, card, readme="", tree="", window=None):
    rec = {"full_name": row["full_name"], "url": row.get("url", ""),
            "language": row.get("language", ""), "stars": row.get("stars", 0),
            "pushed_at": row.get("pushed_at", ""),
            "score": row["score"], "one_liner": row.get("one_liner", ""), "card": card}
    if readme:
        rec["readme"] = readme
    if tree:
        rec["tree"] = tree
    if window:
        rec["window"] = window
    return rec

def _window(date, window_days):
    """本次运行抓取的窗口 [run-window_days, run-1],与 paper 同源(不含运行当天)。

    站点(build_site._window_of)靠它把一次运行的仓库整块归入一个桶,而不是按 pushed_at 的自然周。
    """
    try:
        d = dt.date.fromisoformat((date or "")[:10])
    except ValueError:
        return None
    return {"start": (d - dt.timedelta(days=window_days)).isoformat(),
            "end": (d - dt.timedelta(days=1)).isoformat()}

# README 全文喂给 card,但超大 README(awesome-list 类可上万行)设一个宽松上限,防止撑爆上下文/成本。
_README_CAP = 40000

# 每完成这么多张 Card 就落盘一次:weekly 步骤被 timeout-minutes 杀掉时,已生成部分不会丢。
SAVE_EVERY = 25
_now = time.monotonic

def _card_context(row, fetch, fetch_tree, fetch_deps, tree=""):
    try:
        readme = fetch(row["full_name"]) or ""
    except Exception:
        readme = ""
    full_readme = readme.strip()
    readme = full_readme
    if len(readme) > _README_CAP:
        readme = readme[:_README_CAP] + "\n...(README 过长,已截断)"
    if not tree:                         # 目录树可能已由 archive.tree_text 取过,别重复调 tree API
        try:
            tree = fetch_tree(row["full_name"]) or ""
        except Exception:
            tree = ""
    try:
        deps = fetch_deps(row["full_name"]) if tree else ""
    except Exception:
        deps = ""
    parts = []
    if readme:
        parts.append(f"README:\n{readme}")
    elif (row.get("description") or "").strip():
        parts.append(f"描述:{row['description'].strip()}")
    if tree:
        parts.append(f"目录树:\n{tree}")
    if deps:
        parts.append(f"依赖/构建文件:\n{deps}")
    return "\n\n".join(parts), full_readme

def run(cfg, date, client=None, fetch=None, fetch_tree=None, fetch_deps=None, card_fn=None, tree_fn=None):
    fetch = fetch or gh.fetch_readme
    fetch_tree = fetch_tree or gh.fetch_tree
    fetch_deps = fetch_deps or gh.fetch_dep_files
    tree_fn = tree_fn or archive.tree_text
    enabled = bool(cfg.get("llm", {}).get("enabled", True))
    window = _window(date, int(cfg.get("window_days", 7)))
    scored_path = common.data_dir("scored", f"{date}.json")
    scored = common.load_json(scored_path) if os.path.exists(scored_path) else []
    if enabled:
        client = client if client is not None else agent.make_client()
        card_fn = card_fn or agent.build_code_card
        prompts = load_prompts(os.path.join(common.ROOT, "prompts.yaml"))
        model = agent.model_name()
        min_score = int(cfg.get("llm", {}).get("min_score", 5))
        keepers = archive.threshold(scored, min_score)
    else:
        # noagent:不生成 Code Card,只抓 README 喂站点;范围与归档一致(仅 watchlist)。
        keepers = [r for r in scored if common.has_source(r, "watchlist")]
        keepers.sort(key=lambda r: r.get("stars") or 0, reverse=True)

    card_cfg = cfg.get("cards", {}) or {}
    max_seconds = float(card_cfg.get("max_seconds", 0) or 0)
    deadline = _now() + max_seconds if max_seconds > 0 else None
    save_every = max(1, int(card_cfg.get("checkpoint_every", SAVE_EVERY)))
    breaker = agent.CircuitBreaker(int((cfg.get("llm") or {}).get(
        "connect_fail_limit", agent.DEFAULT_CONNECT_FAIL_LIMIT)))
    out_path = common.data_dir("cards", f"{date}.json")
    out = [card_record(r, "", window=window) for r in keepers]
    done, lock = 0, threading.Lock()

    def work(i, row):
        nonlocal done
        readme = ""
        tree = ""
        if deadline is not None and _now() >= deadline:
            res = card_record(row, "", window=window)
        else:
            try:
                if enabled:
                    breaker.check()     # 熔断后连 README/tree 都不用抓
                tree = tree_fn(row["full_name"]) or ""
                if enabled:
                    text, readme = _card_context(row, fetch, fetch_tree, fetch_deps, tree=tree)
                    if not text.strip():
                        res = card_record(row, "", readme=readme, tree=tree, window=window)
                    else:
                        kw = {"breaker": breaker} if card_fn is agent.build_code_card else {}
                        card = card_fn(client, model, prompts, text, **kw).get("card", "")
                        res = card_record(row, card, readme=readme, tree=tree, window=window)
                else:
                    readme = fetch(row["full_name"]) or ""
                    res = card_record(row, "", readme=readme, tree=tree, window=window)
            except agent.LLMUnavailable:
                res = card_record(row, "", readme=readme, tree=tree, window=window)
            except Exception as e:
                print(f"[card failed] {row['full_name']}: {e}", file=sys.stderr)
                res = card_record(row, "", readme=readme, tree=tree, window=window)
        with lock:
            out[i] = res
            done += 1
            if done % 50 == 0 or done == len(keepers):
                print(f"[cards] {done}/{len(keepers)}", flush=True)
            if done % save_every == 0:
                common.dump_json(out_path, out)

    with ThreadPoolExecutor(max_workers=int(cfg.get("llm", {}).get("concurrency", 8))) as ex:
        futures = [ex.submit(work, i, row) for i, row in enumerate(keepers)]
        for f in futures:
            f.result()
    common.dump_json(out_path, out)
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=os.path.join(common.ROOT, "config.yaml"))
    ap.add_argument("--date", default=None)
    a = ap.parse_args()
    cfg = common.load_config(a.config)
    date = a.date or common.today()
    out = run(cfg, date)
    print(f"{sum(1 for r in out if r['card'])}/{len(out)} cards")

if __name__ == "__main__":
    main()
