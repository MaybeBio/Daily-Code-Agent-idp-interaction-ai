#!/usr/bin/env bash
# 回填历史周次的 Code Card:weekly 因超时没跑到 cards 的日期,用这个脚本补。
# 归档数据(data/archive/{date}.json)当时已完成,不需要重跑 2 小时的 archive。
#
# 用法: bash scripts/backfill_weekly.sh 2026-11-22,2026-11-29,2026-12-06
# 每个日期: aggregate(仅 daily 模式;重算当周 scored,因为 scored/{date}.json 会被次日 daily 覆盖)
#          → cards(生成 Code Card 与窗口字段,站点据此分桶。weekly 模式直接读当周 scored)
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
PY="${PY:-python}"

DATES="${1:-}"
if [ -z "$DATES" ]; then
    echo "usage: $0 YYYY-MM-DD[,YYYY-MM-DD...]" >&2
    exit 2
fi

IFS=',' read -ra DAYS <<< "$DATES"
for raw in "${DAYS[@]}"; do
    d="$(printf '%s' "$raw" | tr -d '[:space:]')"
    if ! [[ "$d" =~ ^[0-9]{4}-[0-9]{2}-[0-9]{2}$ ]]; then
        echo "invalid date: '$raw'" >&2
        exit 2
    fi
    echo "[backfill] $d aggregate"
    "$PY" scripts/aggregate.py --config config.yaml --date "$d"
    echo "[backfill] $d cards"
    "$PY" scripts/cards.py --config config.yaml --date "$d"
done
echo "[backfill] done: ${#DAYS[@]} date(s)"
