#!/usr/bin/env bash
# idr-prediction 环境引导脚本(幂等)。详见 references/mobidb-lite.md。
# 用法: bash scripts/setup_env.sh [--check] [--cache-dir DIR]
#   --check      只探测不安装,输出 JSON {ok, source_dir, venv_python, missing[]}
#   --cache-dir  覆盖缓存根(默认 $IDR_CACHE_DIR 或 ~/.cache/idr-prediction)
# stdout=单个 JSON;进度日志走 stderr;退出码 0=成功/探测完成,1=失败,2=用法错误
set -uo pipefail

SKILL_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
LOCK_FILE="$SKILL_DIR/env/source.lock"
REQ_FILE="$SKILL_DIR/env/requirements.txt"
CACHE_DIR="${IDR_CACHE_DIR:-${XDG_CACHE_HOME:-$HOME/.cache}/idr-prediction}"
# 自检序列:钙调蛋白 P0DP23(149aa,真实蛋白,运行快)
SELFTEST_SEQ="MADQLTEEQIAEFKEAFSLFDKDGDGTITTKELGTVMRSLGQNPTEAELQDMINEVDADGNGTIDFPEFLTMMARKMKDTDSEEEIREAFRVFDKDGNGYISAAELRHVMTNLGEKLTDEEVDEMIREADIDGDGQVNYEEFVQMMTAK"

CHECK_ONLY=0
while [ $# -gt 0 ]; do
  case "$1" in
    --check) CHECK_ONLY=1; shift ;;
    --cache-dir) [ $# -ge 2 ] || { echo "usage: setup_env.sh [--check] [--cache-dir DIR]" >&2; exit 2; }; CACHE_DIR="$2"; shift 2 ;;
    *) echo "usage: setup_env.sh [--check] [--cache-dir DIR]" >&2; exit 2 ;;
  esac
done
SRC_DIR="$CACHE_DIR/MobiDB-lite-src"
VENV_DIR="$CACHE_DIR/.venv"
VENV_PY="$VENV_DIR/bin/python"

emit_err() { printf '{"ok": false, "error": {"code": "%s", "message": "%s"}}\n' "$1" "$2"; exit 1; }
log() { echo "[setup_env] $*" >&2; }

command -v python3 >/dev/null 2>&1 || emit_err missing_dependency "PATH 中找不到 python3"
command -v curl >/dev/null 2>&1 || emit_err missing_dependency "PATH 中找不到 curl"
command -v sha256sum >/dev/null 2>&1 || emit_err missing_dependency "PATH 中找不到 sha256sum"
[ -f "$LOCK_FILE" ] || emit_err file_not_found "缺少 env/source.lock: $LOCK_FILE"
[ -f "$REQ_FILE" ] || emit_err file_not_found "缺少 env/requirements.txt: $REQ_FILE"

LOCK_URL=$(python3 -c "import json;print(json.load(open('$LOCK_FILE'))['tarball_url'])") || emit_err invalid_lock "source.lock 解析失败"
LOCK_SHA=$(python3 -c "import json;print(json.load(open('$LOCK_FILE'))['tarball_sha256'])")
LOCK_COMMIT=$(python3 -c "import json;print(json.load(open('$LOCK_FILE'))['commit'])")

source_ok() {
  [ -f "$SRC_DIR/src/mobidb_lite/__main__.py" ] \
    && [ -f "$SRC_DIR/src/mobidb_lite/bin/DisEMBL/disembl" ] \
    && [ -f "$SRC_DIR/src/mobidb_lite/bin/ESpritz/disbinD" ] \
    && [ -f "$SRC_DIR/.source-lock.json" ] \
    && [ "$(python3 -c "import json;print(json.load(open('$SRC_DIR/.source-lock.json'))['commit'])" 2>/dev/null)" = "$LOCK_COMMIT" ]
}

DEPS_CMD='import importlib.util,sys
missing=[m for m in ["numba","sklearn","pandas","numpy","joblib"] if importlib.util.find_spec(m) is None]
sys.exit(1 if missing else 0)'

venv_deps_ok() { [ -x "$VENV_PY" ] && "$VENV_PY" -c "$DEPS_CMD" >/dev/null 2>&1; }
cur_deps_ok() { python3 -c "$DEPS_CMD" >/dev/null 2>&1; }

if [ "$CHECK_ONLY" = "1" ]; then
  S_OK=0; source_ok && S_OK=1
  V_OK=0; { venv_deps_ok || cur_deps_ok; } && V_OK=1
  S_OK="$S_OK" V_OK="$V_OK" SRC_DIR="$SRC_DIR" VENV_PY="$VENV_PY" python3 - <<'PYEOF'
import json, os
s_ok = os.environ["S_OK"] == "1"
v_ok = os.environ["V_OK"] == "1"
missing = []
if not s_ok: missing.append("mobidb-lite-source")
if not v_ok: missing.append("python-deps")
print(json.dumps({"ok": s_ok and v_ok,
                  "source_dir": os.environ["SRC_DIR"] if s_ok else None,
                  "venv_python": os.environ["VENV_PY"] if v_ok else None,
                  "missing": missing}, ensure_ascii=False))
PYEOF
  exit 0
fi

mkdir -p "$CACHE_DIR" || emit_err cache_dir_failed "无法创建缓存目录: $CACHE_DIR"

# ---------- 1. mobidb-lite 源码树 ----------
if source_ok; then
  log "源码树已就绪(commit $LOCK_COMMIT): $SRC_DIR"
else
  log "源码树缺失或锁不匹配,重新下载 ..."
  rm -rf "$SRC_DIR" && mkdir -p "$SRC_DIR" || emit_err cache_dir_failed "无法重建 $SRC_DIR"
  TMP_TGZ=$(mktemp "$CACHE_DIR/mobidb-lite-XXXXXX.tar.gz")
  DL_OK=0
  for i in 1 2 3; do
    log "下载 tarball(第 $i 次): $LOCK_URL"
    if curl -sL --max-time 300 -o "$TMP_TGZ" "$LOCK_URL" && [ -s "$TMP_TGZ" ]; then DL_OK=1; break; fi
    sleep 2
  done
  if [ "$DL_OK" != "1" ]; then rm -f "$TMP_TGZ"; emit_err source_download_failed "codeload 下载 3 次均失败(网络问题;在线 MobiDB API 路径不受影响)"; fi
  ACTUAL_SHA=$(sha256sum "$TMP_TGZ" | cut -d' ' -f1)
  if [ "$ACTUAL_SHA" != "$LOCK_SHA" ]; then
    rm -f "$TMP_TGZ"
    emit_err source_checksum_mismatch "sha256 不匹配: 期望 $LOCK_SHA 实际 $ACTUAL_SHA(上游 main 可能已更新;升级流程见 references/mobidb-lite.md)"
  fi
  tar xzf "$TMP_TGZ" -C "$SRC_DIR" --strip-components=1 || { rm -f "$TMP_TGZ"; emit_err source_extract_failed "tar 解压失败"; }
  rm -f "$TMP_TGZ"
  cp "$LOCK_FILE" "$SRC_DIR/.source-lock.json" || emit_err cache_dir_failed "无法写入 .source-lock.json"
  source_ok || emit_err selftest_failed "源码树缺 bin/ 模型文件(tarball 结构变化?检查上游仓库)"
  log "源码树就绪: $SRC_DIR"
fi

# ---------- 2. Python 依赖环境(venv 或当前解释器) ----------
RUN_PY=""
if venv_deps_ok; then
  RUN_PY="$VENV_PY"; log "缓存 venv 已就绪: $VENV_DIR"
elif cur_deps_ok; then
  RUN_PY="$(command -v python3)"; log "当前解释器依赖齐备(faculty 注入场景),跳过 venv 创建"
else
  PYBIN="${IDR_PYTHON:-python3}"
  "$PYBIN" -c 'import sys; sys.exit(0 if sys.version_info >= (3, 12) else 1)' \
    || emit_err python_too_old "需要 Python >= 3.12(当前 $("$PYBIN" -c 'import platform;print(platform.python_version())' 2>/dev/null);可用 IDR_PYTHON=/path/to/python3.12 指定)"
  log "创建 venv: $VENV_DIR"
  [ -d "$VENV_DIR" ] && rm -rf "$VENV_DIR"
  "$PYBIN" -m venv "$VENV_DIR" || emit_err venv_create_failed "python -m venv 失败"
  log "安装依赖(env/requirements.txt,约 1-3 分钟)..."
  "$VENV_PY" -m pip install -q --upgrade pip >/dev/null 2>&1 || true
  "$VENV_PY" -m pip install -q -r "$REQ_FILE" || emit_err pip_install_failed "pip install -r requirements.txt 失败(检查网络/PyPI 可达性)"
  RUN_PY="$VENV_PY"
fi

# ---------- 3. 自检:源码模式跑钙调蛋白 ----------
TMP_D=$(mktemp -d "$CACHE_DIR/selftest-XXXXXX") || emit_err cache_dir_failed "无法创建自检临时目录"
printf '>P0DP23_selftest\n%s\n' "$SELFTEST_SEQ" > "$TMP_D/in.fasta"
START_S=$(date +%s)
PYTHONPATH="$SRC_DIR/src" "$RUN_PY" "$SRC_DIR/src/mobidb_lite/__main__.py" \
  "$TMP_D/in.fasta" "$TMP_D/out.ndjson" --format mobidb --tempdir "$TMP_D" > "$TMP_D/run.log" 2>&1
RC=$?
END_S=$(date +%s)
if [ "$RC" != "0" ] || [ ! -s "$TMP_D/out.ndjson" ]; then
  TAIL=$(tail -c 400 "$TMP_D/run.log" | tr '\n"' '  ')
  rm -rf "$TMP_D"
  emit_err selftest_failed "mobidb-lite 自检运行失败(exit $RC): $TAIL"
fi
python3 -c "
import json
d = json.loads(open('$TMP_D/out.ndjson').readline())
assert d['acc'] == 'P0DP23_selftest' and d['length'] == 149, d
" || { rm -rf "$TMP_D"; emit_err selftest_failed "自检输出解析失败(acc/length 不符)"; }
rm -rf "$TMP_D"

DEPS_JSON=$(RUN_PY="$RUN_PY" python3 - <<'PYEOF'
import json, os, subprocess
code = ("import json,platform,numba,numpy,sklearn,pandas,joblib;"
        "print(json.dumps({'python':platform.python_version(),'numba':numba.__version__,"
        "'numpy':numpy.__version__,'scikit-learn':sklearn.__version__,"
        "'pandas':pandas.__version__,'joblib':joblib.__version__}))")
out = subprocess.run([os.environ["RUN_PY"], "-c", code], capture_output=True, text=True)
print(out.stdout.strip() or "{}")
PYEOF
)
log "自检通过(耗时 $((END_S - START_S))s)"
printf '{"ok": true, "source_dir": "%s", "python": "%s", "commit": "%s", "selftest_seconds": %s, "deps": %s}\n' \
  "$SRC_DIR" "$RUN_PY" "$LOCK_COMMIT" "$((END_S - START_S))" "$DEPS_JSON"
