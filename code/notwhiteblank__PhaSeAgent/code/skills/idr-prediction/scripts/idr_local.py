import argparse
import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path


_DEP_MODULES = ("numba", "sklearn", "pandas", "numpy", "joblib")
_AA = frozenset("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz*-")


class LocalError(Exception):
    def __init__(self, code, message):
        self.code = code
        self.message = message
        super().__init__(f"{code}: {message}")


def read_fasta(text):
    if not text or not text.strip():
        raise LocalError("bad_fasta", "输入为空或无有效序列")
    records = []
    cur_id = None
    cur_seq = []
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur_id is not None:
                records.append((cur_id, "".join(cur_seq)))
            header = line[1:].strip()
            cur_id = header.split()[0] if header else "query"
            cur_seq = []
        else:
            if cur_id is None:
                cur_id = "query"
            cur_seq.append(line)
    if cur_id is not None:
        records.append((cur_id, "".join(cur_seq)))
    if not records:
        raise LocalError("bad_fasta", "未解析到任何序列")
    for rid, seq in records:
        if not seq:
            raise LocalError("bad_fasta", f"序列 {rid} 为空")
        if any(c not in _AA for c in seq):
            raise LocalError("bad_fasta", f"序列 {rid} 含非法字符(仅允许字母、*、-)")
    return records


def _deps_importable(python):
    if python is None:
        python = sys.executable
    if python == sys.executable:
        import importlib.util
        return all(importlib.util.find_spec(m) is not None for m in _DEP_MODULES)
    check = ("import importlib.util,sys;"
             "sys.exit(0 if all(importlib.util.find_spec(m) is not None "
             f"for m in {list(_DEP_MODULES)}) else 1)")
    try:
        r = subprocess.run([python, "-c", check], capture_output=True, text=True, timeout=30)
        return r.returncode == 0
    except (OSError, subprocess.TimeoutExpired):
        return False


def resolve_python(explicit, cache_dir):
    if explicit:
        return explicit, "explicit"
    if _deps_importable(sys.executable):
        return sys.executable, "current-interpreter"
    cache_py = str(Path(cache_dir) / ".venv" / "bin" / "python")
    if _deps_importable(cache_py):
        return cache_py, "cache-venv"
    raise LocalError("env_not_ready",
                     "无可用 Python 依赖环境:请使用已有兼容环境运行,或先执行 bash scripts/setup_env.sh(详见 references/mobidb-lite.md)")


def resolve_source(explicit, cache_dir):
    candidates = []
    if explicit:
        candidates.append(explicit)
    env_src = os.environ.get("IDR_MOBIDBLITE_SRC")
    if env_src:
        candidates.append(env_src)
    candidates.append(str(Path(sys.prefix) / "opt" / "mobidb-lite-src"))
    candidates.append(str(Path(cache_dir) / "MobiDB-lite-src"))
    for src in candidates:
        if Path(src, "src", "mobidb_lite", "__main__.py").is_file():
            return src
    raise LocalError("source_unavailable",
                     "mobidb-lite 源码树缺失:执行 bash scripts/setup_env.sh 下载(需网络;在线 MobiDB API 路径不受影响)")


def run_mobidb_lite(python, source_dir, fasta_path, out_path, threads, tempdir, force):
    entry = Path(source_dir, "src", "mobidb_lite", "__main__.py")
    cmd = [python, str(entry), str(fasta_path), str(out_path),
           "--format", "mobidb", "--threads", str(threads), "--tempdir", str(tempdir)]
    if force:
        cmd.append("--force")
    env = dict(os.environ)
    src = str(Path(source_dir, "src"))
    env["PYTHONPATH"] = src + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=1800, env=env)
    except subprocess.TimeoutExpired:
        raise LocalError("upstream_error", "mobidb-lite 运行超时(1800s)")
    if r.returncode != 0 or not Path(out_path).is_file() or Path(out_path).stat().st_size == 0:
        tail = (r.stderr or "").strip()[-500:]
        raise LocalError("upstream_error", f"mobidb-lite 运行失败(exit {r.returncode}): {tail}")


def _emit_error(code, message):
    print(json.dumps({"ok": False, "error": {"code": code, "message": message}}, ensure_ascii=False))


def main(argv=None):
    parser = argparse.ArgumentParser(prog="idr_local")
    parser.add_argument("fasta", nargs="?")
    parser.add_argument("--out")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--tempdir", default=tempfile.gettempdir())
    parser.add_argument("--source-dir")
    parser.add_argument("--python")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)

    if not args.fasta:
        _emit_error("file_not_found", "未指定输入 FASTA 文件")
        return 2
    fasta_path = Path(args.fasta)
    if not fasta_path.is_file():
        _emit_error("file_not_found", f"File not found: {fasta_path}")
        return 2
    try:
        text = fasta_path.read_text(encoding="utf-8")
    except (UnicodeDecodeError, OSError) as exc:
        _emit_error("bad_fasta", str(exc))
        return 2
    try:
        records = read_fasta(text)
    except LocalError as exc:
        _emit_error(exc.code, exc.message)
        return 1

    cache_dir = os.environ.get("IDR_CACHE_DIR")
    if not cache_dir:
        base = os.environ.get("XDG_CACHE_HOME") or str(Path.home() / ".cache")
        cache_dir = os.path.join(base, "idr-prediction")
    try:
        python, mode = resolve_python(args.python, cache_dir)
        source_dir = resolve_source(args.source_dir, cache_dir)
    except LocalError as exc:
        _emit_error(exc.code, exc.message)
        return 1

    out_path = Path(args.out) if args.out else (Path("./idr-prediction") / f"{fasta_path.stem}.local.ndjson")
    out_path.parent.mkdir(parents=True, exist_ok=True)

    start = time.time()
    try:
        run_mobidb_lite(python, source_dir, fasta_path, out_path, args.threads, args.tempdir, args.force)
    except LocalError as exc:
        _emit_error(exc.code, exc.message)
        return 1
    elapsed = round(time.time() - start, 2)

    lines = [ln for ln in out_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    seq_count = len(lines)
    error_line_count = len(records) - seq_count
    result = {"ok": True, "output_path": str(out_path.resolve()), "seq_count": seq_count,
              "error_line_count": error_line_count, "elapsed_sec": elapsed,
              "env": {"python": python, "source_dir": source_dir, "mode": mode}}
    if error_line_count > 0:
        result["warnings"] = [f"{error_line_count} 条序列预测失败(详见 stderr 摘要),可尝试 --force"]
    print(json.dumps(result, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
