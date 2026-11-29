from __future__ import annotations

import argparse
import json
import mimetypes
import re
import shutil
import signal
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlsplit

from .core import Settings
from .jobs import JobManager

STATIC = Path(__file__).parent / "static"


def handler_for(manager):
    class Handler(BaseHTTPRequestHandler):
        server_version = "ESMFold2"

        def setup(self):
            super().setup()
            self.connection.settimeout(30)

        def log_message(self, fmt, *args):
            # Do not log capability tokens from job URLs.
            print(f"{self.log_date_time_string()} {self.client_address[0]} {self.command}", flush=True)

        def send_headers(self, status, content_type, length, download=None):
            self.send_response(status)
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Length", str(length))
            self.send_header("Cache-Control", "no-store")
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Referrer-Policy", "no-referrer")
            self.send_header("Content-Security-Policy", "default-src 'self'; script-src 'self'; style-src 'self'; img-src 'self' data:; object-src 'none'; base-uri 'none'; frame-ancestors 'none'")
            if download:
                self.send_header("Content-Disposition", f'attachment; filename="{download}"')
            self.end_headers()

        def respond(self, status, value):
            data = json.dumps(value, ensure_ascii=False, allow_nan=False).encode("utf-8")
            self.send_headers(status, "application/json; charset=utf-8", len(data))
            self.wfile.write(data)

        def file(self, path, download=None):
            if not path.is_file():
                self.respond(404, {"error": "文件尚未生成或不存在"})
                return
            with path.open("rb") as stream:
                self.send_headers(200, mimetypes.guess_type(path.name)[0] or "application/octet-stream", path.stat().st_size, download)
                shutil.copyfileobj(stream, self.wfile)

        def do_GET(self):
            try:
                path = urlsplit(self.path).path
                static = {"/": "index.html", "/app.js": "app.js", "/style.css": "style.css"}
                if path in static:
                    return self.file(STATIC / static[path])
                if path == "/api/resources":
                    return self.respond(200, manager.resources())
                match = re.fullmatch(r"/api/jobs/([a-f0-9]{32})(?:/(download|skipped|log|pdb/([A-Za-z0-9_-]+\.pdb)))?", path)
                if not match:
                    return self.respond(404, {"error": "接口不存在"})
                token, action, filename = match.groups()
                job = manager.get(token)
                directory = manager.jobs[token][0]
                if action == "download":
                    return self.file(directory / "results.zip", "esmfold2-results.zip")
                if action == "skipped":
                    return self.file(directory / "skipped_too_long.fasta", "skipped_too_long.fasta")
                if action == "log":
                    chunks = []
                    for log in sorted(Path(job.get("log_dir", directory)).glob("worker-*.log")):
                        with log.open("rb") as stream:
                            stream.seek(max(0, log.stat().st_size - 24000))
                            chunks.append(log.name + "\n" + stream.read().decode("utf-8", errors="replace"))
                    return self.respond(200, {"text": "\n".join(chunks)})
                if filename:
                    if filename not in {r["file"] for r in job["results"] if r["status"] == "completed"}:
                        raise KeyError(filename)
                    return self.file(directory / "pdb" / filename, filename)
                return self.respond(200, job)
            except KeyError:
                self.respond(404, {"error": "任务或文件不存在"})
            except RuntimeError as exc:
                self.respond(503, {"error": str(exc)})
            except (BrokenPipeError, ConnectionResetError):
                pass

        def do_POST(self):
            try:
                # JSON and same-origin checks prevent cross-site form submissions.
                if self.headers.get("Content-Type", "").split(";")[0].strip() != "application/json":
                    return self.respond(415, {"error": "需要 application/json 请求"})
                origin = self.headers.get("Origin")
                if origin and urlsplit(origin).netloc != self.headers.get("Host"):
                    return self.respond(403, {"error": "不允许跨站提交"})
                if self.headers.get("Sec-Fetch-Site") == "cross-site":
                    return self.respond(403, {"error": "不允许跨站提交"})
                if self.headers.get("Transfer-Encoding"):
                    return self.respond(400, {"error": "不支持分块上传"})
                length = int(self.headers.get("Content-Length", "0"))
                if not 0 < length <= manager.settings.max_upload + 65536:
                    return self.respond(413, {"error": "上传为空或超过大小上限"})
                body = json.loads(self.rfile.read(length))
                if not isinstance(body, dict):
                    raise ValueError("请求必须是 JSON 对象")
                path = urlsplit(self.path).path
                if path == "/api/models/unload":
                    return self.respond(200, manager.unload())
                if path == "/api/jobs":
                    if "fasta" not in body or "username" not in body:
                        raise ValueError("请填写用户名并上传 FASTA 文件")
                    return self.respond(201, manager.submit(body["username"], body["fasta"], body.get("mode", "single")))
                match = re.fullmatch(r"/api/jobs/([a-f0-9]{32})/cancel", path)
                if match:
                    return self.respond(200, manager.cancel(match[1]))
                match = re.fullmatch(r"/api/jobs/([a-f0-9]{32})/resume", path)
                if match:
                    return self.respond(200, manager.resume(match[1]))
                return self.respond(404, {"error": "接口不存在"})
            except (ValueError, UnicodeError) as exc:
                self.respond(400, {"error": str(exc)})
            except KeyError:
                self.respond(404, {"error": "任务不存在"})
            except RuntimeError as exc:
                self.respond(503, {"error": str(exc)})
            except (BrokenPipeError, ConnectionResetError):
                pass
            except Exception:
                import traceback
                traceback.print_exc()
                self.respond(500, {"error": "服务内部错误，请检查服务日志"})

    return Handler


def main():
    parser = argparse.ArgumentParser(description="ESMFold2 内网预测服务")
    parser.add_argument("--host", default="0.0.0.0")
    parser.add_argument("--port", type=int, default=5536)
    parser.add_argument("--output", type=Path, default=Settings.output)
    parser.add_argument("--model", type=Path, default=Settings.model)
    parser.add_argument("--max-length", type=int, default=2048)
    parser.add_argument("--allowed-gpus", default="", help="逗号分隔的物理 GPU 编号或 UUID；默认所有 GPU")
    parser.add_argument("--memory-fraction", type=float, default=0.90)
    parser.add_argument("--chunk-size", type=int, choices=[16, 32, 64, 128], default=64)
    parser.add_argument("--num-loops", type=int, default=3)
    parser.add_argument("--sampling-steps", type=int, default=50)
    parser.add_argument("--job-timeout", type=int, default=86400)
    parser.add_argument("--idle-timeout", type=int, default=300, help="任务结束后空闲模型保留秒数；0 表示立即释放")
    args = parser.parse_args()
    if not 0.1 <= args.memory_fraction <= 0.95:
        parser.error("memory-fraction 必须在 0.1–0.95 之间")
    if not 1 <= args.max_length <= 4096 or args.num_loops < 1 or args.sampling_steps < 2 or args.job_timeout < 1 or args.idle_timeout < 0:
        parser.error("请检查长度、循环次数、采样步数和超时设置")
    args.output, args.model = args.output.resolve(), args.model.resolve()
    args.allowed_gpus = tuple(x.strip() for x in args.allowed_gpus.split(",") if x.strip())
    if not (args.model / "config.json").exists():
        parser.error("模型目录缺少 config.json")
    manager = JobManager(Settings(**vars(args)))
    try:
        server = ThreadingHTTPServer((args.host, args.port), handler_for(manager))
        def stop(*_):
            threading.Thread(target=server.shutdown, daemon=True).start()
        signal.signal(signal.SIGTERM, stop)
        signal.signal(signal.SIGINT, stop)
        print(f"ESMFold2 listening on http://{args.host}:{args.port}; output: {args.output}", flush=True)
        try:
            server.serve_forever()
        finally:
            server.server_close()
    finally:
        manager.close()


if __name__ == "__main__":
    main()
