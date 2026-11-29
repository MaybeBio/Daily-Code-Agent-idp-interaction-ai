from __future__ import annotations

import fcntl
import json
import os
import secrets
import shutil
import signal
import subprocess
import sys
import threading
import time
import zipfile
from dataclasses import asdict
from pathlib import Path

from .core import BATCH_GPU_LIMITS, ROOT, TERMINAL, Settings, now, parse_fasta, query_gpus, save_json, select_gpus, smi, validate_user


class JobManager:
    def __init__(self, settings: Settings):
        self.settings = settings
        settings.output.mkdir(parents=True, exist_ok=True)
        self.service_lock = (settings.output / ".service.lock").open("a+")
        try:
            fcntl.flock(self.service_lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            self.service_lock.close()
            raise RuntimeError("该输出目录已有服务或预测进程运行，请勿重复启动")
        self.lock = threading.RLock()
        self.jobs = {}
        self.active = {}
        self.warm = []
        self.closing = False
        for path in settings.output.glob("*/job.json"):
            try:
                job = json.loads(path.read_text(encoding="utf-8"))
                if job["status"] not in TERMINAL:
                    job.update(status="interrupted", message="服务异常停止，任务中断；已有结果保留，可点击继续任务")
                    save_json(path, job)
                self.jobs[job["id"]] = (path.parent, job)
            except (OSError, ValueError, KeyError):
                continue
        self.janitor = threading.Thread(target=self._idle_watch, daemon=True)
        self.janitor.start()

    def _idle_watch(self):
        while not self.closing:
            with self.lock:
                for task in list(self.warm):
                    if (time.monotonic() - task["idle_since"] >= self.settings.idle_timeout
                            or any(p.poll() is not None for p in task["processes"])):
                        self._terminate(task)
                        self.warm.remove(task)
            time.sleep(1)

    def unload(self):
        with self.lock:
            count = sum(len(task["uuids"]) for task in self.warm)
            for task in self.warm:
                self._terminate(task)
            self.warm.clear()
            return {"released_gpus": count, "message": f"已卸载 {count} 张显卡上的空闲模型；运行中的任务不受影响"}

    @classmethod
    def _terminate(cls, task):
        cls._stop(task)
        for process in task["processes"]:
            try:
                process.wait(timeout=10)
            except subprocess.TimeoutExpired:
                os.killpg(process.pid, signal.SIGKILL)
                process.wait()

    @staticmethod
    def _owned_gpu(gpu, task):
        groups = {p.pid for p in task["processes"]}
        for pid in gpu["pids"]:
            try:
                if os.getpgid(pid) in groups:
                    continue
                # torchrun creates separate sessions for its ranks. Follow the
                # parent chain rather than treating those ranks as external jobs.
                ancestor = pid
                seen = set()
                while ancestor > 1 and ancestor not in groups and ancestor not in seen:
                    seen.add(ancestor)
                    stat = Path(f"/proc/{ancestor}/stat").read_text()
                    ancestor = int(stat.rsplit(")", 1)[1].split()[1])
                if ancestor not in groups:
                    return False
            except ProcessLookupError:
                continue
            except FileNotFoundError:
                continue
            except (PermissionError, ValueError, IndexError):
                return False
        return True

    def resources(self):
        with self.lock:
            reserved = {u for task in [*self.active.values(), *self.warm] for u in task["uuids"]}
            gpus = query_gpus(self.settings, reserved)
            for gpu in gpus:
                pool = next((task for task in self.warm if gpu["uuid"] in task["uuids"]), None)
                gpu["warm"] = pool is not None
                gpu["reusable"] = pool is not None and self._owned_gpu(gpu, pool)
                if pool:
                    gpu["unload_in"] = max(0, int(self.settings.idle_timeout - (time.monotonic() - pool["idle_since"])))
                gpu.pop("pids", None)
            count = sum(g["idle"] or g["reusable"] for g in gpus)
            message = "目前无空余显卡" if count == 0 else ("至少需要 2 张空闲显卡" if count == 1 else "可以提交预测任务")
            return {"gpus": gpus, "idle": count, "min_idle": 2, "message": message,
                    "max_length": self.settings.max_length, "max_records": self.settings.max_records,
                    "max_upload": self.settings.max_upload, "output_root": str(self.settings.output),
                    "num_loops": self.settings.num_loops, "sampling_steps": self.settings.sampling_steps,
                    "idle_timeout": self.settings.idle_timeout}

    def submit(self, username, fasta, mode):
        username = validate_user(username)
        if mode not in {*BATCH_GPU_LIMITS, "cp4"}:
            raise ValueError("不支持的运行模式")
        if not isinstance(fasta, str) or len(fasta.encode("utf-8")) > self.settings.max_upload:
            raise ValueError("FASTA 文件过大或格式错误")
        parsed = parse_fasta(fasta, self.settings.max_length, self.settings.max_records)
        records = [r for r in parsed if not r["too_long"]]
        skipped = [r for r in parsed if r["too_long"]]
        count = 4 if mode == "cp4" else min(BATCH_GPU_LIMITS[mode], len(records))
        with self.lock:
            if self.closing:
                raise RuntimeError("服务正在停止")
            if not records:
                directory, job = self._create_job(username, fasta, mode, records, skipped, [])
                job.update(status="completed", ended_at=now().isoformat(),
                           message=f"全部 {len(skipped)} 条序列超过长度上限，已导出 skipped_too_long.fasta；未启动 GPU 预测")
                save_json(directory / "job.json", job)
                self._archive(directory)
                return self.get(job["id"])
            load_key = (str(self.settings.model), self.settings.memory_fraction)
            selected, reuse = self._allocate(mode, count, load_key)
            directory, job = self._create_job(username, fasta, mode, records, skipped, selected)
            return self._launch(directory, job, selected, reuse)

    def _allocate(self, mode, count, load_key):
        reuse = next((task for task in self.warm if task["mode"] == mode and len(task["uuids"]) == count and task.get("load_key") == load_key
                      and all(p.poll() is None for p in task["processes"])), None)
        # Reclaim incompatible warm models before probing; never terminate active jobs.
        for pool in list(self.warm):
            if pool is not reuse:
                self._terminate(pool)
                self.warm.remove(pool)
        reserved = {u for task in self.active.values() for u in task["uuids"]}
        devices = query_gpus(self.settings, reserved)
        if reuse:
            for gpu in devices:
                if gpu["uuid"] in reuse["uuids"] and self._owned_gpu(gpu, reuse):
                    gpu["idle"] = True
        try:
            topology = smi("topo", "-m") if count > 1 else ""
        except RuntimeError:
            topology = ""
        selected = select_gpus(devices, count, topology)
        if reuse:
            selected = [g for u in reuse["uuids"] for g in devices if g["uuid"] == u and g["idle"]]
            if len(selected) != count:
                raise ValueError("保留模型所在显卡出现外部任务，请卸载空闲模型后重试")
        # Repeat immediately before launch: the GPU may have acquired an external job.
        fresh = query_gpus(self.settings, reserved)
        if reuse:
            for gpu in fresh:
                if gpu["uuid"] in reuse["uuids"] and self._owned_gpu(gpu, reuse):
                    gpu["idle"] = True
        select_gpus(fresh, count)
        available = {g["uuid"] for g in fresh if g["idle"]}
        if not all(g["uuid"] in available for g in selected):
            raise ValueError("GPU 状态已变化，请重新提交")
        return selected, reuse

    def _launch(self, directory, job, selected, reuse):
        mode, count = job["mode"], len(selected)
        settings = json.loads((directory / "request.json").read_text(encoding="utf-8"))["settings"]
        load_key = (settings["model"], settings["memory_fraction"])
        token = job["id"]
        if reuse:
            self.warm.remove(reuse)
        task = reuse or {"uuids": [g["uuid"] for g in selected], "processes": [], "threads": None,
                         "mode": mode, "load_key": load_key, "control": directory / "control"}
        task["cancel"] = False
        task["control"].mkdir(exist_ok=True)
        save_json(task["control"] / "command.json", {"job_dir": str(directory), "run_id": job.get("run_id", "")})
        self.active[token] = task
        try:
            env = os.environ.copy()
            env.update(PYTHONUNBUFFERED="1", HF_HUB_OFFLINE="1", TRANSFORMERS_OFFLINE="1",
                       OMP_NUM_THREADS="4", MKL_NUM_THREADS="4", NCCL_NVLS_ENABLE="0",
                       ESMCFOLD_DISTRIBUTED_INIT_METHOD="ENV")
            env.setdefault("PYTORCH_ALLOC_CONF", "expandable_segments:True")
            for worker in range(1 if mode == "cp4" else count):
                if reuse:
                    break
                visible = selected if mode == "cp4" else [selected[worker]]
                worker_env = dict(env, CUDA_VISIBLE_DEVICES=",".join(g["uuid"] for g in visible))
                command = [sys.executable]
                if mode == "cp4":
                    command += ["-m", "torch.distributed.run", "--standalone", "--nnodes=1", "--nproc-per-node=4"]
                command += ["-m", "webapp.worker", "--control-dir", str(task["control"]),
                            "--worker", str(worker), "--workers", str(1 if mode == "cp4" else count)]
                with (directory / f"worker-{worker}.log").open("ab") as log:
                    process = subprocess.Popen(command, cwd=ROOT, env=worker_env, stdout=log, stderr=log,
                                               start_new_session=True, pass_fds=(self.service_lock.fileno(),))
                task["processes"].append(process)
            job["reused_model"] = reuse is not None
            job["log_dir"] = str(directory)
            save_json(directory / "job.json", job)
            thread = threading.Thread(target=self._monitor, args=(token,), daemon=True)
            task["threads"] = thread
            thread.start()
        except Exception:
            self._terminate(task)
            self.active.pop(token)
            job.update(status="failed", message="预测进程启动失败，请检查服务日志")
            save_json(directory / "job.json", job)
            raise
        return self.get(token)

    def _create_job(self, username, fasta, mode, records, skipped, selected):
        token = secrets.token_hex(16)
        directory = self.settings.output / f"{now():%Y%m%d_%H%M%S_%f}_{username}"
        directory.mkdir(mode=0o750)
        (directory / "pdb").mkdir()
        (directory / "input.fasta").write_text(fasta, encoding="utf-8")
        if skipped:
            with (directory / "skipped_too_long.fasta").open("w", encoding="utf-8") as stream:
                for record in skipped:
                    stream.write(f">{record['header']}\n")
                    sequence = record["sequence"]
                    for offset in range(0, len(sequence), 80):
                        stream.write(sequence[offset:offset + 80] + "\n")
        settings = {k: str(v) if isinstance(v, Path) else v for k, v in asdict(self.settings).items()}
        save_json(directory / "request.json", {"settings": settings, "records": records, "mode": mode})
        job = {"id": token, "user": username, "created_at": now().isoformat(),
               "status": "running", "message": "正在加载模型", "mode": mode,
               "attempt": 1, "run_id": secrets.token_hex(8),
               "gpus": [g["index"] for g in selected], "output_dir": str(directory),
               "input_total": len(records) + len(skipped), "max_length": self.settings.max_length,
               "skipped_count": len(skipped),
               "skipped": [{"index": r["index"], "header": r["header"], "length": r["length"],
                            "reason": "too_long"} for r in skipped],
               "total": len(records), "results": [], "finished": 0}
        self.jobs[token] = (directory, job)
        save_json(directory / "job.json", job)
        return directory, job

    def resume(self, token):
        with self.lock:
            if self.closing:
                raise RuntimeError("服务正在停止")
            directory, job = self.jobs[token]
            if token in self.active or job["status"] not in TERMINAL:
                raise ValueError("任务仍在运行或释放显卡中，请等待停止后再继续")
            if job["status"] == "completed":
                raise ValueError("任务已经完成，无需继续")
            try:
                request = json.loads((directory / "request.json").read_text(encoding="utf-8"))
            except (OSError, ValueError) as exc:
                raise ValueError("原始任务参数缺失或损坏，无法继续") from exc
            # Recover progress even if the service stopped before its next poll.
            recovered = json.loads(json.dumps(job))
            self._refresh(directory, recovered)
            previous = {r["index"]: r for r in recovered["results"]}
            retained, pending = [], []
            for record in request["records"]:
                path = directory / "pdb" / record["file"]
                try:
                    with path.open(encoding="utf-8") as pdb:
                        complete = any(line.startswith("ATOM  ") for line in pdb)
                except (OSError, UnicodeError):
                    complete = False
                if complete:
                    result = previous.get(record["index"], {})
                    if result.get("status") != "completed":
                        result = {k: v for k, v in record.items() if k != "sequence"}
                        result.update(status="completed", recovered_from_pdb=True)
                    retained.append(result)
                else:
                    pending.append(record)
            if not pending:
                job.update(status="completed", results=retained, retained_results=retained,
                           finished=len(retained), ended_at=now().isoformat(),
                           message="所有序列已有完整 PDB，结果已恢复，无需启动预测")
                save_json(directory / "job.json", job)
                self._archive(directory)
                return self.get(token)
            mode = request["mode"]
            count = 4 if mode == "cp4" else min(BATCH_GPU_LIMITS[mode], len(pending))
            settings = request["settings"]
            selected, reuse = self._allocate(mode, count, (settings["model"], settings["memory_fraction"]))
            # Only change durable state after resource checks pass. Keep all
            # earlier logs/progress for review, and remove stale done markers.
            history = directory / "attempts" / f"{job.get('attempt', 1):04d}_{secrets.token_hex(4)}"
            history.mkdir(parents=True)
            for name in ("job.json", "request.json"):
                shutil.copy2(directory / name, history / name)
            for path in [*directory.glob("progress-*.json"), *directory.glob("done-*.json"),
                         *directory.glob("worker-*.log"), directory / "results.zip"]:
                if path.exists():
                    path.replace(history / path.name)
            request["pending_records"] = pending
            save_json(directory / "request.json", request)
            job.update(status="running", message=f"继续任务：保留 {len(retained)} 条结果，预测剩余 {len(pending)} 条序列",
                       results=retained, retained_results=retained, finished=len(retained), workers=[],
                       attempt=job.get("attempt", 1) + 1, run_id=secrets.token_hex(8),
                       resumed_at=now().isoformat(), gpus=[g["index"] for g in selected])
            job.pop("ended_at", None)
            save_json(directory / "job.json", job)
            return self._launch(directory, job, selected, reuse)

    @staticmethod
    def _archive(directory):
        archive = directory / "results.zip.tmp"
        files = [directory / "job.json", directory / "input.fasta"]
        if (directory / "skipped_too_long.fasta").exists():
            files.append(directory / "skipped_too_long.fasta")
        with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED) as bundle:
            for path in [*files, *sorted((directory / "pdb").glob("*.pdb"))]:
                bundle.write(path, path.relative_to(directory))
        os.replace(archive, directory / "results.zip")

    @staticmethod
    def _stop(task):
        # Kill the dedicated process groups, including torchrun ranks.
        for process in task["processes"]:
            try:
                os.killpg(process.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass

    def _refresh(self, directory, job):
        results = {r["index"]: r for r in job.get("retained_results", [])}
        workers = []
        for path in sorted(directory.glob("progress-*.json")):
            try:
                progress = json.loads(path.read_text(encoding="utf-8"))
                results.update((r["index"], r) for r in progress.get("results", []))
                workers.append({k: v for k, v in progress.items() if k != "results"})
            except (OSError, ValueError):
                continue
        job["results"] = sorted(results.values(), key=lambda r: r["index"])
        job["finished"] = len(results)
        job["workers"] = workers
        if workers:
            job["message"] = "；".join(w.get("message", "") for w in workers)

    def _monitor(self, token):
        directory, job = self.jobs[token]
        task = self.active[token]
        deadline = time.monotonic() + self.settings.job_timeout
        failure = None
        keep_warm = False
        try:
            while any(p.poll() is None for p in task["processes"]):
                expected = 1 if task["mode"] == "cp4" else len(task["processes"])
                if all((directory / f"done-{i}.json").exists() for i in range(expected)):
                    keep_warm = True
                    break
                if time.monotonic() > deadline:
                    failure = "任务超过运行时间上限，已停止"
                if any(p.poll() is not None for p in task["processes"]):
                    failure = failure or "预测进程异常退出，请查看运行日志"
                if task["cancel"] or failure:
                    self._terminate(task)
                    break
                with self.lock:
                    self._refresh(directory, job)
                    save_json(directory / "job.json", job)
                time.sleep(1)
            with self.lock:
                self._refresh(directory, job)
                success = sum(r["status"] == "completed" for r in job["results"])
                if task["cancel"]:
                    status, message = "cancelled", "任务已取消，已生成的结果保留"
                elif failure or not keep_warm:
                    status, message = "failed", failure or "预测进程异常退出，请查看运行日志"
                elif success == job["total"]:
                    status, message = "completed", "符合长度要求的序列全部预测完成" if job.get("skipped_count") else "全部预测完成"
                elif success:
                    status, message = "partial", "部分序列失败，可下载已完成结果并查看失败原因"
                else:
                    status, message = "failed", "预测失败，请查看每条序列的错误和运行日志"
                job.update(status=status, message=message, ended_at=now().isoformat())
                save_json(directory / "job.json", job)
                self._archive(directory)
        except Exception as exc:
            keep_warm = False
            with self.lock:
                job.update(status="failed", message=f"任务管理异常：{type(exc).__name__}，请检查服务日志")
                save_json(directory / "job.json", job)
            import traceback
            traceback.print_exc()
        finally:
            with self.lock:
                if keep_warm and not task["cancel"] and not self.closing:
                    task["idle_since"] = time.monotonic()
                    self.warm.append(task)
                else:
                    self._terminate(task)
                self.active.pop(token, None)

    def get(self, token):
        with self.lock:
            directory, job = self.jobs[token]
            # Copy nested values so the request cannot see a partially refreshed job.
            value = json.loads(json.dumps(job))
            value["download_ready"] = (directory / "results.zip").exists()
            value["remaining"] = max(0, job["total"] - sum(r["status"] == "completed" for r in job["results"]))
            value["can_resume"] = (token not in self.active and job["status"] in TERMINAL
                                   and job["status"] != "completed" and job["total"] > 0)
            return value

    def cancel(self, token):
        with self.lock:
            if token not in self.jobs:
                raise KeyError(token)
            if token in self.active:
                self.active[token]["cancel"] = True
        return self.get(token)

    def close(self):
        with self.lock:
            self.closing = True
            tasks = list(self.active.values())
            for task in tasks:
                task["cancel"] = True
        for task in tasks:
            if task["threads"]:
                task["threads"].join()
        self.janitor.join()
        self.unload()
        self.service_lock.close()
