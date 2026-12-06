"""Run the three retention repeats on explicitly selected GPUs, then merge.

Each worker owns a complete repeat (both conditions and their paired learners).
The coordinator never loads a model. Separate process groups allow cancellation
to stop only this launch's workers and their PADDLE children. ADhunter is a new
process on the first selected GPU, after every worker exits and the study freezes.
"""

import json
import os
import re
import shutil
import signal
import subprocess
import sys
import time
from contextlib import contextmanager
from pathlib import Path

from ..artifacts import file_hash, new_run, write_json
from .assets import ROOT, project_path
from .retention_parallel_data import merge_repeats


def parse_gpus(value):
    """Accept two or three distinct integer CUDA_VISIBLE_DEVICES selectors."""
    if not isinstance(value, str):
        raise ValueError("Specify two or three GPU numbers, for example --gpus 0,1")
    values = [item.strip() for item in value.split(",")]
    if len(values) not in (2, 3) or any(
        not re.fullmatch(r"[0-9]+", item) for item in values
    ):
        raise ValueError(
            "Specify two or three nonnegative GPU numbers, for example 0,1"
        )
    values = [str(int(item)) for item in values]
    if len(set(values)) != len(values):
        raise ValueError("GPU numbers must be distinct")
    return values


def make_parallel_plan(config, gpus):
    """Keep the scientific configuration intact; scheduling is separate metadata."""
    selected = parse_gpus(gpus)
    repeats = [repeat["name"] for repeat in config["replicates"]]
    if len(repeats) != 3 or len(set(repeats)) != 3:
        raise ValueError("Parallel execution requires the three configured repeats")
    if any(not name.replace("-", "").isalnum() for name in repeats):
        raise ValueError("Repeat names must be simple directory names")
    return {
        "mode": "one_repeat_per_gpu" if len(selected) == 3 else "queued_repeats",
        "gpus": selected,
        "assignments": [
            {
                "replicate": name,
                "gpu": selected[index % len(selected)],
                "directory": f"workers/{name}",
            }
            for index, name in enumerate(repeats)
        ],
        "evaluator_gpu": selected[0],
        "inherited_cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES"),
        "gpu_selection": "Each explicit selector replaces CUDA_VISIBLE_DEVICES in its child; the child uses logical cuda:0.",
        "gpu_availability_checked": False,
    }


def worker_command(output, assignment):
    """A worker reads the complete saved configuration and fits only its repeat."""
    return [
        sys.executable,
        "-u",
        "-m",
        "stability_gfn.activation.retention_cli",
        "fit",
        "--config",
        str(output / "config.json"),
        "--output",
        str(output / assignment["directory"]),
        "--device",
        "cuda",
        "--replicate",
        assignment["replicate"],
    ]


@contextmanager
def _interruptible():
    """Unwind through process cleanup on terminal interruption or termination."""

    def interrupted(signum, frame):
        raise KeyboardInterrupt(f"Received {signal.Signals(signum).name}")

    previous = {}
    try:
        for signum in (signal.SIGINT, signal.SIGTERM, signal.SIGHUP):
            previous[signum] = signal.signal(signum, interrupted)
        yield
    finally:
        for signum, handler in previous.items():
            signal.signal(signum, handler)


def _signal_group(process, signum):
    try:
        os.killpg(process.pid, signum)
    except ProcessLookupError:
        pass


def _stop_processes(processes):
    """Terminate launch-owned process groups, including children of failed workers."""
    # A second terminal signal must not interrupt cleanup before SIGKILL.
    previous = {
        signum: signal.signal(signum, signal.SIG_IGN)
        for signum in (signal.SIGINT, signal.SIGTERM, signal.SIGHUP)
    }
    try:
        # A failed worker may have exited while a scoring child remains in its
        # group. Only signal process groups created by this launch.
        for process in processes:
            _signal_group(process, signal.SIGTERM)
        deadline = time.monotonic() + 5.0
        for process in processes:
            try:
                process.wait(timeout=max(0.0, deadline - time.monotonic()))
            except subprocess.TimeoutExpired:
                pass
        for process in processes:
            _signal_group(process, signal.SIGKILL)
        for process in processes:
            process.wait()
    finally:
        for signum, handler in previous.items():
            signal.signal(signum, handler)


def run_workers(output, plan):
    """Run all repeats, with at most one active worker per selected GPU."""
    output = Path(output)
    (output / "logs").mkdir()
    processes = {}
    handles = []
    worker_runtime = {}
    completed = set()
    started = time.monotonic()
    assignments = {item["replicate"]: item for item in plan["assignments"]}
    try:
        with _interruptible():
            while len(completed) < len(assignments):
                # Check every running worker before starting queued work. On a
                # failure, pending repeats stay unstarted and scoring is blocked.
                for name, process in processes.items():
                    if name in completed:
                        continue
                    returncode = process.poll()
                    if returncode is None:
                        continue
                    point = worker_runtime[name]
                    point["wall_seconds"] = time.monotonic() - point.pop("started")
                    point["returncode"] = returncode
                    completed.add(name)
                    if returncode:
                        raise RuntimeError(
                            f"{name} failed on GPU {point['gpu']} (exit {returncode}); inspect {output / 'logs' / (name + '.log')}"
                        )
                    print(
                        f"{name} finished on GPU {point['gpu']} ({point['wall_seconds'] / 3600:.2f} hours)",
                        flush=True,
                    )
                busy_gpus = {
                    assignments[name]["gpu"]
                    for name in processes
                    if name not in completed
                }
                for name, assignment in assignments.items():
                    if name in processes or assignment["gpu"] in busy_gpus:
                        continue
                    log_path = output / "logs" / f"{name}.log"
                    handle = log_path.open("x")
                    handles.append(handle)
                    environment = os.environ.copy()
                    environment["CUDA_VISIBLE_DEVICES"] = assignment["gpu"]
                    environment["PYTHONUNBUFFERED"] = "1"
                    worker_started = time.monotonic()
                    processes[name] = subprocess.Popen(
                        worker_command(output, assignment),
                        cwd=ROOT,
                        env=environment,
                        stdout=handle,
                        stderr=subprocess.STDOUT,
                        start_new_session=True,
                    )
                    worker_runtime[name] = {
                        "started": worker_started,
                        "gpu": assignment["gpu"],
                    }
                    busy_gpus.add(assignment["gpu"])
                    print(
                        f"{name} → GPU {assignment['gpu']} (CUDA_VISIBLE_DEVICES={assignment['gpu']}); log: {log_path}",
                        flush=True,
                    )
                if len(completed) < len(assignments):
                    time.sleep(0.5)
    except BaseException:
        # Successful workers have already closed their scoring child. Their
        # old process IDs must not be signalled hours later after PID reuse.
        unfinished = [
            process
            for name, process in processes.items()
            if name not in completed or worker_runtime[name]["returncode"] != 0
        ]
        _stop_processes(unfinished)
        raise
    finally:
        for name, process in processes.items():
            point = worker_runtime[name]
            if "started" in point:
                point["wall_seconds"] = time.monotonic() - point.pop("started")
                point["returncode"] = process.returncode
        for handle in handles:
            handle.close()
        write_json(
            output / "parallel_runtime.json",
            {
                "generation_parallel_wall_seconds": time.monotonic() - started,
                "workers": worker_runtime,
            },
        )
    return worker_runtime


def _run_evaluation(output, gpu):
    """Release all training workers before starting the evaluator on one GPU."""
    environment = os.environ.copy()
    environment["CUDA_VISIBLE_DEVICES"] = gpu
    command = [
        sys.executable,
        "-u",
        "-m",
        "stability_gfn.activation.retention_cli",
        "evaluate",
        "--run",
        str(output),
        "--output",
        str(output / "evaluation"),
        "--device",
        "cuda",
    ]
    process = None
    try:
        with _interruptible():
            process = subprocess.Popen(
                command, cwd=ROOT, env=environment, start_new_session=True
            )
            returncode = process.wait()
            if returncode:
                raise subprocess.CalledProcessError(returncode, command)
    except BaseException:
        if process is not None:
            _stop_processes([process])
        raise


def run_parallel(config_path, output, gpus):
    """Prepare, fit three complete repeats, verify/merge, then evaluate once."""
    from .retention_experiment import preflight

    config_path = project_path(config_path).resolve()
    output = project_path(output).resolve()
    if output.exists():
        raise FileExistsError(
            f"Preserving existing run {output}; use a new output directory"
        )
    config = json.loads(config_path.read_text())
    plan = make_parallel_plan(config, gpus)
    print(
        f"Checking frozen inputs and assets before running three repeats on {len(plan['gpus'])} GPUs",
        flush=True,
    )
    provenance = preflight(config)
    new_run(output, config)
    write_json(output / "provenance.json", provenance)
    write_json(output / "parallel_plan.json", plan)
    (output / "launch").mkdir()
    names = ["config.json", "provenance.json", "parallel_plan.json"]
    for name in ("run.sh", "run_activation_retention.sh"):
        shutil.copy2(ROOT / "scripts" / name, output / "launch" / name)
        names.append(f"launch/{name}")
    launch_hashes = {name: file_hash(output / name) for name in names}
    write_json(output / "launch_freeze.json", {"sha256": launch_hashes})
    launch_hashes["launch_freeze.json"] = file_hash(output / "launch_freeze.json")
    try:
        write_json(output / "status.json", {"status": "parallel_training"})
        run_workers(output, plan)
        for name, expected in launch_hashes.items():
            if file_hash(output / name) != expected:
                raise ValueError(f"Launch input changed while workers ran: {name}")
        print(
            "All three repeats finished; verifying and freezing the complete study",
            flush=True,
        )
        merge_repeats(output, expected_sources=provenance["sources"])
        print(
            f"All outputs frozen; starting final ADhunter evaluation on GPU {plan['evaluator_gpu']}",
            flush=True,
        )
        _run_evaluation(output, plan["evaluator_gpu"])
    except BaseException as error:
        write_json(
            output / "status.json",
            {
                "status": "generation_frozen_awaiting_withheld_evaluation"
                if (output / "final_manifest.json").exists()
                else "failed",
                "error_type": type(error).__name__,
                "error": str(error),
            },
        )
        raise
    return output / "evaluation" / "report.md"
