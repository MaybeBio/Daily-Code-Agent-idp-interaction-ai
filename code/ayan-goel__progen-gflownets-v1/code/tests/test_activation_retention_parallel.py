"""CPU-only checks for GPU assignment, concurrent launch and scoring boundaries."""

import json
import os
import signal
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

from stability_gfn.activation import retention_cli, retention_parallel
from stability_gfn.artifacts import file_hash, write_json


def study_config():
    return {"replicates": [{"name": f"replicate-{index}"} for index in (1, 2, 3)]}


# Each process must see all three start files before it can finish. This tests
# real concurrency without importing torch or initializing a CUDA device.
WORKER_STUB = """
import json, os, pathlib, signal, subprocess, sys, time
output, name, mode = pathlib.Path(sys.argv[1]), sys.argv[2], sys.argv[3]
if mode == 'failure':
    child_code = 'import signal,time; signal.signal(signal.SIGTERM,signal.SIG_IGN); time.sleep(30)'
    child = subprocess.Popen([sys.executable, '-c', child_code])
    (output / (name + '.child')).write_text(str(child.pid))
(output / (name + '.started')).write_text(json.dumps({
    'gpu': os.environ['CUDA_VISIBLE_DEVICES'], 'pid': os.getpid()
}))
deadline = time.monotonic() + 5
while len(list(output.glob('*.started'))) != 3:
    if time.monotonic() > deadline:
        sys.exit(9)
    time.sleep(0.01)
print(name + ' saw all three workers', flush=True)
if mode == 'failure':
    if name == 'replicate-1':
        sys.exit(7)
    time.sleep(30)
"""

# A nonblocking file lock stands in for exclusive ownership of each GPU. The
# second worker stays active until the queued third worker starts, proving that
# a freed device is reused without waiting for every current worker to finish.
QUEUED_WORKER_STUB = """
import fcntl, json, os, pathlib, sys, time
output, name, mode = pathlib.Path(sys.argv[1]), sys.argv[2], sys.argv[3]
gpu = os.environ['CUDA_VISIBLE_DEVICES']
lock = (output / (gpu + '.lock')).open('w')
fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
(output / (name + '.started')).write_text(json.dumps({
    'gpu': gpu, 'time': time.monotonic()
}))
deadline = time.monotonic() + 5
if name in ('replicate-1', 'replicate-2'):
    while not all((output / (worker + '.started')).exists()
                  for worker in ('replicate-1', 'replicate-2')):
        if time.monotonic() > deadline:
            sys.exit(9)
        time.sleep(0.01)
if mode == 'failure' and name == 'replicate-1':
    sys.exit(7)
if name == 'replicate-2':
    while not (output / 'replicate-3.started').exists():
        if time.monotonic() > deadline:
            sys.exit(9)
        time.sleep(0.01)
if name == 'replicate-3' and not (output / 'replicate-1.finished').exists():
    sys.exit(8)
(output / (name + '.finished')).write_text(str(time.monotonic()))
"""


class RetentionParallelTests(unittest.TestCase):
    def test_gpu_validation_and_complete_repeat_plan(self):
        self.assertEqual(retention_parallel.parse_gpus("00, 1,7"), ["0", "1", "7"])
        self.assertEqual(retention_parallel.parse_gpus("00, 1"), ["0", "1"])
        for value in (
            None,
            "",
            "0",
            "0,0",
            "0,00",
            "0,1,2,3",
            "0,0,7",
            "0,00,7",
            "-1,2,3",
            "0,,2",
            "x,1,2",
            "0;echo,1,2",
        ):
            with self.subTest(value=value), self.assertRaises(ValueError):
                retention_parallel.parse_gpus(value)
        config = study_config()
        with patch.dict(os.environ, {"CUDA_VISIBLE_DEVICES": "99"}):
            plan = retention_parallel.make_parallel_plan(config, "0,1,7")
        self.assertEqual(config, study_config())
        self.assertEqual(plan["evaluator_gpu"], "0")
        self.assertEqual(plan["inherited_cuda_visible_devices"], "99")
        self.assertFalse(plan["gpu_availability_checked"])
        for index, gpu in enumerate(("0", "1", "7"), 1):
            assignment = plan["assignments"][index - 1]
            self.assertEqual(assignment["replicate"], f"replicate-{index}")
            self.assertEqual(assignment["gpu"], gpu)
            command = retention_parallel.worker_command(
                Path("/tmp/example"), assignment
            )
            self.assertEqual(
                command[command.index("--replicate") + 1], assignment["replicate"]
            )
            self.assertEqual(
                command[command.index("--config") + 1], "/tmp/example/config.json"
            )
        queued = retention_parallel.make_parallel_plan(config, "0,1")
        self.assertEqual(queued["mode"], "queued_repeats")
        self.assertEqual(
            [item["gpu"] for item in queued["assignments"]], ["0", "1", "0"]
        )
        self.assertEqual(
            [item["replicate"] for item in queued["assignments"]],
            [item["name"] for item in config["replicates"]],
        )

    def test_two_gpu_queue_runs_all_repeats_without_device_overlap(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory)
            plan = retention_parallel.make_parallel_plan(study_config(), "0,1")

            def command(folder, assignment):
                return [
                    sys.executable,
                    "-c",
                    QUEUED_WORKER_STUB,
                    str(folder),
                    assignment["replicate"],
                    "success",
                ]

            with (
                patch.object(retention_parallel, "worker_command", side_effect=command),
                patch.dict(os.environ, {"CUDA_VISIBLE_DEVICES": "99"}),
            ):
                runtime = retention_parallel.run_workers(output, plan)
                self.assertEqual(os.environ["CUDA_VISIBLE_DEVICES"], "99")
            starts = [
                json.loads((output / f"replicate-{index}.started").read_text())
                for index in (1, 2, 3)
            ]
            finishes = [
                float((output / f"replicate-{index}.finished").read_text())
                for index in (1, 2, 3)
            ]
            self.assertEqual([item["gpu"] for item in starts], ["0", "1", "0"])
            self.assertLess(starts[1]["time"], finishes[0])
            self.assertGreater(starts[2]["time"], finishes[0])
            self.assertLess(starts[2]["time"], finishes[1])
            self.assertEqual(len(runtime), 3)
            self.assertTrue(all(item["returncode"] == 0 for item in runtime.values()))

    def test_two_gpu_failure_does_not_start_queued_repeat(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory)
            plan = retention_parallel.make_parallel_plan(study_config(), "0,1")

            def command(folder, assignment):
                return [
                    sys.executable,
                    "-c",
                    QUEUED_WORKER_STUB,
                    str(folder),
                    assignment["replicate"],
                    "failure",
                ]

            with patch.object(
                retention_parallel, "worker_command", side_effect=command
            ):
                with self.assertRaisesRegex(
                    RuntimeError, r"replicate-1 failed.*exit 7"
                ):
                    retention_parallel.run_workers(output, plan)
            self.assertFalse((output / "replicate-3.started").exists())
            self.assertFalse((output / "logs/replicate-3.log").exists())
            runtime = json.loads((output / "parallel_runtime.json").read_text())[
                "workers"
            ]
            self.assertEqual(set(runtime), {"replicate-1", "replicate-2"})
            self.assertTrue(
                all(item["returncode"] is not None for item in runtime.values())
            )

    def test_real_cpu_workers_launch_concurrently_with_separate_masks(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory)
            plan = retention_parallel.make_parallel_plan(study_config(), "0,1,7")

            def command(folder, assignment):
                return [
                    sys.executable,
                    "-c",
                    WORKER_STUB,
                    str(folder),
                    assignment["replicate"],
                    "success",
                ]

            with (
                patch.object(retention_parallel, "worker_command", side_effect=command),
                patch.dict(os.environ, {"CUDA_VISIBLE_DEVICES": "99"}),
            ):
                runtime = retention_parallel.run_workers(output, plan)
                self.assertEqual(os.environ["CUDA_VISIBLE_DEVICES"], "99")
            for assignment in plan["assignments"]:
                name = assignment["replicate"]
                started = json.loads((output / f"{name}.started").read_text())
                self.assertEqual(started["gpu"], assignment["gpu"])
                self.assertEqual(runtime[name]["returncode"], 0)
                self.assertIn(
                    "saw all three workers",
                    (output / "logs" / f"{name}.log").read_text(),
                )
            self.assertEqual(
                json.loads((output / "parallel_runtime.json").read_text())["workers"],
                runtime,
            )

    def test_failed_worker_stops_siblings_and_orphaned_scoring_children(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory)
            plan = retention_parallel.make_parallel_plan(study_config(), "0,1,7")

            def command(folder, assignment):
                return [
                    sys.executable,
                    "-c",
                    WORKER_STUB,
                    str(folder),
                    assignment["replicate"],
                    "failure",
                ]

            try:
                with patch.object(
                    retention_parallel, "worker_command", side_effect=command
                ):
                    with self.assertRaisesRegex(
                        RuntimeError, r"replicate-1 failed.*exit 7"
                    ):
                        retention_parallel.run_workers(output, plan)
                child_ids = [int(path.read_text()) for path in output.glob("*.child")]
                self.assertEqual(len(child_ids), 3)
                deadline = time.monotonic() + 3
                while time.monotonic() < deadline:
                    # A child orphan can briefly remain a zombie awaiting the
                    # host init reaper; it has already stopped executing.
                    active = []
                    for pid in child_ids:
                        stat = Path(f"/proc/{pid}/stat")
                        try:
                            state = stat.read_text().split()[2]
                        except (FileNotFoundError, ProcessLookupError):
                            continue
                        if state != "Z":
                            active.append(pid)
                    if not active:
                        break
                    time.sleep(0.02)
                self.assertFalse(active, f"Scoring descendants still running: {active}")
            finally:
                for path in output.glob("*.started"):
                    pid = json.loads(path.read_text())["pid"]
                    try:
                        os.killpg(pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass

    def test_evaluator_interruption_cleans_its_group_and_restores_signals(self):
        process = Mock(pid=123456)
        previous = signal.getsignal(signal.SIGINT)
        waits = []

        def wait(**kwargs):
            waits.append(kwargs)
            if len(waits) == 1:
                raise KeyboardInterrupt()
            self.assertEqual(signal.getsignal(signal.SIGINT), signal.SIG_IGN)
            return 0

        process.wait.side_effect = wait
        with (
            patch.object(
                retention_parallel.subprocess, "Popen", return_value=process
            ) as launch,
            patch.object(retention_parallel.os, "killpg") as kill,
        ):
            with self.assertRaises(KeyboardInterrupt):
                retention_parallel._run_evaluation(Path("/tmp/test"), "7")
            self.assertEqual(
                launch.call_args.kwargs["env"]["CUDA_VISIBLE_DEVICES"], "7"
            )
            self.assertTrue(launch.call_args.kwargs["start_new_session"])
            self.assertEqual(
                [item.args for item in kill.call_args_list],
                [(123456, signal.SIGTERM), (123456, signal.SIGKILL)],
            )
        self.assertEqual(signal.getsignal(signal.SIGINT), previous)

    def test_scoring_requires_successful_workers_merge_and_unchanged_launch(self):
        for failure in (None, "worker", "tamper", "merge"):
            with (
                self.subTest(failure=failure),
                tempfile.TemporaryDirectory() as directory,
            ):
                root = Path(directory)
                config_path = root / "input.json"
                write_json(config_path, study_config())
                output = root / "run"
                events = []

                def workers(folder, plan):
                    events.append("workers")
                    if failure == "worker":
                        raise RuntimeError("synthetic worker failure")
                    if failure == "tamper":
                        (folder / "parallel_plan.json").write_text("{}")

                def merge(folder, expected_sources):
                    events.append("merge")
                    self.assertEqual(expected_sources, {"example.py": "synthetic"})
                    freeze = json.loads((folder / "launch_freeze.json").read_text())
                    for name, digest in freeze["sha256"].items():
                        self.assertEqual(file_hash(folder / name), digest)
                    if failure == "merge":
                        raise ValueError("synthetic merge failure")
                    write_json(folder / "final_manifest.json", {"synthetic": True})

                def evaluate(folder, gpu):
                    self.assertTrue((folder / "final_manifest.json").exists())
                    self.assertEqual(gpu, "0")
                    events.append("evaluate")

                with (
                    patch(
                        "stability_gfn.activation.retention_experiment.preflight",
                        return_value={"sources": {"example.py": "synthetic"}},
                    ),
                    patch.object(
                        retention_parallel, "run_workers", side_effect=workers
                    ),
                    patch.object(
                        retention_parallel, "merge_repeats", side_effect=merge
                    ),
                    patch.object(
                        retention_parallel, "_run_evaluation", side_effect=evaluate
                    ),
                ):
                    if failure is None:
                        result = retention_parallel.run_parallel(
                            config_path, output, "0,1,7"
                        )
                        self.assertEqual(result, output / "evaluation/report.md")
                        self.assertEqual(events, ["workers", "merge", "evaluate"])
                    else:
                        with self.assertRaises((ValueError, RuntimeError)):
                            retention_parallel.run_parallel(
                                config_path, output, "0,1,7"
                            )
                        self.assertNotIn("evaluate", events)
                        self.assertEqual(
                            json.loads((output / "status.json").read_text())["status"],
                            "failed",
                        )
                        if failure in ("worker", "tamper"):
                            self.assertNotIn("merge", events)

    def test_existing_output_and_invalid_gpus_fail_before_preflight(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory)
            with patch(
                "stability_gfn.activation.retention_experiment.preflight"
            ) as preflight:
                with self.assertRaises(FileExistsError):
                    retention_parallel.run_parallel("nonexistent.json", output, "0,1,7")
                with self.assertRaises(ValueError):
                    retention_cli.check_study(
                        "configs/activation-retention.json", gpus="0,0,1"
                    )
                preflight.assert_not_called()

    def test_public_cli_routes_gpu_option_and_refuses_cpu_training(self):
        from stability_gfn.__main__ import main

        with (
            patch.object(retention_cli, "check_study", return_value={}) as check,
            patch.object(retention_cli, "run_study", return_value="report") as run,
        ):
            with patch.object(
                sys,
                "argv",
                [
                    "stability_gfn",
                    "activation-retention",
                    "--gpus",
                    "0,1",
                    "--check-only",
                ],
            ):
                main()
                self.assertEqual(check.call_args.kwargs, {"gpus": "0,1"})
                run.assert_not_called()
            with patch.object(
                sys,
                "argv",
                [
                    "stability_gfn",
                    "activation-retention",
                    "--gpus",
                    "0,1",
                    "--output",
                    "runs/test",
                ],
            ):
                main()
                self.assertEqual(run.call_args.kwargs, {"gpus": "0,1"})
            run.reset_mock()
            with (
                patch.object(
                    sys,
                    "argv",
                    [
                        "stability_gfn",
                        "activation-retention",
                        "--gpus",
                        "0,1",
                        "--device",
                        "cpu",
                        "--output",
                        "runs/test",
                    ],
                ),
                self.assertRaises(SystemExit),
            ):
                main()
            run.assert_not_called()

    def test_convenience_script_forwards_gpu_numbers_and_output_override(self):
        # A stand-in shared launcher records arguments, so this exercise cannot
        # accidentally launch training even if argument forwarding regresses.
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            scripts = root / "scripts"
            scripts.mkdir()
            helper = scripts / "run_activation_retention.sh"
            helper.write_bytes(
                (
                    retention_parallel.ROOT / "scripts/run_activation_retention.sh"
                ).read_bytes()
            )
            launcher = scripts / "run.sh"
            launcher.write_text('#!/usr/bin/env bash\nprintf "%s\\n" "$@"\n')
            launcher.chmod(0o755)
            result = subprocess.run(
                ["bash", str(helper), "0,1", "--output", "runs/custom"],
                check=True,
                capture_output=True,
                text=True,
            )
            self.assertEqual(
                result.stdout.splitlines(),
                [
                    "activation-retention",
                    "--output",
                    "runs/activation-retention-v1",
                    "--gpus",
                    "0,1",
                    "--output",
                    "runs/custom",
                ],
            )


if __name__ == "__main__":
    unittest.main()
