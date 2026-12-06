"""Final-evaluation orchestration with synthetic subprocess outputs only."""

import json
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from stability_gfn.activation import generation_cli
from stability_gfn.activation.generation_cli import (
    build_parser,
    evaluate_run,
    run_study,
)
from stability_gfn.activation.generation_evaluation import freeze_generation_inputs
from stability_gfn.artifacts import file_hash


def frozen_fixture(root):
    run = root / "training"
    run.mkdir()
    config = {
        "evaluation_samples_per_prompt": 1,
        "adhunter_batch_size": 16,
        "replicates": [{"name": f"repeat-{seed}"} for seed in range(3)],
    }
    rows = []
    for seed in range(3):
        for index, arm in enumerate(("gfn", "supervised", "prior", "selected")):
            tail = "ACDE"[index] * 53
            rows.append(
                {
                    "id": f"{seed}/{arm}",
                    "replicate": f"repeat-{seed}",
                    "arm": arm,
                    "prompt_id": "fixed-prompt",
                    "prompt_index": 0,
                    "sequence": "P" * 16 + tail,
                    "tail": tail,
                    "paddle_score": 2.0,
                    "disorder_mean": 0.8,
                    "disorder_fraction": 0.9,
                    "disorder_pass": True,
                    "log_factor": 0.0,
                }
            )
    files = {
        "config": config,
        "prompts": [{"id": "fixed-prompt"}],
        "training_tails": ["A" * 53],
        "reference_tails": ["C" * 53],
        "costs": {"prior_proposals": 12, "training_seconds": 3.0},
        "evaluator_manifest": {"synthetic": True},
    }
    artifacts = {}
    for name, value in files.items():
        path = run / f"{name}.json"
        path.write_text(json.dumps(value))
        artifacts[name] = path
    path = run / "candidates.jsonl"
    path.write_text("".join(json.dumps(row) + "\n" for row in rows))
    artifacts["candidates"] = path
    checkpoint = run / "synthetic_checkpoint.txt"
    checkpoint.write_text("no weights")
    artifacts["checkpoint/gfn"] = checkpoint
    for name in ("generation_cli.py", "generation_evaluation.py"):
        artifacts[f"source/{name}"] = Path(generation_cli.__file__).parent / name
    freeze_generation_inputs(run, artifacts, metadata={"synthetic": True})
    return run


def synthetic_adhunter_process(command, check):
    """Produce the real CLI's artifact schema, without importing any predictor."""
    assert check is True
    assert command[2] == "stability_gfn.activation.adhunter_cli"
    output = Path(command[command.index("--output") + 1])
    manifest_path = Path(command[command.index("--manifest") + 1])
    manifest = json.loads(manifest_path.read_text())
    rows_path = manifest_path.parent / manifest["artifacts"]["candidates"]["path"]
    rows = [json.loads(line) for line in rows_path.read_text().splitlines()]
    output.mkdir()
    means = {"gfn": 3.0, "supervised": 2.0, "prior": 1.0, "selected": 4.0}
    predictions = output / "predictions.jsonl"
    predictions.write_text(
        "".join(
            json.dumps(
                {
                    "id": row["id"],
                    "adhunter_score": means[row["arm"]],
                    "ensemble_variance": 0.2,
                }
            )
            + "\n"
            for row in rows
        )
    )
    provenance = {
        "final_manifest_sha256": file_hash(manifest_path),
        "frozen_payload_sha256": manifest["manifest_sha256"],
        "candidates_sha256": manifest["artifacts"]["candidates"]["sha256"],
        "predictions_sha256": file_hash(predictions),
        "rows_requested": len(rows),
        "outputs_selected_using_adhunter": False,
        "activity_threshold": None,
        "unique_tails_scored": 4,
        "esm_forward_batches": 1,
        "head_sequence_evaluations": 80,
        "elapsed_seconds": 0.1,
    }
    (output / "provenance.json").write_text(json.dumps(provenance))
    (output / "status.json").write_text(json.dumps({"status": "complete"}))
    return subprocess.CompletedProcess(command, 0)


class GenerationCliTests(unittest.TestCase):
    def test_root_constrained_preflight_does_not_start_a_study(self):
        from stability_gfn.__main__ import main

        with tempfile.TemporaryDirectory() as directory:
            config = Path(directory) / "config.json"
            config.write_text('{"synthetic": true}')
            with (
                patch(
                    "sys.argv",
                    [
                        "stability_gfn",
                        "activation-constrained",
                        "--check-only",
                        "--config",
                        str(config),
                    ],
                ),
                patch(
                    "stability_gfn.activation.generation_data.preflight",
                    return_value={"status": "ready"},
                ) as preflight,
                patch.object(generation_cli, "run_study") as run,
            ):
                main()
                preflight.assert_called_once_with({"synthetic": True})
                run.assert_not_called()

    def test_root_new_and_legacy_commands_use_their_own_entrypoints(self):
        from stability_gfn.__main__ import main
        from stability_gfn.activation.assets import ROOT

        for command, module, function, config in (
            (
                "activation-study",
                "generation_cli",
                "run_study",
                "activation-generation.json",
            ),
            (
                "activation-constrained",
                "constrained_experiment",
                "run_constrained_study",
                "activation-constrained.json",
            ),
        ):
            with (
                self.subTest(command=command),
                patch(
                    "sys.argv",
                    ["stability_gfn", command, "--output", "runs/unused-fixture"],
                ),
                patch(
                    f"stability_gfn.activation.{module}.{function}",
                    return_value="synthetic report",
                ) as run,
            ):
                main()
                run.assert_called_once_with(
                    ROOT / "configs" / config, ROOT / "runs/unused-fixture", "cuda"
                )

    def test_root_constrained_evaluation_routes_frozen_recovery(self):
        from stability_gfn.__main__ import main
        from stability_gfn.activation.assets import ROOT

        with (
            patch(
                "sys.argv",
                [
                    "stability_gfn",
                    "evaluate-activation-constrained",
                    "--run",
                    "runs/unused-fixture",
                    "--output",
                    "runs/unused-fixture/evaluation-retry",
                    "--device",
                    "cpu",
                ],
            ),
            patch(
                "stability_gfn.activation.constrained_experiment.evaluate_constrained_run",
                return_value="synthetic report",
            ) as evaluate,
        ):
            main()
            evaluate.assert_called_once_with(
                ROOT / "runs/unused-fixture",
                ROOT / "runs/unused-fixture/evaluation-retry",
                "cpu",
            )

    def test_train_child_does_not_precreate_output_and_finishes_before_evaluation(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            config = folder / "config.json"
            config.write_text("{}")
            output = folder / "run"
            order = []

            def child(command, check):
                self.assertFalse(output.exists())
                self.assertEqual(
                    command[2:4], ["stability_gfn.activation.generation_cli", "fit"]
                )
                self.assertEqual(command[command.index("--config") + 1], str(config))
                self.assertTrue(check)
                order.append("training_exited")

            def evaluate(run, destination, device):
                self.assertEqual(order, ["training_exited"])
                self.assertEqual(run, output)
                self.assertEqual(destination, output / "evaluation")
                self.assertEqual(device, "cuda")
                order.append("evaluate")
                return destination / "report.md"

            with (
                patch.object(generation_cli.subprocess, "run", side_effect=child),
                patch.object(generation_cli, "evaluate_run", side_effect=evaluate),
            ):
                report = run_study(config, output, "cuda")
            self.assertEqual(report, output / "evaluation/report.md")
            self.assertEqual(order, ["training_exited", "evaluate"])

    def test_failed_training_never_launches_final_evaluation(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            config = folder / "config.json"
            config.write_text("{}")
            with (
                patch.object(
                    generation_cli.subprocess,
                    "run",
                    side_effect=subprocess.CalledProcessError(1, "fit"),
                ),
                patch.object(generation_cli, "evaluate_run") as evaluate,
            ):
                with self.assertRaises(subprocess.CalledProcessError):
                    run_study(config, folder / "run", "cpu")
                evaluate.assert_not_called()

    def test_frozen_evaluation_reports_all_replicates_and_recovers_without_inference(
        self,
    ):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            run = frozen_fixture(root)
            output = run / "evaluation"
            with patch.object(
                generation_cli.subprocess, "run", side_effect=synthetic_adhunter_process
            ) as process:
                report = evaluate_run(run, output, "cpu")
                process.assert_called_once()
                run_status = json.loads((run / "status.json").read_text())
                self.assertEqual(run_status["status"], "complete")
                self.assertEqual(run_status["evaluation_report"], str(report))
                self.assertEqual(
                    run_status["final_manifest_sha256"],
                    file_hash(run / "final_manifest.json"),
                )
                self.assertIn(
                    "ADhunter predicted activation strength", report.read_text()
                )
                self.assertIn("prior_proposals", report.read_text())
                self.assertIn("no experimental activity", report.read_text().lower())
                saved = json.loads((output / "metrics.json").read_text())
                effects = saved["metrics"]["paired_differences"]
                self.assertEqual(
                    effects["gfn_minus_supervised"]["mean_adhunter_score"]["values"],
                    [1.0, 1.0, 1.0],
                )
                self.assertEqual(
                    effects["gfn_minus_selected"]["mean_adhunter_score"]["values"],
                    [-1.0, -1.0, -1.0],
                )
                old_bytes = report.read_bytes()
                (run / "status.json").write_text(
                    '{"status":"generation_frozen_awaiting_withheld_evaluation"}'
                )
                self.assertEqual(evaluate_run(run, output, "cpu"), report)
                self.assertEqual(
                    json.loads((run / "status.json").read_text())["status"],
                    "complete",
                )
                self.assertEqual(report.read_bytes(), old_bytes)
                (output / "status.json").write_text('{"status":"failed"}')
                evaluate_run(run, output, "cpu")
                process.assert_called_once()

    def test_input_change_stops_before_any_subprocess_or_output_directory(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            run = frozen_fixture(root)
            (run / "costs.json").write_text("{}")
            with patch.object(generation_cli.subprocess, "run") as process:
                with self.assertRaisesRegex(ValueError, "changed"):
                    evaluate_run(run, run / "evaluation", "cpu")
                process.assert_not_called()
            self.assertFalse((run / "evaluation").exists())

    def test_changed_prediction_file_or_result_file_cannot_be_reused(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            run = frozen_fixture(root)
            output = run / "evaluation"
            with patch.object(
                generation_cli.subprocess, "run", side_effect=synthetic_adhunter_process
            ):
                evaluate_run(run, output, "cpu")
            (output / "adhunter/predictions.jsonl").write_text("{}\n")
            with patch.object(generation_cli.subprocess, "run") as process:
                with self.assertRaisesRegex(ValueError, "provenance"):
                    evaluate_run(run, output, "cpu")
                process.assert_not_called()

    def test_incomplete_evaluator_outputs_require_new_folder_not_silent_overwrite(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            run = frozen_fixture(root)
            output = run / "evaluation"

            def interrupted(command, check):
                scorer = Path(command[command.index("--output") + 1])
                scorer.mkdir()
                (scorer / "status.json").write_text('{"status":"failed"}')
                raise subprocess.CalledProcessError(1, command)

            with patch.object(
                generation_cli.subprocess, "run", side_effect=interrupted
            ):
                with self.assertRaises(subprocess.CalledProcessError):
                    evaluate_run(run, output, "cpu")
            with patch.object(generation_cli.subprocess, "run") as process:
                with self.assertRaisesRegex(ValueError, "new evaluation output"):
                    evaluate_run(run, output, "cpu")
                process.assert_not_called()

    def test_subcommands_keep_training_and_evaluation_arguments_distinct(self):
        args = build_parser().parse_args(
            ["evaluate", "--run", "saved", "--output", "new", "--device", "cpu"]
        )
        self.assertEqual(args.command, "evaluate")
        self.assertEqual(args.run, "saved")
        self.assertEqual(args.device, "cpu")
        args = build_parser().parse_args(["fit", "--output", "new"])
        self.assertEqual(args.config, "configs/activation-generation.json")
        self.assertEqual(args.device, "cuda")


if __name__ == "__main__":
    unittest.main()
