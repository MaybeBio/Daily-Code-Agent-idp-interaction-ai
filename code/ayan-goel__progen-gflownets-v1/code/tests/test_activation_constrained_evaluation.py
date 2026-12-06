"""Synthetic score joins and immutable-source checks for the new diagnostics."""

import json
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from stability_gfn.activation import constrained_experiment, generation_cli
from stability_gfn.activation.constrained_experiment import (
    constrained_metrics,
    evaluate_constrained_run,
    run_constrained_study,
)
from stability_gfn.activation.generation_evaluation import (
    evaluate_generation,
    freeze_generation_inputs,
)
from stability_gfn.artifacts import file_hash


def fixture_data():
    config = {
        "reward_formulation": "constrained_activation_v1",
        "evaluation_samples_per_prompt": 2,
        "adhunter_batch_size": 16,
        "reward": {"target_disorder_pass": 0.95, "max_kl": 1.0},
        "evaluation_screen": {"minimum_raw_adhunter_advantage": 0.05},
        "replicates": [{"name": f"repeat-{seed}"} for seed in range(3)],
    }
    rows, scores = [], {}
    for seed in range(3):
        for arm_index, arm in enumerate(("gfn", "supervised", "prior", "selected")):
            for prompt in range(2):
                # An empty selected prompt must remain in equal-prompt denominators.
                if arm == "selected" and prompt == 1:
                    continue
                for index in range(2):
                    tail = "ACDE"[arm_index] * 52 + "AG"[index]
                    identifier = f"{seed}/{arm}/{prompt}/{index}"
                    row = {
                        "id": identifier,
                        "replicate": f"repeat-{seed}",
                        "arm": arm,
                        "prompt_id": f"prompt-{prompt}",
                        "prompt_index": prompt,
                        "sequence": "P" * 16 + tail,
                        "tail": tail,
                        "paddle_score": (-2.0, 3.0)[index],
                        "disorder_mean": 0.8,
                        "disorder_fraction": 0.5
                        if arm == "gfn" and prompt == 1
                        else 0.9,
                        "disorder_pass": not (arm == "gfn" and prompt == 1),
                        "log_factor": 0.0,
                        "log_prior": -4.0,
                    }
                    if arm != "selected":
                        ratio = (-0.2, 0.4)[index] if arm == "gfn" else 0.0
                        row["log_policy"] = row["log_prior"] + ratio
                    else:
                        row["source_proposal_log_policy"] = -4.0
                    rows.append(row)
                    scores[identifier] = {
                        "gfn": 3.0,
                        "supervised": 2.0,
                        "prior": 1.0,
                        "selected": 4.0,
                    }[arm]
    calibration = {"clip_lower": -1.0, "clip_upper": 2.0}
    return config, rows, scores, calibration


def frozen_fixture(root):
    config, rows, _, calibration = fixture_data()
    run = root / "training"
    run.mkdir()
    files = {
        "config": config,
        "prompts": [{"id": f"prompt-{i}"} for i in range(2)],
        "training_tails": ["A" * 53],
        "reference_tails": ["C" * 53],
        "costs": {"synthetic_sequences": len(rows)},
        "evaluator_manifest": {"synthetic": True},
        "calibration": calibration,
    }
    artifacts = {}
    for name, value in files.items():
        path = run / f"{name}.json"
        path.write_text(json.dumps(value))
        artifacts[name] = path
    candidates = run / "candidates.jsonl"
    candidates.write_text("".join(json.dumps(row) + "\n" for row in rows))
    artifacts["candidates"] = candidates
    checkpoint = run / "fake_checkpoint.txt"
    checkpoint.write_text("synthetic fixture, no model")
    artifacts["checkpoint/gfn"] = checkpoint
    for name in (
        "generation_cli.py",
        "generation_evaluation.py",
        "constrained_experiment.py",
    ):
        artifacts[f"source/{name}"] = Path(generation_cli.__file__).parent / name
    freeze_generation_inputs(run, artifacts, metadata={"synthetic": True})
    return run


def fake_adhunter_process(command, check):
    assert check
    output = Path(command[command.index("--output") + 1])
    manifest_path = Path(command[command.index("--manifest") + 1])
    manifest = json.loads(manifest_path.read_text())
    rows_path = manifest_path.parent / manifest["artifacts"]["candidates"]["path"]
    rows = [json.loads(line) for line in rows_path.read_text().splitlines()]
    _, _, scores, _ = fixture_data()
    output.mkdir()
    predictions = output / "predictions.jsonl"
    predictions.write_text(
        "".join(
            json.dumps(
                {
                    "id": row["id"],
                    "adhunter_score": scores[row["id"]],
                    "ensemble_variance": 0.1,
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
        "unique_tails_scored": 8,
        "esm_forward_batches": 1,
        "head_sequence_evaluations": 160,
        "elapsed_seconds": 0.1,
    }
    (output / "provenance.json").write_text(json.dumps(provenance))
    (output / "status.json").write_text(json.dumps({"status": "complete"}))
    return subprocess.CompletedProcess(command, 0)


class ConstrainedEvaluationTests(unittest.TestCase):
    def metric_fixture(self):
        config, rows, scores, calibration = fixture_data()
        primary = evaluate_generation(rows, scores, ["A" * 53], expected_per_prompt=2)
        return constrained_metrics(
            rows, scores, ["A" * 53], config, calibration, primary
        )

    def test_empty_eligible_prompt_stays_undefined_and_primary_is_preserved(self):
        metrics = self.metric_fixture()
        repeat = metrics["replicates"]["repeat-0"]
        self.assertIsNone(repeat["gfn"]["equal_prompt"]["eligible_mean_adhunter"])
        self.assertIsNone(repeat["selected"]["equal_prompt"]["eligible_mean_adhunter"])
        self.assertEqual(repeat["gfn"]["per_prompt"]["prompt-0"]["eligible_noncopy"], 1)
        self.assertEqual(
            repeat["supervised"]["equal_prompt"]["eligible_mean_adhunter"], 2.0
        )
        self.assertIsNone(
            metrics["paired_conditional_differences"]["gfn_minus_supervised"][
                "eligible_mean_adhunter"
            ]["mean"]
        )
        screen = metrics["prospective_engineering_screen"]["replicates"]["repeat-0"]
        self.assertEqual(screen["raw_adhunter_difference"], 1.0)
        self.assertFalse(screen["all_screen_checks_pass"])

    def test_kl_uses_raw_policy_probability_and_selection_is_undefined(self):
        metrics = self.metric_fixture()
        repeat = metrics["replicates"]["repeat-0"]
        point = repeat["gfn"]["per_prompt"]["prompt-0"]
        self.assertAlmostEqual(point["kl_to_prior"]["estimate_nats"], 0.1)
        self.assertAlmostEqual(point["kl_to_prior"]["monte_carlo_standard_error"], 0.3)
        self.assertEqual(point["paddle_below_calibrated_range_fraction"], 0.5)
        self.assertEqual(point["paddle_above_calibrated_range_fraction"], 0.5)
        self.assertIsNone(repeat["selected"]["per_prompt"]["prompt-0"]["kl_to_prior"])
        self.assertEqual(repeat["selected"]["per_prompt"]["prompt-1"]["eligible"], 0)

    def test_frozen_evaluation_adds_report_without_altering_primary_and_recovers(self):
        with tempfile.TemporaryDirectory() as directory:
            run = frozen_fixture(Path(directory))
            output = run / "evaluation"
            with patch.object(
                generation_cli.subprocess, "run", side_effect=fake_adhunter_process
            ) as process:
                report = evaluate_constrained_run(run, output, "cpu")
                self.assertEqual(report, output / "constrained_report.md")
                primary = (output / "metrics.json").read_bytes()
                report_text = report.read_text()
                self.assertIn("development evidence", report_text)
                self.assertIn("not statistical significance", report_text)
                evaluate_constrained_run(run, output, "cpu")
                process.assert_called_once()
                self.assertEqual(primary, (output / "metrics.json").read_bytes())
                self.assertEqual(report_text, report.read_text())

    def test_changed_current_diagnostic_source_stops_before_inference(self):
        with tempfile.TemporaryDirectory() as directory:
            run = frozen_fixture(Path(directory))
            with (
                patch.object(
                    constrained_experiment, "file_hash", return_value="changed"
                ),
                patch.object(constrained_experiment, "evaluate_run") as evaluate,
            ):
                with self.assertRaisesRegex(ValueError, "source differs"):
                    evaluate_constrained_run(run, run / "evaluation", "cpu")
                evaluate.assert_not_called()

    def test_run_adapter_waits_for_original_run_then_adds_diagnostics(self):
        with (
            tempfile.TemporaryDirectory() as directory,
            patch.object(
                constrained_experiment,
                "run_study",
                return_value=Path("run/evaluation/report.md"),
            ) as run,
            patch.object(
                constrained_experiment,
                "write_constrained_report",
                return_value=Path("supplement.md"),
            ) as supplement,
        ):
            config = Path(directory) / "config.json"
            config.write_text(json.dumps(fixture_data()[0]))
            result = run_constrained_study(config, "run", "cuda")
            run.assert_called_once_with(config, "run", "cuda")
            supplement.assert_called_once_with("run", Path("run/evaluation"))
            self.assertEqual(result, Path("supplement.md"))

    def test_wrong_reward_configuration_is_rejected_before_training(self):
        with tempfile.TemporaryDirectory() as directory:
            config = Path(directory) / "config.json"
            config.write_text('{"reward_formulation":"activation_v1"}')
            with patch.object(constrained_experiment, "run_study") as run:
                with self.assertRaisesRegex(ValueError, "constrained activation"):
                    run_constrained_study(config, "unused", "cpu")
                run.assert_not_called()


if __name__ == "__main__":
    unittest.main()
