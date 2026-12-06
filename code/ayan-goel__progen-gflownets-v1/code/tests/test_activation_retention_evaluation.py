"""Paired retention contrasts and final-evaluation guards on synthetic sequences."""

import copy
import json
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from stability_gfn.activation import retention_cli
from stability_gfn.activation.generation_evaluation import freeze_generation_inputs
from stability_gfn.activation.retention_evaluation import (
    evaluate_retention,
    validate_retention_rows,
)
from stability_gfn.artifacts import file_hash


def synthetic_panel():
    config = {
        "reward_formulation": "validated_activation_retention_v1",
        "conditions": ["no_retention", "retention"],
        "replicates": [{"name": f"replicate-{index}"} for index in range(1, 4)],
        "evaluation_samples_per_prompt": 1,
        "adhunter_batch_size": 16,
        "reward": {"target_disorder_pass": 0.95, "max_kl": 1.0},
        "evaluation_screen": {"minimum_raw_adhunter_advantage": 0.05},
    }
    rows = []
    scores = {}
    for condition in config["conditions"]:
        for repeat in config["replicates"]:
            for prompt_index in range(2):
                for arm_index, arm in enumerate(
                    ("gfn", "supervised", "prior", "selected")
                ):
                    tail = "ACDE"[arm_index] * 53
                    identifier = f"{condition}/{repeat['name']}/{prompt_index}/{arm}"
                    row = {
                        "id": identifier,
                        "condition": condition,
                        "replicate": repeat["name"],
                        "arm": arm,
                        "prompt_id": f"prompt-{prompt_index}",
                        "prompt_index": prompt_index,
                        "sequence": "PQ"[prompt_index] * 16 + tail,
                        "tail": tail,
                        "paddle_score": 2.0,
                        "disorder_mean": 0.9,
                        "disorder_fraction": 0.9,
                        "disorder_pass": True,
                        "log_factor": 0.0,
                        "log_prior": -2.0,
                    }
                    if arm == "selected":
                        row["source_proposal_log_policy"] = -2.0
                    else:
                        row["log_policy"] = -1.8
                    rows.append(row)
                    score = {
                        "gfn": 2.0,
                        "supervised": 2.0,
                        "prior": 1.0,
                        "selected": 3.0,
                    }[arm]
                    if condition == "retention":
                        score += {
                            "gfn": 0.3,
                            "supervised": 0.1,
                            "prior": 0.0,
                            "selected": 0.0,
                        }[arm]
                    scores[identifier] = score
    return config, rows, scores


def synthetic_target():
    return {
        "design": {
            "per_prompt": {
                "0": {"prompt_id": "prompt-0", "clip_lower": 0.0, "clip_upper": 1.0},
                "1": {"prompt_id": "prompt-1", "clip_lower": 3.0, "clip_upper": 4.0},
            }
        }
    }


def frozen_fixture(root, *, row_transform=None, changed_source=False):
    config, rows, _ = synthetic_panel()
    if row_transform is not None:
        rows = row_transform(rows)
    run = root / "run"
    run.mkdir()
    artifacts = {}
    for name, value in {
        "config": config,
        "calibration": synthetic_target(),
        "prompts": [{"id": "prompt-0"}, {"id": "prompt-1"}],
        "training_tails": ["W" * 53],
        "reference_tails": ["Y" * 53],
        "evaluator_manifest": {"synthetic": True},
        "costs": {"training_seconds": 4.0, "all_proposals": 48},
    }.items():
        path = run / f"{name}.json"
        path.write_text(json.dumps(value))
        artifacts[name] = path
    path = run / "candidates.jsonl"
    path.write_text("".join(json.dumps(row) + "\n" for row in rows))
    artifacts["candidates"] = path
    checkpoint = run / "checkpoint.txt"
    checkpoint.write_text("synthetic; no weights")
    artifacts["checkpoint/final"] = checkpoint
    for name in retention_cli.AGGREGATION_SOURCES:
        path = run / name
        path.write_text((Path(retention_cli.__file__).parent / name).read_text())
        if changed_source and name == "retention_evaluation.py":
            path.write_text(path.read_text() + "\n# Different frozen implementation\n")
        artifacts[f"source/{name}"] = path
    freeze_generation_inputs(run, artifacts, metadata={"synthetic": True})
    return run


def synthetic_scorer(command, check):
    assert check is True
    assert command[2] == "stability_gfn.activation.adhunter_cli"
    output = Path(command[command.index("--output") + 1])
    manifest_path = Path(command[command.index("--manifest") + 1])
    manifest = json.loads(manifest_path.read_text())
    rows = [
        json.loads(line)
        for line in (manifest_path.parent / manifest["artifacts"]["candidates"]["path"])
        .read_text()
        .splitlines()
    ]
    _, _, scores = synthetic_panel()
    output.mkdir()
    predictions = output / "predictions.jsonl"
    predictions.write_text(
        "".join(
            json.dumps(
                {
                    "id": row["id"],
                    "adhunter_score": scores[row["id"]],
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
    (output / "status.json").write_text('{"status":"complete"}')
    return subprocess.CompletedProcess(command, 0)


class RetentionMetricTests(unittest.TestCase):
    def test_gfn_specific_screen_requires_retained_supervised_noncopy_yield(self):
        config, rows, scores = synthetic_panel()
        result = evaluate_retention(rows, scores, ["A" * 53], config=config)
        screens = result["prospective_engineering_screen"]
        self.assertTrue(screens["all_replicates_pass"]["gfn"])
        self.assertFalse(screens["all_replicates_pass"]["gfn_specific"])
        checks = screens["replicates"]["replicate-1"]["gfn_specific"]["checks"]
        self.assertTrue(checks["positive_raw_retention_interaction"])
        self.assertTrue(
            checks["retained_gfn_advantage_over_retained_supervision_at_least_minimum"]
        )
        self.assertFalse(
            checks[
                "retained_gfn_distinct_eligible_noncopy_yield_not_below_retained_supervision"
            ]
        )

    def test_prompt_specific_clipping_boundaries_and_empty_selected_prompt(self):
        config, rows, scores = synthetic_panel()
        rows = [
            row
            for row in rows
            if not (row["arm"] == "selected" and row["prompt_index"] == 1)
        ]
        scores = {row["id"]: scores[row["id"]] for row in rows}
        for row in rows:
            if row["arm"] == "prior":
                row["paddle_score"] = 1.0 if row["prompt_index"] == 0 else 3.0
        result = evaluate_retention(
            rows, scores, ["W" * 53], config=config, target=synthetic_target()
        )
        diagnostic = result["conditional_and_kl_diagnostics"]["retention"][
            "replicate-1"
        ]
        self.assertEqual(
            diagnostic["gfn"]["per_prompt"]["prompt-0"][
                "paddle_above_calibrated_range_fraction"
            ],
            1.0,
        )
        self.assertEqual(
            diagnostic["gfn"]["per_prompt"]["prompt-1"][
                "paddle_below_calibrated_range_fraction"
            ],
            1.0,
        )
        for direction in ("below", "above"):
            metric = f"paddle_{direction}_calibrated_range_fraction"
            self.assertEqual(diagnostic["gfn"]["equal_prompt"][metric], 0.5)
            self.assertEqual(diagnostic["prior"]["equal_prompt"][metric], 0.0)
            self.assertIsNone(diagnostic["selected"]["equal_prompt"][metric])
            self.assertIsNone(diagnostic["selected"]["per_prompt"]["prompt-1"][metric])

    def test_paired_effects_and_interaction_preserve_three_repeats(self):
        config, rows, scores = synthetic_panel()
        result = evaluate_retention(rows, scores, ["W" * 53], config=config)
        self.assertEqual(len(result["replicate_order"]), 3)
        for arm, expected in (("gfn", 0.3), ("supervised", 0.1)):
            point = result["paired_retention_effects"][arm]["mean_adhunter_score"]
            self.assertEqual(point["available_replicates"], 3)
            for value in point["values"]:
                self.assertAlmostEqual(value, expected)
        for value in result["retention_by_objective_interaction"][
            "mean_adhunter_score"
        ]["values"]:
            self.assertAlmostEqual(value, 0.2)
        self.assertTrue(
            all(
                result["prospective_engineering_screen"]["all_replicates_pass"].values()
            )
        )
        diagnostics = result["conditional_and_kl_diagnostics"]["retention"][
            "replicate-1"
        ]
        self.assertAlmostEqual(
            diagnostics["gfn"]["per_prompt"]["prompt-0"]["kl_to_prior"][
                "estimate_nats"
            ],
            0.2,
        )
        self.assertIsNone(
            diagnostics["selected"]["per_prompt"]["prompt-0"]["kl_to_prior"]
        )

    def test_common_training_union_marks_copies_in_both_conditions(self):
        config, rows, scores = synthetic_panel()
        result = evaluate_retention(rows, scores, ["A" * 53], config=config)
        for condition in config["conditions"]:
            point = result["conditions"][condition]["replicates"]["replicate-1"]["gfn"]
            self.assertEqual(
                point["equal_prompt"][
                    "distinct_disorder_noncopy_fraction_of_requested"
                ],
                0,
            )
            self.assertIsNone(point["equal_prompt"]["eligible_noncopy_mean_adhunter"])
            self.assertEqual(
                point["per_prompt"]["prompt-0"][
                    "exact_training_copy_fraction_of_emitted"
                ],
                1,
            )

    def test_empty_conditional_prompt_is_undefined_and_quality_screen_fails(self):
        config, rows, scores = synthetic_panel()
        for row in rows:
            if (
                row["condition"] == "retention"
                and row["arm"] == "gfn"
                and row["prompt_index"] == 1
            ):
                row["disorder_pass"] = False
                row["disorder_fraction"] = 0.2
        result = evaluate_retention(rows, scores, ["W" * 53], config=config)
        effect = result["paired_retention_effects"]["gfn"]["eligible_mean_adhunter"]
        self.assertEqual(effect["values"], [None] * 3)
        self.assertIsNone(effect["mean"])
        self.assertFalse(
            result["prospective_engineering_screen"]["all_replicates_pass"]["gfn"]
        )
        self.assertAlmostEqual(
            result["paired_retention_effects"]["gfn"]["mean_adhunter_score"]["mean"],
            0.3,
        )

    def test_selected_shortfall_does_not_drop_fixed_prompt(self):
        config, rows, scores = synthetic_panel()
        rows = [
            row
            for row in rows
            if not (row["arm"] == "selected" and row["prompt_index"] == 1)
        ]
        scores = {row["id"]: scores[row["id"]] for row in rows}
        result = evaluate_retention(rows, scores, ["W" * 53], config=config)
        point = result["conditions"]["retention"]["replicates"]["replicate-1"][
            "selected"
        ]["equal_prompt"]
        self.assertIsNone(point["mean_adhunter_score"])
        self.assertEqual(point["shortfall"], 1)
        self.assertEqual(point["emitted_fraction"], 0.5)

    def test_balanced_counts_unknown_conditions_and_raw_probabilities_rejected(self):
        config, rows, _ = synthetic_panel()
        for edit, message in (
            (lambda panel: panel.pop(0), "sample budget"),
            (lambda panel: panel[0].update(condition="unknown"), "conditions"),
            (lambda panel: panel[0].pop("log_policy"), "finite policy"),
            (lambda panel: panel[0].update(log_prior=float("nan")), "finite policy"),
        ):
            altered = copy.deepcopy(rows)
            edit(altered)
            with (
                self.subTest(message=message),
                self.assertRaisesRegex(ValueError, message),
            ):
                validate_retention_rows(altered, config)


class RetentionEvaluationCliTests(unittest.TestCase):
    def test_frozen_evaluation_and_recovery_never_regenerate(self):
        with tempfile.TemporaryDirectory() as directory:
            run = frozen_fixture(Path(directory))
            with patch.object(
                retention_cli.subprocess, "run", side_effect=synthetic_scorer
            ) as process:
                report = retention_cli.evaluate_run(run, run / "evaluation", "cpu")
                self.assertIn(
                    "ADhunter predicted activation strength", report.read_text()
                )
                self.assertIn("Interaction", report.read_text())
                result = json.loads((run / "evaluation/metrics.json").read_text())
                self.assertTrue(
                    result["metrics"]["prospective_engineering_screen"][
                        "all_replicates_pass"
                    ]["gfn_specific"]
                )
                original = report.read_bytes()
                self.assertEqual(
                    retention_cli.evaluate_run(run, run / "evaluation", "cpu"), report
                )
                self.assertEqual(original, report.read_bytes())
                (run / "evaluation/status.json").write_text('{"status":"failed"}')
                retention_cli.evaluate_run(run, run / "evaluation", "cpu")
                process.assert_called_once()
            self.assertEqual(
                json.loads((run / "status.json").read_text())["status"], "complete"
            )

    def test_missing_condition_budget_fails_before_scorer_or_output(self):
        with tempfile.TemporaryDirectory() as directory:
            run = frozen_fixture(Path(directory), row_transform=lambda rows: rows[1:])
            with patch.object(retention_cli.subprocess, "run") as process:
                with self.assertRaisesRegex(ValueError, "sample budget"):
                    retention_cli.evaluate_run(run, run / "evaluation", "cpu")
                process.assert_not_called()
            self.assertFalse((run / "evaluation").exists())

    def test_frozen_artifact_or_aggregation_source_change_blocks_outcomes(self):
        for changed_source in (False, True):
            with (
                self.subTest(changed_source=changed_source),
                tempfile.TemporaryDirectory() as directory,
            ):
                run = frozen_fixture(Path(directory), changed_source=changed_source)
                if not changed_source:
                    (run / "calibration.json").write_text("{}")
                with patch.object(retention_cli.subprocess, "run") as process:
                    with self.assertRaisesRegex(ValueError, "changed|differs"):
                        retention_cli.evaluate_run(run, run / "evaluation", "cpu")
                    process.assert_not_called()

    def test_duplicate_score_join_cannot_be_aggregated(self):
        with tempfile.TemporaryDirectory() as directory:
            run = frozen_fixture(Path(directory))

            def duplicate_score(command, check):
                synthetic_scorer(command, check)
                folder = Path(command[command.index("--output") + 1])
                path = folder / "predictions.jsonl"
                lines = path.read_text().splitlines()
                lines[1] = lines[0]
                path.write_text("\n".join(lines) + "\n")
                provenance_path = folder / "provenance.json"
                provenance = json.loads(provenance_path.read_text())
                provenance["predictions_sha256"] = file_hash(path)
                provenance_path.write_text(json.dumps(provenance))

            with patch.object(
                retention_cli.subprocess, "run", side_effect=duplicate_score
            ):
                with self.assertRaisesRegex(ValueError, "Duplicate IDs"):
                    retention_cli.evaluate_run(run, run / "evaluation", "cpu")
            self.assertFalse((run / "evaluation/metrics.json").exists())

    def test_interrupted_scoring_requires_new_folder(self):
        with tempfile.TemporaryDirectory() as directory:
            run = frozen_fixture(Path(directory))

            def failed(command, check):
                folder = Path(command[command.index("--output") + 1])
                folder.mkdir()
                (folder / "status.json").write_text('{"status":"failed"}')
                raise subprocess.CalledProcessError(1, command)

            with patch.object(retention_cli.subprocess, "run", side_effect=failed):
                with self.assertRaises(subprocess.CalledProcessError):
                    retention_cli.evaluate_run(run, run / "evaluation", "cpu")
            with patch.object(retention_cli.subprocess, "run") as process:
                with self.assertRaisesRegex(ValueError, "new evaluation output"):
                    retention_cli.evaluate_run(run, run / "evaluation", "cpu")
                process.assert_not_called()

    def test_training_child_exits_before_evaluation_and_failure_stops(self):
        with tempfile.TemporaryDirectory() as directory:
            config = Path(directory) / "config.json"
            config.write_text("{}")
            output = Path(directory) / "run"
            events = []

            def child(command, check):
                self.assertFalse(output.exists())
                self.assertEqual(
                    command[2:4], ["stability_gfn.activation.retention_cli", "fit"]
                )
                events.append("child_exited")

            def evaluate(run, destination, device):
                self.assertEqual(events, ["child_exited"])
                self.assertEqual(
                    (run, destination, device), (output, output / "evaluation", "cpu")
                )
                return destination / "report.md"

            with (
                patch.object(retention_cli.subprocess, "run", side_effect=child),
                patch.object(retention_cli, "evaluate_run", side_effect=evaluate),
            ):
                retention_cli.run_study(config, output, "cpu")
            with (
                patch.object(
                    retention_cli.subprocess,
                    "run",
                    side_effect=subprocess.CalledProcessError(1, "fit"),
                ),
                patch.object(retention_cli, "evaluate_run") as final,
            ):
                with self.assertRaises(subprocess.CalledProcessError):
                    retention_cli.run_study(config, output, "cpu")
                final.assert_not_called()

    def test_root_routes_run_check_and_evaluation_separately(self):
        from stability_gfn.__main__ import main
        from stability_gfn.activation.assets import ROOT

        cases = (
            (
                ["activation-retention", "--output", "runs/synthetic"],
                "run_study",
                (
                    ROOT / "configs/activation-retention.json",
                    ROOT / "runs/synthetic",
                    "cuda",
                ),
            ),
            (
                ["activation-retention", "--check-only"],
                "check_study",
                (ROOT / "configs/activation-retention.json",),
            ),
            (
                ["activation-retention-check", "--output", "check.json"],
                "check_study",
                (ROOT / "configs/activation-retention.json", "check.json"),
            ),
            (
                [
                    "activation-retention-evaluate",
                    "--run",
                    "runs/synthetic",
                    "--output",
                    "runs/synthetic/evaluation",
                    "--device",
                    "cpu",
                ],
                "evaluate_run",
                (ROOT / "runs/synthetic", ROOT / "runs/synthetic/evaluation", "cpu"),
            ),
        )
        for arguments, function, expected in cases:
            with (
                self.subTest(command=arguments),
                patch("sys.argv", ["stability_gfn", *arguments]),
                patch.object(
                    retention_cli, function, return_value={"synthetic": True}
                ) as called,
            ):
                main()
                called.assert_called_once_with(*expected)


if __name__ == "__main__":
    unittest.main()
