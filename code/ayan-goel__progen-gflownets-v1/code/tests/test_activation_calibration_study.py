"""Synthetic phase-order, immutable-target, and model-isolation checks."""

import copy
import json
import os
import subprocess
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

from stability_gfn.activation import calibration_study as study
from stability_gfn.activation.constrained_reward import ConstrainedRewardConfig
from stability_gfn.activation.uncertainty_calibration import validate_settings
from stability_gfn.artifacts import file_hash


def fixture(root):
    original = root / "original"
    original.mkdir()
    source = root / "synthetic_source.py"
    source.write_text('"""Synthetic source only."""\n')
    original_config = {"reward": ConstrainedRewardConfig().__dict__}
    original_path = original / "config.json"
    original_path.write_text(json.dumps(original_config))
    config = dict(
        study="synthetic-calibration",
        original_run=str(original),
        original_manifest_sha256="0" * 64,
        calibration_samples_per_prompt=2,
        validation_samples_per_prompt=3,
        calibration_seed=5032800,
        validation_seed=5034800,
        batch_size=2,
        cpu_threads=1,
        paddle_batch_size=4,
        paddle_cpu_threads=1,
        calibration_settings={
            "beta_grid": [0.0, 1.0],
            "calibration_error_probability": 0.025,
            "validation_error_probability": 0.025,
        },
    )
    prompts = [dict(id=f"prompt-{index}", sequence="P" * 69) for index in range(2)]
    inputs = {
        "paths": {"config.json": original_path},
        "hashes": {"config.json": file_hash(original_path)},
        "config": original_config,
        "prompts": prompts,
    }
    design = {"synthetic": True, "clips": [0.0, 1.0]}
    provenance = {"real_models_executed": False, "synthetic": True}
    sources = {"source/synthetic.py": source}
    return config, inputs, design, provenance, sources


def fake_math(calibration_pass=True, validation_status="passed"):
    module = types.ModuleType("stability_gfn.activation.uncertainty_calibration")
    module.validate_settings = validate_settings
    module.calibrate_target = Mock(
        return_value={
            "screen_passed": calibration_pass,
            "reasons": [] if calibration_pass else ["Synthetic infeasibility"],
            "coefficient": 3.0,
        }
    )
    module.validate_target = Mock(
        return_value={
            "screen_passed": validation_status == "passed",
            "status": validation_status,
            "reasons": []
            if validation_status == "passed"
            else ["Synthetic validation uncertainty"],
        }
    )
    return module


def synthetic_rows(config, inputs, phase):
    rows = []
    for identity, (replicate, index) in study._phase_ids(
        config, len(inputs["prompts"]), phase
    ).items():
        rows.append(
            dict(
                id=identity,
                replicate=replicate,
                arm="prior",
                prompt_index=index,
                prompt_id=inputs["prompts"][index]["id"],
                prefix="P" * 16,
                sequence="P" * 16 + "A" * 53,
                tail="A" * 53,
                log_prior=-10.0,
                log_policy=-10.0,
                paddle_score=0.5,
                split=phase,
                disorder_scores=[1.0] * 53,
                disorder_mean=1.0,
                disorder_fraction=1.0,
                disorder_pass=True,
            )
        )
    return rows


class CalibrationStudyTests(unittest.TestCase):
    def test_actual_calibration_and_validation_serialize_without_adapting_target(self):
        from stability_gfn.activation.uncertainty_calibration import prepare_design

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            config, inputs, _, provenance, sources = fixture(root)
            config.update(
                calibration_samples_per_prompt=1024, validation_samples_per_prompt=1024
            )
            config["calibration_settings"]["beta_grid"] = [0.0, 1.0, 2.0]
            output = root / "run"

            def rows_for(phase):
                rows = synthetic_rows(config, inputs, phase)
                counters = {0: 0, 1: 0}
                for row in rows:
                    index = row["prompt_index"]
                    high = (counters[index] + index) % 2 == 1
                    counters[index] += 1
                    row["tail"] = ("C" if high else "A") * 53
                    row["sequence"] = row["prefix"] + row["tail"]
                    row["paddle_score"] = (
                        2.0 if high else (0.25 if phase == "validation" else 0.0)
                    )
                return rows

            original_rows = rows_for("calibration")[:128]
            for row in original_rows:
                row["split"] = "train"
            original_calibration = {
                "center": 0.0,
                "scale": 1.0,
                "settings": inputs["config"]["reward"],
                "per_prompt": {
                    str(index): {"prompt_id": prompt["id"]}
                    for index, prompt in enumerate(inputs["prompts"])
                },
            }
            design = prepare_design(
                original_calibration, original_rows, config["calibration_settings"]
            )
            frozen_before_validation = {}

            def collect(phase, count, seed):
                if phase == "validation":
                    frozen_before_validation["target"] = (
                        output / "target.json"
                    ).read_bytes()
                    frozen_before_validation["sha256"] = file_hash(
                        output / "target.json"
                    )
                    self.assertTrue((output / "target_freeze.json").is_file())
                rows = rows_for(phase)
                return rows, {"sequences": len(rows), "synthetic": True}

            study.execute_study(
                config, output, inputs, design, provenance, collect, sources
            )
            status = json.loads((output / "status.json").read_text())
            target = json.loads((output / "target.json").read_text())
            validation = json.loads((output / "validation_report.json").read_text())
            freeze = json.loads((output / "target_freeze.json").read_text())
            self.assertEqual(status["status"], "validation_passed")
            self.assertTrue(target["screen_passed"])
            self.assertTrue(validation["screen_passed"])
            self.assertEqual(
                (output / "target.json").read_bytes(),
                frozen_before_validation["target"],
            )
            self.assertEqual(
                freeze["sha256"]["target.json"], frozen_before_validation["sha256"]
            )
            for index in ("0", "1"):
                selected = target["per_prompt"][index]["selected"]
                point = validation["per_prompt"][index]
                self.assertEqual(selected["beta"], 2.0)
                self.assertEqual(
                    (point["beta"], point["penalty"]),
                    (selected["beta"], selected["penalty"]),
                )
                self.assertGreaterEqual(point["quality_interval"][0], 0.95)
                self.assertTrue(all(point["metrics"]["empirical_checks"].values()))
                self.assertNotEqual(
                    point["metrics"]["prior_raw_paddle"],
                    selected["metrics"]["prior_raw_paddle"],
                )
            readable = (output / "report.md").read_text()
            self.assertIn("| prompt-0 | 2 |", readable)
            self.assertIn("| prompt-1 | passed |", readable)
            self.assertIn("Quality interval", readable)
            self.assertFalse(status["real_model_acquisition_started"])

    def test_phases_freeze_before_validation_and_preserve_all_draws(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            config, inputs, design, provenance, sources = fixture(root)
            output = root / "run"
            events = []
            math_module = fake_math()

            def collect(phase, count, seed):
                events.append((phase, count, seed))
                self.assertTrue((output / "design_freeze.json").is_file())
                if phase == "validation":
                    self.assertTrue((output / "target_freeze.json").is_file())
                    self.assertEqual(math_module.calibrate_target.call_count, 1)
                    target = json.loads((output / "target.json").read_text())
                    self.assertEqual(target["coefficient"], 3.0)
                rows = synthetic_rows(config, inputs, phase)
                return rows, {"sequences": len(rows), "synthetic": True}

            with patch.dict(sys.modules, {math_module.__name__: math_module}):
                study.execute_study(
                    config, output, inputs, design, provenance, collect, sources
                )
            self.assertEqual(
                events, [("calibration", 2, 5032800), ("validation", 3, 5034800)]
            )
            self.assertEqual(len(math_module.calibrate_target.call_args.args[0]), 4)
            self.assertEqual(len(math_module.validate_target.call_args.args[0]), 6)
            status = json.loads((output / "status.json").read_text())
            self.assertEqual(status["status"], "validation_passed")
            self.assertFalse(status["automatic_training_approval"])
            self.assertEqual(status["policy_updates"], 0)
            self.assertFalse(status["adhunter_executed"])
            freeze = json.loads((output / "target_freeze.json").read_text())
            self.assertNotIn("validation_rows.jsonl", freeze["sha256"])
            self.assertEqual(
                file_hash(output / "target.json"), freeze["sha256"]["target.json"]
            )
            manifest = json.loads((output / "study_manifest.json").read_text())
            self.assertEqual(
                file_hash(output / "validation_rows.jsonl"),
                manifest["sha256"]["validation_rows.jsonl"],
            )
            self.assertEqual(
                len((output / "validation_rows.jsonl").read_text().splitlines()), 6
            )
            self.assertEqual(
                inputs["hashes"]["config.json"],
                file_hash(inputs["paths"]["config.json"]),
            )
            with (
                patch.dict(sys.modules, {math_module.__name__: math_module}),
                self.assertRaises(FileExistsError),
            ):
                study.execute_study(
                    config, output, inputs, design, provenance, collect, sources
                )

    def test_calibration_failure_skips_validation_expense(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            config, inputs, design, provenance, sources = fixture(root)
            output = root / "run"
            collector = Mock(
                side_effect=lambda phase, count, seed: (
                    synthetic_rows(config, inputs, phase),
                    {"sequences": count * 2},
                )
            )
            math_module = fake_math(calibration_pass=False)
            with patch.dict(sys.modules, {math_module.__name__: math_module}):
                study.execute_study(
                    config, output, inputs, design, provenance, collector, sources
                )
            self.assertEqual(collector.call_count, 1)
            math_module.validate_target.assert_not_called()
            self.assertFalse((output / "validation_rows.jsonl").exists())
            self.assertFalse((output / "target_freeze.json").exists())
            status = json.loads((output / "status.json").read_text())
            self.assertEqual(status["status"], "calibration_failed")
            self.assertFalse(status["validation_started"])

    def test_target_tampering_during_validation_fails_without_recalibration(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            config, inputs, design, provenance, sources = fixture(root)
            output = root / "run"
            math_module = fake_math()

            def collect(phase, count, seed):
                if phase == "validation":
                    (output / "target.json").write_text('{"coefficient": 99}')
                return synthetic_rows(config, inputs, phase), {"sequences": count * 2}

            with (
                patch.dict(sys.modules, {math_module.__name__: math_module}),
                self.assertRaisesRegex(ValueError, "Frozen calibration input changed"),
            ):
                study.execute_study(
                    config, output, inputs, design, provenance, collect, sources
                )
            self.assertEqual(math_module.calibrate_target.call_count, 1)
            math_module.validate_target.assert_not_called()
            self.assertFalse((output / "validation_report.json").exists())
            status = json.loads((output / "status.json").read_text())
            self.assertEqual(status["status"], "failed")
            self.assertTrue(status["validation_started"])

    def test_interrupted_collection_preserves_explicit_failure(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            config, inputs, design, provenance, sources = fixture(root)
            output = root / "run"
            math_module = fake_math()
            collector = Mock(side_effect=KeyboardInterrupt())
            with (
                patch.dict(sys.modules, {math_module.__name__: math_module}),
                self.assertRaises(KeyboardInterrupt),
            ):
                study.execute_study(
                    config, output, inputs, design, provenance, collector, sources
                )
            self.assertEqual(
                json.loads((output / "status.json").read_text())["status"],
                "interrupted",
            )
            math_module.calibrate_target.assert_not_called()
            self.assertFalse((output / "study_manifest.json").exists())

    def test_live_source_change_during_final_collection_prevents_completion(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            config, inputs, design, provenance, sources = fixture(root)
            output = root / "run"
            math_module = fake_math()

            def collect(phase, count, seed):
                if phase == "validation":
                    sources["source/synthetic.py"].write_text(
                        "changed during validation"
                    )
                return synthetic_rows(config, inputs, phase), {}

            with (
                patch.dict(sys.modules, {math_module.__name__: math_module}),
                self.assertRaisesRegex(ValueError, "Running source differs"),
            ):
                study.execute_study(
                    config, output, inputs, design, provenance, collect, sources
                )
            math_module.validate_target.assert_not_called()
            self.assertFalse((output / "study_manifest.json").exists())
            self.assertEqual(
                json.loads((output / "status.json").read_text())["status"], "failed"
            )

    def test_bad_counts_duplicate_ids_or_evaluator_fields_are_rejected(self):
        for mutation in ("missing", "duplicate", "evaluator"):
            with (
                self.subTest(mutation=mutation),
                tempfile.TemporaryDirectory() as directory,
            ):
                root = Path(directory)
                config, inputs, design, provenance, sources = fixture(root)
                math_module = fake_math()

                def collect(phase, count, seed):
                    rows = synthetic_rows(config, inputs, phase)
                    if mutation == "missing":
                        rows.pop()
                    elif mutation == "duplicate":
                        rows.append(rows[0])
                    else:
                        rows[0]["adhunter_score"] = 1.0
                    return rows, {}

                with (
                    patch.dict(sys.modules, {math_module.__name__: math_module}),
                    self.assertRaises(ValueError),
                ):
                    study.execute_study(
                        config,
                        root / "run",
                        inputs,
                        design,
                        provenance,
                        collect,
                        sources,
                    )
                math_module.calibrate_target.assert_not_called()

    def test_module_import_and_check_only_do_not_import_model_runtimes(self):
        subprocess.run(
            [
                sys.executable,
                "-c",
                "import sys; import stability_gfn.activation.calibration_study; "
                "assert not {'torch','tensorflow','metapredict'} & set(sys.modules)",
            ],
            check=True,
            cwd=study.ROOT / "src",
        )
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            config, _, _, _, _ = fixture(root)
            path = root / "config.json"
            path.write_text(json.dumps(config))
            with (
                patch.object(
                    study, "preflight", return_value=({}, {}, {"ready": True})
                ) as checked,
                patch.object(study, "run_study") as runner,
            ):
                study.main(["--config", str(path), "--check-only"])
            checked.assert_called_once_with(config)
            runner.assert_not_called()

    def test_root_cli_dispatches_check_only_and_explicit_run(self):
        from stability_gfn.__main__ import main

        with tempfile.TemporaryDirectory() as directory:
            config, _, _, _, _ = fixture(Path(directory))
            path = Path(directory) / "config.json"
            path.write_text(json.dumps(config))
            for check_only in (True, False):
                with self.subTest(check_only=check_only):
                    arguments = [
                        "stability-gfn",
                        "activation-calibration",
                        "--config",
                        str(path),
                    ]
                    arguments.extend(
                        ["--check-only"]
                        if check_only
                        else ["--output", "runs/synthetic-root-cli", "--device", "cpu"]
                    )
                    with (
                        patch.object(sys, "argv", arguments),
                        patch.object(
                            study, "preflight", return_value=({}, {}, {"ready": True})
                        ) as checked,
                        patch.object(
                            study, "run_study", return_value=Path(directory) / "output"
                        ) as runner,
                    ):
                        main()
                    if check_only:
                        checked.assert_called_once_with(config)
                        runner.assert_not_called()
                    else:
                        checked.assert_not_called()
                        runner.assert_called_once_with(
                            config, study.project_path("runs/synthetic-root-cli"), "cpu"
                        )

    def test_root_cli_requires_output_before_preflight_or_execution(self):
        from stability_gfn.__main__ import main

        with tempfile.TemporaryDirectory() as directory:
            config, _, _, _, _ = fixture(Path(directory))
            path = Path(directory) / "config.json"
            path.write_text(json.dumps(config))
            with (
                patch.object(
                    sys,
                    "argv",
                    ["stability-gfn", "activation-calibration", "--config", str(path)],
                ),
                patch.object(sys, "stderr"),
                patch.object(study, "preflight") as checked,
                patch.object(study, "run_study") as runner,
                self.assertRaises(SystemExit) as stopped,
            ):
                main()
            self.assertEqual(stopped.exception.code, 2)
            checked.assert_not_called()
            runner.assert_not_called()

    def test_invalid_configs_and_reused_output_fail_before_preflight(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            config, _, _, _, _ = fixture(root)
            for changes in (
                {"validation_seed": config["calibration_seed"]},
                {"batch_size": True},
                {"unexpected": 1},
                {"calibration_samples_per_prompt": 1},
                {"validation_samples_per_prompt": 1},
                {"validation_seed": 2**64},
                {"calibration_settings": {"unknown": True}},
            ):
                modified = copy.deepcopy(config)
                modified.update(changes)
                with self.assertRaises(ValueError):
                    study.validate_config(modified)
            with (
                patch.object(study, "preflight") as checked,
                self.assertRaises(FileExistsError),
            ):
                study.run_study(config, root)
            checked.assert_not_called()

    def test_standalone_runner_sets_cuda_determinism_before_model_loading(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            config, inputs, design, provenance, sources = fixture(root)
            with (
                patch.dict(os.environ, {}, clear=True),
                patch.object(
                    study, "preflight", return_value=(inputs, design, provenance)
                ),
                patch.object(study, "source_paths", return_value=sources),
                patch.object(
                    study, "execute_study", return_value=root / "run"
                ) as execution,
            ):
                study.run_study(config, root / "run", device="cuda")
                self.assertEqual(os.environ["CUBLAS_WORKSPACE_CONFIG"], ":4096:8")
                self.assertEqual(
                    execution.call_args.args[4]["cublas_workspace_config"], ":4096:8"
                )

    def test_preflight_rejects_changed_runtime_versions_without_loading_models(self):
        with tempfile.TemporaryDirectory() as directory:
            config, inputs, design, _, _ = fixture(Path(directory))
            inputs.update(calibration={}, development_bank=[])
            inputs["provenance"] = {
                "versions": {
                    name: "pinned"
                    for name in (
                        "numpy",
                        "torch",
                        "transformers",
                        "tokenizers",
                        "metapredict",
                    )
                }
            }
            with (
                patch.object(study, "load_original_inputs", return_value=inputs),
                patch(
                    "stability_gfn.activation.uncertainty_calibration.prepare_design",
                    return_value=design,
                ),
                patch.object(
                    study.importlib.metadata, "version", return_value="changed"
                ),
                self.assertRaisesRegex(ValueError, "package versions differ"),
            ):
                study.preflight(config)


if __name__ == "__main__":
    unittest.main()
