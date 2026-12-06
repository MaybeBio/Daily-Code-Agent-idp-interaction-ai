"""Tiny saved-array checks; no pretrained model or scorer is imported."""

import copy
import hashlib
import json
import tempfile
import unittest
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np

from stability_gfn.activation import calibration_diagnostic as diagnostic
from stability_gfn.activation import constrained_reward, reward
from stability_gfn.activation.constrained_reward import (
    ConstrainedRewardConfig,
    calibrate_constrained_activation,
)
from stability_gfn.artifacts import file_hash


def fixtures(count=64):
    settings = replace(
        ConstrainedRewardConfig(), minimum_ess=4, minimum_activation_gain=0.01
    )
    prompts = [dict(id=f"prompt-{index}", sequence="P" * 69) for index in range(2)]
    scores = np.concatenate([np.linspace(0, 1, count), np.linspace(5, 10, count)])
    indices = np.repeat([0, 1], count)
    original = calibrate_constrained_activation(
        scores, np.ones((count * 2, 53)), indices, settings
    )
    rows = []
    for position, (score, index) in enumerate(zip(scores, indices)):
        rows.append(
            dict(
                id=f"draw-{position}",
                replicate="development",
                arm="prior",
                prompt_id=prompts[index]["id"],
                prompt_index=int(index),
                prefix="P" * 16,
                sequence="P" * 16 + "A" * 53,
                tail="A" * 53,
                log_prior=-10.0,
                log_policy=-10.0,
                split="train",
                paddle_score=float(score),
                disorder_scores=[1.0] * 53,
                disorder_mean=1.0,
                disorder_fraction=1.0,
                disorder_pass=True,
            )
        )
    for index in range(2):
        original["per_prompt"][str(index)]["prompt_id"] = prompts[index]["id"]
    return settings, prompts, original, rows


def saved_fixture(root):
    """Create complete miniature frozen inputs; evaluator artifact stays absent."""
    settings, prompts, original, rows = fixtures(count=16)
    config = dict(
        reward=asdict(settings),
        reward_formulation="constrained_activation_v1",
        bank_samples_per_prompt=16,
        batch_size=4,
        evaluation_samples_per_prompt=16,
        selection_factor=1,
        replicates=[dict(name=f"replicate-{index}") for index in range(1, 4)],
    )
    by_prompt = {
        index: [row for row in rows if row["prompt_index"] == index]
        for index in range(2)
    }
    banks = []
    for split in ("train", "audit"):
        bank = []
        counters = {0: 0, 1: 0}
        for identity, (replicate, index) in diagnostic._expected_ids(
            config, 2, split
        ).items():
            row = copy.deepcopy(by_prompt[index][counters[index] % 16])
            counters[index] += 1
            row.update(id=identity, replicate=replicate)
            if split == "audit":
                row.pop("split")
                row.pop("disorder_scores")
            bank.append(row)
        banks.append(bank)
    root.mkdir()
    for filename, value in (
        ("config.json", config),
        ("calibration.json", original),
        ("prompts.json", prompts),
    ):
        (root / filename).write_text(json.dumps(value))
    for filename, bank in zip(
        ("development_bank.jsonl", "prior_proposals.jsonl"), banks
    ):
        (root / filename).write_text("".join(json.dumps(row) + "\n" for row in bank))
    (root / "target_freeze.json").write_text(
        json.dumps(
            {
                "sha256": {
                    name: file_hash(root / name)
                    for name in (
                        "config.json",
                        "calibration.json",
                        "development_bank.jsonl",
                    )
                }
            }
        )
    )
    (root / "source").mkdir()
    for module in (constrained_reward, reward):
        (root / "source" / Path(module.__file__).name).write_bytes(
            Path(module.__file__).read_bytes()
        )
    artifacts = {
        label: dict(
            path=name, sha256=file_hash(root / name), bytes=(root / name).stat().st_size
        )
        for label, name in diagnostic.INPUTS.items()
    }
    artifacts["withheld_outcomes"] = dict(
        path="evaluation/adhunter/DO_NOT_READ.json", sha256="unused", bytes=0
    )
    manifest = dict(schema_version=1, status="frozen", artifacts=artifacts)
    manifest["manifest_sha256"] = hashlib.sha256(
        json.dumps(manifest, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()
    (root / "final_manifest.json").write_text(json.dumps(manifest))
    return banks


class CalibrationDiagnosticTests(unittest.TestCase):
    def test_local_clip_prevents_rare_global_range_weight_explosion(self):
        settings, _, original, rows = fixtures()
        candidate = diagnostic.fit_local_candidate(rows, original, settings)
        self.assertTrue(candidate["screen_passed"], candidate["reasons"])
        audit = copy.deepcopy(rows)
        audit[0].update(paddle_score=9.0, disorder_pass=False, disorder_fraction=0.0)
        old = diagnostic.assess_target(audit, original, settings)["0"]
        new = diagnostic.assess_target(audit, candidate, settings, True)["0"]
        self.assertGreater(old["maximum_normalized_weight"], 0.99)
        self.assertLess(old["ess"], 1.1)
        self.assertGreater(new["ess"], 10)
        self.assertLess(new["maximum_normalized_weight"], 0.1)
        self.assertEqual(candidate["center"], original["center"])
        self.assertEqual(candidate["scale"], original["scale"])
        self.assertFalse(candidate["production_supported"])

    def test_failed_quality_or_gain_is_retained_without_relaxation(self):
        settings, _, original, rows = fixtures()
        for failure in ("quality", "gain"):
            changed = copy.deepcopy(rows)
            for row in changed:
                if failure == "quality":
                    row["disorder_pass"] = False
                else:
                    row["paddle_score"] = 1.0
            candidate = diagnostic.fit_local_candidate(changed, original, settings)
            self.assertFalse(candidate["screen_passed"])
            self.assertTrue(candidate["reasons"])
            if failure == "quality":
                self.assertIsNone(candidate["per_prompt"]["0"]["beta"])
                self.assertFalse(
                    diagnostic.assess_target(changed, candidate, settings, True)["0"][
                        "defined"
                    ]
                )

    def test_stress_data_cannot_change_frozen_coefficients(self):
        settings, _, original, rows = fixtures()
        candidate = diagnostic.fit_local_candidate(rows, original, settings)
        before = copy.deepcopy(candidate)
        audit = copy.deepcopy(rows)
        for row in audit:
            row["paddle_score"] += 20
        diagnostic.assess_target(audit, candidate, settings, True)
        self.assertEqual(candidate, before)
        self.assertNotIn("clip_upper", original["per_prompt"]["0"])

    def test_repeated_draws_are_not_deduplicated(self):
        settings, _, original, rows = fixtures()
        first = diagnostic.assess_target(rows, original, settings)["0"]
        repeated = diagnostic.assess_target(
            rows + copy.deepcopy(rows), original, settings
        )["0"]
        self.assertEqual(first["distinct_tails"], 1)
        self.assertEqual(repeated["count"], first["count"] * 2)
        self.assertAlmostEqual(repeated["ess"], first["ess"] * 2)
        self.assertAlmostEqual(repeated["quality"], first["quality"])
        self.assertAlmostEqual(
            repeated["target_raw_paddle"], first["target_raw_paddle"]
        )

    def test_prior_input_validation_rejects_forbidden_adapted_and_malformed_rows(self):
        settings, prompts, _, rows = fixtures(count=16)
        expected = {row["id"]: (row["replicate"], row["prompt_index"]) for row in rows}
        diagnostic.validate_prior_rows(rows, prompts, settings, expected, "train")
        changes = [
            {"adhunter_score": 1.0},
            {"adapted_base_log_probability": -10.0},
            {"arm": "selected"},
            {"log_policy": -9.0},
            {"log_prior": float("nan")},
            {"prompt_index": True},
            {"prompt_id": "other"},
            {"tail": "X" * 53},
            {"disorder_fraction": 0.123},
            {"disorder_pass": False},
            {"disorder_scores": [0.0] * 53},
            {"paddle_score": float("inf")},
            {"id": "unrecognized"},
        ]
        for change in changes:
            with self.subTest(change=change):
                invalid = copy.deepcopy(rows)
                invalid[0].update(change)
                with self.assertRaises(ValueError):
                    diagnostic.validate_prior_rows(
                        invalid, prompts, settings, expected, "train"
                    )
        for invalid in (rows[:-1], rows + [rows[0]]):
            with self.assertRaises(ValueError):
                diagnostic.validate_prior_rows(
                    invalid, prompts, settings, expected, "train"
                )

    def test_saved_report_checks_freezes_keeps_streams_and_never_reads_evaluator(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            run, output = root / "original", root / "diagnostic"
            saved_fixture(run)
            before = {
                str(path): file_hash(path) for path in run.rglob("*") if path.is_file()
            }
            diagnostic.run_diagnostic(run, output)
            report = json.loads((output / "report.json").read_text())
            self.assertFalse(report["real_models_executed"])
            self.assertFalse(report["adhunter_data_read"])
            self.assertFalse(report["automatic_training_approval"])
            self.assertEqual(
                len(report["targets"]["candidate_local_clips"]["audit_streams"]), 3
            )
            self.assertEqual(report["draw_counts"], {"training": 32, "audit": 96})
            self.assertIn("post-hoc", (output / "report.md").read_text())
            self.assertEqual(
                before,
                {
                    str(path): file_hash(path)
                    for path in run.rglob("*")
                    if path.is_file()
                },
            )
            with self.assertRaises(FileExistsError):
                diagnostic.run_diagnostic(run, output)
            with self.assertRaises(ValueError):
                diagnostic.run_diagnostic(run, run / "nested")
            (run / "prior_proposals.jsonl").write_text("changed")
            with self.assertRaisesRegex(ValueError, "Frozen input changed"):
                diagnostic.load_inputs(run)

    def test_manifest_digest_and_target_freeze_are_verified(self):
        with tempfile.TemporaryDirectory() as directory:
            run = Path(directory) / "original"
            saved_fixture(run)
            manifest_path = run / "final_manifest.json"
            original = manifest_path.read_text()
            manifest = json.loads(original)
            manifest["artifacts"]["prior_proposals"]["bytes"] += 1
            manifest_path.write_text(json.dumps(manifest))
            with self.assertRaisesRegex(ValueError, "Invalid frozen final manifest"):
                diagnostic.load_inputs(run)
            manifest_path.write_text(original)
            (run / "target_freeze.json").write_text('{"sha256": {}}')
            with self.assertRaises(ValueError):
                diagnostic.load_inputs(run)


if __name__ == "__main__":
    unittest.main()
