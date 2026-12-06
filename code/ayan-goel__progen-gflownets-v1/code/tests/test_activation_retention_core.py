"""Saved-input boundaries and deterministic retention mechanics, without models."""

import copy
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from stability_gfn.activation import retention_core as core
from stability_gfn.activation.constrained_reward import ConstrainedRewardConfig
from stability_gfn.artifacts import file_hash


def synthetic_target(prompt_count=2):
    """A finite target with known coefficients for independent arithmetic checks."""
    return {
        "method": core.METHOD,
        "production_supported": False,
        "screen_passed": True,
        "reasons": [],
        "design": {
            "method": core.METHOD,
            "center": 0.5,
            "scale": 2.0,
            "reward_settings": ConstrainedRewardConfig().__dict__,
            "calibration_settings": {
                "beta_grid": [0.0, 1.0, 2.0],
                "calibration_error_probability": 0.025,
                "validation_error_probability": 0.025,
            },
            "per_prompt": {
                str(index): {
                    "prompt_id": f"prompt-{index}",
                    "clip_lower": -1.0,
                    "clip_upper": 2.0 + index,
                }
                for index in range(prompt_count)
            },
        },
        "per_prompt": {
            str(index): {
                "prompt_id": f"prompt-{index}",
                "screen_passed": True,
                "selected": {
                    "beta": 1.0 + (index % 2),
                    "penalty": 3.0,
                    "screen_passed": True,
                    "reasons": [],
                },
            }
            for index in range(prompt_count)
        },
    }


def synthetic_row(identity, tail="A" * 53, index=0):
    return {
        "id": identity,
        "replicate": "development",
        "arm": "prior",
        "prompt_id": f"prompt-{index}",
        "prompt_index": index,
        "prefix": "P" * 16,
        "sequence": "P" * 16 + tail,
        "tail": tail,
        "log_prior": -4.0,
        "log_policy": -4.0,
        "split": "train",
    }


def scored_row(identity, tail="A" * 53, index=0, score=1.0, eligible=True):
    return core.attach_target(
        [synthetic_row(identity, tail, index)],
        [score],
        [[0.9 if eligible else 0.1] * 53],
        synthetic_target(max(2, index + 1)),
    )[0]


def saved_study_fixture(root):
    target = synthetic_target(8)
    prompts = [{"id": f"prompt-{index}", "sequence": "P" * 69} for index in range(8)]
    original = {
        "reward_formulation": "constrained_activation_v1",
        "reward": ConstrainedRewardConfig().__dict__,
        "prefix_length": 16,
        "length": 69,
        "precision": "float32",
        "temperature": 1.0,
        "data": "synthetic-data",
        "manifest_sha256": "0" * 64,
        "checkpoint": "synthetic-checkpoint",
        "bank_samples_per_prompt": 2,
        "batch_size": 8,
    }
    versions = {
        name: "synthetic"
        for name in ("numpy", "torch", "transformers", "tokenizers", "metapredict")
    }
    provenance = {
        "checkpoint": {"weights": "hash"},
        "tokenizer_sha256": "hash",
        "metapredict_files": {"file": "hash"},
        "paddle": {"file": "hash"},
        "versions": versions,
    }
    validation = {
        "status": "passed",
        "screen_passed": True,
        "reasons": [],
        "per_prompt": {
            index: {
                "prompt_id": record["prompt_id"],
                "status": "passed",
                "beta": record["selected"]["beta"],
                "penalty": record["selected"]["penalty"],
            }
            for index, record in target["per_prompt"].items()
        },
    }
    bank = []
    for start in (0, 8):
        for index in range(8):
            bank.append(
                scored_row(f"development-prior-bank-{start}-{index}", index=index)
            )
    for row in bank:
        row["log_factor"] = -123.0  # An old reward factor must never survive loading.
    values = {
        "config.json": {"study": "synthetic-calibration"},
        "status.json": {
            "status": "validation_passed",
            "adhunter_executed": False,
            "policy_updates": 0,
        },
        "provenance.json": provenance,
        "design.json": target["design"],
        "target.json": target,
        "validation_report.json": validation,
        "original/config.json": original,
        "original/prompts.json": prompts,
        "original/provenance.json": provenance,
    }
    for name, value in values.items():
        path = root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(value))
    (root / "original/development_bank.jsonl").write_text(
        "\n".join(json.dumps(row) for row in bank) + "\n"
    )
    # Deliberately unparsable: the loader may hash these files, never read them as draws.
    (root / "calibration_rows.jsonl").write_text("reserved calibration arrays\n")
    (root / "validation_rows.jsonl").write_text("reserved validation arrays\n")
    (root / "design_freeze.json").write_text(
        json.dumps({"sha256": {"design.json": file_hash(root / "design.json")}})
    )
    (root / "target_freeze.json").write_text(
        json.dumps({"sha256": {"target.json": file_hash(root / "target.json")}})
    )
    config = dict(
        original, reward_formulation=core.FORMULATION, calibration_run=str(root)
    )
    repin_fixture(root, config)
    return config, bank, target, provenance


def repin_fixture(root, config):
    hashes = {
        str(path.relative_to(root)): file_hash(path)
        for path in root.rglob("*")
        if path.is_file() and path.name != "study_manifest.json"
    }
    manifest = root / "study_manifest.json"
    manifest.write_text(json.dumps({"status": "validation_passed", "sha256": hashes}))
    config["calibration_manifest_sha256"] = file_hash(manifest)


class FrozenTargetTests(unittest.TestCase):
    def test_target_matches_independent_normalized_weights(self):
        target = synthetic_target()
        target_before = copy.deepcopy(target)
        rows = [synthetic_row(f"row-{index}", index=index // 3) for index in range(6)]
        scores = [-10.0, 1.5, 20.0] * 2
        disorder = [[0.9] * 53, [0.9] * 42 + [0.5] * 11, [0.9] * 43 + [0.5] * 10] * 2
        actual = core.attach_target(rows, scores, disorder, target)
        self.assertEqual(target, target_before)
        self.assertNotIn("log_factor", rows[0])
        for prompt_index in range(2):
            chosen = actual[prompt_index * 3 : (prompt_index + 1) * 3]
            beta = 1 + prompt_index
            upper = 2 + prompt_index
            utility = (np.minimum(np.maximum(scores[:3], -1), upper) - 0.5) / 2
            expected = beta * (utility - (upper - 0.5) / 2) - np.array([0, 3, 0])
            weights = np.exp(expected - expected.max())
            weights /= weights.sum()
            factors = np.array([row["log_factor"] for row in chosen])
            observed = np.exp(factors - factors.max())
            observed /= observed.sum()
            np.testing.assert_allclose(observed, weights, atol=1e-14, rtol=0)
            self.assertEqual(
                [row["disorder_pass"] for row in chosen], [True, False, True]
            )

    def test_bad_target_or_alignment_is_rejected(self):
        for mutate in (
            lambda target: target["design"].update(scale=0),
            lambda target: target["design"]["per_prompt"]["0"].update(clip_lower=5),
            lambda target: target["per_prompt"]["0"]["selected"].update(
                beta=float("nan")
            ),
            lambda target: target["per_prompt"]["0"]["selected"].update(penalty=-1),
            lambda target: target.update(screen_passed=False),
        ):
            target = synthetic_target()
            mutate(target)
            with self.assertRaises(ValueError):
                core.attach_target([synthetic_row("row")], [1], [[0.9] * 53], target)
        for field, value in (
            ("prompt_id", "wrong"),
            ("prefix", "Q" * 16),
            ("sequence", "A" * 69),
            ("log_prior", float("inf")),
            ("split", "validation"),
            ("nested", {"adhunter_score": 1.0}),
        ):
            row = synthetic_row("row")
            row[field] = value
            with self.subTest(field=field), self.assertRaises(ValueError):
                core.attach_target([row], [1], [[0.9] * 53], synthetic_target())
        with self.assertRaises(ValueError):
            core.attach_target(
                [synthetic_row("row")], [1], [[0.9] * 52], synthetic_target()
            )

    def test_known_prompt_prefix_is_enforced(self):
        prompts = [
            {"id": f"prompt-{index}", "sequence": "Q" * 69} for index in range(2)
        ]
        with self.assertRaisesRegex(ValueError, "fixed prompt"):
            core.attach_target(
                [synthetic_row("row")],
                [1],
                [[0.9] * 53],
                synthetic_target(),
                prompts=prompts,
            )


class PinnedInputTests(unittest.TestCase):
    def test_only_original_bank_is_loaded_and_reweighted(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            config, bank, target, provenance = saved_study_fixture(root)
            original_read = Path.read_text

            def guarded_read(path, *args, **kwargs):
                if path.name in ("calibration_rows.jsonl", "validation_rows.jsonl"):
                    self.fail("Reserved draw arrays must never be read as text")
                return original_read(path, *args, **kwargs)

            with patch.object(Path, "read_text", guarded_read):
                inputs = core.load_retention_inputs(config)
            self.assertEqual(
                {row["id"] for row in inputs["bank"]}, {row["id"] for row in bank}
            )
            self.assertTrue(all(row["log_factor"] != -123.0 for row in inputs["bank"]))
            self.assertTrue(all(row["log_factor"] == -123.0 for row in bank))
            self.assertEqual(inputs["target"], target)
            self.assertFalse(inputs["target"]["production_supported"])
            self.assertEqual(inputs["input_paths"]["target.json"], root / "target.json")
            self.assertNotIn("validation_rows.jsonl", inputs["input_paths"])
            core.validate_current_provenance(inputs, provenance)
            changed = copy.deepcopy(provenance)
            changed["checkpoint"] = {"weights": "different"}
            with self.assertRaises(ValueError):
                core.validate_current_provenance(inputs, changed)

    def test_hash_changes_and_failed_validation_are_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            config, _, _, _ = saved_study_fixture(root)
            (root / "validation_rows.jsonl").write_text("changed reserved bytes")
            with self.assertRaisesRegex(ValueError, "artifact changed"):
                core.load_retention_inputs(config)
            repin_fixture(root, config)
            report = json.loads((root / "validation_report.json").read_text())
            report["screen_passed"] = False
            (root / "validation_report.json").write_text(json.dumps(report))
            repin_fixture(root, config)
            with self.assertRaisesRegex(ValueError, "validation must have passed"):
                core.load_retention_inputs(config)

    def test_reserved_or_prompt_corrupt_bank_rejected_even_after_repin(self):
        for mutation in (
            {"split": "validation"},
            {"prompt_id": "wrong"},
            {"log_prior": -10.0},
            {"adhunter_score": 0.8},
            {"phase": "validation"},
        ):
            with (
                self.subTest(mutation=mutation),
                tempfile.TemporaryDirectory() as directory,
            ):
                root = Path(directory)
                config, bank, _, _ = saved_study_fixture(root)
                bank[0].update(mutation)
                (root / "original/development_bank.jsonl").write_text(
                    "\n".join(json.dumps(row) for row in bank)
                )
                repin_fixture(root, config)
                with self.assertRaises(ValueError):
                    core.load_retention_inputs(config)


class RetentionArchiveTests(unittest.TestCase):
    def test_ranked_dedup_diversity_capacity_and_eligibility(self):
        bank = [
            scored_row("low", score=0.0),
            scored_row("duplicate", score=1.0),
            scored_row("five-mismatch", "C" * 5 + "A" * 48, score=0.8),
            scored_row("six-mismatch", "D" * 6 + "A" * 47, score=0.7),
            scored_row("outside-capacity", "E" * 53, score=0.6),
            scored_row("ineligible", "F" * 53, score=20.0, eligible=False),
        ]
        archive = core.RetentionArchive(bank, 1, capacity=2, min_mismatches=6)
        self.assertEqual(
            [row["id"] for row in archive.rows()], ["duplicate", "six-mismatch"]
        )
        rejected = archive.initial_audit["per_prompt"]["0"]["rejected"]
        self.assertEqual(
            rejected,
            {
                "near_representative": 1,
                "capacity": 1,
                "duplicate_tail": 1,
                "ineligible": 1,
            },
        )

    def test_new_better_neighbor_replaces_old_without_resurrection(self):
        bank = [
            scored_row("old", score=0.0),
            scored_row("discarded", "C" * 5 + "A" * 48, score=-0.5),
        ]
        archive = core.RetentionArchive(bank, 1, capacity=2)
        better = scored_row("better", "D" * 5 + "A" * 48, score=1.0)
        audit = archive.update([better])
        self.assertEqual(audit["admitted_ids"], ["better"])
        self.assertEqual(audit["removed_ids"], ["old"])
        # The discarded row is 10 mutations from better, but is not reconsidered.
        self.assertEqual([row["id"] for row in archive.rows()], ["better"])
        self.assertEqual(archive.update([])["admitted_ids"], [])

    def test_order_ties_uniform_draws_and_copies(self):
        bank = [
            scored_row("z", "C" * 53),
            scored_row("a", "A" * 53),
            scored_row("b", "A" * 53),
        ]
        first = core.RetentionArchive(bank, 1)
        second = core.RetentionArchive(reversed(bank), 1)
        self.assertEqual(first.rows(), second.rows())
        self.assertEqual([row["id"] for row in first.rows()], ["a", "z"])
        rng1, rng2 = np.random.default_rng(23), np.random.default_rng(23)
        draws = [first.draw(0, rng1)["id"] for _ in range(200)]
        self.assertEqual(draws, [second.draw(0, rng2)["id"] for _ in range(200)])
        self.assertEqual(set(draws), {"a", "z"})
        exposed = first.draw(0, rng1)
        exposed["disorder_scores"][0] = 0
        self.assertEqual(first.rows()[0]["disorder_scores"][0], 0.9)
        bank[0]["tail"] = "broken"
        self.assertEqual(first.rows(), second.rows())

    def test_training_boundary_mapping_and_empty_fallback(self):
        archive = core.RetentionArchive([scored_row("ineligible", eligible=False)], 1)
        self.assertIsNone(archive.draw(0, np.random.default_rng(0)))
        for mutation in (
            {"split": "validation"},
            {"split": "test"},
            {"stage": "final"},
            {"phase": "validation"},
            {"prompt_id": "wrong"},
            {"disorder_pass": True},
            {"log_factor": float("nan")},
            {"nested": {"withheld_score": 0.5}},
        ):
            row = scored_row("bad", eligible=False)
            row.update(mutation)
            with self.subTest(mutation=mutation), self.assertRaises(ValueError):
                archive.update([row])
        self.assertEqual(archive.rows(), [])


if __name__ == "__main__":
    unittest.main()
