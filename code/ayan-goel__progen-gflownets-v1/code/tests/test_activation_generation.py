"""Synthetic CPU integration: native-length sampling, paired updates, and freeze."""

import copy
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import torch

from stability_gfn.activation import generation_experiment
from stability_gfn.activation.assets import ROOT
from stability_gfn.activation.constrained_reward import (
    ConstrainedRewardConfig,
    constrained_activation_reward,
)
from stability_gfn.activation.generation_data import validate_config
from stability_gfn.activation.generation_evaluation import (
    load_frozen_candidates,
    verify_generation_freeze,
)
from stability_gfn.activation.generation_experiment import fit_and_generate, save_policy
from stability_gfn.activation.policy import (
    context_features,
    make_head,
    sample_batch,
    trajectory_terms,
)
from stability_gfn.backbone import FrozenProGen
from stability_gfn.idr.lastblock_backbone import LastBlockProGen


class SyntheticPaddle:
    """No pretrained scorer: a transparent bounded residue-count function."""

    def __init__(self):
        self.calls = []

    def predict(self, tails):
        self.calls.append(list(tails))
        return np.asarray(
            [sum(residue in "DEWFY" for residue in tail) / 10 for tail in tails]
        )

    def provenance(self):
        return {"synthetic": True, "scored_sequences": sum(map(len, self.calls))}


def synthetic_disorder(tails, version):
    assert version == "V3"
    return [np.full(len(tail), 0.9) for tail in tails]


def tiny_config():
    config = json.loads((ROOT / "configs/activation-generation.json").read_text())
    config.update(
        steps=2,
        refresh_every=1,
        checkpoint_every=1,
        bank_samples_per_prompt=2,
        evaluation_samples_per_prompt=2,
        batch_size=4,
        microbatch_size=4,
        hidden_size=8,
    )
    return config


def prompts():
    return [
        dict(id="first", sequence="ACDEFGHIKLMNPQRS" + "G" * 64, role="prompt"),
        dict(id="second", sequence="LMNPQRSTVWYACDEF" + "S" * 64, role="prompt"),
    ]


class ActivationPolicyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        torch.set_num_threads(1)

    def test_context_contains_only_current_position_and_prompt(self):
        result = context_features([0, 52], [0, 1], 2, 53, "cpu")
        torch.testing.assert_close(result, torch.tensor([[0, 1, 0], [52 / 53, 0, 1]]))
        with self.assertRaises(ValueError):
            context_features([53], [0], 2, 53, "cpu")

    def test_rollout_matches_teacher_forcing_and_keeps_original_prior(self):
        config = tiny_config()
        reference = FrozenProGen.tiny(seed=7)
        head = make_head(reference, 2, config, 41)
        generator = torch.Generator(device="cpu").manual_seed(59)
        rows = sample_batch(
            reference,
            head,
            prompts(),
            [0, 1],
            config,
            generator,
            arm="gfn",
            replicate="fixture",
            batch_id="initial",
        )
        self.assertTrue(all(abs(r["log_policy"] - r["log_prior"]) < 1e-6 for r in rows))
        # Nonzero corrections and an adapted block expose causal off-by-one or
        # accidental use of the adapted policy's base likelihood as p0.
        policy = LastBlockProGen(reference)
        with torch.no_grad():
            head.output.weight.normal_(0, 0.03)
            head.task_weight.normal_(0, 0.03)
            for parameter in policy.last_block.parameters():
                parameter.add_(0.01)
        rows = sample_batch(
            policy,
            head,
            prompts(),
            [0, 1],
            config,
            generator,
            arm="gfn",
            replicate="fixture",
            batch_id="adapted",
        )
        features, logits = policy.forward([r["sequence"][:-1] for r in rows])
        log_q, _, _ = trajectory_terms(features, logits, head, rows, config, 2)
        torch.testing.assert_close(
            log_q, torch.tensor([r["log_policy"] for r in rows]), atol=1e-4, rtol=1e-6
        )
        features, logits = reference.forward([r["sequence"][:-1] for r in rows])
        _, log_p0, _ = trajectory_terms(features, logits, None, rows, config, 2)
        torch.testing.assert_close(log_p0, torch.tensor([r["log_prior"] for r in rows]))
        self.assertTrue(
            any(
                abs(r["adapted_base_log_probability"] - r["log_prior"]) > 1e-3
                for r in rows
            )
        )
        self.assertTrue(
            all(
                not p.requires_grad and p.grad is None
                for p in reference.model.parameters()
            )
        )

    def test_end_to_end_paired_training_selection_and_immutable_freeze(self):
        config = tiny_config()
        reference = FrozenProGen.tiny(seed=13)
        before = copy.deepcopy(reference.model.state_dict())
        paddle = SyntheticPaddle()
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "run"
            source = ROOT / "src/stability_gfn/activation/generation_experiment.py"
            fit_and_generate(
                config,
                output,
                reference,
                paddle,
                synthetic_disorder,
                prompts(),
                prompts(),
                provenance={"synthetic": True},
                sources={"source/generation_experiment.py": source},
            )
            rows, manifest = load_frozen_candidates(output / "final_manifest.json")
            self.assertEqual(len(rows), 3 * 4 * 2 * 2)
            self.assertEqual(len({r["id"] for r in rows}), len(rows))
            self.assertTrue(all(len(r["tail"]) == 53 for r in rows))
            self.assertFalse(any("adhunter" in key for r in rows for key in r))
            self.assertEqual(manifest["metadata"]["final_step"], 2)
            for replicate in config["replicates"]:
                folder = output / replicate["name"]
                logs = [
                    json.loads(line)
                    for line in (folder / "training_log.jsonl").read_text().splitlines()
                ]
                self.assertEqual(len(logs), 2)
                self.assertEqual(
                    logs[0]["gfn"]["example_ids"], logs[0]["supervised"]["example_ids"]
                )
                for arm in ("gfn", "supervised"):
                    checkpoint = torch.load(folder / f"{arm}.pt", weights_only=True)
                    self.assertEqual(checkpoint["step"], 2)
                    self.assertNotIn("reference", checkpoint)
                    initial_head = make_head(
                        reference, 2, config, replicate["training_seed"]
                    )
                    self.assertTrue(
                        any(
                            not torch.equal(value, initial_head.state_dict()[key])
                            for key, value in checkpoint["head"].items()
                        )
                    )
                    initial_block = reference.model.transformer.h[-1].state_dict()
                    self.assertTrue(
                        any(
                            not torch.equal(value, initial_block[key])
                            for key, value in checkpoint["last_block"].items()
                        )
                    )
            costs = json.loads((output / "costs.json").read_text())
            total_scored = sum(
                stage["sequences"] for stage in costs["training_scorers"].values()
            )
            self.assertEqual(total_scored, sum(map(len, paddle.calls)))
            calibration = json.loads((output / "calibration.json").read_text())
            self.assertEqual(calibration["count"], 4)
            self.assertEqual(
                paddle.calls[0],
                [
                    json.loads(line)["tail"]
                    for line in (output / "development_bank.jsonl")
                    .read_text()
                    .splitlines()
                ],
            )
            self.assertTrue(
                all(
                    torch.equal(value, before[key])
                    for key, value in reference.model.state_dict().items()
                )
            )
            self.assertTrue(all(p.grad is None for p in reference.model.parameters()))
            (output / "config.json").write_text("{}")
            with self.assertRaises(ValueError):
                verify_generation_freeze(output / "final_manifest.json")

    def test_failed_checkpoint_write_preserves_previous_complete_file(self):
        reference = FrozenProGen.tiny(seed=2)
        config = tiny_config()
        policy = LastBlockProGen(reference)
        head = make_head(reference, 2, config, 3)
        normalizer = torch.zeros(2)
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "gfn.pt"
            path.write_bytes(b"previous complete checkpoint")

            def failed_save(payload, destination):
                destination.write_bytes(b"partial")
                raise OSError("synthetic full disk")

            with patch(
                "stability_gfn.activation.generation_experiment.torch.save",
                side_effect=failed_save,
            ):
                with self.assertRaises(OSError):
                    save_policy(
                        path, policy, head, normalizer, config, 1, "fixture", "gfn"
                    )
            self.assertEqual(path.read_bytes(), b"previous complete checkpoint")
            self.assertFalse(path.with_suffix(".pt.tmp").exists())

    def test_constrained_target_is_frozen_and_shared_by_both_learned_policies(self):
        config = tiny_config()
        config.update(
            reward_formulation="constrained_activation_v1",
            bank_samples_per_prompt=8,
            reward={"minimum_ess": 1, "minimum_activation_gain": 0},
            evaluation_screen={"minimum_raw_adhunter_advantage": 0.05},
        )
        reference = FrozenProGen.tiny(seed=13)
        before = copy.deepcopy(reference.model.state_dict())
        paddle = SyntheticPaddle()
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "constrained"
            fit_and_generate(
                config,
                output,
                reference,
                paddle,
                synthetic_disorder,
                prompts(),
                prompts(),
                provenance={"synthetic": True},
                sources={
                    "source/generation_experiment.py": Path(
                        generation_experiment.__file__
                    )
                },
            )
            rows, manifest = load_frozen_candidates(output / "final_manifest.json")
            self.assertEqual(len(rows), 3 * 4 * 2 * 2)
            self.assertEqual(
                manifest["metadata"]["reward_formulation"],
                "constrained_activation_v1",
            )
            self.assertFalse(any("adhunter" in key for row in rows for key in row))
            calibration = json.loads((output / "calibration.json").read_text())
            self.assertTrue(calibration["screen_passed"])
            self.assertEqual(calibration["count"], 16)
            bank = [
                json.loads(line)
                for line in (output / "development_bank.jsonl").read_text().splitlines()
            ]
            self.assertEqual(paddle.calls[0], [row["tail"] for row in bank])
            self.assertTrue(all(len(row["disorder_scores"]) == 53 for row in bank))
            for index, record in calibration["per_prompt"].items():
                tails = {r["tail"] for r in bank if r["prompt_index"] == int(index)}
                self.assertEqual(record["distinct_tails"], len(tails))
                self.assertEqual(record["eligible_distinct_tails"], len(tails))
            for replicate in config["replicates"]:
                folder = output / replicate["name"]
                training_rows = [
                    json.loads(line)
                    for line in (folder / "training_rows.jsonl")
                    .read_text()
                    .splitlines()
                ]
                expected = constrained_activation_reward(
                    [row["tail"] for row in training_rows],
                    [row["paddle_score"] for row in training_rows],
                    [[0.9] * 53 for _ in training_rows],
                    [row["prompt_index"] for row in training_rows],
                    calibration,
                    ConstrainedRewardConfig(**config["reward"]),
                )
                np.testing.assert_allclose(
                    [row["log_factor"] for row in training_rows],
                    expected["log_factor"],
                    rtol=0,
                    atol=0,
                )
                logs = [
                    json.loads(line)
                    for line in (folder / "training_log.jsonl").read_text().splitlines()
                ]
                for log in logs:
                    self.assertEqual(
                        log["gfn"]["example_ids"], log["supervised"]["example_ids"]
                    )
                initial_head = make_head(
                    reference, 2, config, replicate["training_seed"]
                ).state_dict()
                initial_block = reference.model.transformer.h[-1].state_dict()
                for arm in ("gfn", "supervised"):
                    checkpoint = torch.load(folder / f"{arm}.pt", weights_only=True)
                    self.assertEqual(checkpoint["step"], config["steps"])
                    self.assertTrue(
                        any(
                            not torch.equal(value, initial_head[key])
                            for key, value in checkpoint["head"].items()
                        )
                    )
                    self.assertTrue(
                        any(
                            not torch.equal(value, initial_block[key])
                            for key, value in checkpoint["last_block"].items()
                        )
                    )
            self.assertTrue(
                all(
                    torch.equal(value, before[key])
                    for key, value in reference.model.state_dict().items()
                )
            )
            calibration["screen_passed"] = False
            (output / "calibration.json").write_text(json.dumps(calibration))
            with self.assertRaisesRegex(ValueError, "changed"):
                verify_generation_freeze(output / "final_manifest.json")

    def test_failed_target_screen_saves_inputs_before_any_policy_update(self):
        config = tiny_config()
        config.update(
            reward_formulation="constrained_activation_v1",
            reward={},
            evaluation_screen={"minimum_raw_adhunter_advantage": 0.05},
        )
        reference = FrozenProGen.tiny(seed=13)
        paddle = SyntheticPaddle()
        calibration = {"screen_passed": False, "reasons": ["synthetic support failure"]}
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "screen"
            with (
                patch(
                    "stability_gfn.activation.generation_experiment.calibrate_constrained_activation",
                    return_value=calibration,
                ) as calibrate,
                patch(
                    "stability_gfn.activation.generation_experiment.LastBlockProGen"
                ) as policy,
                patch(
                    "stability_gfn.activation.generation_experiment.objective_update"
                ) as update,
            ):
                with self.assertRaisesRegex(ValueError, "target screen failed"):
                    fit_and_generate(
                        config,
                        output,
                        reference,
                        paddle,
                        synthetic_disorder,
                        prompts(),
                        prompts(),
                        provenance={"synthetic": True},
                        sources={},
                    )
                policy.assert_not_called()
                update.assert_not_called()
            calibrate.assert_called_once()
            self.assertEqual(calibrate.call_args.args[2], [0, 1, 0, 1])
            self.assertEqual(len(paddle.calls), 1)
            self.assertEqual(
                json.loads((output / "calibration.json").read_text()), calibration
            )
            status = json.loads((output / "status.json").read_text())
            self.assertEqual(status["status"], "target_screen_failed")
            self.assertEqual(status["reasons"], calibration["reasons"])
            self.assertEqual(status["policy_updates"], 0)
            self.assertFalse(status["withheld_evaluation_started"])
            bank = [
                json.loads(line)
                for line in (output / "development_bank.jsonl").read_text().splitlines()
            ]
            self.assertEqual(len(bank), 4)
            self.assertTrue(all(row["split"] == "train" for row in bank))
            self.assertTrue(all(row["disorder_scores"] == [0.9] * 53 for row in bank))
            self.assertFalse(any("adhunter" in key for row in bank for key in row))
            self.assertFalse((output / "final_manifest.json").exists())
            self.assertFalse((output / "candidates.jsonl").exists())
            self.assertTrue((output / "costs.json").is_file())

    def test_public_generation_keeps_intentional_screen_failure_status(self):
        config = tiny_config()
        reference = FrozenProGen.tiny(seed=13)
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "screen"

            def fail_screen(*args, **kwargs):
                output.mkdir()
                (output / "status.json").write_text(
                    json.dumps(
                        {"status": "target_screen_failed", "reasons": ["fixture"]}
                    )
                )
                raise ValueError("target screen failed")

            with (
                patch.object(generation_experiment, "preflight", return_value={}),
                patch.object(
                    generation_experiment,
                    "load_references",
                    return_value=(prompts(), prompts()),
                ),
                patch.object(FrozenProGen, "from_checkpoint", return_value=reference),
                patch.object(generation_experiment, "PaddleClient"),
                patch.object(generation_experiment, "source_paths", return_value={}),
                patch.object(
                    generation_experiment, "fit_and_generate", side_effect=fail_screen
                ),
            ):
                with self.assertRaisesRegex(ValueError, "target screen failed"):
                    generation_experiment.run_generation(config, output, "cpu")
            status = json.loads((output / "status.json").read_text())
            self.assertEqual(status["status"], "target_screen_failed")
            self.assertEqual(status["reasons"], ["fixture"])
            self.assertEqual(status["error_type"], "ValueError")

    def test_derived_rng_collisions_are_rejected(self):
        config = tiny_config()
        config["replicates"][0]["evaluation_seed"] = (
            config["replicates"][0]["training_seed"] + 2
        )
        with self.assertRaisesRegex(ValueError, "streams overlap"):
            validate_config(config)

    def test_invalid_config_fails_before_model_use(self):
        config = tiny_config()
        config["length"] = 80
        with self.assertRaises(ValueError):
            validate_config(config)

    def test_unknown_reward_formulation_is_rejected(self):
        config = tiny_config()
        config["reward_formulation"] = "typo"
        with self.assertRaisesRegex(ValueError, "Unknown activation reward"):
            validate_config(config)

    def test_constrained_config_requires_a_prospective_evaluation_threshold(self):
        config = tiny_config()
        config.update(reward_formulation="constrained_activation_v1", reward={})
        for value in (None, True, float("nan"), -0.1, 0):
            config["evaluation_screen"] = {"minimum_raw_adhunter_advantage": value}
            with (
                self.subTest(value=value),
                self.assertRaisesRegex(ValueError, "minimum_raw_adhunter_advantage"),
            ):
                validate_config(config)

    def test_prefit_target_freeze_rejects_calibration_edits_before_final_freeze(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary)
            for name in ("config.json", "calibration.json", "development_bank.jsonl"):
                (output / name).write_text("{}")
            hashes = generation_experiment._freeze_target_inputs(output)
            generation_experiment._verify_target_inputs(output, hashes)
            saved = json.loads((output / "target_freeze.json").read_text())
            self.assertEqual(
                set(saved["sha256"]),
                {"config.json", "calibration.json", "development_bank.jsonl"},
            )
            (output / "calibration.json").write_text('{"changed": true}')
            with self.assertRaisesRegex(
                ValueError, "Target input changed during training: calibration.json"
            ):
                generation_experiment._verify_target_inputs(output, hashes)


if __name__ == "__main__":
    unittest.main()
