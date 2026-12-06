"""Tiny CPU checks of matched budgets, causal replay and immutable freezing."""

import copy
import json
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
import torch

from stability_gfn.activation.assets import ROOT
from stability_gfn.activation.constrained_reward import ConstrainedRewardConfig
from stability_gfn.activation.generation_evaluation import (
    load_frozen_candidates,
    verify_generation_freeze,
)
from stability_gfn.activation.policy import sample_batch
from stability_gfn.activation.retention_cli import (
    AGGREGATION_SOURCES,
    _read_frozen_inputs,
)
from stability_gfn.activation.retention_core import attach_target
from stability_gfn.activation.retention_experiment import (
    draw_replay,
    fit_and_generate,
    run_generation,
    validate_config,
)
from stability_gfn.activation.retention_parallel_data import merge_repeats
from stability_gfn.artifacts import file_hash, write_json
from stability_gfn.backbone import FrozenProGen


class SyntheticPaddle:
    def __init__(self):
        self.count = 0

    def predict(self, tails):
        self.count += len(tails)
        return np.array(
            [sum(residue in "DEWFY" for residue in tail) / 10 for tail in tails]
        )

    def provenance(self):
        return {"synthetic": True, "scored_sequences": self.count}


def synthetic_disorder(tails, version):
    assert version == "V3"
    return [np.full(len(tail), 0.9) for tail in tails]


def synthetic_target(prompts):
    method = "uncertainty_bounded_prompt_local_v1"
    return {
        "method": method,
        "screen_passed": True,
        "reasons": [],
        "production_supported": False,
        "design": {
            "method": method,
            "center": 0.0,
            "scale": 1.0,
            "reward_settings": ConstrainedRewardConfig().__dict__,
            "calibration_settings": {
                "beta_grid": [0.0, 1.0],
                "calibration_error_probability": 0.025,
                "validation_error_probability": 0.025,
            },
            "per_prompt": {
                str(i): {
                    "prompt_id": prompt["id"],
                    "clip_lower": -1.0,
                    "clip_upper": 2.0,
                }
                for i, prompt in enumerate(prompts)
            },
        },
        "per_prompt": {
            str(i): {
                "prompt_id": prompt["id"],
                "screen_passed": True,
                "selected": {
                    "beta": 1.0,
                    "penalty": 2.0,
                    "screen_passed": True,
                    "reasons": [],
                },
            }
            for i, prompt in enumerate(prompts)
        },
    }


def read_rows(path):
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


class RetentionTrainingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        torch.set_num_threads(1)

    def test_serial_and_split_repeat_budgets_sources_and_final_freeze(self):
        config = json.loads((ROOT / "configs/activation-retention.json").read_text())
        config.update(
            steps=3,
            refresh_every=2,
            checkpoint_every=3,
            bank_samples_per_prompt=2,
            evaluation_samples_per_prompt=1,
            batch_size=4,
            microbatch_size=4,
            hidden_size=8,
        )
        config["retention"]["capacity_per_prompt"] = 4
        prompts = [
            {
                "id": "first",
                "sequence": "ACDEFGHIKLMNPQRS" + "G" * 64,
                "role": "prompt",
            },
            {
                "id": "second",
                "sequence": "LMNPQRSTVWYACDEF" + "S" * 64,
                "role": "prompt",
            },
        ]
        reference = FrozenProGen.tiny(seed=13)
        original = copy.deepcopy(reference.model.state_dict())
        target = synthetic_target(prompts)
        bank = sample_batch(
            reference,
            None,
            prompts,
            [0, 1, 0, 1],
            config,
            torch.Generator().manual_seed(123),
            arm="prior",
            replicate="development",
            batch_id="bank",
        )
        bank = attach_target(
            bank,
            [0.1, 0.2, 0.3, 0.4],
            synthetic_disorder([row["tail"] for row in bank], "V3"),
            target,
            prompts=prompts,
        )
        for row in bank:
            row["split"] = "train"
        paddle = SyntheticPaddle()
        sources = {
            f"source/{name}": ROOT / "src/stability_gfn/activation" / name
            for name in (
                *AGGREGATION_SOURCES,
                "retention_experiment.py",
                "retention_parallel_data.py",
            )
        }
        provenance = {
            "synthetic": True,
            "sources": {label: file_hash(path) for label, path in sources.items()},
        }
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "run"
            fit_and_generate(
                config,
                output,
                reference,
                paddle,
                synthetic_disorder,
                prompts,
                prompts,
                inputs={"target": target, "bank": bank, "input_paths": {}},
                provenance=provenance,
                sources=sources,
            )
            candidates, manifest = load_frozen_candidates(
                output / "final_manifest.json"
            )
            self.assertEqual(len(candidates), 3 * 2 * 4 * 2)
            self.assertEqual(len({row["id"] for row in candidates}), len(candidates))
            self.assertEqual(
                set(row["condition"] for row in candidates),
                {"retention", "no_retention"},
            )
            self.assertFalse(manifest["metadata"]["evaluator_feedback_used"])
            all_training = {row["tail"] for row in bank}
            bank_ids = {row["id"] for row in bank}
            for repeat in config["replicates"]:
                first_fresh = {}
                for condition in config["conditions"]:
                    folder = output / condition / repeat["name"]
                    rows = read_rows(folder / "training_rows.jsonl")
                    first_fresh[condition] = [
                        (row["sequence"], row["log_prior"]) for row in rows[:6]
                    ]
                    self.assertEqual(len(rows), 12)
                    all_training.update(row["tail"] for row in rows)
                    logs = read_rows(folder / "training_log.jsonl")
                    replays = read_rows(folder / "replay_log.jsonl")
                    self.assertEqual(len(logs), 3)
                    self.assertEqual(len(replays), 2)
                    self.assertEqual(
                        logs[0]["gfn"]["example_ids"], logs[1]["gfn"]["example_ids"]
                    )
                    for log in logs:
                        self.assertEqual(
                            log["gfn"]["example_ids"], log["supervised"]["example_ids"]
                        )
                        self.assertEqual(log["gfn"]["examples"], 8)
                    seen = set(bank_ids)
                    for refresh, replay in enumerate(replays):
                        self.assertTrue(
                            all(draw["id"] in seen for draw in replay["draws"])
                        )
                        self.assertEqual(
                            sum(draw["archive_slot"] for draw in replay["draws"]),
                            int(condition == "retention"),
                        )
                        if condition == "no_retention":
                            self.assertTrue(
                                all(draw["id"] in bank_ids for draw in replay["draws"])
                            )
                            self.assertIsNone(replay["archive_update"])
                        seen.update(
                            row["id"] for row in rows[refresh * 6 : (refresh + 1) * 6]
                        )
                    for arm in ("gfn", "supervised"):
                        checkpoint = torch.load(folder / f"{arm}.pt", weights_only=True)
                        self.assertEqual(checkpoint["step"], 3)
                        self.assertEqual(
                            checkpoint["replicate"], f"{condition}/{repeat['name']}"
                        )
                        self.assertTrue(
                            any(
                                not torch.equal(
                                    value,
                                    reference.model.transformer.h[-1].state_dict()[key],
                                )
                                for key, value in checkpoint["last_block"].items()
                            )
                        )
                self.assertEqual(first_fresh["retention"], first_fresh["no_retention"])
                # Common seeds give the same prior control; only identities differ.
                prior = {
                    condition: [
                        row["tail"]
                        for row in candidates
                        if row["condition"] == condition
                        and row["replicate"] == repeat["name"]
                        and row["arm"] == "prior"
                    ]
                    for condition in config["conditions"]
                }
                self.assertEqual(prior["retention"], prior["no_retention"])
            self.assertEqual(
                set(json.loads((output / "training_tails.json").read_text())),
                all_training,
            )
            costs = json.loads((output / "costs.json").read_text())
            self.assertEqual(paddle.count, 144)
            self.assertEqual(
                sum(stage["sequences"] for stage in costs["training_scorers"].values()),
                paddle.count,
            )
            self.assertEqual(costs["new_bank_queries"], 0)
            self.assertTrue(
                all(
                    torch.equal(value, original[key])
                    for key, value in reference.model.state_dict().items()
                )
            )
            self.assertTrue(
                all(
                    parameter.grad is None for parameter in reference.model.parameters()
                )
            )
            # Separate GPU workers must reproduce the same scientific runs. The
            # fixture uses CPU models, retaining both conditions and every RNG.
            split_candidates = []
            split_training_tails = set()
            parallel_output = Path(temporary) / "parallel"
            parallel_output.mkdir()
            worker_provenance = {
                **provenance,
                "retention": {
                    "target_sha256": file_hash(output / "calibration.json")
                },
            }
            plan = {
                "assignments": [
                    {
                        "replicate": repeat["name"],
                        "gpu": gpu,
                        "directory": f"workers/{repeat['name']}",
                    }
                    for repeat, gpu in zip(config["replicates"], ("0", "1", "7"))
                ]
            }
            for name, value in (
                ("config.json", config),
                ("provenance.json", worker_provenance),
                ("parallel_plan.json", plan),
            ):
                write_json(parallel_output / name, value)
            write_json(
                parallel_output / "launch_freeze.json",
                {
                    "sha256": {
                        name: file_hash(parallel_output / name)
                        for name in (
                            "config.json", "provenance.json", "parallel_plan.json"
                        )
                    }
                },
            )
            for repeat in config["replicates"]:
                name = repeat["name"]
                worker = parallel_output / "workers" / name
                fit_and_generate(
                    config,
                    worker,
                    reference,
                    SyntheticPaddle(),
                    synthetic_disorder,
                    prompts,
                    prompts,
                    inputs={"target": target, "bank": bank, "input_paths": {}},
                    provenance=worker_provenance,
                    sources=sources,
                    replicate_name=name,
                )
                self.assertEqual(
                    json.loads((worker / "config.json").read_text()), config
                )
                self.assertFalse((worker / "final_manifest.json").exists())
                frozen = json.loads((worker / "repeat_manifest.json").read_text())
                self.assertEqual(frozen["metadata"]["replicate"], name)
                self.assertEqual(
                    frozen["metadata"]["replicates"],
                    [item["name"] for item in config["replicates"]],
                )
                self.assertEqual(
                    json.loads((worker / "status.json").read_text())["status"],
                    "repeat_frozen_awaiting_merge",
                )
                # A worker freeze cannot be passed to the final evaluator.
                with self.assertRaises(ValueError):
                    verify_generation_freeze(worker / "repeat_manifest.json")
                split_candidates.extend(read_rows(worker / "candidates.jsonl"))
                split_training_tails.update(
                    json.loads((worker / "training_tails.json").read_text())
                )
                for condition in config["conditions"]:
                    self.assertEqual(
                        {folder.name for folder in (worker / condition).iterdir()},
                        {name},
                    )
                    serial_folder = output / condition / name
                    split_folder = worker / condition / name
                    for filename in (
                        "training_rows.jsonl",
                        "replay_log.jsonl",
                        "archive_initial.jsonl",
                        "archive_final.jsonl",
                    ):
                        self.assertEqual(
                            read_rows(serial_folder / filename),
                            read_rows(split_folder / filename),
                        )
                    serial_logs = read_rows(serial_folder / "training_log.jsonl")
                    split_logs = read_rows(split_folder / "training_log.jsonl")
                    for logs in (serial_logs, split_logs):
                        for log in logs:
                            for arm in ("gfn", "supervised"):
                                log[arm].pop("update_seconds")
                    self.assertEqual(serial_logs, split_logs)
                    for arm in ("gfn", "supervised"):
                        serial_checkpoint = torch.load(
                            serial_folder / f"{arm}.pt", weights_only=True
                        )
                        split_checkpoint = torch.load(
                            split_folder / f"{arm}.pt", weights_only=True
                        )
                        for component in ("head", "last_block"):
                            for key, value in serial_checkpoint[component].items():
                                self.assertTrue(
                                    torch.equal(value, split_checkpoint[component][key])
                                )
                        if arm == "gfn":
                            self.assertTrue(
                                torch.equal(
                                    serial_checkpoint["log_z"],
                                    split_checkpoint["log_z"],
                                )
                            )
            self.assertEqual(split_candidates, candidates)
            self.assertEqual(split_training_tails, all_training)
            with self.assertRaises(FileNotFoundError):
                _read_frozen_inputs(parallel_output)
            merge_repeats(parallel_output, expected_sources=provenance["sources"])
            _, merged_manifest, merged_rows, merged_inputs, _ = _read_frozen_inputs(
                parallel_output
            )
            self.assertEqual(merged_rows, candidates)
            self.assertEqual(set(merged_inputs["training_tails"]), all_training)
            self.assertEqual(merged_inputs["costs"]["new_scored_sequences"], 144)
            self.assertEqual(merged_inputs["costs"]["objective_updates"], 36)
            self.assertFalse(merged_manifest["metadata"]["evaluator_feedback_used"])
            self.assertFalse((parallel_output / "evaluation").exists())
            self.assertTrue(
                all(
                    torch.equal(value, original[key])
                    for key, value in reference.model.state_dict().items()
                )
            )
            (output / "retention/replicate-1/archive_final.jsonl").write_text(
                "changed\n"
            )
            with self.assertRaises(ValueError):
                verify_generation_freeze(output / "final_manifest.json")

    def test_invalid_worker_or_existing_output_stops_before_models(self):
        config = json.loads((ROOT / "configs/activation-retention.json").read_text())
        module = "stability_gfn.activation.retention_experiment"
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "worker"
            with (
                mock.patch(f"{module}.preflight") as preflight,
                mock.patch(f"{module}.FrozenProGen.from_checkpoint") as load_model,
            ):
                with self.assertRaisesRegex(ValueError, "Unknown retention replicate"):
                    run_generation(
                        config, output, "cpu", replicate_name="replicate-4"
                    )
                self.assertFalse(output.exists())
                with self.assertRaisesRegex(ValueError, "Unknown retention replicate"):
                    fit_and_generate(
                        config,
                        output,
                        None,
                        None,
                        None,
                        [],
                        [],
                        inputs={},
                        provenance={},
                        sources={},
                        replicate_name="replicate-4",
                    )
                self.assertFalse(output.exists())
                output.mkdir()
                with self.assertRaises(FileExistsError):
                    run_generation(
                        config, output, "cpu", replicate_name="replicate-1"
                    )
                preflight.assert_not_called()
                load_model.assert_not_called()

    def test_empty_archive_fallback_and_balanced_alternation(self):
        bank = {index: [{"id": f"bank-{index}"}] for index in range(8)}

        class EmptyArchive:
            def draw(self, index, generator):
                return None

        generator = np.random.default_rng(11)
        for refresh in range(2):
            rows, audit = draw_replay(bank, EmptyArchive(), generator, refresh)
            self.assertEqual(len(rows), 8)
            self.assertEqual(sum(point["archive_slot"] for point in audit), 4)
            self.assertTrue(all(point["source"] == "fixed_bank" for point in audit))
            self.assertEqual(
                [point["prompt_index"] for point in audit if point["archive_slot"]],
                list(range(refresh, 8, 2)),
            )

    def test_derived_final_rng_collision_is_rejected(self):
        config = json.loads((ROOT / "configs/activation-retention.json").read_text())
        config["replicates"][1]["training_seed"] = (
            config["replicates"][0]["evaluation_seed"] + 10
        )
        with self.assertRaisesRegex(ValueError, "overlap"):
            validate_config(config)
