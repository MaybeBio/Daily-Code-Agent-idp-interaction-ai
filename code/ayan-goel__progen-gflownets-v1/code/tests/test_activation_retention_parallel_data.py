"""Synthetic artifact checks for the all-repeats-before-evaluation barrier."""

import copy
import json
import tempfile
import unittest
from pathlib import Path

from stability_gfn.activation.generation_evaluation import (
    _digest,
    select_paddle_candidates,
    verify_generation_freeze,
)
from stability_gfn.activation.retention_parallel_data import (
    freeze_repeat_inputs,
    merge_repeats,
    verify_repeat_freeze,
)
from stability_gfn.artifacts import file_hash, write_json


def write_rows(path, rows):
    path.write_text("".join(json.dumps(row) + "\n" for row in rows))


def make_row(identifier, replicate, condition, arm, index, residue="G"):
    prefix = ("ACDEFGHIKLMNPQRS", "LMNPQRSTVWYACDEF")[index]
    tail = residue * 53
    return {
        "id": identifier,
        "replicate": replicate,
        "condition": condition,
        "arm": arm,
        "prompt_index": index,
        "prompt_id": f"prompt-{index}",
        "tail": tail,
        "sequence": prefix + tail,
        "paddle_score": 1.0,
        "disorder_mean": 0.9,
        "disorder_fraction": 1.0,
        "disorder_pass": True,
        "log_factor": 1.0,
        "log_prior": -10.0,
        "log_policy": -9.0,
    }


def make_study(root):
    """Create honest tiny manifests, without importing torch or any scorer."""
    config = {
        "study": "synthetic-retention",
        "conditions": ["no_retention", "retention"],
        "replicates": [
            {"name": f"replicate-{index}", "training_seed": index}
            for index in range(1, 4)
        ],
        "steps": 2,
        "refresh_every": 1,
        "evaluation_samples_per_prompt": 1,
        "selection_factor": 2,
        "reward_formulation": "validated_activation_retention_v1",
    }
    prompts = [
        {
            "id": f"prompt-{index}",
            "sequence": make_row("", "", "", "prior", index)["sequence"],
        }
        for index in range(2)
    ]
    bank = [
        make_row(f"bank-{index}", "development", "", "prior", index, "A")
        for index in range(2)
    ]
    source = root / "source.py"
    source.write_text("# Synthetic source identity\n")
    target = root / "target.json"
    write_json(target, {"target": "fixed"})
    provenance = {
        "sources": {"source/example.py": file_hash(source)},
        "retention": {"target_sha256": file_hash(target)},
    }
    write_json(root / "config.json", config)
    write_json(root / "provenance.json", provenance)
    assignments = [
        {
            "replicate": point["name"],
            "gpu": str(index),
            "directory": f"workers/{point['name']}",
        }
        for index, point in enumerate(config["replicates"])
    ]
    write_json(
        root / "parallel_plan.json",
        {
            "mode": "one_repeat_per_gpu",
            "gpus": ["0", "1", "2"],
            "assignments": assignments,
        },
    )
    write_json(
        root / "launch_freeze.json",
        {
            "sha256": {
                name: file_hash(root / name)
                for name in ("config.json", "provenance.json", "parallel_plan.json")
            }
        },
    )
    write_json(
        root / "parallel_runtime.json",
        {
            "generation_parallel_wall_seconds": 4.0,
            "workers": {
                point["name"]: {"returncode": 0, "wall_seconds": 3.0}
                for point in config["replicates"]
            },
        },
    )
    for repeat_index, repeat in enumerate(config["replicates"]):
        name = repeat["name"]
        folder = root / "workers" / name
        folder.mkdir(parents=True)
        artifacts = {}

        def save(label, filename, value, *, rows=False):
            path = folder / filename
            path.parent.mkdir(parents=True, exist_ok=True)
            (write_rows if rows else write_json)(path, value)
            artifacts[label] = path

        save("config", "config.json", config)
        save("calibration", "calibration.json", {"target": "fixed"})
        save("development_bank", "development_bank.jsonl", bank, rows=True)
        save("prompts", "prompts.json", prompts)
        save("references", "references.json", prompts)
        save("reference_tails", "reference_tails.json", ["A" * 53])
        save("evaluator_manifest", "evaluator_manifest.json", {"evaluator": "withheld"})
        save("target_freeze", "target_freeze.json", {"fixed": True})
        save("provenance", "provenance.json", provenance)
        save("paddle_runtime", "paddle_runtime.json", {"synthetic": True})
        snapshot = folder / "source/example.py"
        snapshot.parent.mkdir()
        snapshot.write_text(source.read_text())
        artifacts["source/example.py"] = snapshot
        candidates, proposals, audits = [], [], []
        training_tails = {row["tail"] for row in bank}
        costs = {
            "total_fit_and_generation_seconds": 2.0,
            "setup_seconds": {},
            "original_reference_work": {"sequences": 20},
            "reused_bank_rows": 2,
            "new_bank_queries": 0,
            "replicates": {},
            "generation": {},
            "training_scorers": {},
        }
        for condition in config["conditions"]:
            label = f"{condition}/{name}"
            training, logs, replay = [], [], []
            for step in (1, 2):
                fresh = [
                    make_row(
                        f"{label}/train/{step}/{arm}/{index}",
                        name,
                        condition,
                        arm,
                        index,
                        "CDE"[repeat_index],
                    )
                    for arm in ("gfn", "supervised", "prior")
                    for index in range(2)
                ]
                for row in fresh:
                    row["split"] = "train"
                training.extend(fresh)
                training_tails.update(row["tail"] for row in fresh)
                stats = {
                    "examples": 8,
                    "example_ids": [row["id"] for row in fresh + bank],
                }
                logs.append(
                    {
                        "step": step,
                        "gfn": copy.deepcopy(stats),
                        "supervised": copy.deepcopy(stats),
                    }
                )
                replay.append(
                    {
                        "step": step,
                        "draws": [
                            {"id": row["id"], "prompt_index": row["prompt_index"]}
                            for row in bank
                        ],
                    }
                )
            for key, value in (
                ("training_rows", training),
                ("training_log", logs),
                ("replay_log", replay),
                ("archive_initial", []),
                ("archive_final", []),
            ):
                save(
                    f"training/{label}/{key}", f"{label}/{key}.jsonl", value, rows=True
                )
            for arm in ("gfn", "supervised"):
                path = folder / label / f"{arm}.pt"
                path.write_bytes(b"synthetic checkpoint bytes; never deserialized")
                artifacts[f"checkpoint/{label}/{arm}"] = path
                candidates.extend(
                    make_row(
                        f"{label}/final/{arm}/{index}", name, condition, arm, index
                    )
                    for index in range(2)
                )
            prior = [
                make_row(
                    f"{label}/final/prior/{draw}/{index}",
                    name,
                    condition,
                    "prior",
                    index,
                )
                for draw in range(2)
                for index in range(2)
            ]
            proposals.extend(prior)
            candidates.extend(prior[:2])
            selected, audit = select_paddle_candidates(prior, 1)
            candidates.extend(selected)
            audits.append({"condition": condition, **audit})
            costs["replicates"][label] = {
                "updates_per_arm": 2,
                "examples_per_update": 8,
            }
            costs["training_scorers"][f"{label}/training"] = {"sequences": 12}
            for arm in ("gfn", "supervised", "prior"):
                costs["generation"][f"{label}/training/{arm}"] = {"sequences": 4}
                count = 4 if arm == "prior" else 2
                costs["generation"][f"{label}/final/{arm}"] = {"sequences": count}
                costs["training_scorers"][f"{label}/final/{arm}"] = {"sequences": count}
        for label, value in (
            ("candidates", candidates),
            ("prior_proposals", proposals),
        ):
            save(label, f"{label}.jsonl", value, rows=True)
        for label, value in (
            ("selection", audits),
            ("training_tails", sorted(training_tails)),
            ("costs", costs),
        ):
            save(label, f"{label}.json", value)
        metadata = {
            "kind": "retention_repeat",
            "replicate": name,
            "study": config["study"],
            "conditions": config["conditions"],
            "replicates": [point["name"] for point in config["replicates"]],
            "final_step": config["steps"],
            "expected_per_prompt": 1,
            "reward_formulation": config["reward_formulation"],
            "evaluator_feedback_used": False,
        }
        freeze_repeat_inputs(folder, artifacts, metadata=metadata)
    return config


def reseal_worker(root, repeat="replicate-1"):
    """Simulate internally consistent, but scientifically mismatched worker data."""
    folder = root / "workers" / repeat
    path = folder / "repeat_manifest.json"
    manifest = json.loads(path.read_text())
    for entry in manifest["artifacts"].values():
        artifact = folder / entry["path"]
        entry["sha256"] = file_hash(artifact)
        entry["bytes"] = artifact.stat().st_size
    payload = {
        key: value for key, value in manifest.items() if key != "manifest_sha256"
    }
    manifest["manifest_sha256"] = _digest(payload)
    write_json(path, manifest)


class RetentionParallelDataTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.config = make_study(self.root)
        self.worker = self.root / "workers/replicate-1"

    def replace_plan(self, plan):
        """Seal a prospective scheduling plan without changing scientific inputs."""
        path = self.root / "parallel_plan.json"
        write_json(path, plan)
        freeze_path = self.root / "launch_freeze.json"
        freeze = json.loads(freeze_path.read_text())
        freeze["sha256"]["parallel_plan.json"] = file_hash(path)
        write_json(freeze_path, freeze)

    def queued_plan(self):
        plan = json.loads((self.root / "parallel_plan.json").read_text())
        plan.update(mode="queued_repeats", gpus=["0", "1"])
        for index, assignment in enumerate(plan["assignments"]):
            assignment["gpu"] = plan["gpus"][index % 2]
        return plan

    def test_two_gpu_queue_merges_all_three_repeats_without_changing_budgets(self):
        self.replace_plan(self.queued_plan())
        merge_repeats(self.root)
        manifest = verify_generation_freeze(self.root / "final_manifest.json")
        self.assertEqual(
            manifest["metadata"]["execution"], "queued_independent_repeats"
        )
        self.assertEqual(
            manifest["metadata"]["replicates"],
            [point["name"] for point in self.config["replicates"]],
        )
        costs = json.loads((self.root / "costs.json").read_text())
        self.assertEqual(costs["new_scored_sequences"], 120)
        self.assertEqual(costs["objective_updates"], 24)
        self.assertIn("worker/replicate-3/repeat_manifest", manifest["artifacts"])

    def test_two_gpu_queue_still_requires_third_repeat(self):
        self.replace_plan(self.queued_plan())
        (self.root / "workers/replicate-3/repeat_manifest.json").unlink()
        with self.assertRaises(FileNotFoundError):
            merge_repeats(self.root)
        self.assertFalse((self.root / "final_manifest.json").exists())

    def test_invalid_gpu_lists_modes_and_round_robin_assignments_are_rejected(self):
        variants = []
        for gpus in (["0"], ["0", "0"], ["0", "1", "2", "3"], ["0", "-1"]):
            variants.append({**self.queued_plan(), "gpus": gpus})
        variants.append({**self.queued_plan(), "mode": "one_repeat_per_gpu"})
        wrong_assignment = self.queued_plan()
        wrong_assignment["assignments"][2]["gpu"] = "1"
        variants.append(wrong_assignment)
        wrong_order = self.queued_plan()
        wrong_order["assignments"].reverse()
        variants.append(wrong_order)
        for plan in variants:
            with self.subTest(plan=plan):
                self.replace_plan(plan)
                with self.assertRaises(ValueError):
                    merge_repeats(self.root)
                self.assertFalse((self.root / "final_manifest.json").exists())

    def test_legacy_three_gpu_plan_remains_accepted(self):
        plan = json.loads((self.root / "parallel_plan.json").read_text())
        self.replace_plan({"assignments": plan["assignments"]})
        merge_repeats(self.root)
        manifest = verify_generation_freeze(self.root / "final_manifest.json")
        self.assertEqual(
            manifest["metadata"]["execution"], "one_independent_repeat_per_gpu"
        )

    def test_complete_merge_seals_all_inputs_union_and_exact_costs(self):
        result = merge_repeats(self.root)
        self.assertEqual(result, self.root)
        manifest = verify_generation_freeze(self.root / "final_manifest.json")
        rows = [
            json.loads(line)
            for line in (self.root / "candidates.jsonl").read_text().splitlines()
        ]
        self.assertEqual(len(rows), 48)
        self.assertEqual(
            [row["replicate"] for row in rows[::16]],
            ["replicate-1", "replicate-2", "replicate-3"],
        )
        self.assertEqual(
            set(json.loads((self.root / "training_tails.json").read_text())),
            {letter * 53 for letter in "ACDE"},
        )
        costs = json.loads((self.root / "costs.json").read_text())
        self.assertEqual(costs["reused_bank_rows"], 2)
        self.assertEqual(costs["new_scored_sequences"], 120)
        self.assertEqual(costs["objective_updates"], 24)
        self.assertEqual(costs["worker_fit_and_generation_seconds_sum"], 6)
        self.assertEqual(costs["generation_parallel_wall_seconds"], 4)
        self.assertIn("worker/replicate-3/repeat_manifest", manifest["artifacts"])
        self.assertTrue(
            manifest["artifacts"]["source/example.py"]["path"].startswith(
                "workers/replicate-1/"
            )
        )
        self.assertFalse((self.root / "retention/replicate-1/gfn.pt").exists())
        with self.assertRaises(FileExistsError):
            merge_repeats(self.root)

    def test_repeat_cannot_be_used_as_a_global_evaluation_manifest(self):
        path = self.worker / "repeat_manifest.json"
        verify_repeat_freeze(path)
        with self.assertRaises(ValueError):
            verify_generation_freeze(path)

    def test_missing_worker_and_tampered_artifacts_stop_before_global_freeze(self):
        (self.worker / "candidates.jsonl").write_text("changed\n")
        with self.assertRaises(ValueError):
            merge_repeats(self.root)
        (self.worker / "repeat_manifest.json").unlink()
        with self.assertRaises(FileNotFoundError):
            merge_repeats(self.root)
        self.assertFalse((self.root / "final_manifest.json").exists())

    def test_common_input_and_config_mismatches_are_rejected(self):
        for filename, replacement in (
            ("calibration.json", {"target": "changed"}),
            ("references.json", []),
            (
                "config.json",
                {
                    **self.config,
                    "replicates": [
                        {**self.config["replicates"][0], "training_seed": 999},
                        *self.config["replicates"][1:],
                    ],
                },
            ),
        ):
            with self.subTest(filename=filename):
                path = self.worker / filename
                original = path.read_text()
                write_json(path, replacement)
                reseal_worker(self.root)
                with self.assertRaises(ValueError):
                    merge_repeats(self.root)
                path.write_text(original)
                reseal_worker(self.root)

    def test_source_changes_are_rejected_even_when_worker_is_resealed(self):
        (self.worker / "source/example.py").write_text("# changed code\n")
        reseal_worker(self.root)
        with self.assertRaisesRegex(ValueError, "source snapshots"):
            merge_repeats(self.root)

    def test_worker_input_provenance_and_gpu_assignment_must_match(self):
        path = self.worker / "provenance.json"
        original = json.loads(path.read_text())
        variants = (
            {**original, "retention": {"target_sha256": "different"}},
            {**original, "cuda_visible_devices": "7"},
        )
        for variant in variants:
            with self.subTest(variant=variant):
                write_json(path, variant)
                reseal_worker(self.root)
                with self.assertRaises(ValueError):
                    merge_repeats(self.root)

    def test_scorer_counts_must_include_all_proposals(self):
        path = self.worker / "costs.json"
        costs = json.loads(path.read_text())
        costs["training_scorers"]["retention/replicate-1/final/prior"]["sequences"] = 2
        write_json(path, costs)
        reseal_worker(self.root)
        with self.assertRaisesRegex(ValueError, "training_scorers counts"):
            merge_repeats(self.root)

    def test_wrong_replicate_and_injected_withheld_score_are_rejected(self):
        path = self.worker / "candidates.jsonl"
        original = path.read_text()
        for change in ({"replicate": "replicate-2"}, {"adhunter_score": 99.0}):
            with self.subTest(change=change):
                rows = [json.loads(line) for line in original.splitlines()]
                rows[0].update(change)
                write_rows(path, rows)
                reseal_worker(self.root)
                with self.assertRaises(ValueError):
                    merge_repeats(self.root)

    def test_duplicate_assignments_and_parent_config_changes_are_rejected(self):
        plan_path = self.root / "parallel_plan.json"
        plan = json.loads(plan_path.read_text())
        plan["assignments"][1] = copy.deepcopy(plan["assignments"][0])
        write_json(plan_path, plan)
        freeze_path = self.root / "launch_freeze.json"
        freeze = json.loads(freeze_path.read_text())
        freeze["sha256"]["parallel_plan.json"] = file_hash(plan_path)
        write_json(freeze_path, freeze)
        with self.assertRaisesRegex(ValueError, "exactly once"):
            merge_repeats(self.root)
        write_json(self.root / "config.json", {**self.config, "steps": 3})
        with self.assertRaisesRegex(ValueError, "launch artifact changed"):
            merge_repeats(self.root)

    def test_incomplete_updates_and_missing_copy_reference_are_rejected(self):
        log = self.worker / "retention/replicate-1/training_log.jsonl"
        original = log.read_text()
        log.write_text(original.splitlines()[0] + "\n")
        reseal_worker(self.root)
        with self.assertRaisesRegex(ValueError, "every declared training update"):
            merge_repeats(self.root)
        log.write_text(original)
        write_json(self.worker / "training_tails.json", ["A" * 53])
        reseal_worker(self.root)
        with self.assertRaisesRegex(ValueError, "copy-reference union"):
            merge_repeats(self.root)

    def test_artifact_paths_cannot_escape_the_worker(self):
        path = self.worker / "repeat_manifest.json"
        manifest = json.loads(path.read_text())
        manifest["artifacts"]["calibration"]["path"] = "../../target.json"
        manifest["manifest_sha256"] = _digest(
            {key: value for key, value in manifest.items() if key != "manifest_sha256"}
        )
        write_json(path, manifest)
        with self.assertRaisesRegex(ValueError, "escapes"):
            verify_repeat_freeze(path)


if __name__ == "__main__":
    unittest.main()
