"""Synthetic final-freeze, selection-budget and paired-evaluation contracts."""

import copy
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from stability_gfn.activation.generation_evaluation import (
    ARMS,
    _cluster_sizes,
    evaluate_generation,
    freeze_generation_inputs,
    load_frozen_candidates,
    nearest_reference_identity,
    select_paddle_candidates,
    validate_generation_rows,
    verify_generation_freeze,
)


def candidate(identifier, arm="gfn", replicate="repeat-0", prompt=0, tail="A" * 53):
    return {
        "id": identifier,
        "arm": arm,
        "replicate": replicate,
        "prompt_id": f"prompt-{prompt}",
        "prompt_index": prompt,
        "sequence": ("P" if prompt == 0 else "Q") * 16 + tail,
        "tail": tail,
        "paddle_score": 2.0,
        "disorder_mean": 0.8,
        "disorder_fraction": 0.9,
        "disorder_pass": True,
        "log_factor": 0.0,
    }


def paired_rows():
    rows = []
    scores = {}
    arm_effect = {"gfn": 3, "supervised": 1, "prior": 0, "selected": 4}
    for seed in range(3):
        for arm in ARMS:
            for prompt in range(2):
                for index, residue in enumerate("AC"):
                    identifier = f"{seed}/{arm}/{prompt}/{index}"
                    rows.append(
                        candidate(
                            identifier, arm, f"repeat-{seed}", prompt, residue * 53
                        )
                    )
                    scores[identifier] = float(
                        seed + arm_effect[arm] + prompt * 10 + index
                    )
    return rows, scores


class GenerationFreezeTests(unittest.TestCase):
    def _artifacts(self, folder, rows):
        artifacts = {}
        for label in (
            "config",
            "prompts",
            "training_tails",
            "evaluator_manifest",
            "checkpoint/gfn",
            "source/generation",
        ):
            path = folder / label.replace("/", "_")
            path.write_text("source")
            artifacts[label] = path
        path = folder / "candidates.jsonl"
        path.write_text("".join(json.dumps(row) + "\n" for row in rows))
        artifacts["candidates"] = path
        return artifacts

    def test_final_manifest_is_exclusive_and_checks_every_input(self):
        rows, _ = paired_rows()
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            artifacts = self._artifacts(folder, rows)
            manifest = freeze_generation_inputs(
                folder, artifacts, metadata={"seed_count": 3}
            )
            self.assertEqual(manifest["schema_version"], 1)
            self.assertTrue(
                all(
                    not Path(entry["path"]).is_absolute()
                    for entry in manifest["artifacts"].values()
                )
            )
            loaded, verified = load_frozen_candidates(folder / "final_manifest.json")
            self.assertEqual(loaded, rows)
            self.assertEqual(verified, manifest)
            with self.assertRaises(FileExistsError):
                freeze_generation_inputs(folder, artifacts, metadata={})
            artifacts["source/generation"].write_text("sourcf")
            with self.assertRaisesRegex(ValueError, "hash changed"):
                verify_generation_freeze(folder / "final_manifest.json")

    def test_manifest_metadata_and_artifact_deletions_are_detected(self):
        rows, _ = paired_rows()
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            artifacts = self._artifacts(folder, rows)
            manifest = freeze_generation_inputs(
                folder, artifacts, metadata={"seed_count": 3}
            )
            path = folder / "final_manifest.json"
            manifest["metadata"]["seed_count"] = 1
            path.write_text(json.dumps(manifest))
            with self.assertRaisesRegex(ValueError, "contents changed"):
                verify_generation_freeze(path)
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            artifacts = self._artifacts(folder, rows)
            freeze_generation_inputs(folder, artifacts, metadata={})
            artifacts["checkpoint/gfn"].unlink()
            with self.assertRaisesRegex(ValueError, "missing or changed"):
                verify_generation_freeze(folder / "final_manifest.json")

    def test_required_inputs_and_unscored_candidates_are_enforced(self):
        rows, _ = paired_rows()
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            artifacts = self._artifacts(folder, rows)
            missing = {
                key: value
                for key, value in artifacts.items()
                if key != "training_tails"
            }
            with self.assertRaisesRegex(ValueError, "required frozen artifacts"):
                freeze_generation_inputs(folder, missing, metadata={})
            rows[0]["adhunter_score"] = 9
            artifacts["candidates"].write_text(
                "".join(json.dumps(row) + "\n" for row in rows)
            )
            with self.assertRaisesRegex(ValueError, "withheld ADhunter"):
                freeze_generation_inputs(folder, artifacts, metadata={})
            self.assertFalse((folder / "final_manifest.json").exists())


class SelectionTests(unittest.TestCase):
    def test_only_eligible_paddle_scores_select_with_explicit_shortfalls(self):
        proposals = [candidate("b"), candidate("a"), candidate("c", prompt=1)]
        proposals[0]["paddle_score"] = 2
        proposals[1]["paddle_score"] = 2
        proposals[1]["log_policy"] = -42
        proposals[2].update(paddle_score=999, disorder_pass=False)
        before = copy.deepcopy(proposals)
        selected, audit = select_paddle_candidates(proposals, per_prompt=1)
        self.assertEqual([row["source_proposal_id"] for row in selected], ["a"])
        self.assertEqual(selected[0]["id"], "selected:a")
        self.assertEqual(selected[0]["arm"], "selected")
        self.assertNotIn("log_policy", selected[0])
        self.assertEqual(selected[0]["source_proposal_log_policy"], -42)
        self.assertEqual(
            selected[0]["probability_semantics"],
            "proposal_path_probability_not_selected_distribution",
        )
        self.assertEqual(audit["shortfall"], 1)
        self.assertEqual(audit["proposals"], 3)
        self.assertEqual(audit["groups"][1]["emitted"], 0)
        self.assertEqual(proposals, before)

    def test_selection_rejects_withheld_scores_and_keeps_duplicate_costs(self):
        proposals = [candidate("a"), candidate("b")]
        selected, audit = select_paddle_candidates(proposals, per_prompt=2)
        self.assertEqual(len(selected), 2)
        self.assertEqual(audit["proposals"], 2)
        self.assertEqual(len({row["tail"] for row in selected}), 1)
        proposals[0]["adhunter_score"] = -1
        with self.assertRaisesRegex(ValueError, "withheld ADhunter"):
            select_paddle_candidates(proposals, per_prompt=2)


class GenerationMetricTests(unittest.TestCase):
    def test_independent_replicates_are_paired_without_sequence_bootstrap(self):
        rows, scores = paired_rows()
        result = evaluate_generation(
            rows, scores, ["A" * 53], expected_per_prompt=2, reference_tails=["C" * 53]
        )
        self.assertEqual(
            result["replicate_order"], ["repeat-0", "repeat-1", "repeat-2"]
        )
        effect = result["paired_differences"]["gfn_minus_supervised"][
            "mean_adhunter_score"
        ]
        self.assertEqual(effect["values"], [2, 2, 2])
        self.assertEqual(effect["sample_std"], 0)
        self.assertEqual(effect["available_replicates"], 3)
        self.assertNotIn("ci95", effect)
        self.assertIsNone(result["activity_success_cutoff"])
        point = result["replicates"]["repeat-0"]["gfn"]["per_prompt"]["prompt-0"]
        self.assertEqual(point["distinct_noncopy_tail_count"], 1)
        self.assertEqual(point["exact_training_copy_fraction_of_emitted"], 0.5)
        self.assertEqual(point["exact_reference_copy_fraction_of_emitted"], 0.5)

    def test_selection_deficits_keep_requested_denominators_and_missing_prompts(self):
        rows, scores = paired_rows()
        rows = [
            row
            for row in rows
            if row["arm"] != "selected"
            or (row["prompt_id"] == "prompt-0" and row["tail"] == "C" * 53)
        ]
        scores = {row["id"]: scores[row["id"]] for row in rows}
        result = evaluate_generation(rows, scores, ["A" * 53], expected_per_prompt=2)
        summary = result["replicates"]["repeat-0"]["selected"]["equal_prompt"]
        self.assertEqual(summary["requested"], 4)
        self.assertEqual(summary["emitted"], 1)
        self.assertEqual(summary["shortfall"], 3)
        self.assertEqual(summary["disorder_pass_fraction_of_requested"], 0.25)
        self.assertIsNone(summary["mean_adhunter_score"])
        self.assertIsNotNone(
            summary["conditional_mean_adhunter_score_available_prompts"]
        )
        effect = result["paired_differences"]["gfn_minus_selected"][
            "mean_adhunter_score"
        ]
        self.assertEqual(effect["values"], [None, None, None])
        self.assertIsNone(effect["mean"])

    def test_scores_are_joined_by_id_and_all_arms_and_replicates_are_required(self):
        rows, scores = paired_rows()
        for bad in (
            {**scores, "extra": 1},
            {key: value for key, value in scores.items() if key != rows[0]["id"]},
        ):
            with self.assertRaisesRegex(ValueError, "identities"):
                evaluate_generation(rows, bad, ["A" * 53], expected_per_prompt=2)
        with self.assertRaisesRegex(ValueError, "replicate"):
            evaluate_generation(
                rows[:16],
                {row["id"]: scores[row["id"]] for row in rows[:16]},
                ["A" * 53],
                expected_per_prompt=2,
            )
        incomplete = rows[1:]
        with self.assertRaisesRegex(ValueError, "same requested sample budget"):
            evaluate_generation(
                incomplete,
                {row["id"]: scores[row["id"]] for row in incomplete},
                ["A" * 53],
                expected_per_prompt=2,
            )

    def test_nonfinite_scores_and_inconsistent_prefixes_fail(self):
        rows, scores = paired_rows()
        scores[rows[0]["id"]] = np.nan
        with self.assertRaisesRegex(ValueError, "finite"):
            evaluate_generation(rows, scores, ["A" * 53], expected_per_prompt=2)
        rows[0]["sequence"] = "R" * 16 + rows[0]["tail"]
        with self.assertRaisesRegex(ValueError, "prefix changed"):
            validate_generation_rows(rows)

    def test_hamming_near_copy_boundary_and_transitive_cluster_definition(self):
        tails = ["A" * 53, "C" * 5 + "A" * 48, "C" * 6 + "A" * 47]
        identities = nearest_reference_identity(tails, ["A" * 53])
        self.assertEqual(identities[tails[1]], 48 / 53)
        self.assertEqual(identities[tails[2]], 47 / 53)
        chain = ["A" * 53, "A" * 53, "C" * 10 + "A" * 43, "C" * 20 + "A" * 33]
        self.assertEqual(_cluster_sizes(chain), [4])
        self.assertEqual(nearest_reference_identity(tails, []), dict.fromkeys(tails))

    def test_reference_similarity_crosses_both_memory_chunk_boundaries(self):
        rng = np.random.default_rng(91)
        alphabet = np.asarray(list("ACDEFGHIKLMNPQRSTVWY"))
        references = ["".join(row) for row in rng.choice(alphabet, size=(1030, 53))]
        tails = [
            sequence[:-1] + ("A" if sequence[-1] != "A" else "C")
            for sequence in references[-33:]
        ]
        actual = nearest_reference_identity(tails, references)
        expected = {
            tail: max(
                sum(left == right for left, right in zip(tail, reference))
                for reference in references
            )
            / 53
            for tail in tails
        }
        self.assertEqual(actual, expected)

    def test_pairwise_hamming_and_copy_metrics_keep_raw_multiplicity(self):
        rows = []
        for arm in ARMS:
            for index, tail in enumerate(["A" * 53, "A" * 53, "C" * 53]):
                rows.append(candidate(f"{arm}/{index}", arm, tail=tail))
        scores = {row["id"]: 1.0 for row in rows}
        result = evaluate_generation(
            rows, scores, ["A" * 53], expected_per_prompt=3, expected_replicates=1
        )
        point = result["replicates"]["repeat-0"]["gfn"]["per_prompt"]["prompt-0"]
        self.assertAlmostEqual(point["mean_pairwise_hamming_fraction"], 2 / 3)
        self.assertEqual(point["unique_tail_count"], 2)
        self.assertEqual(point["distinct_noncopy_tail_count"], 1)
        self.assertAlmostEqual(point["exact_training_copy_fraction_of_emitted"], 2 / 3)
        self.assertAlmostEqual(point["cluster_fraction_of_requested"], 2 / 3)


if __name__ == "__main__":
    unittest.main()
