"""Hand-calculated checks of scorer auditing without real model execution."""

import json
import unittest

import numpy as np

from stability_gfn.activation.metrics import composition_ridge_oof, evaluate_scores


def rows_for(activities, parents=None):
    if parents is None:
        parents = [str(index) for index in range(len(activities))]
    return [
        {
            "id": str(index),
            "sequence": "A" * 53,
            "parent_id": parent,
            "species": "plant" if index % 2 else "yeast",
            "activity": activity,
        }
        for index, (activity, parent) in enumerate(zip(activities, parents))
    ]


class ActivationMetricTests(unittest.TestCase):
    def test_tied_spearman_matches_hand_calculation(self):
        rows = rows_for([0, 1, 2])
        pooled = evaluate_scores(rows, [0, 1, 1], [0, 1, 2], 0)["strata"]["pooled"]
        self.assertAlmostEqual(pooled["paddle"]["spearman"], np.sqrt(3) / 2)

    def test_group_holdout_and_equal_parent_intercept(self):
        rows = rows_for([1, 1, 1, 1, 10, 10, 100], ["a"] * 4 + ["b"] * 2 + ["c"])
        predicted = composition_ridge_oof(rows, folds=3)
        # Identical features force the unpenalized training-group mean. All
        # copies of the held-out parent must receive the same honest prediction.
        np.testing.assert_allclose(predicted, [55, 55, 55, 55, 50.5, 50.5, 5.5])

    def test_cutoff_tie_is_not_resolved_using_labels_or_row_order(self):
        rows = rows_for([0, 2, 4, 10])
        result = evaluate_scores(rows, [0, 1, 2, 2], [0, 0, 0, 0], 0, top_fraction=0.25)
        pooled = result["strata"]["pooled"]
        self.assertAlmostEqual(pooled["paddle"]["selection_mean"], 7)
        self.assertAlmostEqual(pooled["composition"]["selection_mean"], 4)
        self.assertAlmostEqual(pooled["composition"]["selection_uplift"], 0)
        self.assertIsNone(pooled["composition"]["spearman"])
        reversed_result = evaluate_scores(
            rows[::-1], [2, 2, 1, 0], [0] * 4, 0, top_fraction=0.25
        )
        self.assertEqual(
            pooled["paddle"], reversed_result["strata"]["pooled"]["paddle"]
        )

    def test_balanced_population_and_hand_calculated_rank(self):
        rows = rows_for([0, 0, 0, 10], ["a", "a", "a", "b"])
        pooled = evaluate_scores(rows, [0, 0, 0, 1], [1, 1, 1, 0], 0, top_fraction=0.5)[
            "strata"
        ]["pooled"]
        self.assertEqual(pooled["measured_mean"], 2.5)
        self.assertEqual(pooled["equal_parent_measured_mean"], 5)
        self.assertEqual(pooled["paddle"]["selection_mean"], 5)
        self.assertEqual(pooled["paddle"]["equal_parent_selection_mean"], 10)
        self.assertEqual(pooled["paddle"]["spearman"], 1)
        self.assertEqual(pooled["composition"]["spearman"], -1)

    def test_paired_intervals_and_json_are_reproducible(self):
        rows = rows_for([0, 1, 2, 3, 4, 5])
        first = evaluate_scores(rows, list(range(6)), list(range(6)), 20)
        second = evaluate_scores(rows, list(range(6)), list(range(6)), 20)
        self.assertEqual(first, second)
        intervals = first["strata"]["pooled"]["parent_bootstrap"][
            "paddle_minus_composition"
        ]
        self.assertEqual(intervals["selection_mean"]["ci95"], [0, 0])
        json.dumps(first, allow_nan=False)

    def test_single_parent_and_constant_outcomes_have_no_spurious_confidence(self):
        rows = rows_for([2, 2], ["a", "a"])
        result = evaluate_scores(rows, [0, 1], [1, 0], 20)
        pooled = result["strata"]["pooled"]
        self.assertIsNone(pooled["paddle"]["spearman"])
        self.assertIsNone(
            pooled["parent_bootstrap"]["paddle"]["selection_mean"]["ci95"]
        )
        with self.assertRaises(ValueError):
            composition_ridge_oof(rows)

    def test_invalid_inputs_fail_instead_of_silent_metric_changes(self):
        rows = rows_for([0, 1])
        with self.assertRaises(ValueError):
            evaluate_scores(rows, [0, float("nan")], [0, 1])
        with self.assertRaises(ValueError):
            evaluate_scores(rows, [0], [0, 1])
        with self.assertRaises(ValueError):
            evaluate_scores(rows, [0, 1], [0, 1], top_fraction=0)
        with self.assertRaises(ValueError):
            composition_ridge_oof(rows, alpha=0)
        rows[0]["sequence"] = "X" * 53
        with self.assertRaises(ValueError):
            composition_ridge_oof(rows)


if __name__ == "__main__":
    unittest.main()
