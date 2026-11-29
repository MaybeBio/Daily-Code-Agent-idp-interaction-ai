"""Pure synthetic reward checks; no trained scorer or ProGen is executed."""

import dataclasses
import unittest

import numpy as np

from stability_gfn.activation.reward import (
    ActivationRewardConfig,
    activation_reward,
    calibrate_activation,
)


class ActivationRewardTests(unittest.TestCase):
    def test_train_pool_calibration_is_order_invariant_and_floored(self):
        expected = calibrate_activation([1.0, 2.0, 3.0, 4.0])
        self.assertEqual(expected, calibrate_activation([4.0, 1.0, 3.0, 2.0]))
        self.assertEqual(expected["center"], 2.5)
        self.assertEqual(expected["scale"], 1.5)
        concentrated = calibrate_activation([7.0, 7.0, 7.0, 7.0])
        self.assertEqual(concentrated["raw_iqr"], 0)
        self.assertEqual(concentrated["scale"], 1)
        for values in ([1], [[1, 2]], [np.nan, 1], [np.inf, 1]):
            with self.subTest(values=values), self.assertRaises(ValueError):
                calibrate_activation(values)

    def test_activation_monotonicity_bounded_factor_and_median_value(self):
        scores = [-1e30, -1, 0, 1, 1e30]
        result = activation_reward(
            ["A" * 53] * 5, scores, np.ones((5, 53)), {"center": 0, "scale": 1}
        )
        np.testing.assert_array_less(0, np.diff(result["log_factor"]))
        self.assertEqual(result["log_factor"][2], -2)
        self.assertEqual(result["log_factor"][0], -4)
        self.assertEqual(result["log_factor"][-1], 0)
        self.assertTrue(np.all(np.exp(result["log_factor"]) > 0))
        self.assertTrue(np.all(result["log_factor"] <= 0))

    def test_historical_disorder_fraction_boundary_and_exact_penalty(self):
        disorder = np.zeros((3, 53))
        disorder[0, :43] = 0.6
        disorder[1, :42] = 0.6
        disorder[2] = 0.5
        result = activation_reward(
            ["A" * 53] * 3, [0, 0, 0], disorder, {"center": 0, "scale": 1}
        )
        np.testing.assert_array_equal(result["disorder_pass"], [True, False, False])
        np.testing.assert_allclose(result["disorder_fraction"], [43 / 53, 42 / 53, 0])
        # Forty-three residues above cutoff suffice despite mean score below .5.
        self.assertLess(result["disorder_mean"][0], 0.5)
        expected = -2 - 2.5 * max(0.8 - 42 / 53, 0) / 0.2
        self.assertAlmostEqual(result["log_factor"][1], expected)
        self.assertEqual(result["log_factor"][2], -12)

    def test_no_extra_reward_inside_disorder_eligible_region(self):
        disorder = np.ones((2, 53))
        disorder[0, 43:] = 0
        result = activation_reward(
            ["A" * 53] * 2, [1, 1], disorder, {"center": 0, "scale": 1}
        )
        self.assertEqual(result["log_factor"][0], result["log_factor"][1])
        zero_beta = dataclasses.replace(ActivationRewardConfig(), beta=0)
        zero_result = activation_reward(
            ["A" * 53] * 2,
            [-100, 100],
            disorder,
            {"center": 0, "scale": 1},
            zero_beta,
        )
        np.testing.assert_array_equal(zero_result["log_factor"], [0, 0])

    def test_shapes_invalid_values_and_native_tail_contract(self):
        arguments = dict(
            tails=["A" * 53],
            paddle_scores=[0],
            disorder_scores=np.ones((1, 53)),
            calibration={"center": 0, "scale": 1},
        )
        changes = [
            {"tails": ["A" * 52]},
            {"tails": ["X" * 53]},
            {"paddle_scores": [np.nan]},
            {"paddle_scores": [[0]]},
            {"disorder_scores": np.ones((1, 54))},
            {"disorder_scores": np.full((1, 53), 1.01)},
            {"calibration": {"center": 0, "scale": 0}},
        ]
        for change in changes:
            with self.subTest(change=change), self.assertRaises(ValueError):
                activation_reward(**{**arguments, **change})
        for change in (
            {"tail_length": 64},
            {"beta": -1},
            {"disorder_deficit_scale": 0},
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                ActivationRewardConfig(**change)


if __name__ == "__main__":
    unittest.main()
