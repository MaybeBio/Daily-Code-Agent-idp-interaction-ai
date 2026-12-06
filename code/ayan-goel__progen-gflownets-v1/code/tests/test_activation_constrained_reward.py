"""Synthetic checks of fixed target calibration, constraints and scorer isolation."""

import copy
import dataclasses
import json
import unittest

import numpy as np

from stability_gfn.activation.constrained_reward import (
    ConstrainedRewardConfig,
    calibrate_constrained_activation,
    constrained_activation_reward,
)


class ConstrainedActivationRewardTests(unittest.TestCase):
    def setUp(self):
        self.settings = dataclasses.replace(
            ConstrainedRewardConfig(),
            minimum_ess=4,
            minimum_activation_gain=0.05,
            target_disorder_pass=0.8,
            max_kl=0.8,
        )
        self.scores = np.tile(np.linspace(-1, 3, 16), 2)
        self.disorder = np.ones((32, 53))
        self.disorder[16:] = 0
        self.indices = np.zeros(32, dtype=int)

    def calibrate(self, **changes):
        return calibrate_constrained_activation(
            **{
                "paddle_scores": self.scores,
                "disorder_scores": self.disorder,
                "prompt_indices": self.indices,
                "settings": self.settings,
                **changes,
            }
        )

    def reward(self, calibration, **changes):
        return constrained_activation_reward(
            **{
                "tails": ["A" * 53] * 32,
                "paddle_scores": self.scores,
                "disorder_scores": self.disorder,
                "prompt_indices": self.indices,
                "calibration": calibration,
                "settings": self.settings,
                **changes,
            }
        )

    def test_frozen_reward_recovers_calibrated_quality_kl_ess_and_gain(self):
        calibration = self.calibrate()
        self.assertTrue(calibration["screen_passed"], calibration["reasons"])
        record = calibration["per_prompt"]["0"]
        result = self.reward(calibration)
        factors = result["log_factor"]
        weights = np.exp(factors - np.logaddexp.reduce(factors))
        kl = np.sum(weights * np.log(len(weights) * weights))
        ess = 1 / np.sum(weights**2)
        self.assertAlmostEqual(weights @ result["disorder_pass"], 0.8)
        self.assertAlmostEqual(kl, record["kl"])
        self.assertAlmostEqual(ess, record["ess"])
        self.assertLessEqual(kl, self.settings.max_kl + 1e-12)
        self.assertGreaterEqual(ess, 4 - 1e-12)
        self.assertGreater(record["activation_gain"], 0.05)
        # At least one concentration constraint is binding, not an arbitrary beta.
        self.assertTrue(abs(kl - 0.8) < 1e-10 or abs(ess - 4) < 1e-10)
        self.assertTrue(np.isfinite(factors).all())
        self.assertTrue((factors <= 0).all())
        self.assertTrue((np.exp(factors) > 0).all())
        self.assertEqual(
            calibration, json.loads(json.dumps(calibration, allow_nan=False))
        )

    def test_calibration_is_exactly_order_invariant_across_prompts(self):
        indices = np.tile([1, 0], 16)
        expected = self.calibrate(prompt_indices=indices)
        order = np.random.default_rng(5).permutation(32)
        actual = self.calibrate(
            paddle_scores=self.scores[order],
            disorder_scores=self.disorder[order],
            prompt_indices=indices[order],
        )
        self.assertEqual(expected, actual)

    def test_ess_constraint_can_bind_before_kl(self):
        settings = dataclasses.replace(self.settings, minimum_ess=20, max_kl=3)
        calibration = self.calibrate(settings=settings)
        self.assertTrue(calibration["screen_passed"], calibration["reasons"])
        record = calibration["per_prompt"]["0"]
        self.assertAlmostEqual(record["ess"], 20)
        self.assertLess(record["kl"], 3)

    def test_all_good_needs_no_failure_penalty(self):
        calibration = self.calibrate(disorder_scores=np.ones((32, 53)))
        self.assertTrue(calibration["screen_passed"])
        self.assertEqual(calibration["per_prompt"]["0"]["penalty"], 0)
        self.assertAlmostEqual(calibration["per_prompt"]["0"]["quality"], 1)

    def test_quality_only_infeasibility_and_low_gain_fail_closed(self):
        cases = [
            {"disorder_scores": np.zeros((32, 53))},
            {"settings": dataclasses.replace(self.settings, max_kl=0.001)},
            {"settings": dataclasses.replace(self.settings, minimum_ess=32)},
            {"paddle_scores": np.ones(32)},
        ]
        for change in cases:
            with self.subTest(change=change):
                calibration = self.calibrate(**change)
                self.assertFalse(calibration["screen_passed"])
                self.assertTrue(calibration["reasons"])
                with self.assertRaisesRegex(ValueError, "successful frozen"):
                    self.reward(calibration)

    def test_failure_penalty_is_binary_and_preserves_residue_boundary(self):
        calibration = self.calibrate()
        disorder = np.ones((32, 53))
        disorder[1, 42:] = 0
        disorder[2] = 0.5  # Exactly cutoff is not disordered.
        disorder[0, 43:] = 0
        result = self.reward(
            calibration, paddle_scores=np.ones(32), disorder_scores=disorder
        )
        np.testing.assert_array_equal(result["disorder_pass"][:3], [True, False, False])
        np.testing.assert_array_equal(result["violations"][:3], [0, 1, 1])
        self.assertEqual(result["log_factor"][1], result["log_factor"][2])
        self.assertAlmostEqual(
            result["log_factor"][0] - result["log_factor"][1],
            calibration["per_prompt"]["0"]["penalty"],
        )

    def test_linear_inside_supported_range_and_clipped_outside(self):
        calibration = self.calibrate()
        scores = np.linspace(-0.5, 2.5, 32)
        result = self.reward(
            calibration, paddle_scores=scores, disorder_scores=np.ones((32, 53))
        )
        differences = np.diff(result["log_factor"])
        self.assertGreater(differences[0], 0)
        np.testing.assert_allclose(differences, differences[0], atol=1e-12)
        scores[:2], scores[-2:] = [-100, -90], [90, 100]
        clipped = self.reward(
            calibration, paddle_scores=scores, disorder_scores=np.ones((32, 53))
        )
        self.assertEqual(clipped["log_factor"][0], clipped["log_factor"][1])
        self.assertEqual(clipped["log_factor"][-2], clipped["log_factor"][-1])
        self.assertEqual(clipped["log_factor"][-1], 0)

    def test_frozen_calibration_rejects_changed_settings_unknown_prompt_and_damage(
        self,
    ):
        calibration = self.calibrate()
        with self.assertRaises(ValueError):
            self.reward(calibration, prompt_indices=np.ones(32, dtype=int))
        with self.assertRaises(ValueError):
            self.reward(
                calibration,
                settings=dataclasses.replace(self.settings, target_disorder_pass=0.9),
            )
        for path, value in [
            (("scale",), 0),
            (("clip_upper",), np.inf),
            (("per_prompt", "0", "beta"), -1),
            (("per_prompt", "0", "penalty"), np.nan),
        ]:
            modified = copy.deepcopy(calibration)
            target = modified
            for key in path[:-1]:
                target = target[key]
            target[path[-1]] = value
            with self.subTest(path=path), self.assertRaises(ValueError):
                self.reward(modified)

    def test_invalid_shapes_scores_indices_and_configuration(self):
        changes = [
            {"paddle_scores": np.full(32, np.nan)},
            {"disorder_scores": np.ones((32, 52))},
            {"disorder_scores": np.full((32, 53), 1.1)},
            {"prompt_indices": np.zeros(32, dtype=float)},
            {"prompt_indices": np.full(32, -1)},
        ]
        for change in changes:
            with self.subTest(change=change), self.assertRaises(ValueError):
                self.calibrate(**change)
        for change in [
            {"tail_length": 54},
            {"target_disorder_pass": 1},
            {"minimum_ess": 0},
            {"max_kl": np.inf},
            {"beta_ceiling": -1},
            {"lower_quantile": 0.99, "upper_quantile": 0.01},
            {"minimum_ess_fraction": 1.1},
            {"minimum_activation_gain": -1},
        ]:
            with self.subTest(change=change), self.assertRaises(ValueError):
                ConstrainedRewardConfig(**change)
        # No alternate evaluator input or unknown configuration knobs are accepted.
        with self.assertRaises(TypeError):
            ConstrainedRewardConfig(adhunter_weight=1)


if __name__ == "__main__":
    unittest.main()
