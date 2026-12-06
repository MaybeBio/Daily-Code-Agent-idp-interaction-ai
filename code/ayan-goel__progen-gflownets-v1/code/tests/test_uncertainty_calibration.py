"""Exact and small synthetic controls for reward-mass confidence bounds."""

import copy
import math
import unittest
from dataclasses import asdict

import numpy as np

from stability_gfn.activation.constrained_reward import ConstrainedRewardConfig
from stability_gfn.activation.uncertainty_calibration import (
    calibrate_target,
    mean_bounds,
    prepare_design,
    validate_settings,
    validate_target,
)


def fixture(count=512):
    """An explicit two-score prior; all sequences pass the synthetic predictor."""
    reward = ConstrainedRewardConfig(minimum_activation_gain=0.01, minimum_ess=4)
    settings = {
        "beta_grid": [0.0, 0.5, 1.0],
        "calibration_error_probability": 0.025,
        "validation_error_probability": 0.025,
    }
    original = {
        "settings": asdict(reward),
        "center": 0.0,
        "scale": 1.0,
        "per_prompt": {"0": {}},
    }
    rows = [
        {
            "id": f"calibration-{index}",
            "arm": "prior",
            "prompt_index": 0,
            "prompt_id": "synthetic",
            "split": "train",
            "paddle_score": float(index % 2),
            "log_prior": -10.0,
            "log_policy": -10.0,
            "disorder_scores": [1.0] * 53,
            "disorder_pass": True,
        }
        for index in range(count)
    ]
    return rows, prepare_design(original, rows, settings), settings


class UncertaintyCalibrationTests(unittest.TestCase):
    def test_bound_formula_and_unobserved_failures(self):
        values = np.array([0.0, 0.0, 0.5, 1.0] * 32)
        delta = 0.01
        result = mean_bounds(values, delta)
        radius = math.sqrt(
            2 * np.var(values, ddof=1) * math.log(2 / delta) / len(values)
        )
        radius += 7 * math.log(2 / delta) / (3 * (len(values) - 1))
        self.assertAlmostEqual(result["radius"], radius)
        self.assertEqual(result["mean"], values.mean())
        unseen = mean_bounds(np.zeros(512), delta)
        self.assertGreater(unseen["upper"], 0)
        self.assertEqual(unseen["lower"], 0)

    def test_conservative_penalty_accounts_for_zero_observed_failures(self):
        rows, design, settings = fixture(256)
        target = calibrate_target(rows, design, settings)
        self.assertTrue(target["screen_passed"], target["reasons"])
        point = target["per_prompt"]["0"]["selected"]
        self.assertEqual(point["beta"], 1.0)
        self.assertGreater(point["penalty"], 0)
        self.assertGreaterEqual(point["quality_lower_bound"], 0.95 - 1e-12)
        self.assertEqual(target["confidence"]["directions"], 6)
        # Independent two-state calculation of empirical target concentration.
        weights = np.array([math.exp(-1), 1.0])
        weights /= weights.sum()
        expected_kl = float(np.sum(weights * np.log(2 * weights)))
        expected_ess = len(rows) / (2 * float(weights @ weights))
        self.assertAlmostEqual(point["metrics"]["kl"], expected_kl)
        self.assertAlmostEqual(point["metrics"]["ess"], expected_ess)
        self.assertAlmostEqual(
            point["metrics"]["clipped_utility_gain"], weights[1] - 0.5
        )

    def test_stricter_confidence_increases_penalty_at_a_fixed_beta(self):
        rows, design, settings = fixture(512)
        target = calibrate_target(rows, design, settings)
        strict_settings = copy.deepcopy(settings)
        strict_settings["calibration_error_probability"] = 0.0001
        strict_design = copy.deepcopy(design)
        strict_design["calibration_settings"] = strict_settings
        strict = calibrate_target(rows, strict_design, strict_settings)
        first = target["per_prompt"]["0"]["candidates"][-1]
        second = strict["per_prompt"]["0"]["candidates"][-1]
        self.assertGreater(second["penalty"], first["penalty"])

    def test_no_supported_mass_or_gain_fails_without_relaxation(self):
        for failure in ("no_passing_mass", "no_gain"):
            rows, design, settings = fixture()
            for row in rows:
                if failure == "no_passing_mass":
                    row["disorder_scores"] = [0.0] * 53
                    row["disorder_pass"] = False
                else:
                    row["paddle_score"] = 0.0
            target = calibrate_target(rows, design, settings)
            self.assertFalse(target["screen_passed"])
            self.assertIsNone(target["per_prompt"]["0"]["selected"])
            with self.assertRaises(ValueError):
                validate_target(rows, target, settings)

    def test_validation_is_frozen_and_can_reject_or_remain_inconclusive(self):
        rows, design, settings = fixture()
        target = calibrate_target(rows, design, settings)
        before = copy.deepcopy(target)
        valid = copy.deepcopy(rows)
        for row in valid:
            row["id"] = row["id"].replace("calibration", "validation")
        report = validate_target(valid, target, settings)
        self.assertEqual(report["status"], "passed")
        self.assertEqual(report["confidence"]["directions"], 4)
        self.assertFalse(report["automatic_training_approval"])
        for row in valid:
            row["disorder_scores"] = [0.0] * 53
            row["disorder_pass"] = False
        failed = validate_target(valid, target, settings)
        self.assertEqual(failed["status"], "failed")
        self.assertEqual(failed["per_prompt"]["0"]["quality_status"], "violated")
        self.assertEqual(target, before)
        # A tiny validation pool must not be called a pass just because every
        # observed sequence passes; restore sufficient empirical ESS for this fixture.
        tiny = copy.deepcopy(rows[:8])
        uncertain = validate_target(tiny, target, settings)
        self.assertEqual(uncertain["per_prompt"]["0"]["quality_status"], "inconclusive")
        self.assertFalse(uncertain["screen_passed"])

    def test_exact_binomial_mass_bound_coverage_for_fixed_grid(self):
        # Exhaust all possible passing counts. This is an exact probability
        # calculation for a known two-outcome prior, not a Monte Carlo test.
        count = 128
        prior_pass = 0.7
        betas = [0.0, 0.5, 1.0]
        family_error = 0.025
        direction_error = family_error / (2 * len(betas))
        violation_probability = 0.0
        for passing in range(count + 1):
            eligible = np.arange(count) < passing
            violates = False
            for beta in betas:
                # Passing outcome has score zero; failure outcome has score one.
                activity = np.where(eligible, math.exp(-beta), 1.0)
                good = mean_bounds(activity * eligible, direction_error)
                bad = mean_bounds(activity * (~eligible), direction_error)
                if good["lower"] <= 0:
                    continue
                penalty = max(0.0, math.log(19 * bad["upper"] / good["lower"]))
                true_good = prior_pass * math.exp(-beta)
                true_bad = (1 - prior_pass) * math.exp(-penalty)
                violates |= true_good / (true_good + true_bad) < 0.95 - 1e-12
            if violates:
                violation_probability += (
                    math.comb(count, passing)
                    * prior_pass**passing
                    * (1 - prior_pass) ** (count - passing)
                )
        self.assertLessEqual(violation_probability, family_error)

    def test_malformed_or_leaked_inputs_and_settings_are_rejected(self):
        rows, design, settings = fixture()
        for change in (
            {"adhunter_score": 1.0},
            {"log_policy": -9.0},
            {"arm": "selected"},
            {"paddle_score": float("nan")},
            {"disorder_scores": [1.0]},
            {"prompt_id": "other"},
        ):
            changed = copy.deepcopy(rows)
            changed[0].update(change)
            with self.subTest(change=change), self.assertRaises(ValueError):
                calibrate_target(changed, design, settings)
        with self.assertRaises(ValueError):
            calibrate_target(rows + [rows[0]], design, settings)
        with self.assertRaises(ValueError):
            calibrate_target(rows[:1], design, settings)
        for grid in ([0.0, 0.0], [0.0, float("nan")], [1.0, 2.0]):
            changed = {**settings, "beta_grid": grid}
            with self.assertRaises(ValueError):
                validate_settings(changed)


if __name__ == "__main__":
    unittest.main()
