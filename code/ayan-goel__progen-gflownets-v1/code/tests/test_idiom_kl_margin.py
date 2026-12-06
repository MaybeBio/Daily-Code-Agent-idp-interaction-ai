"""Check calibration margin selection independently of the one-nat validation rule."""

import unittest

from stability_gfn.activation.idiom_kl_margin import select_with_margin


class MarginTests(unittest.TestCase):
    def test_selection_preserves_other_screens_and_validation_budget(self):
        candidates = [
            {"beta": beta, "metrics": {"kl": kl}, "screen_passed": ok, "reasons": []}
            for beta, kl, ok in [
                (0.1, 0.5, True),
                (0.2, 0.8, True),
                (0.3, 0.81, True),
                (0.4, 0.79, False),
            ]
        ]
        original = {
            "design": {"reward_settings": {"max_kl": 1.0}},
            "per_prompt": {
                "0": {"prompt_id": "A", "candidates": candidates},
                "1": {"prompt_id": "B", "candidates": candidates[2:]},
            },
        }
        target = select_with_margin(original)
        self.assertEqual(target["per_prompt"]["0"]["selected"]["beta"], 0.2)
        self.assertIsNone(target["per_prompt"]["1"]["selected"])
        self.assertFalse(target["screen_passed"])
        self.assertEqual(target["design"]["reward_settings"]["max_kl"], 1.0)
        self.assertTrue(candidates[2]["screen_passed"])
