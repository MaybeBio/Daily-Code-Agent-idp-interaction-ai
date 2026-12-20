"""Regression checks for the 1AS3 processing and the independent GDP overlay."""

import unittest
from unittest.mock import patch

import numpy as np

from pocket_sample import demo
from pocket_sample.mapping import pockets_for_frame


class GraspExampleTests(unittest.TestCase):
    def test_saved_pocket(self):
        # Residues from the original run, before comparison with the ligand.
        expected = {42, 43, 44, 45, 46, 47, 48, 150, 151, 175, 176, 177, 178,
                    179, 181, 200, 202, 203, 204, 269, 270, 272, 273, 325, 326, 327}
        with patch.object(demo, "gdp_contacts", side_effect=AssertionError):
            pocket, = demo.detect()
        self.assertEqual(set(pocket.residue_ids), {f"{i}A" for i in expected})
        self.assertEqual(len(pocket.score_rows), 92)
        self.assertAlmostEqual(pocket.mean_probability, 0.815502, places=5)

    def test_atom_order_invariance(self):
        xyz, residues = demo.protein()
        self.assertEqual(len(xyz), 2640)
        with np.load(demo.DATA / "1as3_grasp.npz", allow_pickle=False) as scores:
            self.assertEqual(scores["probs"].shape, (1398, 2))
            self.assertEqual(scores["surf_mask"].sum(), 1398)
            reversed_pdb = pockets_for_frame(
                "1AS3", **scores, pdb_coords=xyz[::-1], residue_ids=residues[::-1],
                tolerance=0.01,
            )
        self.assertEqual(reversed_pdb, demo.detect())

    def test_contact_sets_differ_even_though_counts_agree(self):
        pocket, = demo.detect()
        predicted = set(pocket.residue_ids)
        contacts = demo.gdp_contacts()
        self.assertEqual(len(predicted & contacts), 23)
        self.assertEqual(predicted - contacts, {"202A", "203A", "204A"})
        self.assertEqual(contacts - predicted, {"41A", "271A", "324A"})
