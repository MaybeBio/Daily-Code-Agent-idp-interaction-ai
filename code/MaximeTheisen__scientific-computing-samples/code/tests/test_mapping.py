import unittest

import numpy as np

from pocket_sample.mapping import pockets_for_frame


def example(*, reordered=True):
    # Original PDB order. Residue numbers repeat across the two chains.
    pdb = np.array([
        [0, 0, 0], [1, 0, 0], [2, 0, 0],
        [9, 0, 0], [10, 0, 0], [30, 0, 0], [40, 0, 0],
    ])
    residues = ["7A", "7A", "8A", "7B", "8B", "9B", "10B"]
    if reordered:
        mol2 = pdb[[6, 3, 1, 5, 0, 4, 2]]
        atom_indices = [1, 2, 0, 3, 5, 4, 6]
    else:
        mol2 = pdb
        atom_indices = [3, 1, 6, 5, 4, 0, 2]

    # Both exports select PDB rows 3, 1, 5, 4, 0, 2 in that order.
    return pockets_for_frame(
        frame="frame-07",
        probs=[0.9, 0.6, 0.9, 0.7, 0.8, 0.7],
        atom_indices=atom_indices,
        surf_mask=[True, True, False, True, True, True, True],
        mol2_coords=mol2,
        pdb_coords=pdb,
        residue_ids=residues,
        eps=1.1,
        min_samples=2,
    )


class MappingTests(unittest.TestCase):
    def setUp(self):
        self.inputs = dict(
            frame="f", probs=[[0.1, 0.9], [0.7, 0.3], [0.2, 0.8]],
            atom_indices=[0, 1, 2], surf_mask=[2, 0, 1],
            mol2_coords=[[0, 0, 0], [10, 0, 0], [11, 0, 0]],
            pdb_coords=[[0, 0, 0], [10, 0, 0], [11, 0, 0]],
            residue_ids=["1A", "2A", "2B"], min_samples=2,
        )

    def run_frame(self, **kwargs):
        return pockets_for_frame(**(self.inputs | kwargs))

    def test_reordered_atoms_and_noise(self):
        a, b = example()
        self.assertEqual([a, b], example(reordered=False))
        self.assertEqual(a.residue_ids, ("7A", "8A"))
        self.assertEqual(b.residue_ids, ("7B", "8B"))
        self.assertEqual(a.score_rows, (1, 4, 5))
        self.assertEqual(b.score_rows, (0, 3))
        self.assertAlmostEqual(a.mean_probability, 0.7)
        self.assertAlmostEqual(b.mean_probability, 0.8)

    def test_original_score_rows_survive_thresholding(self):
        p, = self.run_frame(probs=[0.1, 0.8, 0.9], surf_mask=[0, 2, 1])
        self.assertEqual(p.score_rows, (1, 2))
        self.assertEqual(p.residue_ids, ("2A", "2B"))

    def test_pdb_order_does_not_determine_residue_assignment(self):
        original = self.run_frame()
        order = [2, 0, 1]
        self.assertEqual(original, self.run_frame(
            pdb_coords=[self.inputs["pdb_coords"][i] for i in order],
            residue_ids=[self.inputs["residue_ids"][i] for i in order],
        ))

    def test_integer_selection_and_positive_column(self):
        p, = self.run_frame()
        self.assertEqual(p.residue_ids, ("2A", "2B"))
        self.assertEqual(p.score_rows, (0, 2))
        self.assertAlmostEqual(p.mean_probability, 0.85)

    def test_threshold_is_strict(self):
        self.assertEqual(self.run_frame(probs=[0.9, 0.3, 0.3]), [])

    def test_empty_surface(self):
        self.assertEqual(self.run_frame(probs=[], surf_mask=[False] * 3), [])

    def test_single_atom(self):
        p, = self.run_frame(probs=[1], surf_mask=[0], min_samples=1,
                            pdb_coords=[[0, 0, 0]], residue_ids=["8A"])
        self.assertEqual(p.residue_ids, ("8A",))

    def test_invalid_alignment(self):
        for change in (
            dict(probs=[1, 1]), dict(surf_mask=[True]), dict(surf_mask=[0, -1, 1]),
            dict(atom_indices=[1, 0, 3]), dict(probs=[1, np.nan, 1]),
            dict(probs=[1, 1.1, 1]), dict(residue_ids=["1", "2A", "2B"]),
            dict(pdb_coords=[[0, 0, 0], [10, 0, 0], [np.inf, 0, 0]]),
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                self.run_frame(**change)

    def test_unreliable_matches(self):
        for point, reason in [([4, 0, 0], "within tolerance"),
                              ([10.5, 0, 0], "Ambiguous"),
                              ([11.1, 0, 0], "same frame atom")]:
            with self.subTest(point=point), self.assertRaisesRegex(ValueError, reason):
                self.run_frame(mol2_coords=[point, [10, 0, 0], [11, 0, 0]])
