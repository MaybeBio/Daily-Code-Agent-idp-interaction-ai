"""Check the pocket encoder interface with the protein from 1AS3."""

from dataclasses import replace
import unittest
from unittest.mock import Mock

import numpy as np

from pocket_sample.demo import detect, protein
from pocket_sample.inference import Frame, PocketOnly


class PocketOnlyTests(unittest.TestCase):
    def setUp(self):
        xyz, residues = protein()
        self.frame = Frame("1AS3", xyz, tuple(residues))
        self.pocket, = detect()
        self.inputs = [(self.frame, self.pocket)]

    def test_encoder_receives_all_atoms_of_selected_residues(self):
        encoder = Mock(return_value=np.ones((1, 4)))
        result, = PocketOnly(encoder).forward_p_only(self.inputs)
        self.assertEqual(result.pocket, self.pocket)
        self.assertEqual(result.vector.shape, (4,))
        encoder.assert_called_once()
        coords, = encoder.call_args.args[0]
        self.assertEqual(coords.shape, (189, 3))
        expected = [x for rid in self.pocket.residue_ids
                    for x, r in zip(self.frame.xyz, self.frame.residue_ids) if r == rid]
        np.testing.assert_array_equal(coords, expected)

    def test_batch_order(self):
        other = replace(self.frame, name="second")
        pocket = replace(self.pocket, frame=other.name)
        model = PocketOnly(Mock(return_value=np.array([[1], [2]])))
        results = model.forward_p_only(self.inputs + [(other, pocket)])
        self.assertEqual([v.pocket.frame for v in results], ["1AS3", "second"])
        self.assertEqual([v.vector.item() for v in results], [1, 2])
        self.assertEqual(model.forward_p_only([]), [])

    def test_misaligned_input(self):
        with self.assertRaisesRegex(ValueError, "different frames"):
            self.frame.select(replace(self.pocket, frame="other"))
        with self.assertRaisesRegex(ValueError, "missing"):
            self.frame.select(replace(self.pocket, residue_ids=("30B",)))
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            PocketOnly(Mock()).forward_p_only(self.inputs * 2)

    def test_encoder_contract(self):
        for output in (np.ones((2, 4)), np.ones(3), np.ones((1, 0)), np.full((1, 4), np.nan)):
            with self.subTest(shape=output.shape), self.assertRaises(ValueError):
                PocketOnly(Mock(return_value=output)).forward_p_only(self.inputs)
