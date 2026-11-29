"""Synthetic table checks for activation provenance and external-audit filtering."""

import math
import tempfile
import unittest
from pathlib import Path

from openpyxl import Workbook

from stability_gfn.activation.data import (
    load_sanborn_references,
    normalize_parent_id,
    prepare_data,
)


class ActivationDataTests(unittest.TestCase):
    def _write_table(self, directory, entries):
        path = Path(directory) / "source.xlsx"
        workbook = Workbook()
        sheet = workbook.active
        sheet.title = "SI Table3"
        sheet.append(["Table 4 title"])
        sheet.append([])
        sheet.append(
            [
                "Unique_tile_ID",
                "Locus",
                "Tile_position_in_parent_protein",
                "protein",
                "Activity_1mil_GFP_sort",
                "log2_activity",
                "Z-score_PADDLE",
            ]
        )
        for entry in entries:
            sheet.append(entry)
        workbook.save(path)
        return path

    def test_native_sequences_and_measured_not_predicted_label(self):
        with tempfile.TemporaryDirectory() as directory:
            path = self._write_table(
                directory,
                [
                    ["tile1", "AT1G01040.2", 10, "A" * 53, 8, 3, 99],
                    ["tile2", "YGL245W", 20, "C" * 53, 4, 2, -99],
                    ["bad_length", "YGL245W", 20, "C" * 52, 4, 2, 8],
                    ["bad_label", "YGL245W", 20, "D" * 53, None, None, 8],
                    ["control", "VP16", 20, "E" * 53, 4, 2, 8],
                ],
            )
            rows, audit = prepare_data(path)
            self.assertEqual(len(rows), 2)
            self.assertEqual(rows[0]["activity"], 3)
            self.assertEqual(rows[0]["published_paddle_z_score"], 99)
            self.assertEqual(rows[0]["source_row_id"], 4)
            self.assertEqual(rows[0]["parent_id"], "AT1G01040")
            self.assertEqual(audit["source_rows"], 5)
            self.assertEqual(
                audit["exclusion_counts"],
                {
                    "invalid_sequence": 1,
                    "invalid_measurement": 1,
                    "control_or_unrecognized_parent": 1,
                },
            )
            self.assertFalse(audit["homology_holdout_established"])

    def test_reference_overlap_is_excluded_and_recorded(self):
        with tempfile.TemporaryDirectory() as directory:
            path = self._write_table(
                directory,
                [
                    ["tile1", "AT1G01040.2", 10, "A" * 53, 8, 3, 99],
                    ["tile2", "YGL245W", 20, "C" * 53, 4, 2, -99],
                    ["tile3", "YBR001C", 20, "D" * 53, 4, 2, -99],
                ],
            )
            rows, audit = prepare_data(
                path,
                reference_sequences=["C" * 53],
                reference_parent_ids=["AT1G01040.1"],
            )
            self.assertEqual([row["id"] for row in rows], ["tile3"])
            self.assertEqual(
                audit["exclusion_counts"],
                {
                    "reference_parent": 1,
                    "reference_exact_sequence": 1,
                },
            )

    def test_inconsistent_measured_transform_fails(self):
        with tempfile.TemporaryDirectory() as directory:
            path = self._write_table(
                directory,
                [
                    ["tile1", "YGL245W", 10, "A" * 53, 8, math.log(8), 99],
                ],
            )
            with self.assertRaisesRegex(ValueError, "Inconsistent measured"):
                prepare_data(path)

    def test_matching_window_excludes_its_whole_parent(self):
        with tempfile.TemporaryDirectory() as directory:
            path = self._write_table(
                directory,
                [
                    ["tile1", "YGL245W", 10, "A" * 53, 8, 3, 99],
                    ["tile2", "YGL245W", 20, "C" * 53, 4, 2, -99],
                    ["tile3", "YBR001C", 20, "D" * 53, 4, 2, -99],
                ],
            )
            rows, audit = prepare_data(path, reference_protein_windows=["A" * 53])
            self.assertEqual([row["id"] for row in rows], ["tile3"])
            self.assertEqual(audit["automatically_excluded_parent_ids"], ["YGL245W"])
            self.assertEqual(
                audit["exclusion_counts"],
                {
                    "reference_protein_window": 1,
                    "reference_parent": 1,
                },
            )

    def test_transcript_groups_and_duplicate_source_ids(self):
        self.assertEqual(normalize_parent_id("AT1G01040.2"), "AT1G01040")
        self.assertEqual(normalize_parent_id("YGL245W"), "YGL245W")
        with tempfile.TemporaryDirectory() as directory:
            entry = ["tile1", "YGL245W", 10, "A" * 53, 8, 3, 99]
            path = self._write_table(directory, [entry, entry])
            with self.assertRaisesRegex(ValueError, "Duplicate source"):
                prepare_data(path)

    def test_original_test_is_not_treated_as_external(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "sanborn.xlsx"
            workbook = Workbook()
            protein_sheet = workbook.active
            protein_sheet.title = "TF sequences, see Fig 1"
            protein_sheet.append(["protein sequence"])
            protein_sheet.append(["A" * 53 + "C"])
            train_sheet = workbook.create_sheet("TF tiles, see Fig 1")
            train_sheet.append(["protein sequence", "PADDLE split"])
            train_sheet.append(["A" * 53, "test"])
            train_sheet.append(["D" * 53, "val0"])
            later_sheet = workbook.create_sheet("Nuclear proteins, see Fig 7")
            later_sheet.append(["protein sequence"])
            later_sheet.append(["E" * 53])
            workbook.save(path)
            training, windows, broader, audit = load_sanborn_references(path)
            self.assertEqual(training, {"A" * 53, "D" * 53})
            self.assertIn("A" * 52 + "C", windows)
            self.assertIn("E" * 53, broader)
            self.assertNotIn("E" * 53, training)
            self.assertTrue(audit["original_test_included"])


if __name__ == "__main__":
    unittest.main()
