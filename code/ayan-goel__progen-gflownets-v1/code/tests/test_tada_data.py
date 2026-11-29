"""Synthetic checks of the TADA audit's measured-data and exposure boundaries."""

import copy
import csv
import hashlib
import io
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from openpyxl import Workbook

from stability_gfn.activation.tada_data import (
    MEASURED_ROW_FIELDS,
    _verify_data_source,
    exclude_sanborn_exposure,
    filter_tada_exposure,
    load_measured_hummel,
    load_tada_references,
    sequence_windows,
    shared_reference_controls,
    tada_parent_name,
)


def measured_row(identifier, sequence, parent="AT1G01040", **extra):
    return {
        "id": identifier,
        "sequence": sequence,
        "parent_id": parent,
        "source_parent_id": parent + ".1",
        "species": "plant",
        "activity": 3.0,
        "measured_activity": 8.0,
        **extra,
    }


def reference_row(sequence, name="unknown_control"):
    return {"sequence": sequence, "name": name, "parent_id": tada_parent_name(name)}


class TadaDataTests(unittest.TestCase):
    def _write_hummel(self, directory, entries):
        path = Path(directory) / "hummel.xlsx"
        workbook = Workbook()
        sheet = workbook.active
        sheet.append(["Published source table"])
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

    def test_loader_keeps_measured_labels_and_never_projects_paddle_scores(self):
        with tempfile.TemporaryDirectory() as directory:
            path = self._write_hummel(
                directory,
                [["a", "AT1G01040.2", 3, "A" * 53, 8, 3, "not a score"]],
            )
            source_hash = hashlib.sha256(path.read_bytes()).hexdigest()
            rows, audit = load_measured_hummel(path)
            self.assertEqual(rows[0]["activity"], 3)
            self.assertEqual(rows[0]["measured_activity"], 8)
            self.assertEqual(rows[0]["parent_id"], "AT1G01040")
            self.assertEqual(rows[0]["source_row_id"], 3)
            self.assertEqual(set(rows[0]), set(MEASURED_ROW_FIELDS))
            self.assertEqual(audit["prediction_columns_read"], [])
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), source_hash)

    def test_measurement_validation_does_not_use_predictions(self):
        with tempfile.TemporaryDirectory() as directory:
            path = self._write_hummel(
                directory,
                [
                    ["valid", "YGL245W", 3, "A" * 53, 8, 3, -99999],
                    ["length", "YGL245W", 3, "C" * 52, 8, 3, 99999],
                    ["missing", "YGL245W", 3, "D" * 53, None, None, 99999],
                    ["control", "VP16", 3, "E" * 53, 8, 3, 99999],
                ],
            )
            rows, audit = load_measured_hummel(path)
            self.assertEqual([row["id"] for row in rows], ["valid"])
            self.assertEqual(
                audit["exclusion_counts"],
                {
                    "invalid_sequence": 1,
                    "invalid_measurement": 1,
                    "control_or_unrecognized_parent": 1,
                },
            )
            path = self._write_hummel(
                directory, [["bad", "YGL245W", 3, "A" * 53, 8, 2, 3]]
            )
            with self.assertRaisesRegex(ValueError, "Inconsistent measured"):
                load_measured_hummel(path)

    def test_duplicate_source_identifiers_fail(self):
        with tempfile.TemporaryDirectory() as directory:
            row = ["same", "YGL245W", 3, "A" * 53, 8, 3, 3]
            path = self._write_hummel(directory, [row, row])
            with self.assertRaisesRegex(ValueError, "Duplicate source"):
                load_measured_hummel(path)

    def test_window_matches_at_every_offset_and_excludes_neighboring_tiles(self):
        reference = "ACDEFGHIKLMNPQRSTVWY" * 2
        self.assertEqual(len(reference), 40)
        references = [reference_row(reference)]
        rows = [
            measured_row("start", reference + "Q" * 13),
            measured_row("end", "Q" * 13 + reference, "AT1G02000"),
            measured_row("middle", "Q" * 7 + reference + "Q" * 6, "AT1G03000"),
            measured_row("neighbor", "W" * 53),
            measured_row("clean", "G" * 53, "AT1G04000"),
        ]
        original = copy.deepcopy(rows)
        kept, audit = filter_tada_exposure(rows, references)
        self.assertEqual([row["id"] for row in kept], ["clean"])
        self.assertEqual(audit["indirect_parent_exclusion_ids"], ["neighbor"])
        self.assertEqual(audit["excluded"]["parents"], 3)
        self.assertFalse(audit["homology_holdout_established"])
        self.assertFalse(audit["exclusion_selection_uses_outcomes"])
        self.assertEqual(rows, original)

    def test_known_parent_and_short_control_are_conservative_exclusions(self):
        rows = [
            measured_row("parent", "A" * 53),
            measured_row("short", "C" * 17 + "D" * 36, "AT2G02000"),
            measured_row("clean", "E" * 53, "AT3G03000"),
        ]
        references = [
            reference_row("W" * 40, "AT1G01040.2_1-40"),
            reference_row("C" * 17),
        ]
        kept, audit = filter_tada_exposure(rows, references)
        self.assertEqual([row["id"] for row in kept], ["clean"])
        self.assertEqual(
            audit["direct_match_reasons_by_id"]["parent"],
            ["same_normalized_parent_id"],
        )
        self.assertEqual(
            audit["direct_match_reasons_by_id"]["short"],
            ["short_reference_containment"],
        )

    def test_score_fields_are_blocked_even_for_caller_supplied_rows(self):
        rows = [
            measured_row(
                "clean",
                "A" * 53,
                paddle_noSS_score=999,
                published_paddle_z_score=100,
                composition_prediction=4,
            )
        ]
        kept, _ = filter_tada_exposure(rows, [reference_row("C" * 40)])
        original_kept, _ = exclude_sanborn_exposure(rows, set(), set())
        for result in (kept[0], original_kept[0]):
            self.assertTrue(set(result).issubset(MEASURED_ROW_FIELDS))
            self.assertEqual(result["activity"], 3)

    def test_sanborn_parent_exclusion_is_preserved(self):
        rows = [
            measured_row("match", "A" * 53),
            measured_row("neighbor", "C" * 53),
            measured_row("clean", "D" * 53, "AT2G02000"),
        ]
        kept, audit = exclude_sanborn_exposure(rows, set(), {"A" * 53})
        self.assertEqual([row["id"] for row in kept], ["clean"])
        self.assertEqual(audit["excluded_ids"], ["match", "neighbor"])
        self.assertEqual(audit["training_protein_window_ids"], ["match"])

    def test_tada_reader_does_not_access_labels_or_overwrite_the_source(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "reference.csv"
            with path.open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(["ID", "Name", "Sequence", "Length", "Score", "Class"])
                writer.writerow([5, "AT1G01040.2_1-40", "A" * 40, 40, "bad", "bad"])
            source_hash = hashlib.sha256(path.read_bytes()).hexdigest()
            references = load_tada_references(path)
            self.assertEqual(references[0]["parent_id"], "AT1G01040")
            self.assertEqual(
                set(references[0]), {"source_id", "name", "parent_id", "sequence"}
            )
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), source_hash)

    def test_shared_controls_remain_a_model_provenance_limit(self):
        audit = shared_reference_controls(
            [reference_row("A" * 40, "GAL4_AD1"), reference_row("C" * 40, "OTHER")],
            {"Q" * 13 + "A" * 40, "A" * 40 + "R" * 13, "D" * 53},
        )
        self.assertEqual(audit["shared_unique_40mers"], 1)
        self.assertEqual(audit["shared_tada_names"], ["GAL4_AD1"])
        self.assertEqual(audit["sanborn_training_tiles_with_match"], 2)
        self.assertFalse(audit["strict_model_training_independence_established"])

    def test_only_explicit_isoforms_and_coordinate_suffixes_are_normalized(self):
        self.assertEqual(tada_parent_name("AT1G01040.2_1-40"), "AT1G01040")
        self.assertEqual(tada_parent_name("AT1G01040.2_123"), "AT1G01040")
        self.assertEqual(tada_parent_name("RAP2.2"), "RAP2.2")
        self.assertEqual(tada_parent_name("RAP2.3"), "RAP2.3")
        self.assertEqual(sequence_windows("A" * 39), set())
        with self.assertRaisesRegex(ValueError, "positive"):
            sequence_windows("A", 0)

    def test_missing_source_requires_explicit_fetch_and_matching_payload(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "data.csv"
            payload = b"pinned source data\n"
            source = {
                "path": str(path),
                "url": "https://example.test/pinned.csv",
                "sha256": hashlib.sha256(payload).hexdigest(),
            }
            with patch("urllib.request.urlopen") as download:
                with self.assertRaises(FileNotFoundError):
                    _verify_data_source(source, source, fetch=False)
                download.assert_not_called()
            with patch("urllib.request.urlopen", return_value=io.BytesIO(payload)):
                returned, audit = _verify_data_source(source, source, fetch=True)
            self.assertEqual(returned, path)
            self.assertEqual(path.read_bytes(), payload)
            self.assertEqual(audit["sha256"], source["sha256"])

    def test_bad_download_never_creates_a_source_file(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "data.csv"
            source = {
                "path": str(path),
                "url": "https://example.test/pinned.csv",
                "sha256": hashlib.sha256(b"expected").hexdigest(),
            }
            with patch("urllib.request.urlopen", return_value=io.BytesIO(b"wrong")):
                with self.assertRaisesRegex(ValueError, "Downloaded data hash"):
                    _verify_data_source(source, source, fetch=True)
            self.assertFalse(path.exists())
            self.assertEqual(list(Path(directory).iterdir()), [])

    def test_existing_mismatch_and_unpinned_url_are_not_replaced_or_downloaded(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "data.csv"
            path.write_bytes(b"existing input")
            source = {
                "path": str(path),
                "url": "https://example.test/pinned.csv",
                "sha256": hashlib.sha256(b"expected").hexdigest(),
            }
            with patch("urllib.request.urlopen") as download:
                with self.assertRaisesRegex(ValueError, "Local data hash"):
                    _verify_data_source(source, source, fetch=True)
                with self.assertRaisesRegex(ValueError, "URL or hash"):
                    _verify_data_source(
                        {**source, "url": "https://example.test/unpinned.csv"},
                        source,
                        fetch=True,
                    )
                download.assert_not_called()
            self.assertEqual(path.read_bytes(), b"existing input")


if __name__ == "__main__":
    unittest.main()
