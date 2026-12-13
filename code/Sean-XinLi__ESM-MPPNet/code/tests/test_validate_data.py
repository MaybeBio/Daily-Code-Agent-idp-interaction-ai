from pathlib import Path

import pytest

from esm_mppnet.validate_data import validate_file


def test_example_record_is_valid():
    result = validate_file(Path("data/examples/example.fasta"))
    assert result == {"protein_id": "EXAMPLE_001", "length": 9, "annotation_lines": 5}


def test_mismatched_labels_are_rejected(tmp_path):
    record = tmp_path / "bad.fasta"
    record.write_text(">bad\nACD\nCC\n", encoding="utf-8")
    with pytest.raises(ValueError, match="secondary-structure"):
        validate_file(record)


def test_blank_annotations_preserve_field_positions(tmp_path):
    record = tmp_path / "partial.fasta"
    record.write_text(">partial\nACD\n\n\nD--\n\n\n", encoding="utf-8")
    result = validate_file(record)
    assert result["protein_id"] == "partial"
    assert result["length"] == 3
