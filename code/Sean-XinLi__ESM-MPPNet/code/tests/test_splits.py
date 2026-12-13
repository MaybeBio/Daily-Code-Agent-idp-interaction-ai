import csv
import hashlib
import json
from pathlib import Path

from cv_experiment.common import fold_ids, read_manifest


ROOT = Path(__file__).resolve().parents[1]
SPLITS = ROOT / "data/splits"


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fasta_lengths(path):
    records = {}
    identifier = None
    parts = []
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if line.startswith(">"):
            if identifier is not None:
                records[identifier] = len("".join(parts))
            identifier = line[1:].split()[0]
            parts = []
        elif line:
            parts.append(line)
    if identifier is not None:
        records[identifier] = len("".join(parts))
    return records


def test_published_manifest_matches_fasta_and_metadata():
    manifest_path = SPLITS / "dataset_manifest.csv"
    with manifest_path.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert rows[0].keys() == {"protein_id", "split", "fold", "length"}
    assert len({row["protein_id"] for row in rows}) == len(rows)

    development = fasta_lengths(SPLITS / "train_set.fasta")
    test = fasta_lengths(SPLITS / "test_set.fasta")
    development_rows = {row["protein_id"]: row for row in rows if row["split"] == "development"}
    test_rows = {row["protein_id"]: row for row in rows if row["split"] == "test"}
    assert set(development_rows) == set(development)
    assert set(test_rows) == set(test)
    assert not set(development) & set(test)
    assert all(int(row["length"]) == development[protein_id] for protein_id, row in development_rows.items())
    assert all(int(row["length"]) == test[protein_id] for protein_id, row in test_rows.items())
    assert all(row["fold"] in {"1", "2", "3", "4", "5"} for row in development_rows.values())
    assert all(not row["fold"] for row in test_rows.values())

    metadata = json.loads((SPLITS / "split_metadata.json").read_text(encoding="utf-8"))
    assert metadata["development_count"] == len(development) == 2694
    assert metadata["test_count"] == len(test) == 168
    assert metadata["development_test_id_overlap"] == 0
    assert metadata["manifest_sha256"] == sha256(manifest_path)
    assert metadata["train_set_sha256"] == sha256(SPLITS / "train_set.fasta")
    assert metadata["test_set_sha256"] == sha256(SPLITS / "test_set.fasta")


def test_fold_files_partition_the_development_set():
    with (SPLITS / "dataset_manifest.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    development = {row["protein_id"] for row in rows if row["split"] == "development"}
    all_validation = set()
    for fold in range(1, 6):
        payload = json.loads((SPLITS / f"fold_{fold}.json").read_text(encoding="utf-8"))
        train_ids = set(payload["train_ids"])
        validation_ids = set(payload["val_ids"])
        assert payload["fold"] == fold
        assert not train_ids & validation_ids
        assert train_ids | validation_ids == development
        assert not all_validation & validation_ids
        all_validation.update(validation_ids)
    assert all_validation == development


def test_training_loader_ignores_test_rows():
    rows = read_manifest(SPLITS / "dataset_manifest.csv")
    train_ids, validation_ids = fold_ids(rows, 1)
    assert len(train_ids) == 2157
    assert len(validation_ids) == 537
    assert not set(train_ids) & set(validation_ids)
    assert all(row["split"] == "development" for row in rows if row["protein_id"] in validation_ids)
