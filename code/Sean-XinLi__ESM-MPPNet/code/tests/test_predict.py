import csv
import json

import pytest

from esm_mppnet.predict import FastaRecord, read_fasta, run_mppnet, write_outputs


class DummyModel:
    def __call__(self, features):
        import torch

        count = features.shape[0]
        ss = torch.zeros(count, 8)
        ss[:, 6] = 2
        rsa = torch.arange(count, dtype=torch.float32).unsqueeze(1)
        disorder = torch.tensor([[2.0, 1.0]]).repeat(count, 1)
        domain = torch.tensor([[0.0, 3.0]]).repeat(count, 1)
        return [ss, rsa, disorder, domain]


METADATA = {
    "tasks": ["ss", "rsa", "disorder", "domain"],
    "feature_extractor": {"model": "test-esm"},
    "labels": {
        "ss": ["C", "T", "B", "E", "G", "I", "H", "S"],
        "disorder": ["ordered", "disordered"],
        "domain": ["non_domain", "domain"],
    },
    "thresholds": {"disorder": 0.5, "domain": 0.5},
}


def test_read_standard_multirecord_fasta(tmp_path):
    fasta = tmp_path / "input.fasta"
    fasta.write_text(">one description\nMKT\nLL\n>two\nAXZ\n", encoding="utf-8")
    assert read_fasta(fasta) == [FastaRecord("one", "MKTLL"), FastaRecord("two", "AXZ")]


@pytest.mark.parametrize(
    "contents, message",
    [(">same\nAAA\n>same\nCCC\n", "duplicate"), (">empty\n", "empty sequence"), ("AAA\n", "before")],
)
def test_invalid_fasta_is_rejected(tmp_path, contents, message):
    fasta = tmp_path / "bad.fasta"
    fasta.write_text(contents, encoding="utf-8")
    with pytest.raises(ValueError, match=message):
        read_fasta(fasta)


def test_predictions_and_outputs_are_residue_aligned(tmp_path):
    torch = pytest.importorskip("torch")
    records = [FastaRecord("p1", "MKT")]
    results = run_mppnet(
        records,
        [torch.zeros(3, 4)],
        DummyModel(),
        METADATA,
        ["ss", "rsa", "disorder", "domain"],
        torch.device("cpu"),
        max_residues=2,
    )
    checkpoint = tmp_path / "model.pt"
    checkpoint.write_bytes(b"model")
    output = tmp_path / "predictions"
    write_outputs(
        output, results, ["ss", "rsa", "disorder", "domain"], METADATA, checkpoint,
        torch.device("cpu"), ["csv", "json"], False,
    )
    with (output / "predictions.csv").open(encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 3
    assert list(rows[0]) == [
        "protein_id", "residue_index", "amino_acid", "ss_prediction",
        "rsa_prediction", "disorder_probability", "disorder_prediction",
        "domain_probability", "domain_prediction",
    ]
    assert rows[0]["residue_index"] == "1"
    assert rows[0]["amino_acid"] == "M"
    assert rows[0]["ss_prediction"] == "H"
    assert float(rows[0]["disorder_probability"]) == pytest.approx(0.26894143)
    assert rows[0]["disorder_prediction"] == "0"
    assert float(rows[0]["domain_probability"]) == pytest.approx(0.95257413)
    assert rows[0]["domain_prediction"] == "1"
    document = json.loads((output / "predictions.json").read_text(encoding="utf-8"))
    assert document["metadata"]["output_format_version"] == 1
    assert document["metadata"]["residue_index_base"] == 1
    assert document["metadata"]["thresholds"] == {"disorder": 0.5, "domain": 0.5}
    assert document["proteins"][0]["sequence"] == "MKT"
    predictions = document["proteins"][0]["predictions"]
    assert predictions["secondary_structure"] == ["H", "H", "H"]
    assert predictions["rsa"] == [0.0, 1.0, 0.0]
    assert predictions["disorder_prediction"] == [0, 0, 0]
    assert predictions["disorder_probability"][0] == pytest.approx(0.26894143)
    assert predictions["domain_prediction"] == [1, 1, 1]
    assert predictions["domain_probability"][0] == pytest.approx(0.95257413)
