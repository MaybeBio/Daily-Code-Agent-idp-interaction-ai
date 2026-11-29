"""Check the final-evaluator boundary using a constant fake scorer only."""

import json
from pathlib import Path

import numpy as np
import pytest

from stability_gfn.activation import adhunter_cli
from stability_gfn.activation.assets import sha256
from stability_gfn.activation.generation_evaluation import freeze_generation_inputs


def frozen_inputs(tmp_path):
    directory = tmp_path / "frozen"
    directory.mkdir()
    rows = []
    for index in range(2):
        rows.append({
            "id": f"test-{index}", "tail": "A" * 53,
            "sequence": "G" * 16 + "A" * 53, "arm": "gfn",
            "replicate": "replicate-1", "prompt_id": "prompt-1", "prompt_index": 0,
            "paddle_score": 1.0, "disorder_mean": 0.8,
            "disorder_fraction": 0.9, "disorder_pass": True, "log_factor": 0.0,
        })
    candidates = directory / "candidates.jsonl"
    candidates.write_text("".join(json.dumps(row) + "\n" for row in rows))
    files = {"candidates": candidates}
    for label in ("config", "prompts", "training_tails", "evaluator_manifest", "checkpoint/fake"):
        path = directory / label.replace("/", "_")
        path.write_text("{}\n")
        files[label] = path
    for name in adhunter_cli.EVALUATOR_SOURCES:
        path = directory / name
        path.write_bytes((Path(adhunter_cli.__file__).parent / name).read_bytes())
        files[f"source/{name}"] = path
    freeze_generation_inputs(directory, files, metadata={"synthetic_fixture": True})
    return directory / "final_manifest.json", files


class FakeScorer:
    requests = []

    def __init__(self, **kwargs):
        self.provenance = {"synthetic_fixture": True}

    def predict_with_uncertainty(self, sequences):
        self.requests.extend(sequences)
        return np.full(len(sequences), 2.0), np.full(len(sequences), 0.25)


def fake_assets(monkeypatch, files):
    monkeypatch.setattr(adhunter_cli, "check_assets", lambda **kwargs: {
        "manifest_sha256": sha256(files["evaluator_manifest"]),
    })


def test_frozen_rows_are_all_retained_and_duplicates_only_save_computation(tmp_path, monkeypatch):
    manifest, files = frozen_inputs(tmp_path)
    fake_assets(monkeypatch, files)
    FakeScorer.requests = []
    output = tmp_path / "evaluation"
    predictions = adhunter_cli.score_frozen_manifest(
        manifest, output, scorer_factory=FakeScorer
    )
    rows = [json.loads(line) for line in predictions.read_text().splitlines()]
    assert [row["id"] for row in rows] == ["test-0", "test-1"]
    assert all(row["adhunter_score"] == 2.0 for row in rows)
    assert FakeScorer.requests == ["A" * 53]
    assert json.loads((output / "status.json").read_text())["status"] == "complete"
    provenance = json.loads((output / "provenance.json").read_text())
    assert provenance["duplicates_retained_in_outputs"] == 1
    with pytest.raises(FileExistsError):
        adhunter_cli.score_frozen_manifest(manifest, output, scorer_factory=FakeScorer)


def test_changed_candidates_block_model_construction(tmp_path, monkeypatch):
    manifest, files = frozen_inputs(tmp_path)
    fake_assets(monkeypatch, files)
    files["candidates"].write_text(files["candidates"].read_text() + "\n")
    constructed = []
    with pytest.raises(ValueError, match="Frozen artifact"):
        adhunter_cli.score_frozen_manifest(
            manifest, tmp_path / "evaluation", scorer_factory=lambda **kwargs: constructed.append(True)
        )
    assert not constructed


def test_different_evaluator_contract_blocks_model_construction(tmp_path, monkeypatch):
    manifest, _ = frozen_inputs(tmp_path)
    monkeypatch.setattr(adhunter_cli, "check_assets", lambda **kwargs: {
        "manifest_sha256": "0" * 64,
    })
    constructed = []
    with pytest.raises(ValueError, match="evaluator contract"):
        adhunter_cli.score_frozen_manifest(
            manifest, tmp_path / "evaluation", scorer_factory=lambda **kwargs: constructed.append(True)
        )
    assert not constructed


def test_changed_current_source_blocks_scoring(tmp_path, monkeypatch):
    manifest, files = frozen_inputs(tmp_path)
    fake_assets(monkeypatch, files)
    real_sha256 = adhunter_cli.sha256
    monkeypatch.setattr(
        adhunter_cli, "sha256",
        lambda path: "0" * 64 if Path(path).name == "adhunter_model.py" else real_sha256(path),
    )
    with pytest.raises(ValueError, match="frozen source"):
        adhunter_cli.score_frozen_manifest(manifest, tmp_path / "evaluation", scorer_factory=FakeScorer)
