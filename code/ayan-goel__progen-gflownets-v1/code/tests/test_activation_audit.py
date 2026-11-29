"""Synthetic orchestration and immutable-input checks; no real model/scorer."""

import json
from unittest.mock import patch

import numpy as np
import pytest

from stability_gfn.activation.assets import read_config, sha256, verify_assets
from stability_gfn.activation.audit import inspect_inputs, run_audit


def test_changed_asset_is_rejected_without_replacement(tmp_path):
    asset = tmp_path / "data" / "example.txt"
    asset.parent.mkdir()
    asset.write_text("original")
    manifest = tmp_path / "manifest.json"
    manifest.write_text(
        json.dumps(
            {
                "paddle_commit": "fixture",
                "hummel_commit": "fixture",
                "files": [
                    {
                        "path": "example.txt",
                        "url": "https://example.invalid/not-fetched",
                        "sha256": sha256(asset),
                    }
                ],
            }
        )
    )
    config = {"assets": str(manifest), "data_root": str(asset.parent)}
    verify_assets(config)
    asset.write_text("changed")
    with pytest.raises(ValueError, match="Local asset hash mismatch"):
        verify_assets(config, fetch=True)
    assert asset.read_text() == "changed"


def test_file_preflight_does_not_construct_scorer():
    config = read_config()
    rows = [
        {
            "id": str(index),
            "sequence": "A" * 52 + residue,
            "parent_id": str(index),
            "activity": float(index),
            "species": "yeast",
        }
        for index, residue in enumerate("ACDEF")
    ]
    with (
        patch("stability_gfn.activation.audit.verify_assets", return_value={}),
        patch(
            "stability_gfn.activation.audit.load_sanborn_references",
            return_value=(set(), set(), set(), {}),
        ),
        patch("stability_gfn.activation.audit.prepare_data", return_value=(rows, {})),
        patch("stability_gfn.activation.audit.PaddleNoSS.from_directory") as loader,
    ):
        prepared, audit = inspect_inputs(config)
    assert prepared == rows
    assert audit["real_model_executed"] is False
    loader.assert_not_called()


def test_synthetic_end_to_end_and_existing_output_protection(tmp_path):
    config = read_config()
    config.update(composition_folds=2, bootstrap_repeats=5, batch_size=2)
    rows = []
    for index, residue in enumerate("ACDEFG"):
        rows.append(
            {
                "id": str(index),
                "sequence": "A" * 52 + residue,
                "parent_id": str(index // 2),
                "species": "plant" if index < 4 else "yeast",
                "activity": float(index),
            }
        )

    class SyntheticScorer:
        def predict(self, sequences):
            return np.asarray(["ACDEFG".index(sequence[-1]) for sequence in sequences])

    output = tmp_path / "run"
    with (
        patch(
            "stability_gfn.activation.audit.inspect_inputs",
            return_value=(rows, {"assets": {}}),
        ),
        patch("stability_gfn.activation.audit.verify_assets", return_value={}),
        patch(
            "stability_gfn.activation.audit.PaddleNoSS.from_directory",
            return_value=SyntheticScorer(),
        ),
        patch(
            "stability_gfn.activation.audit.check_upstream_equivalence",
            return_value={"passed": True, "synthetic": True},
        ),
    ):
        report = run_audit(config, output)
        before = (output / "metrics.json").read_bytes()
        with pytest.raises(FileExistsError):
            run_audit(config, output)
    assert report.is_file()
    assert (output / "metrics.json").read_bytes() == before
    assert json.loads((output / "status.json").read_text())["status"] == "complete"
    predictions = (output / "predictions.jsonl").read_text().splitlines()
    assert len(predictions) == len(rows)
    assert (
        json.loads(before)["metrics"]["strata"]["pooled"]["paddle"]["spearman"] == 1.0
    )
    assert (output / "source" / "scorer.py").is_file()


def test_failure_is_recorded_without_claiming_completion(tmp_path):
    config = read_config()
    output = tmp_path / "failure"
    with (
        patch(
            "stability_gfn.activation.audit.inspect_inputs",
            return_value=([{"sequence": "A" * 53}], {"assets": {}}),
        ),
        patch(
            "stability_gfn.activation.audit.PaddleNoSS.from_directory",
            side_effect=RuntimeError("synthetic load failure"),
        ),
    ):
        with pytest.raises(RuntimeError, match="synthetic load failure"):
            run_audit(config, output)
    assert json.loads((output / "status.json").read_text())["status"] == "failed"
    assert not (output / "report.md").exists()
