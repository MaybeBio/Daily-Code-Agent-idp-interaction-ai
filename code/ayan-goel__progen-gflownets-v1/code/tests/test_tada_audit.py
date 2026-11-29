"""Synthetic audit, evaluation isolation and recovery checks; no real scorer."""

import json
from unittest.mock import patch

import numpy as np
import pytest

from stability_gfn.activation.metrics import evaluate_scores
from stability_gfn.activation.tada_audit import (
    aggregate_windows,
    inspect_inputs,
    read_config,
    run_audit,
    score_chunks,
    suitability_screen,
)


def fixture_rows():
    return [
        {
            "id": str(i),
            "sequence": "A" * 52 + residue,
            "parent_id": str(i // 2),
            "species": "plant" if i < 4 else "yeast",
            "activity": float(i),
        }
        for i, residue in enumerate("ACDEFG")
    ]


class SyntheticScorer:
    def score_windows(self, sequences):
        return np.asarray(
            [["ACDEFG".index(sequence[-1]) / 10] * 14 for sequence in sequences]
        )

    def verify_upstream_parity(self, sequences):
        return {"passed": True, "synthetic": True}

    def verify_published_fixtures(self):
        return {"passed": True, "synthetic": True}

    def provenance(self):
        return {"synthetic": True}


def test_maximum_contract_and_nonfinite_failure():
    values = np.tile(np.arange(14) / 14, (2, 1))
    np.testing.assert_allclose(aggregate_windows(values, 2), [13 / 14] * 2)
    for bad in (values[:, :13], np.full((2, 14), np.nan), np.full((2, 14), 1.1)):
        with pytest.raises(ValueError):
            aggregate_windows(bad, 2)


def test_metric_label_changes_do_not_change_calculations():
    rows = fixture_rows()
    scores = list(range(6))
    old = evaluate_scores(rows, scores, scores, 5)
    new = evaluate_scores(rows, scores, scores, 5, scorer_name="tada")
    expected = json.dumps(old).replace("paddle", "tada")
    assert json.loads(expected) == new
    assert "paddle" not in json.dumps(new)
    assert suitability_screen(new)["outcome"] == "not_established"


def test_preflight_never_constructs_model_or_fits_control():
    with (
        patch(
            "stability_gfn.activation.tada_audit.verify_tada_assets", return_value={}
        ),
        patch(
            "stability_gfn.activation.tada_audit.verify_installed_tada", return_value={}
        ),
        patch(
            "stability_gfn.activation.tada_audit.prepare_tada_data",
            return_value=(fixture_rows(), {}),
        ),
        patch("stability_gfn.activation.tada_audit.TadaScorer.from_assets") as loader,
        patch("stability_gfn.activation.tada_audit.composition_ridge_oof") as fit,
    ):
        config = read_config()
        config["composition_folds"] = 2
        _, audit = inspect_inputs(config)
    loader.assert_not_called()
    fit.assert_not_called()
    assert audit["paddle_predictions_used"] is False


def test_score_recovery_checks_identity_and_shape(tmp_path):
    rows = fixture_rows()
    first = score_chunks(rows, SyntheticScorer(), tmp_path, 2)
    np.testing.assert_array_equal(first, score_chunks(rows, None, tmp_path, 2))
    changed = [dict(row) for row in rows]
    changed[0]["id"] = "different"
    with pytest.raises(ValueError, match="identities"):
        score_chunks(changed, None, tmp_path, 2)
    chunk = tmp_path / "score_chunks/000000.json"
    payload = json.loads(chunk.read_text())
    payload["window_scores"][0][0] = 4
    chunk.write_text(json.dumps(payload))
    with pytest.raises(ValueError, match=r"within \[0, 1\]"):
        score_chunks(rows, None, tmp_path, 2)


def test_end_to_end_and_resume_without_repeating_inference(tmp_path):
    config = read_config()
    config.update(composition_folds=2, bootstrap_repeats=5, chunk_size=2)
    rows = fixture_rows()
    folder = tmp_path / "run"
    with (
        patch(
            "stability_gfn.activation.tada_audit.inspect_inputs",
            return_value=(rows, {"synthetic": True}),
        ),
        patch(
            "stability_gfn.activation.tada_audit.TadaScorer.from_assets",
            return_value=SyntheticScorer(),
        ) as loader,
        patch("stability_gfn.activation.tada_audit.source_files", return_value=[]),
    ):
        report = run_audit(config, folder)
        assert report.is_file()
        loader.assert_called_once()
        before = (folder / "metrics.json").read_bytes()
        with pytest.raises(FileExistsError):
            run_audit(config, folder)
        assert run_audit(config, folder, resume=True) == report
        assert before == (folder / "metrics.json").read_bytes()
        (folder / "status.json").write_text('{"status":"failed"}')
        run_audit(config, folder, resume=True)
        loader.assert_called_once()
        changed = {**config, "seed": 123}
        with pytest.raises(ValueError, match="unchanged"):
            run_audit(changed, folder, resume=True)
    saved = [
        json.loads(line)
        for line in (folder / "predictions.jsonl").read_text().splitlines()
    ]
    assert len(saved) == 6
    assert not any("paddle" in key for row in saved for key in row)
    assert all(len(row["tada_window_scores"]) == 14 for row in saved)


def test_failed_parity_stops_before_scoring_and_baseline(tmp_path):
    config = read_config()
    with (
        patch(
            "stability_gfn.activation.tada_audit.inspect_inputs",
            return_value=(fixture_rows(), {}),
        ),
        patch("stability_gfn.activation.tada_audit.source_files", return_value=[]),
        patch("stability_gfn.activation.tada_audit.TadaScorer.from_assets") as loader,
        patch("stability_gfn.activation.tada_audit.composition_ridge_oof") as fit,
    ):
        loader.return_value.verify_published_fixtures.return_value = {"passed": False}
        with pytest.raises(ValueError, match="fixtures"):
            run_audit(config, tmp_path / "failed")
        loader.return_value.score_windows.assert_not_called()
        fit.assert_not_called()
    status = json.loads((tmp_path / "failed/status.json").read_text())
    assert status["status"] == "failed"
