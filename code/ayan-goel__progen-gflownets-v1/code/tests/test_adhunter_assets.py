"""Tiny local-file tests for asset integrity; no network or model execution."""

import hashlib
import json

import pytest

from stability_gfn.activation.adhunter_assets import check_assets


def asset_fixture(tmp_path):
    content = b"synthetic asset"
    folder = tmp_path / "assets"
    folder.mkdir()
    (folder / "fixture.bin").write_bytes(content)
    manifest = {
        "schema_version": 1, "sequence_length": 53,
        "embedding_model": "esm2_t33_650M_UR50D", "embedding_layer": 33,
        "embedding_size": 1280, "ensemble_size": 20,
        "aggregation": "arithmetic_mean", "uncertainty": "population_variance_ddof_0",
        "adhunter_commit": "synthetic", "data_root": str(folder),
        "versions": {}, "installed_files": [],
        "files": [{
            "path": "fixture.bin", "bytes": len(content),
            "sha256": hashlib.sha256(content).hexdigest(),
            "url": "https://example.invalid/never-fetched",
        }],
    }
    path = tmp_path / "manifest.json"
    path.write_text(json.dumps(manifest))
    return path, folder, manifest


def test_local_files_are_verified_without_fetching(tmp_path):
    manifest, _, _ = asset_fixture(tmp_path)
    result = check_assets(assets=manifest)
    assert result["real_model_executed"] is False
    assert len(result["files"]) == 1


def test_same_size_changed_asset_is_rejected(tmp_path):
    manifest, folder, _ = asset_fixture(tmp_path)
    (folder / "fixture.bin").write_bytes(b"synthetic bad!!")
    with pytest.raises(ValueError, match="hash mismatch"):
        check_assets(assets=manifest)


def test_asset_cannot_escape_data_root(tmp_path):
    path, _, manifest = asset_fixture(tmp_path)
    manifest["files"][0]["path"] = "../escape.bin"
    path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="inside the data folder"):
        check_assets(assets=path)


def test_asset_manifest_cannot_change_model_contract(tmp_path):
    path, _, manifest = asset_fixture(tmp_path)
    manifest["embedding_layer"] = 32
    path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="Unsupported ADhunter contract"):
        check_assets(assets=path)
