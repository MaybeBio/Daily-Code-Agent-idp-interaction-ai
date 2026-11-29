"""Download and verify the fixed ADhunter evaluator without importing a model."""

import argparse
import hashlib
import importlib.metadata
import json
import os
import tempfile
import urllib.request
from pathlib import Path

from .assets import project_path, sha256

DEFAULT_ASSETS = "configs/adhunter-assets.json"
DEFAULT_DATA_ROOT = "data/adhunter-v1"


def _download(entry, destination):
    """Stream large weights to a temporary file; publish only verified bytes."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    request = urllib.request.Request(
        entry["url"], headers={"User-Agent": "activation-adhunter-evaluation/1.0"}
    )
    temporary = None
    try:
        digest = hashlib.sha256()
        count = 0
        with urllib.request.urlopen(request, timeout=120) as response:
            with tempfile.NamedTemporaryFile(
                dir=destination.parent, delete=False
            ) as handle:
                temporary = Path(handle.name)
                while chunk := response.read(8 * 1024 * 1024):
                    handle.write(chunk)
                    digest.update(chunk)
                    count += len(chunk)
        if count != entry["bytes"] or digest.hexdigest() != entry["sha256"]:
            raise ValueError(f"Downloaded ADhunter asset differs: {entry['path']}")
        # Refuse to replace an asset created by another setup process.
        os.link(temporary, destination)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def check_assets(fetch=False, assets=DEFAULT_ASSETS, data_root=None):
    """Return verified provenance; never load weights, import ESM, or score data.

    Downloading is explicit. Existing mismatched files are never replaced.
    Source-file checks also catch a locally modified fair-esm installation.
    """
    manifest_path = project_path(assets)
    manifest = json.loads(manifest_path.read_text())
    contract = {
        "schema_version": 1,
        "sequence_length": 53,
        "embedding_model": "esm2_t33_650M_UR50D",
        "embedding_layer": 33,
        "embedding_size": 1280,
        "ensemble_size": 20,
        "aggregation": "arithmetic_mean",
        "uncertainty": "population_variance_ddof_0",
    }
    for key, expected in contract.items():
        if manifest.get(key) != expected:
            raise ValueError(f"Unsupported ADhunter contract: {key}")
    root = project_path(data_root or manifest.get("data_root", DEFAULT_DATA_ROOT))
    root = root.resolve()
    verified = {}
    for entry in manifest["files"]:
        destination = (root / entry["path"]).resolve()
        if not destination.is_relative_to(root):
            raise ValueError("ADhunter assets must remain inside the data folder.")
        if not destination.exists() and fetch:
            print(f"Downloading {entry['path']} ({entry['bytes']:,} bytes)", flush=True)
            _download(entry, destination)
        if not destination.is_file():
            raise FileNotFoundError(
                f"Missing {destination}; run scripts/setup_adhunter.sh first."
            )
        if destination.stat().st_size != entry["bytes"]:
            raise ValueError(f"ADhunter asset size mismatch: {destination}")
        actual = sha256(destination)
        if actual != entry["sha256"]:
            raise ValueError(f"ADhunter asset hash mismatch: {destination}")
        verified[entry["path"]] = {
            "url": entry["url"],
            "sha256": actual,
            "bytes": entry["bytes"],
        }
    versions = {}
    for package, expected in manifest["versions"].items():
        actual = importlib.metadata.version(package)
        if actual != expected:
            raise RuntimeError(f"{package} must be {expected}; found {actual}.")
        versions[package] = actual
    installed_files = {}
    for entry in manifest["installed_files"]:
        distribution = importlib.metadata.distribution(entry["distribution"])
        installed = Path(distribution.locate_file(entry["path"]))
        if not installed.is_file() or sha256(installed) != entry["sha256"]:
            raise RuntimeError(f"Installed ESM source differs: {installed}")
        installed_files[entry["path"]] = entry["sha256"]
    for package in ("torch", "numpy"):
        versions[package] = importlib.metadata.version(package)
    return {
        "manifest_sha256": sha256(manifest_path),
        "adhunter_commit": manifest["adhunter_commit"],
        "data_root": str(root),
        "files": verified,
        "versions": versions,
        "installed_files": installed_files,
        "real_model_executed": False,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare", action="store_true")
    parser.add_argument("--assets", default=DEFAULT_ASSETS)
    parser.add_argument("--data-root")
    args = parser.parse_args()
    print(json.dumps(check_assets(args.prepare, args.assets, args.data_root), indent=2))
