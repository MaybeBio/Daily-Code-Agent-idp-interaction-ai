"""Pinned TADA packages and installed file checks without importing any model."""

import argparse
import hashlib
import importlib.metadata
import json
import os
import tempfile
import urllib.request
from pathlib import Path

from .assets import project_path, sha256

DEFAULT_ASSETS = "configs/tada-audit-assets.json"
DEFAULT_DATA_ROOT = "data/tada-audit-v1"


def verify_tada_assets(config=None, fetch=False):
    """Verify public source archives, downloading missing hash-pinned files only."""
    config = {} if config is None else config
    manifest_path = project_path(config.get("assets", DEFAULT_ASSETS))
    manifest = json.loads(manifest_path.read_text())
    data_root = project_path(config.get("data_root", DEFAULT_DATA_ROOT)).resolve()
    verified = {}
    for entry in manifest["files"]:
        target = (data_root / entry["path"]).resolve()
        if not target.is_relative_to(data_root):
            raise ValueError("TADA assets must remain inside the data folder.")
        if not target.exists() and fetch:
            print(f"Downloading {entry['path']}", flush=True)
            request = urllib.request.Request(
                entry["url"], headers={"User-Agent": "tada-measured-audit/1.0"}
            )
            with urllib.request.urlopen(request, timeout=120) as response:
                payload = response.read()
            if hashlib.sha256(payload).hexdigest() != entry["sha256"]:
                raise ValueError(f"Downloaded TADA hash mismatch: {entry['path']}")
            target.parent.mkdir(parents=True, exist_ok=True)
            temporary = None
            try:
                with tempfile.NamedTemporaryFile(
                    dir=target.parent, delete=False
                ) as handle:
                    temporary = Path(handle.name)
                    handle.write(payload)
                os.link(temporary, target)
            finally:
                if temporary is not None:
                    temporary.unlink(missing_ok=True)
        if not target.is_file():
            raise FileNotFoundError(
                f"Missing {target}; run scripts/setup_tada_audit.sh first."
            )
        actual = sha256(target)
        if actual != entry["sha256"]:
            raise ValueError(f"Local TADA asset hash mismatch: {target}")
        verified[entry["path"]] = {
            "url": entry["url"],
            "sha256": actual,
            "bytes": target.stat().st_size,
        }
    return {
        "manifest_sha256": sha256(manifest_path),
        "tada_commit": manifest["tada_commit"],
        "original_tada_commit": manifest["original_tada_commit"],
        "files": verified,
    }


def verify_installed_tada(manifest_path=DEFAULT_ASSETS):
    """Check package metadata and files without triggering alphaPredict imports.

    Importing alphaPredict loads pretrained weights. ``metadata.distribution``
    only reads packaging records and is therefore safe during read-only setup.
    """
    manifest = json.loads(project_path(manifest_path).read_text())
    versions = {}
    for name, expected in manifest["versions"].items():
        actual = importlib.metadata.version(name)
        if actual != expected:
            raise RuntimeError(f"{name} must be {expected}; found {actual}.")
        versions[name] = actual
    installed = {}
    for entry in manifest["installed_files"]:
        distribution = importlib.metadata.distribution(entry["distribution"])
        path = Path(distribution.locate_file(entry["path"]))
        if not path.is_file() or sha256(path) != entry["sha256"]:
            raise RuntimeError(f"Installed TADA dependency file differs: {path}")
        installed[entry["path"]] = {
            "sha256": entry["sha256"],
            "bytes": path.stat().st_size,
        }
    return {"versions": versions, "installed_files": installed}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare", action="store_true")
    parser.add_argument("--check-installed", action="store_true")
    args = parser.parse_args()
    result = verify_tada_assets(fetch=args.prepare)
    if args.check_installed:
        result["environment"] = verify_installed_tada()
    print(json.dumps(result, indent=2))
