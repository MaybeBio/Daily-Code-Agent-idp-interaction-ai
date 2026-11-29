"""Fetch and verify pinned public inputs without importing a model runtime."""

import hashlib
import json
import os
import tempfile
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]


def project_path(path):
    """Resolve relative command/config paths against the project root."""
    path = Path(path)
    return path if path.is_absolute() else ROOT / path


def read_config(path="configs/activation-audit.json"):
    config = json.loads(project_path(path).read_text())
    if config["scorer"] != "PADDLE_noSS" or config["sequence_length"] != 53:
        raise ValueError("This audit implements only native-length PADDLE-noSS.")
    return config


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verify_assets(config, fetch=False):
    """Download missing pinned files only; never replace a mismatched input.

    Expected hashes live in the tracked manifest, independent of local downloads.
    Merely checking assets never imports TensorFlow, loads weights, or scores data.
    """
    manifest_path = project_path(config["assets"])
    manifest = json.loads(manifest_path.read_text())
    data_root = project_path(config["data_root"]).resolve()
    verified = {}
    for entry in manifest["files"]:
        target = (data_root / entry["path"]).resolve()
        if not target.is_relative_to(data_root):
            raise ValueError(
                "Asset paths must remain inside the configured data folder."
            )
        if not target.exists() and fetch:
            print(f"Downloading {entry['path']}", flush=True)
            request = urllib.request.Request(
                entry["url"], headers={"User-Agent": "activation-scorer-audit/1.0"}
            )
            with urllib.request.urlopen(request, timeout=120) as response:
                payload = response.read()
            if hashlib.sha256(payload).hexdigest() != entry["sha256"]:
                raise ValueError(f"Downloaded asset hash mismatch: {entry['path']}")
            target.parent.mkdir(parents=True, exist_ok=True)
            temporary = None
            try:
                with tempfile.NamedTemporaryFile(
                    dir=target.parent, delete=False
                ) as handle:
                    temporary = Path(handle.name)
                    handle.write(payload)
                # link() refuses to replace an input created by another process.
                os.link(temporary, target)
            finally:
                if temporary is not None:
                    temporary.unlink(missing_ok=True)
        if not target.is_file():
            raise FileNotFoundError(
                f"Missing {target}; run scripts/setup_activation_audit.sh first."
            )
        actual = sha256(target)
        if actual != entry["sha256"]:
            raise ValueError(f"Local asset hash mismatch: {target}")
        verified[entry["path"]] = {
            "url": entry["url"],
            "sha256": actual,
            "bytes": target.stat().st_size,
        }
    return {
        "manifest_sha256": sha256(manifest_path),
        "paddle_commit": manifest["paddle_commit"],
        "hummel_commit": manifest["hummel_commit"],
        "files": verified,
    }
