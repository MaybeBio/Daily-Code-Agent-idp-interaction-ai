"""Output locations and provenance.

Large outputs go to $PROJECTDIR/anchored_idp_cylinder, outside the repo.
Set ANCHORED_IDP_OUTDIR to override.
"""

from __future__ import annotations

import json
import os
import platform
import subprocess
import time
from importlib import metadata
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
REPORT_FIGURES = REPO_ROOT / "reports" / "figures"


def output_root() -> Path:
    if "ANCHORED_IDP_OUTDIR" in os.environ:
        root = Path(os.environ["ANCHORED_IDP_OUTDIR"])
    elif "PROJECTDIR" in os.environ:
        root = Path(os.environ["PROJECTDIR"]) / "anchored_idp_cylinder"
    else:
        raise RuntimeError("Set PROJECTDIR or ANCHORED_IDP_OUTDIR to choose where outputs go.")
    root.mkdir(parents=True, exist_ok=True)
    return root


def git_state() -> dict:
    def run(*args):
        try:
            return subprocess.run(["git", *args], cwd=REPO_ROOT, capture_output=True, text=True, check=True).stdout.strip()
        except (subprocess.CalledProcessError, FileNotFoundError):
            return None

    return {"commit": run("rev-parse", "HEAD"), "dirty": bool(run("status", "--porcelain"))}


def provenance() -> dict:
    pkgs = {}
    for name in ("openmm", "calvados", "numpy", "scipy", "mdtraj", "MDAnalysis"):
        try:
            pkgs[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            pkgs[name] = None
    return {
        "time": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "git": git_state(),
        "python": platform.python_version(),
        "machine": platform.platform(),
        "packages": pkgs,
    }


def save_json(path: Path, obj: dict) -> None:
    def default(o):
        if isinstance(o, np.generic):
            return o.item()
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, Path):
            return str(o)
        raise TypeError(type(o))

    Path(path).write_text(json.dumps(obj, indent=2, default=default))
