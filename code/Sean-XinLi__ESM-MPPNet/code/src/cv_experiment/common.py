from __future__ import annotations

import csv
import hashlib
import json
import os
import random
import resource
import threading
import time
from pathlib import Path
from typing import Any, Iterable


CLASSIFICATION_TASKS = {"ss", "disorder", "domain", "bind"}
BINARY_TASKS = {"disorder", "domain", "bind"}


def atomic_json_dump(value: Any, path: os.PathLike[str] | str) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(
        json.dumps(value, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    temporary.replace(path)


def sha256_file(path: os.PathLike[str] | str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_manifest(path: os.PathLike[str] | str) -> list[dict[str, str]]:
    with open(path, newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    required = {"protein_id", "split", "fold", "length"}
    if not rows or not required.issubset(rows[0]):
        raise ValueError(f"{path} must contain columns {sorted(required)}")
    seen: set[str] = set()
    for row in rows:
        protein_id = row["protein_id"]
        if not protein_id or protein_id in seen:
            raise ValueError(f"{path} contains an empty or duplicate protein ID: {protein_id!r}")
        seen.add(protein_id)
        if row["split"] == "development":
            try:
                fold = int(row["fold"])
            except ValueError as error:
                raise ValueError(
                    f"development protein {protein_id!r} has an invalid fold"
                ) from error
            if fold < 1:
                raise ValueError(f"development protein {protein_id!r} has an invalid fold")
        elif row["split"] == "test":
            if row["fold"]:
                raise ValueError(f"test protein {protein_id!r} must not have a fold")
        else:
            raise ValueError(f"protein {protein_id!r} has an unsupported split")
        if int(row["length"]) < 1:
            raise ValueError(f"protein {protein_id!r} has an invalid length")
    return rows


def fold_ids(rows: Iterable[dict[str, str]], fold: int) -> tuple[list[str], list[str]]:
    rows = [row for row in rows if row["split"] == "development"]
    val = [row["protein_id"] for row in rows if int(row["fold"]) == fold]
    train = [row["protein_id"] for row in rows if int(row["fold"]) != fold]
    if not train or not val:
        raise ValueError(f"fold {fold} has an empty train or validation partition")
    return train, val


def dataset_id_to_index(dataset: Any) -> dict[str, int]:
    """Build an ID map without calling __getitem__ (and therefore without loading FASTA)."""
    import torch

    if hasattr(dataset, "pt_files"):
        groups = [(path,) for path in dataset.pt_files]
    elif hasattr(dataset, "data_group"):
        groups = dataset.data_group
    else:
        raise TypeError("dataset exposes neither pt_files nor data_group")

    result: dict[str, int] = {}
    for index, group in enumerate(groups):
        if len(group) != 1:
            raise ValueError(
                "Per-protein CV requires exactly one .pt file per dataset item; "
                "the legacy multi-directory dataset concatenates proteins."
            )
        payload = torch.load(group[0], map_location="cpu")
        protein_id = str(payload["identifier"])
        if protein_id in result:
            raise ValueError(f"duplicate protein identifier: {protein_id}")
        result[protein_id] = index
    return result


def indices_for_ids(dataset: Any, protein_ids: Iterable[str]) -> list[int]:
    mapping = dataset_id_to_index(dataset)
    requested = list(protein_ids)
    missing = sorted(set(requested) - set(mapping))
    if missing:
        raise ValueError(f"{len(missing)} manifest proteins are absent; examples: {missing[:5]}")
    return [mapping[protein_id] for protein_id in requested]


def seed_everything(seed: int) -> Any:
    import numpy as np
    import torch

    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False
    generator = torch.Generator()
    generator.manual_seed(seed)
    return generator


def synchronize_cuda() -> None:
    try:
        import torch

        if torch.cuda.is_available():
            torch.cuda.synchronize()
    except ImportError:
        pass


class ResourceMonitor:
    """Wall time, process-tree RSS, and PyTorch CUDA peak monitor."""

    def __init__(self, interval_seconds: float = 0.5):
        self.interval_seconds = interval_seconds
        self.peak_rss_bytes = 0
        self._stop = threading.Event()
        self._thread: threading.Thread | None = None
        self.started_at = 0.0

    @staticmethod
    def _rss_bytes() -> int:
        try:
            import psutil

            process = psutil.Process()
            total = process.memory_info().rss
            for child in process.children(recursive=True):
                try:
                    total += child.memory_info().rss
                except (psutil.NoSuchProcess, psutil.AccessDenied):
                    continue
            return total
        except ImportError:
            # macOS reports bytes; Linux reports KiB.
            value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            return int(value if os.uname().sysname == "Darwin" else value * 1024)

    def _sample(self) -> None:
        while not self._stop.wait(self.interval_seconds):
            self.peak_rss_bytes = max(self.peak_rss_bytes, self._rss_bytes())

    def __enter__(self) -> "ResourceMonitor":
        try:
            import torch

            if torch.cuda.is_available():
                torch.cuda.empty_cache()
                torch.cuda.reset_peak_memory_stats()
        except ImportError:
            pass
        self.peak_rss_bytes = self._rss_bytes()
        synchronize_cuda()
        self.started_at = time.perf_counter()
        self._thread = threading.Thread(target=self._sample, daemon=True)
        self._thread.start()
        return self

    def __exit__(self, *_: Any) -> None:
        synchronize_cuda()
        self.elapsed_seconds = time.perf_counter() - self.started_at
        self._stop.set()
        if self._thread:
            self._thread.join(timeout=2)
        self.peak_rss_bytes = max(self.peak_rss_bytes, self._rss_bytes())

    def summary(self) -> dict[str, Any]:
        result: dict[str, Any] = {
            "wall_seconds": self.elapsed_seconds,
            "peak_process_tree_rss_gib": self.peak_rss_bytes / 1024**3,
        }
        try:
            import torch

            result.update(
                {
                    "device": (
                        torch.cuda.get_device_name(0) if torch.cuda.is_available() else "cpu"
                    ),
                    "peak_gpu_allocated_gib": (
                        torch.cuda.max_memory_allocated() / 1024**3
                        if torch.cuda.is_available()
                        else 0.0
                    ),
                    "peak_gpu_reserved_gib": (
                        torch.cuda.max_memory_reserved() / 1024**3
                        if torch.cuda.is_available()
                        else 0.0
                    ),
                }
            )
        except ImportError:
            result["device"] = "unknown"
        return result
