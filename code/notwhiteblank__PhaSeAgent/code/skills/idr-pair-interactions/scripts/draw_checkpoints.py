"""Atomic, process-safe checkpoints for expensive independent IDR calculations (POSIX).

This module does not select a scientific model, metric, or stopping budget.
The caller's identity must include sequences, model/version, parameters, metric and seed.
"""
from contextlib import contextmanager
import fcntl
import hashlib
import json
import os
from pathlib import Path
import random
import socket
import tempfile
import time


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def digest(value):
    return hashlib.sha256(canonical(value).encode()).hexdigest()


def shuffled_pair(seq1, seq2, *, identity, seed, draw):
    """Each draw has its own deterministic RNG; skipping saved draws changes nothing."""
    if isinstance(draw, bool) or not isinstance(draw, int) or draw < 0:
        raise ValueError("draw must be a nonnegative integer")
    rng = random.Random(digest({"identity": identity, "seed": seed, "draw": draw}))
    a, b = list(seq1), list(seq2)
    rng.shuffle(a)
    rng.shuffle(b)
    return "".join(a), "".join(b)


class CheckpointBusy(RuntimeError):
    """Another live lock owner is working; continue other units instead of waiting."""
    def __init__(self, filename, owner=None):
        self.filename = str(filename)
        self.owner = owner
        super().__init__(f"Checkpoint is being written: {filename}. Continue another unit and retry later.")

    def as_dict(self):
        return {"status": "busy", "file": self.filename, "owner": self.owner,
                "next_action": "continue_other_units_then_retry"}


@contextmanager
def locked(filename, *, wait=False, unit=None):
    filename = Path(filename)
    filename.parent.mkdir(parents=True, exist_ok=True)
    with filename.open("a") as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | (0 if wait else fcntl.LOCK_NB))
        except BlockingIOError:
            try:
                owner = json.loads(filename.read_text())
            except (ValueError, OSError):
                owner = None  # The holder may be updating this advisory metadata.
            raise CheckpointBusy(filename, owner) from None
        try:
            handle.seek(0)
            handle.truncate()
            handle.write(canonical({"pid": os.getpid(), "host": socket.gethostname(),
                                    "unit": unit, "started_at": time.time()}))
            handle.flush()
            yield
        finally:
            fcntl.flock(handle, fcntl.LOCK_UN)


def atomic_json(filename, value):
    filename = Path(filename)
    payload = canonical(value) + "\n"  # Reject nonfinite/non-JSON results before creating a file.
    filename.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=".checkpoint-", suffix=".tmp", dir=filename.parent)
    try:
        with os.fdopen(fd, "w") as handle:
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, filename)
        directory_fd = os.open(filename.parent, os.O_DIRECTORY)
        try:
            os.fsync(directory_fd)
        finally:
            os.close(directory_fd)
    finally:
        Path(temporary).unlink(missing_ok=True)


class Checkpoints:
    def __init__(self, root, identity):
        # Freeze the supplied identity so a later caller mutation cannot change its meaning.
        self.identity = json.loads(canonical(identity))
        self.key = digest(self.identity)
        self.directory = Path(root) / self.key

    def filename(self, unit):
        if not isinstance(unit, str) or not unit:
            raise ValueError("unit must be a nonempty string")
        return self.directory / f"{digest(unit)}.json"

    def read(self, unit):
        record = json.loads(self.filename(unit).read_text())
        if (record.get("version") != 1 or record.get("identity") != self.identity
                or record.get("unit") != unit or "result" not in record):
            raise ValueError("Checkpoint does not match the requested calculation")
        return record["result"]

    def compute(self, unit, calculate, *, wait=False):
        filename = self.filename(unit)
        # Completed units are immutable. Atomic replace makes this fast path safe.
        if filename.exists():
            return self.read(unit)
        # Busy defaults to a notification, so a scheduler can run another unit.
        with locked(filename.with_suffix(".lock"), wait=wait, unit=unit):
            if filename.exists():
                return self.read(unit)
            result = calculate()  # A crash or exception leaves no completed record.
            atomic_json(filename, {"version": 1, "identity": self.identity,
                                   "unit": unit, "result": result})
            return result

    def collect(self, units, output, *, wait=False):
        units = list(units)
        if len(set(units)) != len(units):
            raise ValueError("Expected units must be unique")
        # Only aggregation writes the summary; workers never update a shared read/modify/write file.
        with locked(Path(output).with_suffix(".lock"), wait=wait, unit="aggregate"):
            entries = [{"unit": unit, "result": self.read(unit)} for unit in units]
            record = {"version": 1, "identity": self.identity, "entries": entries}
            atomic_json(output, record)
            return record
