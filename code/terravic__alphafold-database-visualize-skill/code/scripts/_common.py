"""Shared internal utilities for AlphaFold visualization scripts."""

import argparse
import math
import os
import pathlib
import sys
import tempfile
from typing import Any, Tuple

VALID_FORMATS = frozenset({"cif", "pdb", "both"})


def configure_stdio() -> None:
    """Avoid UnicodeEncodeError on ASCII or legacy Windows console encodings."""
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            try:
                stream.reconfigure(errors="replace")
            except Exception:
                pass


def is_int(val: Any) -> bool:
    """Return True if val is an int and not a bool."""
    return isinstance(val, int) and not isinstance(val, bool)


def is_positive_int(val: Any) -> bool:
    """Return True if val is an integer >= 1 and not a bool."""
    return is_int(val) and val >= 1


def is_finite_number(val: Any) -> bool:
    """Return True if val is a finite int/float and not a bool."""
    return not isinstance(val, bool) and isinstance(val, (int, float)) and math.isfinite(val)


def validate_positive_timeout(timeout: Any) -> float:
    """Validate timeout is a finite positive number and return it as float."""
    if not is_finite_number(timeout) or timeout <= 0:
        raise ValueError(f"timeout must be a finite positive number, got {timeout!r}")
    return float(timeout)


def validate_fetch_options(
    output_dir: Any,
    file_format: str,
    timeout: Any,
) -> Tuple[pathlib.Path, float]:
    """Validate output_dir, file_format, and timeout shared by fetch and pipeline APIs."""
    if not str(output_dir).strip():
        raise ValueError("output_dir must be a non-empty directory path.")
    if file_format not in VALID_FORMATS:
        raise ValueError(
            f"Unsupported file_format {file_format!r}. "
            f"Expected one of: {', '.join(sorted(VALID_FORMATS))}."
        )
    return pathlib.Path(output_dir), validate_positive_timeout(timeout)


def atomic_write_bytes(dest: pathlib.Path, data: bytes) -> None:
    """Write bytes atomically via temp file + os.replace (safe on POSIX and Windows)."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{dest.name}.", suffix=".tmp", dir=str(dest.parent))
    tmp_path = pathlib.Path(tmp_name)
    try:
        with os.fdopen(fd, "wb") as f:
            f.write(data)
        os.replace(str(tmp_path), str(dest))
    except BaseException:
        try:
            tmp_path.unlink(missing_ok=True)
        except OSError:
            pass
        raise


def atomic_write_text(dest: pathlib.Path, text: str) -> None:
    """Write UTF-8 text atomically via temp file + os.replace."""
    atomic_write_bytes(dest, text.encode("utf-8"))


def non_empty_path(value: str) -> pathlib.Path:
    """Argparse type converter rejecting empty or whitespace-only paths."""
    if not value.strip():
        raise argparse.ArgumentTypeError("must be a non-empty path.")
    return pathlib.Path(value)


def positive_int(value: str) -> int:
    """Argparse type converter requiring a strictly positive integer."""
    try:
        parsed = int(value)
    except ValueError as err:
        raise argparse.ArgumentTypeError(f"invalid positive integer value: {value!r}") from err
    if parsed <= 0:
        raise argparse.ArgumentTypeError("must be a positive integer.")
    return parsed
