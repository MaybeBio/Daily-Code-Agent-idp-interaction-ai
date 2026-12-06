"""Where a run writes its files (the PNG and the audit trace).

Defaults to the current directory, which is what both entry points did
before --out existed. Set once per run by pipeline.run(), the same way
_cache.set_refresh() is.
"""

from pathlib import Path

_output_dir = Path(".")


def set_output_dir(path) -> None:
    global _output_dir
    _output_dir = Path(path)


def output_path(filename: str) -> Path:
    return _output_dir / filename
