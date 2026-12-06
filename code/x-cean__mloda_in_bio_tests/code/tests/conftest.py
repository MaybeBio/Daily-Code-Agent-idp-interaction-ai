import pytest

import bio_plugins._cache as _cache


@pytest.fixture(autouse=True)
def isolated_cache(tmp_path, monkeypatch):
    """Never let a test read or write the real .mloda_cache directory."""
    monkeypatch.setattr(_cache, "CACHE_DIR", tmp_path / "cache")
    monkeypatch.setattr(_cache, "_refresh", False)


@pytest.fixture(autouse=True)
def isolated_output(tmp_path, monkeypatch):
    """Never let a test write a figure or audit log into the repo."""
    import bio_plugins._output as _output
    monkeypatch.setattr(_output, "_output_dir", tmp_path)
