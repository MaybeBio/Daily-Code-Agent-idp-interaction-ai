import pytest

from bio_plugins._windows import sliding_windows


def test_one_window_per_residue():
    seq = "ACDEFGHIKLMNPQRSTVWY" * 3
    assert len(list(sliding_windows(seq, 21))) == len(seq)


def test_termini_are_truncated_not_padded():
    seq = "ACDEFGHIKLMNPQRSTVWYACDEF"
    windows = list(sliding_windows(seq, 21))
    # First residue: no left half, so 1 center + 10 right = 11.
    assert windows[0] == seq[:11]
    assert windows[-1] == seq[-11:]
    # Interior residue has the full window.
    assert windows[12] == seq[2:23]
    assert len(windows[12]) == 21


def test_sequence_shorter_than_window():
    seq = "ACDEF"
    windows = list(sliding_windows(seq, 21))
    assert len(windows) == 5
    assert all(w == seq for w in windows)


def test_even_window_is_exactly_that_many_residues():
    """A size of 10 must yield 10-residue windows, not 11. The old
    half = size // 2 on both sides silently returned size + 1."""
    seq = "ACDEFGHIKLMNPQRSTVWY" * 3
    windows = list(sliding_windows(seq, 10))
    assert len(windows) == len(seq)
    interior = windows[20]
    assert len(interior) == 10
    # 4 before, the residue itself, 5 after
    assert interior == seq[16:26]


def test_odd_window_stays_symmetric():
    seq = "ACDEFGHIKLMNPQRSTVWY" * 3
    assert list(sliding_windows(seq, 21))[20] == seq[10:31]


def test_window_bounds_split():
    from bio_plugins._windows import window_bounds
    assert window_bounds(21) == (10, 10)
    assert window_bounds(10) == (4, 5)
    assert window_bounds(1) == (0, 0)


def test_invalid_window_size_raises():
    from bio_plugins._windows import window_bounds
    with pytest.raises(ValueError):
        window_bounds(0)
