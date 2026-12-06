"""Sliding-window iteration shared by the per-residue profile groups.

Convention (documented rather than hidden): windows are truncated at the
termini, not zero-padded. Every per-residue profile in this pipeline uses
it; localCIDER's linear profiles do NOT (they zero-pad half a window at
each end, which plots as a flat run of fabricated values), which is why
NCPR and hydropathy stay hand-rolled here.

Even window sizes cannot be centered on a residue. A size of w takes
(w-1)//2 residues before and w//2 after, so 21 -> 10/10 (symmetric) and
10 -> 4/5 (one extra downstream). The half-residue phase shift that
introduces is the price of an even window; prefer odd sizes when the
choice is free.
"""


def window_bounds(size: int):
    """(before, after) residue counts for a window of `size`, including center."""
    if size < 1:
        raise ValueError(f"window size must be >= 1, got {size}")
    return (size - 1) // 2, size // 2


def sliding_windows(seq: str, size: int):
    """Yield one window per residue of seq, truncated at the termini.

    len(list(sliding_windows(seq, size))) == len(seq) always, and interior
    windows are exactly `size` residues, so profile builders can rely on
    the length == sequence invariant.
    """
    before, after = window_bounds(size)
    n = len(seq)
    for i in range(n):
        yield seq[max(0, i - before):min(n, i + after + 1)]
