"""
Tests for the transcript-level splicing-event classifier.

The tests use synthetic exon chains so the expected answer is unambiguous, and they
check both strands: a flipped donor/acceptor assignment would silently mislabel every
minus-strand gene in a results table.

No database is needed.  Run from ``backend/``:

    python -m unittest tests.test_splice_events -v

They also run under pytest:

    python -m pytest tests/test_splice_events.py -v
"""

import json
import sys
import unittest
from pathlib import Path

BACKEND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BACKEND))

from app.analysis.splice_events import (  # noqa: E402
    classify_splice_events,
    parse_exons,
    _transcriptional_order,
)


CANON = json.dumps([[100, 200], [300, 400], [500, 600], [700, 800]])


def _events(iso, strand="+"):
    return classify_splice_events(json.dumps(iso), CANON, strand).events


class TestSpliceEvents(unittest.TestCase):
    def test_identical_chain_is_not_an_error(self):
        call = classify_splice_events(CANON, CANON, "+")
        assert call.primary_event == "no_exon_difference"
        assert "other than exon structure" in " ".join(call.notes)

    def test_skipped_internal_exon(self):
        assert _events([[100, 200], [500, 600], [700, 800]]) == {"cassette_exon"}

    def test_plus_strand_donor_shift_is_alt_5_prime(self):
        assert "alternative_5_prime_splice_site" in _events(
            [[100, 200], [300, 450], [500, 600], [700, 800]]
        )

    def test_plus_strand_acceptor_shift_is_alt_3_prime(self):
        assert "alternative_3_prime_splice_site" in _events(
            [[100, 200], [250, 400], [500, 600], [700, 800]]
        )

    def test_minus_strand_flips_donor_and_acceptor(self):
        """On the minus strand the transcriptional donor is the genomic start."""
        shifted_start = [[100, 200], [250, 400], [500, 600], [700, 800]]
        shifted_end = [[100, 200], [300, 450], [500, 600], [700, 800]]
        assert "alternative_5_prime_splice_site" in _events(shifted_start, "-")
        assert "alternative_3_prime_splice_site" in _events(shifted_end, "-")
        # and the opposite of the plus-strand assignment
        assert "alternative_3_prime_splice_site" in _events(shifted_start, "+")
        assert "alternative_5_prime_splice_site" in _events(shifted_end, "+")

    def test_minus_strand_first_exon_is_highest_coordinate(self):
        ordered = _transcriptional_order(parse_exons(CANON), "-")
        assert ordered[0] == (700, 800)
        assert ordered[-1] == (100, 200)

    def test_intron_retention_detected(self):
        assert "intron_retention" in _events(
            [[100, 200], [300, 600], [700, 800]]
        )

    def test_promoter_flag_requires_identical_downstream_chain(self):
        same_downstream = classify_splice_events(
            json.dumps([[10, 50], [300, 400], [500, 600], [700, 800]]), CANON, "+"
        )
        assert same_downstream.promoter_driven is True
        assert same_downstream.events == {"alternative_first_exon"}

        also_skips = classify_splice_events(
            json.dumps([[10, 50], [500, 600], [700, 800]]), CANON, "+"
        )
        assert also_skips.promoter_driven is False

    def test_promoter_flag_follows_strand(self):
        """The 'first' exon is strand-dependent, so the same chain flips meaning."""
        iso = json.dumps([[10, 50], [300, 400], [500, 600], [700, 800]])
        assert classify_splice_events(iso, CANON, "+").promoter_driven is True
        minus = classify_splice_events(iso, CANON, "-")
        assert minus.promoter_driven is False
        assert "alternative_last_exon" in minus.events

    def test_missing_coordinates_do_not_raise(self):
        call = classify_splice_events(None, CANON, "+")
        assert call.primary_event == "unclassified"
        assert parse_exons("not json") == []

    # ---- mutually exclusive exons ------------------------------------------
    # MXE is the class a reviewer of this resource singled out, because it is the
    # one event that a protein-level pairwise alignment renders as a deletion
    # immediately followed by an insertion. These tests pin the distinction.

    def test_mutually_exclusive_exons(self):
        """One internal exon swapped for a non-overlapping one, shared flanks.

        The replacement must not overlap the exon it replaces; an overlapping
        replacement is an alternative splice site, which
        ``test_overlapping_replacement_is_not_mxe`` covers.
        """
        iso = [[100, 200], [420, 470], [500, 600], [700, 800]]
        call = classify_splice_events(json.dumps(iso), CANON, "+")
        assert "mutually_exclusive_exons" in call.events
        # MXE supersedes the cassette call rather than being reported alongside it.
        assert "cassette_exon" not in call.events
        assert call.primary_event == "mutually_exclusive_exons"

    def test_mxe_survives_boundary_wobble_on_flanking_exons(self):
        """The ENO1-216 shape: a real MXE pair plus a few nt of end wobble.

        Long-read and annotation chains routinely differ by 2-3 nt at unrelated
        exon ends. Those pairs still overlap, so they are not skip/include events
        and must not break the one-skipped-one-included MXE rule. The swap here
        sits between two exactly-shared exons, which is what the flank test needs.
        """
        canon5 = json.dumps(
            [[100, 200], [300, 400], [500, 600], [700, 800], [900, 1000]]
        )
        iso = [[102, 200], [300, 400], [620, 680], [700, 800], [900, 1003]]
        call = classify_splice_events(json.dumps(iso), canon5, "+")
        assert "mutually_exclusive_exons" in call.events

    def test_mxe_flank_test_requires_exactly_shared_exons(self):
        """Documents a real limitation: wobble on the only flank suppresses MXE.

        The flank condition is exact-coordinate equality, so when the sole exon
        upstream of the swap differs by even 2 nt the pair is reported as a
        cassette event instead. Recorded as a known conservative failure mode --
        it under-calls MXE, it does not invent one.
        """
        iso = [[102, 200], [420, 470], [500, 600], [700, 800]]
        call = classify_splice_events(json.dumps(iso), CANON, "+")
        assert "mutually_exclusive_exons" not in call.events
        assert "cassette_exon" in call.events

    def test_two_swapped_exons_are_not_called_mxe(self):
        """Two skipped and two included exons is not a mutually exclusive pair."""
        iso = [[100, 200], [420, 470], [620, 680], [700, 800]]
        call = classify_splice_events(json.dumps(iso), CANON, "+")
        assert "mutually_exclusive_exons" not in call.events
        assert "cassette_exon" in call.events

    def test_overlapping_replacement_is_not_mxe(self):
        """An exon replaced by one that overlaps it is an alternative splice site."""
        iso = [[100, 200], [340, 400], [500, 600], [700, 800]]
        call = classify_splice_events(json.dumps(iso), CANON, "+")
        assert "mutually_exclusive_exons" not in call.events

    def test_mxe_requires_shared_flanks_on_both_sides(self):
        """A swap at the transcript edge is terminal-exon choice, not MXE."""
        iso = [[100, 200], [300, 400], [500, 600], [900, 1000]]
        call = classify_splice_events(json.dumps(iso), CANON, "+")
        assert "mutually_exclusive_exons" not in call.events
        assert "alternative_last_exon" in call.events


if __name__ == "__main__":
    unittest.main()
