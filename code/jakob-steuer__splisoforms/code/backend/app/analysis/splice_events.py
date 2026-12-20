"""
Transcript-level alternative-splicing event classification.

Classifies how a non-canonical isoform's exon chain differs from its gene's
designated canonical isoform, using the genomic exon intervals stored in
``isoforms.exons_json`` and the gene's strand.

Why this exists
---------------
A protein-level difference between an isoform and its canonical does not say
*what kind of splicing event* produced it.  That matters because some variation
attributed to "alternative splicing" is in fact alternative promoter / first-exon
use, which is a different biological mechanism and must be reported as such.  This
module makes that distinction explicit via ``promoter_driven``.

Scope and caveats
-----------------
* ``exons_json`` holds **transcript** exons (UTRs included), not CDS exons.  Event
  types here are therefore transcript-level annotations and do **not** map 1:1 onto
  protein-level residue differences.  An isoform can carry a cassette-exon event
  that is entirely within a UTR and so changes no residue.
* Classification is purely coordinate-based.  It does not use SQANTI categories,
  which exist only for the ccRCC source (GENCODE rows are tagged ``reference`` and
  breast-cancer rows carry only a coarse ``novel``/``FSM`` label).  SQANTI is
  therefore usable as corroboration, not as the primary call.
* A transcript whose exon chain is identical to the canonical's yields
  ``no_exon_difference``.  That is not an error: such isoforms exist in the data
  because the protein-level record was deduplicated by sequence md5 while the
  transcript coordinates still differ in ways invisible at this resolution, or
  because the difference lies in a translation start rather than in splicing.
  The classical progesterone-receptor PR-A isoform is exactly this case: it arises
  from an internal translation start on the PR-B mRNA, so it is not a separate
  transcript and cannot be represented as a splicing event at all.

References
----------
Event nomenclature follows the conventional five-class scheme (Wang et al.,
Nature 2008): cassette exon, intron retention, alternative 5' splice site,
alternative 3' splice site, mutually exclusive exons; extended here with
alternative first/last exon, which the conventional scheme folds into promoter and
polyadenylation choice respectively.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from typing import Iterable, List, Optional, Sequence, Set, Tuple

Exon = Tuple[int, int]

# Boundary shifts at or below this many nucleotides are treated as annotation
# noise rather than a genuine alternative splice site.  Transcript-end wobble of a
# few bases is pervasive in long-read assemblies.
BOUNDARY_TOLERANCE_NT = 10


@dataclass
class SpliceEventCall:
    """Outcome of comparing one isoform's exon chain to its canonical's."""

    events: Set[str] = field(default_factory=set)
    primary_event: str = "unclassified"
    promoter_driven: bool = False
    n_exons_isoform: int = 0
    n_exons_canonical: int = 0
    n_shared_exons: int = 0
    n_isoform_only_exons: int = 0
    n_canonical_only_exons: int = 0
    notes: List[str] = field(default_factory=list)

    # The two exons forming a mutually exclusive pair, when one was found: the
    # canonical exon that is absent from the isoform, and the isoform exon that
    # replaces it. Carried so a viewer can draw the pair as one event instead of
    # as an unrelated skip and insertion, which is what makes an MXE read as
    # "exon skipped, then novel exon included" on screen.
    mxe_skipped: Optional[Exon] = None
    mxe_included: Optional[Exon] = None

    @property
    def events_str(self) -> str:
        return ";".join(sorted(self.events)) if self.events else "none"


# Priority used to pick a single ``primary_event`` for tabulation.  Ordered by how
# much the event is expected to reshape the protein, most disruptive first.
_EVENT_PRIORITY: Tuple[str, ...] = (
    "intron_retention",
    "mutually_exclusive_exons",
    "cassette_exon",
    "alternative_first_exon",
    "alternative_last_exon",
    "alternative_5_prime_splice_site",
    "alternative_3_prime_splice_site",
    "exon_boundary_shift",
    "no_exon_difference",
)


def parse_exons(exons_json: Optional[str]) -> List[Exon]:
    """Parse an ``exons_json`` payload into sorted, merged genomic intervals.

    Returns intervals ascending by genomic start, regardless of strand.  Returns an
    empty list for null / empty / malformed input rather than raising, because a
    handful of rows in the database carry ``[]``.
    """
    if not exons_json:
        return []
    try:
        raw = json.loads(exons_json)
    except (ValueError, TypeError):
        return []
    out: List[Exon] = []
    for item in raw or []:
        try:
            start, end = int(item[0]), int(item[1])
        except (TypeError, ValueError, IndexError):
            continue
        if end < start:
            start, end = end, start
        out.append((start, end))
    out.sort()
    return _merge_overlaps(out)


def _merge_overlaps(exons: Sequence[Exon]) -> List[Exon]:
    """Merge exons that overlap or abut, which occasionally occurs in assemblies."""
    merged: List[Exon] = []
    for start, end in exons:
        if merged and start <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def _transcriptional_order(exons: Sequence[Exon], strand: Optional[str]) -> List[Exon]:
    """Return exons in 5'->3' transcriptional order for the given strand."""
    ordered = list(exons)
    if (strand or "+").strip() in {"-", "-1", "minus"}:
        ordered = ordered[::-1]
    return ordered


def _close(a: int, b: int, tol: int = BOUNDARY_TOLERANCE_NT) -> bool:
    return abs(a - b) <= tol


def _introns(exons: Sequence[Exon]) -> List[Exon]:
    """Genomic intervals between consecutive exons, ascending by coordinate."""
    return [
        (exons[i][1] + 1, exons[i + 1][0] - 1)
        for i in range(len(exons) - 1)
        if exons[i + 1][0] - exons[i][1] > 1
    ]


def _overlaps(a: Exon, b: Exon) -> bool:
    return a[0] <= b[1] and b[0] <= a[1]


def _contains(outer: Exon, inner: Exon) -> bool:
    return outer[0] <= inner[0] and outer[1] >= inner[1]


def detect_mutually_exclusive(
    iso_exons: Sequence[Sequence[int]],
    can_exons: Sequence[Sequence[int]],
    strand: Optional[str],
) -> Optional[Tuple[Exon, Exon]]:
    """Return a mutually exclusive pair as ``(skipped canonical, included isoform)``.

    One internal canonical exon absent from the isoform, one internal isoform exon
    absent from the canonical, the two not overlapping each other, and a shared exon
    on each side of both.  Returns ``None`` when no such pair exists.

    This is the single definition of "mutually exclusive" in the codebase:
    :func:`classify_splice_events` and the isoform-profile exon badges both call it,
    so the API, the gene-page track and the badge chips cannot disagree about whether
    an isoform carries an MXE.  Reporting one as an unrelated skip plus an unrelated
    insertion is the misreading that this single shared definition exists to prevent.

    Accepts parsed intervals (tuples or lists), ascending by genomic start.
    """
    iso = [(int(e[0]), int(e[1])) for e in iso_exons]
    can = [(int(e[0]), int(e[1])) for e in can_exons]
    if len(iso) < 3 or len(can) < 3:
        return None

    iso_t = _transcriptional_order(iso, strand)
    can_t = _transcriptional_order(can, strand)

    skipped = [e for e in can_t[1:-1] if not any(_overlaps(e, f) for f in iso)]
    included = [e for e in iso_t[1:-1] if not any(_overlaps(e, f) for f in can)]
    if len(skipped) != 1 or len(included) != 1:
        return None
    if _overlaps(skipped[0], included[0]):
        return None

    shared = set(iso) & set(can)
    lo = min(skipped[0][0], included[0][0])
    hi = max(skipped[0][1], included[0][1])
    if any(e[1] < lo for e in shared) and any(e[0] > hi for e in shared):
        return skipped[0], included[0]
    return None


def classify_splice_events(
    isoform_exons_json: Optional[str],
    canonical_exons_json: Optional[str],
    strand: Optional[str],
) -> SpliceEventCall:
    """Classify the exon-chain difference between an isoform and its canonical.

    Both arguments are raw ``exons_json`` strings as stored on ``isoforms``.
    ``strand`` comes from ``genes.strand`` and is used only to decide which exon is
    transcriptionally first, which is what separates a promoter choice from a
    polyadenylation choice.
    """
    iso = parse_exons(isoform_exons_json)
    can = parse_exons(canonical_exons_json)

    call = SpliceEventCall(
        n_exons_isoform=len(iso),
        n_exons_canonical=len(can),
    )

    if not iso or not can:
        call.primary_event = "unclassified"
        call.notes.append("missing exon coordinates for isoform or canonical")
        return call

    iso_set, can_set = set(iso), set(can)
    shared_exact = iso_set & can_set
    call.n_shared_exons = len(shared_exact)
    call.n_isoform_only_exons = len(iso_set - can_set)
    call.n_canonical_only_exons = len(can_set - iso_set)

    if not (iso_set - can_set) and not (can_set - iso_set):
        call.events.add("no_exon_difference")
        call.primary_event = "no_exon_difference"
        call.notes.append(
            "exon chains identical; any protein difference arises from something "
            "other than exon structure, e.g. an alternative translation start"
        )
        return call

    iso_t = _transcriptional_order(iso, strand)
    can_t = _transcriptional_order(can, strand)

    # ---- intron retention -------------------------------------------------
    # An isoform exon that fully spans a canonical intron merges two canonical
    # exons; that is retention of that intron.
    can_introns = _introns(can)
    for exon in iso:
        for intron in can_introns:
            if _contains(exon, intron):
                call.events.add("intron_retention")
                break

    # ---- cassette exons ---------------------------------------------------
    # Internal exons present in one chain and absent (no overlap at all) from the
    # other.  Restricting to internal exons keeps terminal-exon choice out of this
    # class, where it belongs to the first/last-exon events below.
    can_internal = can_t[1:-1] if len(can_t) > 2 else []
    iso_internal = iso_t[1:-1] if len(iso_t) > 2 else []

    skipped = [e for e in can_internal if not any(_overlaps(e, f) for f in iso)]
    included = [e for e in iso_internal if not any(_overlaps(e, f) for f in can)]
    if skipped or included:
        call.events.add("cassette_exon")

    # ---- mutually exclusive exons ----------------------------------------
    # One skipped canonical internal exon and one included isoform internal exon
    # that do not overlap each other but sit between the same shared flanks.
    # The rule itself lives in detect_mutually_exclusive, which the isoform-profile
    # badges also call, so the two can never drift apart.
    pair = detect_mutually_exclusive(iso, can, strand)
    if pair is not None:
        call.events.add("mutually_exclusive_exons")
        call.events.discard("cassette_exon")
        call.mxe_skipped, call.mxe_included = pair

    # ---- terminal exon choice --------------------------------------------
    # "Alternative first exon" means the transcriptionally first exons do not
    # overlap at all: a different transcription start, i.e. a promoter choice.
    if not _overlaps(iso_t[0], can_t[0]):
        call.events.add("alternative_first_exon")
    if not _overlaps(iso_t[-1], can_t[-1]):
        call.events.add("alternative_last_exon")

    # ---- alternative splice sites ----------------------------------------
    # For exon pairs that overlap, a shifted acceptor (5' end in transcriptional
    # terms) or donor (3' end) is an alternative splice site.  Terminal boundaries
    # are transcript ends, not splice sites, so they are excluded.
    minus = (strand or "+").strip() in {"-", "-1", "minus"}
    for i, iexon in enumerate(iso_t):
        for j, cexon in enumerate(can_t):
            if not _overlaps(iexon, cexon):
                continue
            iso_first, iso_last = i == 0, i == len(iso_t) - 1
            can_first, can_last = j == 0, j == len(can_t) - 1
            # Transcriptional 5' boundary of each exon.
            i5, i3 = (iexon[1], iexon[0]) if minus else (iexon[0], iexon[1])
            c5, c3 = (cexon[1], cexon[0]) if minus else (cexon[0], cexon[1])
            if not iso_first and not can_first and not _close(i5, c5):
                call.events.add("alternative_3_prime_splice_site")
            if not iso_last and not can_last and not _close(i3, c3):
                call.events.add("alternative_5_prime_splice_site")

    if not call.events:
        # Chains differ but no named class fired: boundary wobble only.
        call.events.add("exon_boundary_shift")

    # ---- promoter-driven flag --------------------------------------------
    # Set when the ONLY difference is the transcriptionally first exon and every
    # downstream exon matches exactly.  This is the honest label for PGR/ESR-type
    # variation that is often loosely called alternative splicing.
    downstream_identical = iso_t[1:] == can_t[1:]
    if downstream_identical and iso_t[0] != can_t[0]:
        call.promoter_driven = True
        call.events = {"alternative_first_exon"}
        call.notes.append(
            "only the transcriptionally first exon differs; downstream exon chain "
            "is identical, so this is alternative promoter / first-exon use rather "
            "than a splicing event within the body of the transcript"
        )

    for candidate in _EVENT_PRIORITY:
        if candidate in call.events:
            call.primary_event = candidate
            break

    return call


def summarise_event_counts(calls: Iterable[SpliceEventCall]) -> dict:
    """Tally primary events and the promoter flag across many calls."""
    counts: dict = {}
    promoter = 0
    for call in calls:
        counts[call.primary_event] = counts.get(call.primary_event, 0) + 1
        promoter += int(call.promoter_driven)
    return {"primary_event_counts": counts, "promoter_driven": promoter}
