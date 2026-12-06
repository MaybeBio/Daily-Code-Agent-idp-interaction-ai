"""Single cached MobiDB fetch shared across FeatureGroups.

One GET returns ~180 keys per protein. The pipeline reads:
- prediction-disorder-mobidb_lite  -> panel 1 consensus curve (per-residue scores)
- prediction-plddt-alphafold       -> folded-region shading (regions)
- prediction-low_complexity-seg    -> panel 6 SEG reference marks (regions)
- homology-domain-pfam             -> silent domain-track cross-check, never drawn
- curated-phase_separation-*       -> header flag (PhasePro / PhaSePDB curation)

Because the raw response is cached by accession, any number of groups can
call fetch_mobidb without a second network hit.
"""

from ._cache import cached_get_json

MOBIDB_URL = "https://mobidb.org/api/download?acc={accession}&format=json"

# MobiDB appends these two suffixes across most of its namespaces
# (curated-disorder-merge, homology-domain-merge, prediction-disorder-priority,
# curated-phase_separation-merge, ...) for its own aggregation of the
# underlying sources. They are not source databases. Counting them as sources
# doubled the apparent independent support behind the header's curated
# phase-separation flag: P35637 lists merge/phasepdb/phasepro/priority, which
# is two real curations (PhaSePDB, PhasePro), not four.
AGGREGATE_SUFFIXES = frozenset({"merge", "priority"})


def fetch_mobidb(accession):
    """Return the full MobiDB record for an accession (raises FetchError)."""
    return cached_get_json(
        "mobidb", accession, MOBIDB_URL.format(accession=accession)
    )
