from urllib.parse import quote

import pandas as pd
from mloda.provider import FeatureGroup

from ._cache import cached_get_json

SEARCH_URL = (
    "https://rest.uniprot.org/uniprotkb/search"
    "?query={query}&format=json&size=10"
    "&fields=accession,id,protein_name,organism_name"
)
ENTRY_URL = "https://rest.uniprot.org/uniprotkb/{accession}?format=json"


class AmbiguousGeneError(ValueError):
    """A gene symbol matched more than one reviewed UniProt entry."""

    def __init__(self, gene_id, candidates):
        self.gene_id = gene_id
        self.candidates = candidates
        lines = "\n".join(
            f"  {c['accession']:<10} {c['organism']:<35} {c['name']}"
            for c in candidates
        )
        super().__init__(
            f"Gene symbol {gene_id!r} matches {len(candidates)} reviewed UniProt"
            f" entries:\n{lines}\n"
            f"Rerun with a UniProt accession, or add an organism filter."
        )


def _protein_name(record):
    """Recommended full name, else the first submitted name, else None.

    Search results and full entries share the proteinDescription shape, so
    both paths read names through here.
    """
    description = record.get("proteinDescription", {})
    return (
        description.get("recommendedName", {}).get("fullName", {}).get("value")
        or (description.get("submissionNames") or [{}])[0]
        .get("fullName", {})
        .get("value")
    )


def resolve_gene_symbol(gene_id, organism_id=None):
    """Search reviewed UniProt entries for a gene symbol.

    Returns a list of candidate dicts (accession, organism, name). The
    reviewed:true filter is not optional: an unfiltered symbol search
    silently resolves to the first hit of any species and review status
    (gene:FUS alone returns an unreviewed Lates calcarifer entry).
    """
    query = f"gene:{gene_id} AND reviewed:true"
    if organism_id:
        query += f" AND organism_id:{organism_id}"

    cache_key = f"{gene_id}_{organism_id or 'any'}"
    data = cached_get_json(
        "uniprot_search", cache_key, SEARCH_URL.format(query=quote(query))
    )

    candidates = []
    for result in data.get("results", []):
        candidates.append(
            {
                "accession": result["primaryAccession"],
                "organism": result.get("organism", {}).get("scientificName", "?"),
                "name": _protein_name(result) or "?",
            }
        )
    return candidates


def fetch_entry(accession):
    """Fetch (or read from cache) the full UniProt entry for an accession."""
    return cached_get_json(
        "uniprot", accession, ENTRY_URL.format(accession=quote(str(accession)))
    )


class ProteinSequenceFeatureGroup(FeatureGroup):
    """
    Given a Gene Name or UniProt ID, fetches the sequence and the curated
    annotation (protein name, organism, review status, features array) from
    UniProt. A failed lookup raises; it never emits a None row.
    """

    @classmethod
    def match_feature_group_criteria(cls, feature_name: str, *args, **kwargs) -> bool:
        return feature_name in [
            "protein_sequence",
            "uniprot_id",
            "protein_name",
            "organism_name",
            "reviewed",
            "uniprot_features",
        ]

    def input_features(self, options, feature_name):
        from mloda.user import Feature
        return getattr(options, "input_features", {Feature(name="gene_id")})

    @classmethod
    def calculate_feature(cls, data: pd.DataFrame, features: list) -> pd.DataFrame:
        has_uids = "uniprot_query" in data.columns
        has_organism = "organism_id" in data.columns

        columns = {
            "protein_sequence": [],
            "uniprot_id": [],
            "protein_name": [],
            "organism_name": [],
            "reviewed": [],
            "uniprot_features": [],
        }

        for _, row in data.iterrows():
            gene_id = row["gene_id"]
            uid_input = row["uniprot_query"] if has_uids else None
            organism_id = row["organism_id"] if has_organism else None
            if pd.isna(organism_id):
                organism_id = None

            if pd.notna(uid_input):
                accession = str(uid_input)
            else:
                candidates = resolve_gene_symbol(gene_id, organism_id)
                if not candidates:
                    raise ValueError(
                        f"No reviewed UniProt entry matches gene symbol {gene_id!r}"
                        + (f" for organism_id {organism_id}" if organism_id else "")
                        + "."
                    )
                if len(candidates) > 1:
                    raise AmbiguousGeneError(gene_id, candidates)
                accession = candidates[0]["accession"]

            entry = fetch_entry(accession)
            try:
                sequence = entry["sequence"]["value"]
            except KeyError:
                raise ValueError(f"UniProt entry {accession} carries no sequence.")

            protein_name = _protein_name(entry) or gene_id
            organism_name = entry.get("organism", {}).get("scientificName", "?")
            reviewed = entry.get("entryType") == "UniProtKB reviewed (Swiss-Prot)"

            columns["protein_sequence"].append(sequence)
            columns["uniprot_id"].append(entry.get("primaryAccession", accession))
            columns["protein_name"].append(protein_name)
            columns["organism_name"].append(organism_name)
            columns["reviewed"].append(reviewed)
            columns["uniprot_features"].append(entry.get("features", []))

            print(
                f"Fetched {accession}: {protein_name} ({organism_name}), "
                f"{len(sequence)} aa, reviewed={reviewed}, "
                f"{len(entry.get('features', []))} curated features"
            )

        for name, values in columns.items():
            data[name] = values
        return data
