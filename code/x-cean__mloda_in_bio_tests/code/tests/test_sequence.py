"""R1: the gene-symbol lookup must never silently take the first hit of any
species/review status, and the group must surface the curated annotation."""

from urllib.parse import unquote

import pandas as pd
import pytest
import responses

from bio_plugins.sequence import (
    AmbiguousGeneError,
    ProteinSequenceFeatureGroup,
    resolve_gene_symbol,
)

SEARCH_RE = "https://rest.uniprot.org/uniprotkb/search"


def _search_result(accession, organism, name):
    return {
        "primaryAccession": accession,
        "organism": {"scientificName": organism},
        "proteinDescription": {
            "recommendedName": {"fullName": {"value": name}}
        },
    }


def _entry(accession, sequence, reviewed=True, features=None):
    return {
        "primaryAccession": accession,
        "entryType": "UniProtKB reviewed (Swiss-Prot)" if reviewed
        else "UniProtKB unreviewed (TrEMBL)",
        "sequence": {"value": sequence},
        "organism": {"scientificName": "Homo sapiens"},
        "proteinDescription": {
            "recommendedName": {"fullName": {"value": "RNA-binding protein FUS"}}
        },
        "features": features or [],
    }


@responses.activate
def test_symbol_query_filters_reviewed_and_organism():
    responses.get(
        SEARCH_RE,
        json={"results": [_search_result("P35637", "Homo sapiens", "FUS")]},
    )
    candidates = resolve_gene_symbol("FUS", organism_id="9606")

    sent = unquote(responses.calls[0].request.url)
    assert "gene:FUS AND reviewed:true AND organism_id:9606" in sent
    assert candidates == [
        {"accession": "P35637", "organism": "Homo sapiens", "name": "FUS"}
    ]


@responses.activate
def test_ambiguous_symbol_raises_with_candidate_list():
    responses.get(
        SEARCH_RE,
        json={"results": [
            _search_result("P35637", "Homo sapiens", "FUS human"),
            _search_result("P56959", "Mus musculus", "FUS mouse"),
        ]},
    )
    data = pd.DataFrame({"gene_id": ["FUS"]})
    with pytest.raises(AmbiguousGeneError) as excinfo:
        ProteinSequenceFeatureGroup.calculate_feature(data, [])
    assert "P35637" in str(excinfo.value)
    assert "P56959" in str(excinfo.value)


@responses.activate
def test_zero_hits_raises_not_none_row():
    responses.get(SEARCH_RE, json={"results": []})
    data = pd.DataFrame({"gene_id": ["NOSUCHGENE"]})
    with pytest.raises(ValueError, match="No reviewed UniProt entry"):
        ProteinSequenceFeatureGroup.calculate_feature(data, [])


@responses.activate
def test_accession_path_populates_annotation_columns():
    features = [{"type": "Domain", "location": {"start": {"value": 285},
                                                "end": {"value": 371}},
                 "description": "RRM"}]
    responses.get(
        "https://rest.uniprot.org/uniprotkb/P35637",
        json=_entry("P35637", "MASNDY", features=features),
    )
    data = pd.DataFrame({"gene_id": ["FUS"], "uniprot_query": ["P35637"]})
    out = ProteinSequenceFeatureGroup.calculate_feature(data, [])

    row = out.iloc[0]
    assert row["protein_sequence"] == "MASNDY"
    assert row["uniprot_id"] == "P35637"
    assert row["protein_name"] == "RNA-binding protein FUS"
    assert row["organism_name"] == "Homo sapiens"
    assert row["reviewed"] is True or row["reviewed"] == True  # noqa: E712
    assert row["uniprot_features"] == features


def test_group_provides_the_new_annotation_features():
    for name in ["protein_sequence", "uniprot_id", "protein_name",
                 "organism_name", "reviewed", "uniprot_features"]:
        assert ProteinSequenceFeatureGroup.match_feature_group_criteria(name)
    assert not ProteinSequenceFeatureGroup.match_feature_group_criteria("gene_id")
