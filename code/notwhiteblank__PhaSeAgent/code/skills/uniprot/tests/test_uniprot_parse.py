import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import uniprot_parse


def make_entry(**overrides):
    entry = {
        "primaryAccession": "P04637",
        "secondaryAccessions": ["Q15086", "Q15087"],
        "uniProtkbId": "P53_HUMAN",
        "entryType": "UniProtKB reviewed (Swiss-Prot)",
        "proteinExistence": "1: Evidence at protein level",
        "annotationScore": 5.0,
        "organism": {
            "scientificName": "Homo sapiens",
            "commonName": "Human",
            "taxonId": 9606,
            "lineage": ["Eukaryota", "Metazoa", "Chordata", "Homo"],
        },
        "proteinDescription": {
            "recommendedName": {"fullName": {"value": "Cellular tumor antigen p53"}}
        },
        "genes": [{"geneName": {"value": "TP53"}, "synonyms": [{"value": "P53"}]}],
        "entryAudit": {
            "firstPublicDate": "1987-08-13",
            "lastAnnotationUpdateDate": "2026-06-10",
            "lastSequenceUpdateDate": "2009-11-24",
            "entryVersion": 314,
            "sequenceVersion": 4,
        },
        "sequence": {
            "value": "M" * 393,
            "length": 393,
            "molWeight": 43653,
            "crc64": "AD5C149FD8106131",
            "md5": "deadbeef",
        },
        "keywords": [],
        "comments": [],
        "features": [],
        "references": [],
        "uniProtKBCrossReferences": [],
    }
    entry.update(overrides)
    return entry


def test_fasta_reviewed_header():
    entry = make_entry()
    header = uniprot_parse.render_fasta(entry).split("\n")[0]
    assert header == (
        ">sp|P04637|P53_HUMAN Cellular tumor antigen p53 "
        "OS=Homo sapiens OX=9606 GN=TP53 PE=1 SV=4"
    )


def test_fasta_unreviewed_prefix():
    entry = make_entry(entryType="UniProtKB unreviewed (TrEMBL)")
    header = uniprot_parse.render_fasta(entry).split("\n")[0]
    assert header.startswith(">tr|")


def test_fasta_no_genes_omits_gn():
    entry = make_entry()
    entry.pop("genes", None)
    header = uniprot_parse.render_fasta(entry).split("\n")[0]
    assert "GN=" not in header
    assert header == (
        ">sp|P04637|P53_HUMAN Cellular tumor antigen p53 "
        "OS=Homo sapiens OX=9606 PE=1 SV=4"
    )


def test_fasta_pe_parse_from_description():
    entry = make_entry(proteinExistence="5: Uncertain")
    header = uniprot_parse.render_fasta(entry).split("\n")[0]
    assert "PE=5" in header


def test_fasta_sequence_wrap_and_trailing_newline():
    entry = make_entry()
    entry["sequence"] = {"value": "A" * 61, "length": 61, "molWeight": 6000, "crc64": "X"}
    fasta = uniprot_parse.render_fasta(entry)
    body = fasta.split("\n")[1:]
    assert body[0] == "A" * 60
    assert body[1] == "A"
    assert fasta.endswith("\n")


def test_fasta_name_fallback_to_submitted():
    entry = make_entry()
    entry["proteinDescription"] = {"submittedNames": [{"fullName": {"value": "Submitted name"}}]}
    header = uniprot_parse.render_fasta(entry).split("\n")[0]
    assert header == (
        ">sp|P04637|P53_HUMAN Submitted name "
        "OS=Homo sapiens OX=9606 GN=TP53 PE=1 SV=4"
    )


def test_title_block_table_rows():
    md = uniprot_parse.render_markdown(make_entry())
    assert md.startswith("# Cellular tumor antigen p53\n")
    assert "| Accession | P04637 |" in md
    assert "| Secondary accessions | Q15086, Q15087 |" in md
    assert "| Entry name | P53_HUMAN |" in md
    assert "| Status | Reviewed (Swiss-Prot) |" in md
    assert "| Organism | Homo sapiens (Human) (taxon: 9606) |" in md
    assert "| Genes | TP53 (synonyms: P53) |" in md
    assert "| Protein existence | 1: Evidence at protein level |" in md
    assert "| Annotation score | 5.0 |" in md


def test_names_and_taxonomy_section():
    entry = make_entry()
    entry["proteinDescription"] = {
        "recommendedName": {
            "fullName": {"value": "Cellular tumor antigen p53"},
            "shortNames": [{"value": "p53"}],
            "ecNumber": "1.2.3.4",
        },
        "alternativeNames": [
            {"fullName": {"value": "Antigen NY-CO-13"}},
            {"fullName": {"value": "Phosphoprotein p53"}},
        ],
        "orfNames": [{"value": "TP53orf"}],
        "submittedNames": [{"fullName": {"value": "Submitted name"}}],
    }
    md = uniprot_parse.render_markdown(entry)
    assert "## Names & Taxonomy" in md
    assert "**Recommended name:** Cellular tumor antigen p53 (p53) (EC:1.2.3.4)" in md
    assert "**Alternative names:** Antigen NY-CO-13; Phosphoprotein p53" in md
    assert "**ORF names:** TP53orf" in md
    assert "**Submitted names:** Submitted name" in md
    assert "**Gene names:** TP53 (synonyms: P53)" in md
    assert "**Organism:** Homo sapiens (Human)" in md
    assert "**Lineage:** Eukaryota > Metazoa > Chordata > Homo" in md
    assert "**Taxon ID:** 9606" in md


def test_function_text_rendered_verbatim():
    text = "Multifunctional transcription factor (PubMed:11025664, PubMed:12524540)"
    entry = make_entry(comments=[{"commentType": "FUNCTION", "texts": [{"value": text}]}])
    md = uniprot_parse.render_markdown(entry)
    assert "## Function" in md
    assert "**Function**" in md
    assert text in md


def test_function_text_with_molecule_prefix():
    entry = make_entry(
        comments=[
            {
                "commentType": "FUNCTION",
                "texts": [{"value": "Isoform-specific role."}],
                "molecule": "Isoform 2",
            }
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "**[Isoform 2]** Isoform-specific role." in md


def test_catalytic_activity_rendering():
    entry = make_entry(
        comments=[
            {
                "commentType": "CATALYTIC ACTIVITY",
                "reaction": {
                    "name": "L-serine + H2O = D-serine",
                    "ecNumber": "3.1.3.3",
                    "reactionCrossReferences": [{"database": "Rhea", "id": "RHEA:12345"}],
                },
            }
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "**Catalytic activity**" in md
    assert "- L-serine + H2O = D-serine (EC:3.1.3.3) [Rhea:RHEA:12345]" in md


def test_cofactor_rendering_with_note():
    entry = make_entry(
        comments=[
            {
                "commentType": "COFACTOR",
                "cofactors": [
                    {
                        "name": "Zn(2+)",
                        "cofactorCrossReference": {"database": "ChEBI", "id": "CHEBI:29105"},
                    }
                ],
                "note": {"texts": [{"value": "Binds 1 zinc ion per subunit."}]},
            }
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "**Cofactor**" in md
    assert "- Zn(2+) (ChEBI:CHEBI:29105)" in md
    assert "Note: Binds 1 zinc ion per subunit." in md


def test_subcellular_location_rows_and_note():
    entry = make_entry(
        comments=[
            {
                "commentType": "SUBCELLULAR LOCATION",
                "subcellularLocations": [
                    {"location": {"value": "Cytoplasm"}},
                    {
                        "location": {"value": "Membrane"},
                        "topology": {"value": "Single-pass type I membrane protein"},
                    },
                ],
                "note": {"texts": [{"value": "Some note."}]},
            }
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## Subcellular location" in md
    assert "- Cytoplasm" in md
    assert "- Membrane; Single-pass type I membrane protein" in md
    assert "Note: Some note." in md


def test_tissue_specificity_and_induction():
    entry = make_entry(
        comments=[
            {"commentType": "TISSUE SPECIFICITY", "texts": [{"value": "Found in all tissues."}]},
            {"commentType": "INDUCTION", "texts": [{"value": "Induced by DNA damage."}]},
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## Expression" in md
    assert "**Tissue specificity:** Found in all tissues." in md
    assert "**Induction:** Induced by DNA damage." in md


def test_interaction_table_rows():
    entry = make_entry(
        comments=[
            {
                "commentType": "INTERACTION",
                "interactions": [
                    {
                        "interactantOne": {"uniProtKBAccession": "P04637", "intActId": "EBI-366083"},
                        "interactantTwo": {
                            "uniProtKBAccession": "P00519",
                            "geneName": "ABL1",
                            "intActId": "EBI-375543",
                        },
                        "numberOfExperiments": 2,
                        "organismDiffer": False,
                    },
                    {
                        "interactantOne": {"uniProtKBAccession": "P04637", "intActId": "EBI-366083"},
                        "interactantTwo": {
                            "uniProtKBAccession": "Q13155",
                            "intActId": "EBI-745226",
                        },
                        "numberOfExperiments": 3,
                        "organismDiffer": True,
                    },
                ],
            }
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## Interaction" in md
    assert "**Binary interactions**" in md
    assert "| Interactor | Gene | IntAct ID | Experiments | Organism differs |" in md
    assert "| P00519 | ABL1 | EBI-375543 | 2 | no |" in md
    assert "| Q13155 | - | EBI-745226 | 3 | yes |" in md


def test_subunit_text_rendering():
    entry = make_entry(
        comments=[{"commentType": "SUBUNIT", "texts": [{"value": "Interacts with MDM2."}]}]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "**Subunit**" in md
    assert "Interacts with MDM2." in md


def test_helix_feature_in_structure_table():
    entry = make_entry(
        features=[
            {
                "type": "Helix",
                "location": {"start": {"value": 5, "modifier": "EXACT"}, "end": {"value": 7, "modifier": "EXACT"}},
                "description": "",
                "evidences": [{"evidenceCode": "ECO:0007829", "source": "PDB", "id": "5HOU"}],
            }
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## Structure" in md
    assert "| Helix | 5-7 | - | - | PDB:5HOU |" in md


def test_domain_similarity_and_feature_table():
    entry = make_entry(
        comments=[
            {"commentType": "DOMAIN", "texts": [{"value": "The transactivation domain."}]},
            {"commentType": "SIMILARITY", "texts": [{"value": "Belongs to the p53 family."}]},
        ],
        features=[
            {
                "type": "Region",
                "location": {"start": {"value": 1, "modifier": "EXACT"}, "end": {"value": 42, "modifier": "EXACT"}},
                "description": "Transactivation",
                "featureId": "PRO_0000185705",
            },
            {
                "type": "Motif",
                "location": {"start": {"value": 100, "modifier": "EXACT"}, "end": {"value": 200, "modifier": "EXACT"}},
                "description": "Nuclear export",
            },
        ],
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## Family & Domains" in md
    assert "**Domain**" in md
    assert "The transactivation domain." in md
    assert "**Similarity**" in md
    assert "Belongs to the p53 family." in md
    assert "| Region | 1-42 | Transactivation | PRO_0000185705 | - |" in md
    assert "| Motif | 100-200 | Nuclear export | - | - |" in md


def test_disease_full_render_and_note_only():
    entry = make_entry(
        comments=[
            {
                "commentType": "DISEASE",
                "disease": {
                    "diseaseId": "Esophageal cancer",
                    "diseaseAccession": "DI-01537",
                    "acronym": "ESCR",
                    "description": "A malignancy of the esophagus.",
                    "diseaseCrossReference": {"database": "MIM", "id": "133239"},
                },
                "note": {"texts": [{"value": "The disease is caused by variants."}]},
            },
            {"commentType": "DISEASE", "note": {"texts": [{"value": "Only a note."}]}},
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## Pathology" in md
    assert "**Diseases**" in md
    assert "**Esophageal cancer (ESCR, DI-01537)** [MIM:133239]" in md
    assert "A malignancy of the esophagus." in md
    assert "Note: The disease is caused by variants." in md
    assert "Note: Only a note." in md


def test_disease_missing_acronym():
    entry = make_entry(
        comments=[
            {
                "commentType": "DISEASE",
                "disease": {
                    "diseaseId": "Some disease",
                    "diseaseAccession": "DI-99999",
                    "description": "Desc.",
                },
            }
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "**Some disease (DI-99999)**" in md


def test_natural_variant_table_cell():
    entry = make_entry(
        features=[
            {
                "type": "Natural variant",
                "location": {"start": {"value": 175, "modifier": "EXACT"}, "end": {"value": 175, "modifier": "EXACT"}},
                "description": "in sporadic cancer",
                "featureId": "VAR_000001",
                "alternativeSequence": {"originalSequence": "Q", "alternativeSequences": ["H"]},
            }
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## Pathology" in md
    assert "| Natural variant | 175 | in sporadic cancer (Q -> H) | VAR_000001 | - |" in md


def test_mutagenesis_table_cell():
    entry = make_entry(
        features=[
            {
                "type": "Mutagenesis",
                "location": {"start": {"value": 15, "modifier": "EXACT"}, "end": {"value": 15, "modifier": "EXACT"}},
                "description": "Loss of interaction",
                "alternativeSequence": {"originalSequence": "S", "alternativeSequences": ["A"]},
                "evidences": [{"evidenceCode": "ECO:0000269", "source": "PubMed", "id": "17967874"}],
            }
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "| Mutagenesis | 15 | Loss of interaction (S -> A) | - | PubMed:17967874 |" in md


def test_position_formatting_variants():
    entry = make_entry(
        features=[
            {
                "type": "Region",
                "location": {"start": {"value": 1, "modifier": "EXACT"}, "end": {"value": 393, "modifier": "EXACT"}},
                "description": "full range",
            },
            {
                "type": "Region",
                "location": {"start": {"value": None, "modifier": "UNKNOWN"}, "end": {"value": 393, "modifier": "EXACT"}},
                "description": "unknown start",
            },
            {
                "type": "Region",
                "location": {"start": {"value": 1, "modifier": "BEYOND"}, "end": {"value": 393, "modifier": "EXACT"}},
                "description": "beyond start",
            },
            {
                "type": "Region",
                "location": {"start": {"value": 1, "modifier": "EXACT"}, "end": {"value": 393, "modifier": "BEYOND"}},
                "description": "beyond end",
            },
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "| Region | 1-393 | full range | - | - |" in md
    assert "| Region | ?-393 | unknown start | - | - |" in md
    assert "| Region | <1-393 | beyond start | - | - |" in md
    assert "| Region | 1->393 | beyond end | - | - |" in md


def test_sequence_section_length_isoforms_and_fence():
    seq = "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGPDE"[:60]
    entry = make_entry()
    entry["sequence"] = {
        "value": seq,
        "length": 60,
        "molWeight": 43653,
        "crc64": "AD5C149FD8106131",
    }
    entry["comments"] = [
        {
            "commentType": "ALTERNATIVE PRODUCTS",
            "events": ["Alternative promoter usage", "Alternative splicing"],
            "isoforms": [
                {
                    "name": {"value": "1"},
                    "synonyms": [{"value": "p53"}],
                    "isoformIds": ["P04637-1"],
                    "isoformSequenceStatus": "Displayed",
                },
                {
                    "name": {"value": "2"},
                    "synonyms": [{"value": "p53beta"}],
                    "isoformIds": ["P04637-2"],
                    "sequenceIds": ["VSP_006535", "VSP_006536"],
                    "isoformSequenceStatus": "Described",
                },
            ],
        }
    ]
    entry["features"] = [
        {
            "type": "Sequence conflict",
            "location": {"start": {"value": 5, "modifier": "EXACT"}, "end": {"value": 5, "modifier": "EXACT"}},
            "description": "in a different strain",
        }
    ]
    md = uniprot_parse.render_markdown(entry)
    assert "## Sequence" in md
    assert "Length: 60 aa | Mass: 43653 Da | CRC64: AD5C149FD8106131" in md
    assert "Events: Alternative promoter usage; Alternative splicing" in md
    assert "| Name | Isoform ID(s) | Synonyms | Sequence status | Sequence features |" in md
    assert "| 1 | P04637-1 | p53 | Displayed | - |" in md
    assert "| 2 | P04637-2 | p53beta | Described | VSP_006535, VSP_006536 |" in md
    assert "| Sequence conflict | 5 | in a different strain | - | - |" in md
    assert ("```\n" + seq + "\n```") in md


def test_keywords_grouped_by_category():
    entry = make_entry(
        keywords=[
            {"id": "KW-0002", "category": "Technical term", "name": "3D-structure"},
            {"id": "KW-0007", "category": "PTM", "name": "Acetylation"},
            {"id": "KW-0010", "category": "Molecular function", "name": "Activator"},
            {"id": "KW-0009", "category": "PTM", "name": "Isopeptide bond"},
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## Keywords" in md
    assert "**Technical term:** 3D-structure" in md
    assert "**PTM:** Acetylation, Isopeptide bond" in md
    assert "**Molecular function:** Activator" in md


def test_publications_journal_and_submission():
    entry = make_entry(
        references=[
            {
                "referenceNumber": 1,
                "citation": {
                    "id": "4006916",
                    "citationType": "journal article",
                    "authors": ["Zakut-Houri R.", "Oren M."],
                    "citationCrossReferences": [
                        {"database": "PubMed", "id": "4006916"},
                        {"database": "DOI", "id": "10.1002/j.1460-2075.1985.tb03768.x"},
                    ],
                    "title": "Human p53 cellular tumor antigen.",
                    "publicationDate": "1985",
                    "journal": "EMBO J.",
                    "firstPage": "1251",
                    "lastPage": "1255",
                    "volume": "4",
                },
                "referencePositions": ["NUCLEOTIDE SEQUENCE [MRNA] (ISOFORM 1)"],
            },
            {
                "referenceNumber": 2,
                "citation": {
                    "id": "CI-8C1T8BUL7KG2A",
                    "citationType": "submission",
                    "authors": ["Chumakov P.M."],
                    "publicationDate": "JUN-1991",
                    "submissionDatabase": "EMBL/GenBank/DDBJ databases",
                },
                "referencePositions": ["NUCLEOTIDE SEQUENCE [GENOMIC DNA]"],
            },
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## Publications" in md
    assert "**1. Human p53 cellular tumor antigen.**" in md
    assert "Zakut-Houri R., Oren M." in md
    assert "EMBO J. 4:1251-1255 (1985). PubMed:4006916 DOI:10.1002/j.1460-2075.1985.tb03768.x" in md
    assert "Scope: NUCLEOTIDE SEQUENCE [MRNA] (ISOFORM 1)" in md
    assert "**2. (no title)**" in md
    assert "EMBL/GenBank/DDBJ databases (JUN-1991)." in md


def test_cross_references_grouped():
    entry = make_entry(
        uniProtKBCrossReferences=[
            {
                "database": "EMBL",
                "id": "X02469",
                "properties": [
                    {"key": "ProteinId", "value": "CAA26306.1"},
                    {"key": "Status", "value": "-"},
                    {"key": "MoleculeType", "value": "mRNA"},
                ],
            },
            {"database": "EMBL", "id": "M13121", "properties": [{"key": "ProteinId", "value": "AAA59987.1"}]},
            {"database": "PDB", "id": "5HOU", "properties": [{"key": "Method", "value": "X-ray"}]},
            {"database": "MIM", "id": "191170", "isoformId": "P04637-1"},
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## Cross-references" in md
    assert "### EMBL" in md
    assert "### PDB" in md
    assert "### MIM" in md
    assert "- X02469; ProteinId=CAA26306.1; MoleculeType=mRNA" in md
    assert "Status=" not in md
    assert "- M13121; ProteinId=AAA59987.1" in md
    assert "- 5HOU; Method=X-ray" in md
    assert "- 191170 (isoform P04637-1)" in md


def test_entry_information_dates_and_versions():
    md = uniprot_parse.render_markdown(make_entry())
    assert "## Entry information" in md
    assert "- **Entry name:** P53_HUMAN" in md
    assert "- **Accession:** P04637" in md
    assert "- **Secondary accessions:** Q15086, Q15087" in md
    assert "- **Status:** Reviewed (Swiss-Prot)" in md
    assert "- **First public:** 1987-08-13" in md
    assert "- **Last annotation update:** 2026-06-10" in md
    assert "- **Last sequence update:** 2009-11-24" in md
    assert "- **Entry version:** 314" in md
    assert "- **Sequence version:** 4" in md
    assert "- **Protein existence:** 1: Evidence at protein level" in md


def test_web_resource_markdown_link():
    entry = make_entry(
        comments=[
            {
                "commentType": "WEB RESOURCE",
                "resourceName": "The TP53 Database",
                "resourceUrl": "https://tp53.cancer.gov/",
                "ftp": False,
            }
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## Miscellaneous" in md
    assert "**Web resources**" in md
    assert "- [The TP53 Database](https://tp53.cancer.gov/)" in md


def test_miscellaneous_with_molecule_prefix():
    entry = make_entry(
        comments=[
            {
                "commentType": "MISCELLANEOUS",
                "texts": [{"value": "Expressed in quiescent lymphocytes."}],
                "molecule": "Isoform 2",
            }
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "**[Isoform 2]** Expressed in quiescent lymphocytes." in md


def test_caution_rendering():
    entry = make_entry(
        comments=[{"commentType": "CAUTION", "texts": [{"value": "This is a caution."}]}]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "**Caution**" in md
    assert "This is a caution." in md


def test_build_summary_fields():
    function_text = "F" * 500
    entry = make_entry(
        comments=[
            {"commentType": "FUNCTION", "texts": [{"value": function_text}]},
            {
                "commentType": "DISEASE",
                "disease": {"diseaseId": "Esophageal cancer"},
            },
            {"commentType": "DISEASE", "note": {"texts": [{"value": "note only"}]}},
            {
                "commentType": "SUBCELLULAR LOCATION",
                "subcellularLocations": [
                    {"location": {"value": "Cytoplasm"}},
                    {"location": {"value": "Nucleus"}},
                    {"location": {"value": "Cytoplasm"}},
                ],
            },
            {
                "commentType": "ALTERNATIVE PRODUCTS",
                "events": [],
                "isoforms": [{"name": {"value": str(i)}} for i in range(5)],
            },
        ],
        keywords=[
            {"id": "KW-1", "category": "PTM", "name": "Acetylation"},
            {"id": "KW-2", "category": "Technical term", "name": "3D-structure"},
        ],
    )
    summary = uniprot_parse.build_summary(entry)
    assert summary["accession"] == "P04637"
    assert summary["entry_name"] == "P53_HUMAN"
    assert summary["reviewed"] is True
    assert summary["recommended_name"] == "Cellular tumor antigen p53"
    assert summary["organism"] == "Homo sapiens"
    assert summary["taxon_id"] == 9606
    assert summary["gene_names"] == ["TP53", "P53"]
    assert summary["sequence_length"] == 393
    assert summary["mol_weight"] == 43653
    assert summary["function"] == function_text[:400]
    assert len(summary["function"]) == 400
    assert summary["keywords"] == ["Acetylation", "3D-structure"]
    assert summary["diseases"] == ["Esophageal cancer"]
    assert summary["subcellular_locations"] == ["Cytoplasm", "Nucleus"]
    assert summary["number_of_publications"] == 0
    assert summary["number_of_isoforms"] == 5


def test_build_summary_no_function_comment():
    summary = uniprot_parse.build_summary(make_entry())
    assert summary["function"] == ""


def test_cli_success_writes_files(tmp_path, capsys):
    raw = tmp_path / "in.json"
    raw.write_text(json.dumps(make_entry()))
    out_dir = tmp_path / "out"
    code = uniprot_parse.main([str(raw), "--out", str(out_dir)])
    assert code == 0
    assert (out_dir / "P04637.md").exists()
    assert (out_dir / "P04637.fasta").exists()
    result = json.loads(capsys.readouterr().out)
    assert result["ok"] is True
    assert result["accession"] == "P04637"
    assert result["entry_name"] == "P53_HUMAN"
    assert result["md_path"] == str((out_dir / "P04637.md").resolve())
    assert result["fasta_path"] == str((out_dir / "P04637.fasta").resolve())
    assert result["summary"]["accession"] == "P04637"


def test_cli_default_out_dir(tmp_path, capsys, monkeypatch):
    raw = tmp_path / "in.json"
    data = make_entry(primaryAccession="A0A123")
    data["uniProtkbId"] = "SOME_ID"
    raw.write_text(json.dumps(data))
    monkeypatch.chdir(tmp_path)
    code = uniprot_parse.main([str(raw)])
    assert code == 0
    assert (tmp_path / "uniprot" / "A0A123.md").exists()
    assert (tmp_path / "uniprot" / "A0A123.fasta").exists()


def test_cli_missing_file(tmp_path, capsys):
    code = uniprot_parse.main([str(tmp_path / "nope.json"), "--out", str(tmp_path / "o")])
    assert code == 2
    result = json.loads(capsys.readouterr().out)
    assert result["ok"] is False
    assert result["error"]["code"] == "file_not_found"


def test_cli_invalid_json(tmp_path, capsys):
    raw = tmp_path / "bad.json"
    raw.write_text("{not valid json")
    code = uniprot_parse.main([str(raw), "--out", str(tmp_path / "o")])
    assert code == 2
    result = json.loads(capsys.readouterr().out)
    assert result["ok"] is False
    assert result["error"]["code"] == "invalid_json"


def test_cli_missing_primary_accession(tmp_path, capsys):
    raw = tmp_path / "noacc.json"
    raw.write_text(json.dumps({"entryType": "UniProtKB reviewed (Swiss-Prot)"}))
    code = uniprot_parse.main([str(raw), "--out", str(tmp_path / "o")])
    assert code == 2
    result = json.loads(capsys.readouterr().out)
    assert result["ok"] is False
    assert result["error"]["code"] == "invalid_entry"


def test_minimal_entry_no_empty_sections():
    entry = {
        "primaryAccession": "A0A123",
        "entryType": "UniProtKB unreviewed (TrEMBL)",
        "sequence": {"value": "M", "length": 1, "molWeight": 100, "crc64": "X"},
        "organism": {"scientificName": "Some organism", "taxonId": 1},
    }
    md = uniprot_parse.render_markdown(entry)
    for section in [
        "## Function",
        "## Subcellular location",
        "## PTM/Processing",
        "## Expression",
        "## Interaction",
        "## Structure",
        "## Family & Domains",
        "## Pathology",
        "## Miscellaneous",
        "## Other features",
        "## Keywords",
        "## Cross-references",
    ]:
        assert section not in md
    assert "## Names & Taxonomy" in md
    assert "## Sequence" in md


def test_unknown_feature_type_into_other_features():
    entry = make_entry(
        features=[
            {
                "type": "Unknown feature",
                "location": {"start": {"value": 1, "modifier": "EXACT"}, "end": {"value": 5, "modifier": "EXACT"}},
                "description": "mystery",
            }
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## Other features" in md
    assert md.index("## Other features") < md.index("## Sequence")
    assert "| Unknown feature | 1-5 | mystery | - | - |" in md


def test_active_and_binding_sites_in_function():
    entry = make_entry(
        features=[
            {
                "type": "Active site",
                "location": {"start": {"value": 275, "modifier": "EXACT"}, "end": {"value": 275, "modifier": "EXACT"}},
                "description": "Proton acceptor",
            },
            {
                "type": "Binding site",
                "location": {"start": {"value": 176, "modifier": "EXACT"}, "end": {"value": 176, "modifier": "EXACT"}},
                "description": "",
                "ligand": {"name": "Zn(2+)", "id": "ChEBI:CHEBI:29105"},
            },
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## Function" in md
    assert "**Sites**" in md
    assert "| Active site | 275 | Proton acceptor | - | - |" in md
    assert "| Binding site | 176 | - | - | - |" in md


def test_section_order():
    entry = make_entry(
        comments=[
            {"commentType": "FUNCTION", "texts": [{"value": "func."}]},
            {"commentType": "PTM", "texts": [{"value": "ptm."}]},
            {"commentType": "SUBUNIT", "texts": [{"value": "subunit."}]},
            {"commentType": "TISSUE SPECIFICITY", "texts": [{"value": "tissue."}]},
            {"commentType": "DOMAIN", "texts": [{"value": "domain."}]},
            {"commentType": "MISCELLANEOUS", "texts": [{"value": "misc."}]},
            {"commentType": "CAUTION", "texts": [{"value": "caution."}]},
            {"commentType": "WEB RESOURCE", "resourceName": "Site", "resourceUrl": "https://x.example"},
            {
                "commentType": "SUBCELLULAR LOCATION",
                "subcellularLocations": [{"location": {"value": "Cytoplasm"}}],
            },
            {"commentType": "DISEASE", "disease": {"diseaseId": "Some disease"}},
        ],
        features=[
            {
                "type": "Helix",
                "location": {"start": {"value": 5, "modifier": "EXACT"}, "end": {"value": 7, "modifier": "EXACT"}},
                "description": "",
            },
            {
                "type": "Unknown feature",
                "location": {"start": {"value": 1, "modifier": "EXACT"}, "end": {"value": 2, "modifier": "EXACT"}},
                "description": "mystery",
            },
        ],
        keywords=[{"id": "KW-1", "category": "PTM", "name": "Acetylation"}],
        references=[
            {
                "referenceNumber": 1,
                "citation": {
                    "id": "1",
                    "citationType": "journal article",
                    "title": "Some paper.",
                    "publicationDate": "1985",
                    "journal": "J",
                },
            }
        ],
        uniProtKBCrossReferences=[{"database": "PDB", "id": "1ABC"}],
    )
    md = uniprot_parse.render_markdown(entry)
    sections = [s for s in md.split("\n") if s.startswith("## ")]
    assert sections[:12] == [
        "## Function",
        "## Names & Taxonomy",
        "## Subcellular location",
        "## PTM/Processing",
        "## Expression",
        "## Interaction",
        "## Structure",
        "## Family & Domains",
        "## Pathology",
        "## Miscellaneous",
        "## Other features",
        "## Sequence",
    ]
    assert sections[12:] == ["## Keywords", "## Publications", "## Cross-references", "## Entry information"]


def test_ptm_section_rendering():
    entry = make_entry(
        comments=[{"commentType": "PTM", "texts": [{"value": "Phosphorylated by ATM."}]}]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## PTM/Processing" in md
    assert "**PTM**" in md
    assert "Phosphorylated by ATM." in md


def test_function_multiple_texts_blank_line_separated():
    entry = make_entry(
        comments=[
            {
                "commentType": "FUNCTION",
                "texts": [{"value": "First paragraph."}, {"value": "Second paragraph."}],
            }
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "First paragraph.\n\nSecond paragraph." in md


def test_fasta_no_name_no_double_space():
    entry = make_entry()
    entry["proteinDescription"] = {}
    header = uniprot_parse.render_fasta(entry).split("\n")[0]
    assert header == ">sp|P04637|P53_HUMAN OS=Homo sapiens OX=9606 GN=TP53 PE=1 SV=4"
    assert "  " not in header

def test_status_inactive_entry():
    assert uniprot_parse._status("Inactive") == "Inactive"


def test_inactive_entry_renders_status_and_reason():
    entry = make_entry(
        entryType="Inactive",
        inactiveReason={
            "inactiveReasonType": "DELETED",
            "deletedReason": "Not part of a reference proteome",
        },
    )
    md = uniprot_parse.render_markdown(entry)
    assert "| Status | Inactive (DELETED; Not part of a reference proteome) |" in md
    assert "Unreviewed" not in md


def _text_comment(comment_type, text, **extra):
    comment = {"commentType": comment_type, "texts": [{"value": text}]}
    comment.update(extra)
    return comment


def test_allergen_rendered_in_miscellaneous():
    entry = make_entry(
        comments=[
            _text_comment("CAUTION", "caution."),
            _text_comment("ALLERGEN", "Skin contact elicits hypersensitivity."),
            {"commentType": "WEB RESOURCE", "resourceName": "Site", "resourceUrl": "https://x.example"},
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## Miscellaneous" in md
    assert "**Allergen**" in md
    assert "Skin contact elicits hypersensitivity." in md
    assert md.index("**Caution**") < md.index("**Allergen**") < md.index("**Web resources**")


def test_biotechnology_rendered_in_miscellaneous():
    entry = make_entry(comments=[_text_comment("BIOTECHNOLOGY", "Used in bioremediation.")])
    md = uniprot_parse.render_markdown(entry)
    assert "**Biotechnology**" in md
    assert "Used in bioremediation." in md


def test_pharmaceutical_rendered_in_miscellaneous():
    entry = make_entry(comments=[_text_comment("PHARMACEUTICAL", "Leads to vaccine candidates.")])
    md = uniprot_parse.render_markdown(entry)
    assert "**Pharmaceutical**" in md
    assert "Leads to vaccine candidates." in md


def test_toxic_dose_rendered_in_miscellaneous():
    entry = make_entry(comments=[_text_comment("TOXIC DOSE", "LD50 = 0.1 mg/kg in mice.")])
    md = uniprot_parse.render_markdown(entry)
    assert "**Toxic dose**" in md
    assert "LD50 = 0.1 mg/kg in mice." in md


def test_developmental_stage_in_expression_after_induction():
    entry = make_entry(
        comments=[
            _text_comment("INDUCTION", "Induced by stress."),
            _text_comment("DEVELOPMENTAL STAGE", "Expressed during embryogenesis."),
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## Expression" in md
    assert "**Developmental stage**" in md
    assert "Expressed during embryogenesis." in md
    assert md.index("**Induction:**") < md.index("**Developmental stage**")


def test_disruption_phenotype_after_diseases_before_polymorphism():
    entry = make_entry(
        comments=[
            _text_comment("POLYMORPHISM", "Allelic variant found in population."),
            _text_comment("DISRUPTION PHENOTYPE", "Knockout is lethal."),
            {"commentType": "DISEASE", "disease": {"diseaseId": "Some disease"}},
        ],
        features=[
            {
                "type": "Natural variant",
                "location": {"start": {"value": 175, "modifier": "EXACT"}, "end": {"value": 175, "modifier": "EXACT"}},
                "description": "in cancer",
            }
        ],
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## Pathology" in md
    assert "**Disruption phenotype**" in md
    assert "Knockout is lethal." in md
    assert "**Polymorphism**" in md
    assert "Allelic variant found in population." in md
    assert md.index("**Diseases**") < md.index("**Disruption phenotype**")
    assert md.index("**Disruption phenotype**") < md.index("**Polymorphism**")
    assert md.index("**Polymorphism**") < md.index("| Natural variant |")


def test_text_topic_molecule_prefix():
    entry = make_entry(comments=[_text_comment("POLYMORPHISM", "Iso-specific.", molecule="Isoform 3")])
    md = uniprot_parse.render_markdown(entry)
    assert "**[Isoform 3]** Iso-specific." in md


def test_mass_spectrometry_rendering():
    entry = make_entry(
        comments=[
            {
                "commentType": "MASS SPECTROMETRY",
                "method": "Unknown",
                "molWeight": 35639.8,
                "molWeightError": 0.0,
                "evidences": [{"evidenceCode": "ECO:0000269", "source": "PubMed", "id": "17322308"}],
            },
            _text_comment("PTM", "Phosphorylated."),
        ],
        features=[
            {
                "type": "Modified residue",
                "location": {"start": {"value": 15, "modifier": "EXACT"}, "end": {"value": 15, "modifier": "EXACT"}},
                "description": "Phosphothreonine",
            }
        ],
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## PTM/Processing" in md
    assert "**Mass spectrometry**" in md
    assert "- Molecular weight: 35639.8 Da (±0.0 Da), method: Unknown" in md
    assert md.index("**PTM**") < md.index("**Mass spectrometry**") < md.index("| Modified residue |")


def test_mass_spectrometry_molecule_and_note():
    entry = make_entry(
        comments=[
            {
                "commentType": "MASS SPECTROMETRY",
                "method": "Electrospray",
                "molWeight": 35639.8,
                "molWeightError": 5.0,
                "molecule": "Isoform 1",
                "note": {"texts": [{"value": "Determined by ESI."}]},
            }
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "- Molecular weight: 35639.8 Da (±5.0 Da), method: Electrospray (Isoform 1)" in md
    assert "Note: Determined by ESI." in md


def test_mass_spectrometry_missing_values_keep_bullet():
    entry = make_entry(comments=[{"commentType": "MASS SPECTROMETRY", "evidences": []}])
    md = uniprot_parse.render_markdown(entry)
    assert "**Mass spectrometry**" in md
    assert "- Mass spectrometry" in md


def test_rna_editing_rendering():
    entry = make_entry(
        comments=[
            {
                "commentType": "RNA EDITING",
                "locationType": "Known",
                "positions": [
                    {"position": "430", "evidences": [{"evidenceCode": "ECO:0000269", "source": "PubMed", "id": "10917596"}]},
                    {"position": "471", "evidences": [{"evidenceCode": "ECO:0000269", "source": "PubMed", "id": "10917596"}]},
                ],
                "note": {"texts": [{"value": "Partially edited in liver."}]},
            }
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## Sequence" in md
    assert "**RNA editing**" in md
    assert "- Positions: 430, 471 (location: Known)" in md
    assert "Note: Partially edited in liver." in md
    assert md.index("**RNA editing**") < md.index("```")


def test_sequence_caution_with_sequence():
    entry = make_entry(
        comments=[
            {
                "commentType": "SEQUENCE CAUTION",
                "sequenceCautionType": "Erroneous gene model prediction",
                "sequence": "AAA59179.1",
                "evidences": [{"evidenceCode": "ECO:0000305"}],
            }
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "**Sequence caution**" in md
    assert "- Erroneous gene model prediction (sequence: AAA59179.1)" in md
    assert md.index("**Sequence caution**") < md.index("```")


def test_sequence_caution_note_and_no_sequence():
    entry = make_entry(
        comments=[
            {
                "commentType": "SEQUENCE CAUTION",
                "sequenceCautionType": "Erroneous initiation",
                "note": {"texts": [{"value": "May start at position 2."}]},
            }
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "- Erroneous initiation" in md
    assert "Note: May start at position 2." in md


def test_biophysicochemical_km_vmax():
    entry = make_entry(
        comments=[
            {
                "commentType": "BIOPHYSICOCHEMICAL PROPERTIES",
                "kineticParameters": {
                    "maximumVelocities": [
                        {"velocity": 8.8, "unit": "umol/min/mg", "enzyme": "enzyme towards cAMP", "evidences": []}
                    ],
                    "michaelisConstants": [
                        {"constant": 2.0, "unit": "uM", "substrate": "cAMP", "evidences": []}
                    ],
                },
            },
            _text_comment("PATHWAY", "cAMP pathway."),
        ],
        features=[
            {
                "type": "Active site",
                "location": {"start": {"value": 275, "modifier": "EXACT"}, "end": {"value": 275, "modifier": "EXACT"}},
                "description": "Proton acceptor",
            }
        ],
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## Function" in md
    assert "**Biophysicochemical properties**" in md
    assert "- Km: 2.0 uM (cAMP)" in md
    assert "- Vmax: 8.8 umol/min/mg (enzyme towards cAMP)" in md
    assert md.index("- Km:") < md.index("- Vmax:")
    assert md.index("**Pathway**") < md.index("**Biophysicochemical properties**") < md.index("**Sites**")


def test_biophysicochemical_ph_dependence():
    entry = make_entry(
        comments=[
            {
                "commentType": "BIOPHYSICOCHEMICAL PROPERTIES",
                "phDependence": {"texts": [{"value": "Optimal pH 7.5"}]},
                "redoxPotential": {"texts": [{"value": "Redox potential is -290 mV"}]},
                "temperatureDependence": {"texts": [{"value": "Active below 40 degC"}]},
                "absorption": {"max": "280", "texts": [{"value": "Peak at 280 nm"}]},
            }
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "- pH dependence: Optimal pH 7.5" in md
    assert "- Redox potential: Redox potential is -290 mV" in md
    assert "- Temperature dependence: Active below 40 degC" in md
    assert "- Absorption max: 280 Peak at 280 nm" in md


def test_initiator_methionine_in_ptm_table():
    entry = make_entry(
        features=[
            {
                "type": "Initiator methionine",
                "location": {"start": {"value": 1, "modifier": "EXACT"}, "end": {"value": 1, "modifier": "EXACT"}},
                "description": "in isoform 2",
            }
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## PTM/Processing" in md
    assert "| Initiator methionine | 1 | in isoform 2 | - | - |" in md
    assert "## Other features" not in md


def test_non_terminal_and_non_adjacent_residues_in_sequence():
    entry = make_entry(
        features=[
            {
                "type": "Non-terminal residue",
                "location": {"start": {"value": 1, "modifier": "EXACT"}, "end": {"value": 1, "modifier": "EXACT"}},
                "description": "fragment",
            },
            {
                "type": "Non-adjacent residues",
                "location": {"start": {"value": 1, "modifier": "EXACT"}, "end": {"value": 2, "modifier": "EXACT"}},
                "description": "missing region",
            },
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert "## Sequence" in md
    assert "| Non-terminal residue | 1 | fragment | - | - |" in md
    assert "| Non-adjacent residues | 1-2 | missing region | - | - |" in md
    assert "## Other features" not in md


def test_unknown_topic_with_texts_renders_title_case_in_misc():
    entry = make_entry(comments=[{"commentType": "UNKNOWN TOPIC", "texts": [{"value": "mystery text"}]}])
    md = uniprot_parse.render_markdown(entry)
    assert "## Miscellaneous" in md
    assert "**Unknown Topic**" in md
    assert "mystery text" in md


def test_unknown_topic_without_texts_renders_key_values():
    entry = make_entry(comments=[{"commentType": "MYSTERY TYPE", "foo": "bar", "count": 3}])
    md = uniprot_parse.render_markdown(entry)
    assert "**Mystery Type**" in md
    assert '- foo: "bar"' in md
    assert "- count: 3" in md


def test_fallback_between_toxic_dose_and_web_resources():
    entry = make_entry(
        comments=[
            _text_comment("TOXIC DOSE", "toxic."),
            {"commentType": "UNKNOWN TOPIC", "texts": [{"value": "mystery"}]},
            {"commentType": "WEB RESOURCE", "resourceName": "Site", "resourceUrl": "https://x.example"},
        ]
    )
    md = uniprot_parse.render_markdown(entry)
    assert md.index("**Toxic dose**") < md.index("**Unknown Topic**") < md.index("**Web resources**")


def test_known_comment_topics_covers_all_official():
    expected = {
        "ALLERGEN",
        "ALTERNATIVE PRODUCTS",
        "BIOPHYSICOCHEMICAL PROPERTIES",
        "BIOTECHNOLOGY",
        "CATALYTIC ACTIVITY",
        "CAUTION",
        "COFACTOR",
        "DEVELOPMENTAL STAGE",
        "DISEASE",
        "DISRUPTION PHENOTYPE",
        "DOMAIN",
        "ACTIVITY REGULATION",
        "FUNCTION",
        "INDUCTION",
        "INTERACTION",
        "MASS SPECTROMETRY",
        "MISCELLANEOUS",
        "PATHWAY",
        "PHARMACEUTICAL",
        "POLYMORPHISM",
        "PTM",
        "RNA EDITING",
        "SEQUENCE CAUTION",
        "SIMILARITY",
        "SUBCELLULAR LOCATION",
        "SUBUNIT",
        "TISSUE SPECIFICITY",
        "TOXIC DOSE",
        "WEB RESOURCE",
    }
    assert uniprot_parse._KNOWN_COMMENT_TOPICS == expected


def _feat(feature_type, start, end=None, description="", **extra):
    end_value = end if end is not None else start
    return {
        "type": feature_type,
        "location": {
            "start": {"value": start, "modifier": "EXACT"},
            "end": {"value": end_value, "modifier": "EXACT"},
        },
        "description": description,
        **extra,
    }


def test_extract_overview():
    result = uniprot_parse.extract_overview(make_entry())
    assert result["accession"] == "P04637"
    assert result["secondary_accessions"] == ["Q15086", "Q15087"]
    assert result["entry_name"] == "P53_HUMAN"
    assert result["status"] == "Reviewed (Swiss-Prot)"
    assert result["organism"] == "Homo sapiens"
    assert result["common_name"] == "Human"
    assert result["taxon_id"] == 9606
    assert result["genes"] == [{"name": "TP53", "synonyms": ["P53"]}]
    assert result["protein_existence"] == "1: Evidence at protein level"
    assert result["annotation_score"] == 5.0


def test_extract_overview_inactive_status():
    entry = make_entry(
        entryType="Inactive",
        inactiveReason={"inactiveReasonType": "DELETED", "deletedReason": "Merged"},
    )
    result = uniprot_parse.extract_overview(entry)
    assert result["status"] == "Inactive (DELETED; Merged)"


def test_extract_names():
    entry = make_entry(
        proteinDescription={
            "recommendedName": {
                "fullName": {"value": "Cellular tumor antigen p53"},
                "shortNames": [{"value": "p53"}],
                "ecNumber": "1.2.3.4",
            },
            "alternativeNames": [{"fullName": {"value": "Antigen NY-CO-13"}}],
            "orfNames": [{"value": "TP53orf"}],
            "submittedNames": [{"fullName": {"value": "Submitted name"}}],
        }
    )
    result = uniprot_parse.extract_names(entry)
    assert result["recommended_name"] == "Cellular tumor antigen p53"
    assert result["short_names"] == ["p53"]
    assert result["ec_numbers"] == ["1.2.3.4"]
    assert result["alternative_names"] == ["Antigen NY-CO-13"]
    assert result["orf_names"] == ["TP53orf"]
    assert result["submitted_names"] == ["Submitted name"]
    assert result["genes"] == [{"name": "TP53", "synonyms": ["P53"]}]
    assert result["organism"] == "Homo sapiens"
    assert result["common_name"] == "Human"
    assert result["lineage"] == ["Eukaryota", "Metazoa", "Chordata", "Homo"]
    assert result["taxon_id"] == 9606


def test_extract_function_texts_activity_pathway():
    entry = make_entry(
        comments=[
            {
                "commentType": "FUNCTION",
                "texts": [{"value": "Multifunctional."}, {"value": "Second."}],
                "molecule": "Isoform 2",
            },
            {"commentType": "ACTIVITY REGULATION", "texts": [{"value": "Activated by phosphorylation."}]},
            {"commentType": "PATHWAY", "texts": [{"value": "Part of the p53 pathway."}]},
        ]
    )
    result = uniprot_parse.extract_function(entry)
    assert result["texts"] == [
        {"value": "Multifunctional.", "molecule": "Isoform 2"},
        {"value": "Second.", "molecule": "Isoform 2"},
    ]
    assert result["activity_regulation"] == [{"value": "Activated by phosphorylation.", "molecule": None}]
    assert result["pathway"] == [{"value": "Part of the p53 pathway.", "molecule": None}]
    assert result["catalytic_activity"] == []
    assert result["cofactors"] == []
    assert result["cofactor_notes"] == []
    assert result["biophysicochemical"] is None
    assert result["sites"] == []


def test_extract_function_catalytic_cofactors_bio_sites():
    entry = make_entry(
        comments=[
            {
                "commentType": "CATALYTIC ACTIVITY",
                "reaction": {
                    "name": "L-serine + H2O = D-serine",
                    "ecNumber": "3.1.3.3",
                    "reactionCrossReferences": [{"database": "Rhea", "id": "RHEA:12345"}],
                },
            },
            {"commentType": "CATALYTIC ACTIVITY", "reaction": {"name": "Another."}},
            {
                "commentType": "COFACTOR",
                "cofactors": [
                    {"name": "Zn(2+)", "cofactorCrossReference": {"database": "ChEBI", "id": "CHEBI:29105"}},
                    {"name": "Mg(2+)"},
                ],
                "note": {"texts": [{"value": "Binds zinc."}, {"value": "Second note."}]},
            },
            {
                "commentType": "BIOPHYSICOCHEMICAL PROPERTIES",
                "kineticParameters": {
                    "maximumVelocities": [{"velocity": 8.8, "unit": "umol/min/mg", "enzyme": "toward cAMP"}],
                    "michaelisConstants": [{"constant": 2.0, "unit": "uM", "substrate": "cAMP"}],
                },
                "absorption": {"max": "280", "texts": [{"value": "Peak."}]},
            },
        ],
        features=[
            _feat("Active site", 275, description="Proton acceptor"),
            _feat("Binding site", 176, description="", ligand={"name": "Zn(2+)", "id": "ChEBI:CHEBI:29105"}),
            _feat("Helix", 5, 7),
        ],
    )
    result = uniprot_parse.extract_function(entry)
    assert result["catalytic_activity"][0] == {
        "name": "L-serine + H2O = D-serine",
        "ec": "3.1.3.3",
        "rhea": ["RHEA:12345"],
    }
    assert result["catalytic_activity"][1] == {"name": "Another.", "ec": None, "rhea": []}
    assert result["cofactors"] == [
        {"name": "Zn(2+)", "database": "ChEBI", "id": "CHEBI:29105"},
        {"name": "Mg(2+)", "database": None, "id": None},
    ]
    assert result["cofactor_notes"] == ["Binds zinc.", "Second note."]
    bio = result["biophysicochemical"]
    assert bio["km"] == [{"value": 2.0, "unit": "uM", "substrate": "cAMP"}]
    assert bio["vmax"] == [{"value": 8.8, "unit": "umol/min/mg", "enzyme": "toward cAMP"}]
    assert bio["absorption"] == {"max": "280", "texts": ["Peak."]}
    assert bio["ph_dependence"] == []
    assert bio["redox_potential"] == []
    assert bio["temperature_dependence"] == []
    assert [s["type"] for s in result["sites"]] == ["Active site", "Binding site"]


def test_extract_subcellular_location():
    entry = make_entry(
        comments=[
            {
                "commentType": "SUBCELLULAR LOCATION",
                "subcellularLocations": [
                    {"location": {"value": "Cytoplasm"}},
                    {
                        "location": {"value": "Membrane"},
                        "topology": {"value": "Single-pass membrane protein"},
                        "orientation": {"value": "Cytoplasmic side"},
                    },
                ],
                "note": {"texts": [{"value": "Some note."}]},
            }
        ]
    )
    result = uniprot_parse.extract_subcellular_location(entry)
    assert result["locations"] == [
        "Cytoplasm",
        "Membrane; Single-pass membrane protein; Cytoplasmic side",
    ]
    assert result["notes"] == ["Some note."]


def test_extract_ptm():
    entry = make_entry(
        comments=[
            {"commentType": "PTM", "texts": [{"value": "Phosphorylated."}]},
            {
                "commentType": "MASS SPECTROMETRY",
                "molWeight": 35639.8,
                "molWeightError": 5.0,
                "method": "Electrospray",
                "molecule": "Isoform 1",
                "note": {"texts": [{"value": "Determined by ESI."}]},
            },
            {"commentType": "MASS SPECTROMETRY", "molWeight": 100.0},
        ],
        features=[
            _feat("Modified residue", 15, description="Phosphothreonine"),
            _feat("Helix", 5, 7),
        ],
    )
    result = uniprot_parse.extract_ptm(entry)
    assert result["texts"] == [{"value": "Phosphorylated.", "molecule": None}]
    assert result["mass_spectrometry"][0] == {
        "mol_weight": 35639.8,
        "mol_weight_error": 5.0,
        "method": "Electrospray",
        "molecule": "Isoform 1",
        "note": "Determined by ESI.",
    }
    assert result["mass_spectrometry"][1]["note"] is None
    assert len(result["features"]) == 1
    assert result["features"][0]["type"] == "Modified residue"


def test_extract_expression():
    entry = make_entry(
        comments=[
            {"commentType": "TISSUE SPECIFICITY", "texts": [{"value": "All tissues."}]},
            {"commentType": "INDUCTION", "texts": [{"value": "By DNA damage."}]},
            {"commentType": "DEVELOPMENTAL STAGE", "texts": [{"value": "Embryogenesis."}]},
        ]
    )
    result = uniprot_parse.extract_expression(entry)
    assert result["tissue_specificity"] == [{"value": "All tissues.", "molecule": None}]
    assert result["induction"] == [{"value": "By DNA damage.", "molecule": None}]
    assert result["developmental_stage"] == [{"value": "Embryogenesis.", "molecule": None}]


def test_extract_interaction():
    entry = make_entry(
        comments=[
            {"commentType": "SUBUNIT", "texts": [{"value": "Interacts with MDM2."}]},
            {
                "commentType": "INTERACTION",
                "interactions": [
                    {
                        "interactantTwo": {"uniProtKBAccession": "P00519", "geneName": "ABL1", "intActId": "EBI-375543"},
                        "numberOfExperiments": 2,
                        "organismDiffer": False,
                    },
                    {
                        "interactantTwo": {"intActId": "EBI-745226"},
                        "numberOfExperiments": 3,
                        "organismDiffer": True,
                    },
                ],
            },
        ]
    )
    result = uniprot_parse.extract_interaction(entry)
    assert result["subunit"] == [{"value": "Interacts with MDM2.", "molecule": None}]
    assert result["interactions"] == [
        {
            "interactor": "P00519",
            "gene": "ABL1",
            "intact_id": "EBI-375543",
            "experiments": 2,
            "organism_differ": False,
        },
        {
            "interactor": None,
            "gene": None,
            "intact_id": "EBI-745226",
            "experiments": 3,
            "organism_differ": True,
        },
    ]


def test_extract_structure():
    entry = make_entry(
        features=[
            _feat("Helix", 5, 7),
            _feat("Beta strand", 10, 20),
            _feat("Turn", 30, 40),
            _feat("Domain", 1, 100, description="DNA binding"),
        ]
    )
    result = uniprot_parse.extract_structure(entry)
    assert [f["type"] for f in result["features"]] == ["Helix", "Beta strand", "Turn"]


def test_extract_domains():
    entry = make_entry(
        comments=[
            {"commentType": "DOMAIN", "texts": [{"value": "The transactivation domain."}]},
            {"commentType": "SIMILARITY", "texts": [{"value": "Belongs to p53 family."}], "molecule": "Isoform 2"},
        ],
        features=[
            _feat("Domain", 1, 42, description="Transactivation"),
            _feat("Motif", 100, 200, description="Nuclear export"),
            _feat("Helix", 5, 7),
        ],
    )
    result = uniprot_parse.extract_domains(entry)
    assert result["texts"] == [
        {"section": "Domain", "value": "The transactivation domain.", "molecule": None},
        {"section": "Similarity", "value": "Belongs to p53 family.", "molecule": "Isoform 2"},
    ]
    assert [f["type"] for f in result["features"]] == ["Domain", "Motif"]


def test_extract_diseases_full_and_general_notes():
    entry = make_entry(
        comments=[
            {
                "commentType": "DISEASE",
                "disease": {
                    "diseaseId": "Esophageal cancer",
                    "diseaseAccession": "DI-01537",
                    "acronym": "ESCR",
                    "description": "A malignancy of the esophagus.",
                    "diseaseCrossReference": {"database": "MIM", "id": "133239"},
                },
                "note": {"texts": [{"value": "Caused by variants."}]},
            },
            {"commentType": "DISEASE", "disease": {"diseaseId": "Lung cancer"}},
            {"commentType": "DISEASE", "note": {"texts": [{"value": "Only a note."}]}},
        ]
    )
    result = uniprot_parse.extract_diseases(entry)
    assert result["diseases"][0] == {
        "name": "Esophageal cancer",
        "acronym": "ESCR",
        "accession": "DI-01537",
        "description": "A malignancy of the esophagus.",
        "mim": "133239",
        "note": "Caused by variants.",
    }
    assert result["diseases"][1] == {
        "name": "Lung cancer",
        "acronym": None,
        "accession": None,
        "description": None,
        "mim": None,
        "note": None,
    }
    assert result["general_notes"] == ["Only a note."]


def test_extract_variants():
    entry = make_entry(
        features=[
            _feat("Natural variant", 175, description="in sporadic cancer", featureId="VAR_000001"),
            _feat("Mutagenesis", 15, description="Loss of interaction"),
            _feat("Region", 1, 42, description="Transactivation"),
        ]
    )
    result = uniprot_parse.extract_variants(entry)
    assert [f["type"] for f in result["features"]] == ["Natural variant", "Mutagenesis"]


def test_extract_disruption_phenotype_and_polymorphism():
    entry = make_entry(
        comments=[
            {"commentType": "DISRUPTION PHENOTYPE", "texts": [{"value": "Knockout is lethal."}]},
            {"commentType": "POLYMORPHISM", "texts": [{"value": "Allelic variant."}]},
        ]
    )
    result = uniprot_parse.extract_disruption_phenotype(entry)
    assert result["texts"] == [{"value": "Knockout is lethal.", "molecule": None}]
    result = uniprot_parse.extract_polymorphism(entry)
    assert result["texts"] == [{"value": "Allelic variant.", "molecule": None}]


def test_extract_standard_feature():
    entry = make_entry(
        features=[
            {
                "type": "Mutagenesis",
                "location": {"start": {"value": 15, "modifier": "EXACT"}, "end": {"value": 15, "modifier": "EXACT"}},
                "description": "Loss of interaction",
                "featureId": "VAR_X",
                "evidences": [
                    {"evidenceCode": "ECO:0000269", "source": "PubMed", "id": "11025664"},
                    {"evidenceCode": "ECO:0007829", "source": "PDB", "id": "5HOU"},
                ],
                "alternativeSequence": {"originalSequence": "S", "alternativeSequences": ["A", "T"]},
                "ligand": {"name": "Zn(2+)", "id": "ChEBI:CHEBI:29105"},
            }
        ]
    )
    feat = uniprot_parse.extract_variants(entry)["features"][0]
    assert feat["position"] == "15"
    assert feat["start"] == 15
    assert feat["end"] == 15
    assert feat["evidences"] == ["PubMed:11025664", "PDB:5HOU"]
    assert feat["original"] == "S"
    assert feat["alternatives"] == ["A", "T"]
    assert feat["ligand"] == {"name": "Zn(2+)", "id": "ChEBI:CHEBI:29105"}
    assert feat["feature_id"] == "VAR_X"
    assert feat["description"] == "Loss of interaction"
    assert feat["type"] == "Mutagenesis"


def test_extract_standard_feature_position_formats():
    features = [
        {
            "type": "Region",
            "location": {"start": {"value": 1, "modifier": "EXACT"}, "end": {"value": 393, "modifier": "EXACT"}},
            "description": "full",
        },
        {
            "type": "Region",
            "location": {"start": {"value": None, "modifier": "UNKNOWN"}, "end": {"value": 393, "modifier": "EXACT"}},
            "description": "unknown start",
        },
        {
            "type": "Region",
            "location": {"start": {"value": 1, "modifier": "BEYOND"}, "end": {"value": 393, "modifier": "EXACT"}},
            "description": "beyond start",
        },
        {
            "type": "Region",
            "location": {"start": {"value": 1, "modifier": "EXACT"}, "end": {"value": 393, "modifier": "BEYOND"}},
            "description": "beyond end",
        },
        {
            "type": "Region",
            "location": {"start": {"value": 15, "modifier": "EXACT"}},
            "description": "point",
        },
    ]
    result = uniprot_parse.extract_domains(make_entry(features=features))
    positions = [f["position"] for f in result["features"]]
    assert positions == ["1-393", "?-393", "<1-393", "1->393", "15"]


def test_extract_disordered_regions_filters():
    entry = make_entry(
        features=[
            _feat("Region", 1, 286, description="Disordered"),
            _feat("Region", 375, 424, description="Disordered (stretched)."),
            _feat("Region", 10, 20, description="DNA binding"),
            _feat("Compositional bias", 30, 40, description="Disordered region"),
        ]
    )
    result = uniprot_parse.extract_disordered_regions(entry)
    assert len(result["features"]) == 2
    for f in result["features"]:
        assert f["type"] == "Region"
        assert "disordered" in f["description"].lower()


def test_extract_structural_annotation_fields():
    entry = make_entry(
        features=[
            _feat("Transmembrane", 12, 34),
            _feat("Transmembrane", 60, 82),
            _feat("Signal", 1, 17),
            _feat("Topological domain", 35, 59),
            _feat("Coiled coil", 100, 130),
            _feat("Compositional bias", 140, 160, description="Polar residues"),
            _feat("Region", 1, 10, description="Disordered"),
        ]
    )
    tm = uniprot_parse.extract_transmembrane(entry)["features"]
    assert [f["type"] for f in tm] == ["Transmembrane", "Transmembrane"]
    sig = uniprot_parse.extract_signal_peptide(entry)["features"]
    assert [f["type"] for f in sig] == ["Signal"]
    topo = uniprot_parse.extract_topological_domains(entry)["features"]
    assert [f["type"] for f in topo] == ["Topological domain"]
    cc = uniprot_parse.extract_coiled_coil(entry)["features"]
    assert [f["type"] for f in cc] == ["Coiled coil"]
    cb = uniprot_parse.extract_compositional_bias(entry)["features"]
    assert [f["type"] for f in cb] == ["Compositional bias"]


def test_extract_isoforms():
    entry = make_entry(
        comments=[
            {
                "commentType": "ALTERNATIVE PRODUCTS",
                "events": ["Alternative promoter usage", "Alternative splicing"],
                "isoforms": [
                    {
                        "name": {"value": "1"},
                        "synonyms": [{"value": "p53"}],
                        "isoformIds": ["P04637-1"],
                        "sequenceIds": ["VSP_006535"],
                        "isoformSequenceStatus": "Displayed",
                    },
                ],
            }
        ]
    )
    result = uniprot_parse.extract_isoforms(entry)
    assert result["events"] == ["Alternative promoter usage", "Alternative splicing"]
    assert result["isoforms"] == [
        {
            "name": "1",
            "synonyms": ["p53"],
            "isoform_ids": ["P04637-1"],
            "sequence_ids": ["VSP_006535"],
            "sequence_status": "Displayed",
        }
    ]


def test_extract_isoforms_empty():
    assert uniprot_parse.extract_isoforms(make_entry()) == {"events": [], "isoforms": []}


def test_extract_sequence():
    entry = make_entry(
        comments=[
            {
                "commentType": "RNA EDITING",
                "locationType": "Known",
                "positions": [{"position": "430"}, {"position": "471"}],
                "note": {"texts": [{"value": "Partially edited."}]},
            },
            {
                "commentType": "SEQUENCE CAUTION",
                "sequenceCautionType": "Erroneous gene model prediction",
                "sequence": "AAA59179.1",
                "note": {"texts": [{"value": "Check this."}]},
            },
            {"commentType": "SEQUENCE CAUTION", "sequenceCautionType": "Erroneous initiation"},
        ],
        features=[
            _feat("Sequence conflict", 5, description="in a different strain"),
            _feat("Alternative sequence", 10, 20, description="in isoform 2"),
            _feat("Helix", 1, 3),
        ],
    )
    result = uniprot_parse.extract_sequence(entry)
    assert result["length"] == 393
    assert result["mol_weight"] == 43653
    assert result["crc64"] == "AD5C149FD8106131"
    assert result["sequence"] == "M" * 393
    assert result["rna_editing"] == [
        {"positions": ["430", "471"], "location_type": "Known", "note": "Partially edited."}
    ]
    assert result["sequence_cautions"] == [
        {"type": "Erroneous gene model prediction", "sequence": "AAA59179.1", "note": "Check this."},
        {"type": "Erroneous initiation", "sequence": None, "note": None},
    ]
    assert [f["type"] for f in result["features"]] == ["Sequence conflict", "Alternative sequence"]


def test_extract_keywords():
    entry = make_entry(
        keywords=[
            {"id": "KW-1", "category": "Technical term", "name": "3D-structure"},
            {"id": "KW-2", "category": "PTM", "name": "Acetylation"},
            {"id": "KW-3", "category": "PTM", "name": "Isopeptide bond"},
        ]
    )
    result = uniprot_parse.extract_keywords(entry)
    assert result["groups"] == [
        {"category": "Technical term", "names": ["3D-structure"]},
        {"category": "PTM", "names": ["Acetylation", "Isopeptide bond"]},
    ]


def test_extract_publications():
    entry = make_entry(
        references=[
            {
                "referenceNumber": 1,
                "citation": {
                    "id": "4006916",
                    "citationType": "journal article",
                    "authors": ["Zakut-Houri R.", "Oren M."],
                    "citationCrossReferences": [
                        {"database": "PubMed", "id": "4006916"},
                        {"database": "DOI", "id": "10.1002/j.1460-2075.1985.tb03768.x"},
                    ],
                    "title": "Human p53 cellular tumor antigen.",
                    "publicationDate": "1985",
                    "journal": "EMBO J.",
                    "firstPage": "1251",
                    "lastPage": "1255",
                    "volume": "4",
                },
                "referencePositions": ["NUCLEOTIDE SEQUENCE [MRNA] (ISOFORM 1)"],
            },
            {
                "referenceNumber": 2,
                "citation": {
                    "id": "CI-X",
                    "citationType": "submission",
                    "authors": ["Chumakov P.M."],
                    "publicationDate": "JUN-1991",
                    "submissionDatabase": "EMBL/GenBank/DDBJ databases",
                },
                "referencePositions": ["NUCLEOTIDE SEQUENCE"],
            },
        ]
    )
    result = uniprot_parse.extract_publications(entry)
    ref0 = result["references"][0]
    assert ref0["number"] == 1
    assert ref0["title"] == "Human p53 cellular tumor antigen."
    assert ref0["citation_type"] == "journal article"
    assert ref0["authors"] == ["Zakut-Houri R.", "Oren M."]
    assert ref0["journal"] == "EMBO J."
    assert ref0["volume"] == "4"
    assert ref0["first_page"] == "1251"
    assert ref0["last_page"] == "1255"
    assert ref0["date"] == "1985"
    assert ref0["pubmed"] == "4006916"
    assert ref0["doi"] == "10.1002/j.1460-2075.1985.tb03768.x"
    assert ref0["scope"] == ["NUCLEOTIDE SEQUENCE [MRNA] (ISOFORM 1)"]
    ref1 = result["references"][1]
    assert ref1["journal"] == "EMBL/GenBank/DDBJ databases"
    assert ref1["pubmed"] is None
    assert ref1["doi"] is None


def test_extract_xrefs():
    entry = make_entry(
        uniProtKBCrossReferences=[
            {
                "database": "EMBL",
                "id": "X02469",
                "properties": [
                    {"key": "ProteinId", "value": "CAA26306.1"},
                    {"key": "Status", "value": "-"},
                    {"key": "MoleculeType", "value": "mRNA"},
                ],
            },
            {"database": "PDB", "id": "5HOU", "properties": [{"key": "Method", "value": "X-ray"}]},
            {"database": "EMBL", "id": "M13121", "properties": [{"key": "ProteinId", "value": "AAA59987.1"}]},
            {"database": "MIM", "id": "191170", "isoformId": "P04637-1"},
        ]
    )
    result = uniprot_parse.extract_xrefs(entry)
    assert [db["database"] for db in result["databases"]] == ["EMBL", "PDB", "MIM"]
    emb = result["databases"][0]
    assert emb["entries"][0] == {
        "id": "X02469",
        "properties": {"ProteinId": "CAA26306.1", "MoleculeType": "mRNA"},
        "isoform_id": None,
    }
    assert len(emb["entries"]) == 2
    assert result["databases"][2]["entries"][0]["isoform_id"] == "P04637-1"


def test_extract_entry_info():
    result = uniprot_parse.extract_entry_info(make_entry())
    assert result["entry_name"] == "P53_HUMAN"
    assert result["accession"] == "P04637"
    assert result["secondary_accessions"] == ["Q15086", "Q15087"]
    assert result["status"] == "Reviewed (Swiss-Prot)"
    assert result["first_public"] == "1987-08-13"
    assert result["last_annotation_update"] == "2026-06-10"
    assert result["last_sequence_update"] == "2009-11-24"
    assert result["entry_version"] == 314
    assert result["sequence_version"] == 4
    assert result["protein_existence"] == "1: Evidence at protein level"
    assert result["annotation_score"] == 5.0


def test_extract_miscellaneous():
    entry = make_entry(
        comments=[
            {"commentType": "MISCELLANEOUS", "texts": [{"value": "Expressed in lymphocytes."}]},
            {"commentType": "CAUTION", "texts": [{"value": "This is a caution."}]},
            {"commentType": "ALLERGEN", "texts": [{"value": "Skin contact."}], "molecule": "Isoform 2"},
            {"commentType": "BIOTECHNOLOGY", "texts": [{"value": "Bioremediation."}]},
            {"commentType": "PHARMACEUTICAL", "texts": [{"value": "Vaccine."}]},
            {"commentType": "TOXIC DOSE", "texts": [{"value": "LD50 0.1 mg/kg."}]},
            {"commentType": "UNKNOWN TOPIC", "texts": [{"value": "Mystery."}]},
            {"commentType": "WEB RESOURCE", "resourceName": "Site", "resourceUrl": "https://x.example"},
        ]
    )
    result = uniprot_parse.extract_miscellaneous(entry)
    assert [t["section"] for t in result["texts"]] == [
        "Miscellaneous",
        "Caution",
        "Allergen",
        "Biotechnology",
        "Pharmaceutical",
        "Toxic dose",
        "Unknown Topic",
    ]
    assert result["texts"][2]["molecule"] == "Isoform 2"
    assert result["web_resources"] == [{"name": "Site", "url": "https://x.example"}]


def test_extract_empty_fields_structure():
    entry = make_entry()
    assert uniprot_parse.extract_function(entry)["texts"] == []
    assert uniprot_parse.extract_function(entry)["sites"] == []
    assert uniprot_parse.extract_ptm(entry)["mass_spectrometry"] == []
    assert uniprot_parse.extract_sequence(entry)["sequence_cautions"] == []
    assert uniprot_parse.extract_diseases(entry)["diseases"] == []
    assert uniprot_parse.extract_publications(entry)["references"] == []
    assert uniprot_parse.extract_interaction(entry)["interactions"] == []
    assert uniprot_parse.extract_expression(entry)["tissue_specificity"] == []
    assert uniprot_parse.extract_structure(entry)["features"] == []
    assert uniprot_parse.extract_subcellular_location(entry)["locations"] == []
    assert uniprot_parse.extract_keywords(entry)["groups"] == []
    assert uniprot_parse.extract_xrefs(entry)["databases"] == []


_FAIR_FIELD_NAMES = [
    "overview",
    "names",
    "function",
    "subcellular_location",
    "ptm",
    "expression",
    "interaction",
    "structure",
    "domains",
    "diseases",
    "variants",
    "disruption_phenotype",
    "polymorphism",
    "disordered_regions",
    "transmembrane",
    "signal_peptide",
    "topological_domains",
    "coiled_coil",
    "compositional_bias",
    "isoforms",
    "sequence",
    "keywords",
    "publications",
    "xrefs",
    "entry_info",
    "miscellaneous",
]


def test_cli_list_fields(tmp_path, capsys):
    code = uniprot_parse.main(["--list-fields"])
    assert code == 0
    result = json.loads(capsys.readouterr().out)
    assert result["ok"] is True
    assert len(result["fields"]) == 26
    assert [f["name"] for f in result["fields"]] == _FAIR_FIELD_NAMES
    assert all("description" in f and f["description"] for f in result["fields"])


def test_cli_list_fields_does_not_read_any_file(capsys):
    code = uniprot_parse.main(["--list-fields", "/nonexistent/path.json"])
    assert code == 0
    result = json.loads(capsys.readouterr().out)
    assert result["ok"] is True
    assert len(result["fields"]) == 26


def test_cli_unknown_field(tmp_path, capsys):
    raw = tmp_path / "in.json"
    raw.write_text(json.dumps(make_entry()))
    code = uniprot_parse.main([str(raw), "--fields", "bogus"])
    assert code == 2
    result = json.loads(capsys.readouterr().out)
    assert result["ok"] is False
    assert result["error"]["code"] == "unknown_field"
    assert "bogus" in result["error"]["message"]
    assert "overview" in result["error"]["message"]
    assert "miscellaneous" in result["error"]["message"]


def test_cli_fields_multiple_keep_order(tmp_path, capsys):
    raw = tmp_path / "in.json"
    entry = make_entry(
        comments=[{"commentType": "DISEASE", "disease": {"diseaseId": "Some disease"}}],
        features=[_feat("Natural variant", 175, description="in cancer")],
    )
    raw.write_text(json.dumps(entry))
    code = uniprot_parse.main([str(raw), "--fields", "diseases,variants"])
    assert code == 0
    result = json.loads(capsys.readouterr().out)
    assert result["ok"] is True
    assert result["mode"] == "fields"
    assert result["accession"] == "P04637"
    assert list(result["fields"].keys()) == ["diseases", "variants"]
    assert result["fields"]["diseases"]["diseases"][0]["name"] == "Some disease"
    assert result["fields"]["variants"]["features"][0]["type"] == "Natural variant"


def test_cli_fields_mode_writes_no_files(tmp_path, capsys, monkeypatch):
    raw = tmp_path / "in.json"
    raw.write_text(json.dumps(make_entry()))
    monkeypatch.chdir(tmp_path)
    code = uniprot_parse.main([str(raw), "--fields", "overview", "--out", str(tmp_path / "out")])
    assert code == 0
    assert set(tmp_path.iterdir()) == {raw}


def test_cli_format_unsupported(tmp_path, capsys):
    raw = tmp_path / "in.json"
    raw.write_text(json.dumps(make_entry()))
    for fmt in ("csv", "txt"):
        capsys.readouterr()
        code = uniprot_parse.main([str(raw), "--fields", "function", "--format", fmt])
        assert code == 2
        result = json.loads(capsys.readouterr().out)
        assert result["ok"] is False
        assert result["error"]["code"] == "unsupported_format"


def test_cli_list_fields_and_fields_conflict(tmp_path, capsys):
    raw = tmp_path / "in.json"
    raw.write_text(json.dumps(make_entry()))
    code = uniprot_parse.main([str(raw), "--list-fields", "--fields", "overview"])
    assert code == 2
    result = json.loads(capsys.readouterr().out)
    assert result["ok"] is False
    assert result["error"]["code"] == "conflicting_args"


def test_cli_fields_output_single_line(tmp_path, capsys):
    raw = tmp_path / "in.json"
    raw.write_text(json.dumps(make_entry()))
    code = uniprot_parse.main([str(raw), "--fields", "overview", "--format", "json"])
    assert code == 0
    out = capsys.readouterr().out
    assert len(out.splitlines()) == 1
    json.loads(out)


def test_cli_fields_missing_file(tmp_path, capsys):
    code = uniprot_parse.main([str(tmp_path / "nope.json"), "--fields", "overview"])
    assert code == 2
    result = json.loads(capsys.readouterr().out)
    assert result["error"]["code"] == "file_not_found"


def test_cli_fields_invalid_json(tmp_path, capsys):
    raw = tmp_path / "bad.json"
    raw.write_text("{not valid json")
    code = uniprot_parse.main([str(raw), "--fields", "overview"])
    assert code == 2
    result = json.loads(capsys.readouterr().out)
    assert result["error"]["code"] == "invalid_json"


def test_cli_fields_missing_accession(tmp_path, capsys):
    raw = tmp_path / "noacc.json"
    raw.write_text(json.dumps({"entryType": "UniProtKB reviewed (Swiss-Prot)"}))
    code = uniprot_parse.main([str(raw), "--fields", "overview"])
    assert code == 2
    result = json.loads(capsys.readouterr().out)
    assert result["error"]["code"] == "invalid_entry"


def test_cli_whole_file_ignores_format(tmp_path, capsys, monkeypatch):
    raw = tmp_path / "in.json"
    raw.write_text(json.dumps(make_entry()))
    monkeypatch.chdir(tmp_path)
    code = uniprot_parse.main([str(raw), "--format", "md"])
    assert code == 0
    assert (Path("uniprot") / "P04637.md").exists()
    result = json.loads(capsys.readouterr().out)
    assert result["ok"] is True
    assert "mode" not in result


_WHOLE_SECTION_MD_FIELDS = [
    "overview",
    "names",
    "function",
    "subcellular_location",
    "ptm",
    "expression",
    "interaction",
    "structure",
    "domains",
    "keywords",
    "publications",
    "xrefs",
    "entry_info",
    "miscellaneous",
]

_PARTIAL_MD_FIELDS = [
    "diseases",
    "variants",
    "disruption_phenotype",
    "polymorphism",
    "disordered_regions",
    "isoforms",
    "sequence",
]

_DISEASE_COMMENT = {
    "commentType": "DISEASE",
    "disease": {
        "diseaseId": "Li-Fraumeni syndrome",
        "acronym": "LFS",
        "diseaseAccession": "DI-00521",
        "description": "A cancer predisposition syndrome.",
        "diseaseCrossReference": {"database": "MIM", "id": "151623"},
    },
}

_ALTERNATIVE_PRODUCTS_COMMENT = {
    "commentType": "ALTERNATIVE PRODUCTS",
    "events": ["Alternative splicing"],
    "isoforms": [
        {
            "name": {"value": "Isoform 1"},
            "isoformIds": ["P04637-1"],
            "isoformSequenceStatus": "Reviewed",
            "sequenceIds": ["VSP_000001"],
        }
    ],
}


def _rich_md_entry():
    return make_entry(
        proteinDescription={
            "recommendedName": {
                "fullName": {"value": "Cellular tumor antigen p53"},
                "shortNames": [{"value": "p53"}],
                "ecNumber": "1.1.1.1",
            },
            "alternativeNames": [{"fullName": {"value": "Phosphoprotein p53"}}],
            "orfNames": [{"value": "TP53A"}],
            "submittedNames": [{"fullName": {"value": "Antigen NY-CO-13"}}],
        },
        keywords=[
            {"category": "Biological process", "name": "Apoptosis"},
            {"category": "Cellular component", "name": "Cytoplasm"},
        ],
        comments=[
            _text_comment("FUNCTION", "Functions as a tumor suppressor."),
            {
                "commentType": "SUBCELLULAR LOCATION",
                "subcellularLocations": [{"location": {"value": "Nucleus"}}],
            },
            _text_comment("TISSUE SPECIFICITY", "Expressed in most tissues."),
            _text_comment("SUBUNIT", "Homodimer."),
            _text_comment("DOMAIN", "The DNA-binding domain."),
            _DISEASE_COMMENT,
            _text_comment("DISRUPTION PHENOTYPE", "Knockout mice develop cancer."),
            _text_comment("POLYMORPHISM", "Some variants are neutral."),
            _text_comment("PTM", "Phosphorylated at multiple sites."),
            _text_comment("MISCELLANEOUS", "Ubiquitously expressed."),
            _ALTERNATIVE_PRODUCTS_COMMENT,
            {"commentType": "RNA EDITING", "positions": [{"position": 10}]},
            {"commentType": "SEQUENCE CAUTION", "sequenceCautionType": "Erroneous initiation"},
        ],
        features=[
            _feat("Helix", 10, 20),
            _feat("Modified residue", 30, 30, "Phosphothreonine"),
            _feat("Domain", 40, 60, "DNA-binding"),
            _feat("Natural variant", 175, description="Missense in cancer"),
            _feat("Region", 1, 286, "Disordered"),
            _feat("Region", 300, 310, "Stable core"),
            _feat("Alternative sequence", 5, 8),
        ],
        references=[
            {
                "referenceNumber": 1,
                "citation": {
                    "title": "The p53 tumor suppressor gene.",
                    "journal": "Nature",
                    "volume": "351",
                    "firstPage": "453",
                    "lastPage": "456",
                    "publicationDate": "1991",
                    "authors": ["Lane D.P."],
                    "citationCrossReferences": [{"database": "PubMed", "id": "2046748"}],
                },
                "referencePositions": ["transcription", "modification"],
            }
        ],
        uniProtKBCrossReferences=[
            {
                "database": "EMBL",
                "id": "X02469",
                "properties": [{"key": "ProteinId", "value": "AAA25172"}],
            }
        ],
    )


def test_md_whole_section_fragments_substrings_of_full_render():
    entry = _rich_md_entry()
    full = uniprot_parse.render_markdown(entry)
    for field in _WHOLE_SECTION_MD_FIELDS:
        frag = uniprot_parse.render_field_markdown(entry, field)
        assert frag, field
        assert frag in full, field


def test_md_overview_fragment_equals_title_block():
    entry = make_entry()
    assert uniprot_parse.render_field_markdown(entry, "overview") == uniprot_parse._title_block(entry)


def test_md_fields_covered_all_slots():
    entry = make_entry()
    for name, _, _ in uniprot_parse._FIELD_SPECS:
        frag = uniprot_parse.render_field_markdown(entry, name)
        assert isinstance(frag, str), name
    for partial in _PARTIAL_MD_FIELDS:
        assert partial not in _WHOLE_SECTION_MD_FIELDS


def test_md_diseases_fragment_verbatim_with_full_section():
    entry = make_entry(comments=[_DISEASE_COMMENT])
    assert uniprot_parse.render_field_markdown(entry, "diseases") == uniprot_parse._section_pathology(
        entry
    )


def test_md_isoforms_fragment_content_matches_full_render():
    entry = make_entry(comments=[_ALTERNATIVE_PRODUCTS_COMMENT])
    frag = uniprot_parse.render_field_markdown(entry, "isoforms")
    full = uniprot_parse.render_markdown(entry)
    for chunk in ("Events: Alternative splicing", "**Isoforms**", "| Isoform 1 | P04637-1 | - | Reviewed | VSP_000001 |"):
        assert chunk in frag
        assert chunk in full


def test_cli_md_diseases_fragment_no_variant_rows(tmp_path, capsys):
    raw = tmp_path / "in.json"
    raw.write_text(
        json.dumps(
            make_entry(comments=[_DISEASE_COMMENT], features=[_feat("Natural variant", 175, description="x")])
        )
    )
    code = uniprot_parse.main([str(raw), "--fields", "diseases", "--format", "md"])
    assert code == 0
    out = capsys.readouterr().out
    assert "## Pathology" in out
    assert "**Diseases**" in out
    assert "Li-Fraumeni syndrome" in out
    assert "| Natural variant" not in out


def test_cli_md_variants_fragment_has_variants_not_diseases(tmp_path, capsys):
    raw = tmp_path / "in.json"
    raw.write_text(
        json.dumps(
            make_entry(comments=[_DISEASE_COMMENT], features=[_feat("Natural variant", 175, description="in cancer")])
        )
    )
    code = uniprot_parse.main([str(raw), "--fields", "variants", "--format", "md"])
    assert code == 0
    out = capsys.readouterr().out
    assert "## Pathology" in out
    assert "**Variants**" in out
    assert "| Natural variant | 175 | in cancer |" in out
    assert "**Diseases**" not in out


def test_cli_md_disordered_regions_fragment_filters(tmp_path, capsys):
    raw = tmp_path / "in.json"
    raw.write_text(
        json.dumps(
            make_entry(
                features=[
                    _feat("Region", 1, 286, "Disordered"),
                    _feat("Region", 300, 310, "Stable core"),
                    _feat("Helix", 11, 20),
                ]
            )
        )
    )
    code = uniprot_parse.main([str(raw), "--fields", "disordered_regions", "--format", "md"])
    assert code == 0
    out = capsys.readouterr().out
    assert "## Family & Domains" in out
    assert "**Disordered regions**" in out
    assert "| Region | 1-286 | Disordered |" in out
    assert "Stable core" not in out
    assert "| Helix" not in out


def test_cli_md_isoforms_fragment_events_and_table(tmp_path, capsys):
    raw = tmp_path / "in.json"
    raw.write_text(json.dumps(make_entry(comments=[_ALTERNATIVE_PRODUCTS_COMMENT])))
    code = uniprot_parse.main([str(raw), "--fields", "isoforms", "--format", "md"])
    assert code == 0
    out = capsys.readouterr().out
    assert "## Sequence" in out
    assert "Events: Alternative splicing" in out
    assert "**Isoforms**" in out
    assert "| Name | Isoform ID(s) | Synonyms | Sequence status | Sequence features |" in out
    assert "| Isoform 1 | P04637-1 | - | Reviewed | VSP_000001 |" in out


def test_cli_md_sequence_fragment_has_code_block_no_isoforms(tmp_path, capsys):
    raw = tmp_path / "in.json"
    raw.write_text(
        json.dumps(
            make_entry(
                comments=[
                    _ALTERNATIVE_PRODUCTS_COMMENT,
                    {"commentType": "RNA EDITING", "positions": [{"position": 10}]},
                    {"commentType": "SEQUENCE CAUTION", "sequenceCautionType": "Erroneous initiation"},
                ],
                features=[_feat("Alternative sequence", 5, 8)],
            )
        )
    )
    code = uniprot_parse.main([str(raw), "--fields", "sequence", "--format", "md"])
    assert code == 0
    out = capsys.readouterr().out
    assert "## Sequence" in out
    assert "Length: 393 aa" in out
    assert "**RNA editing**" in out
    assert "**Sequence caution**" in out
    assert "```\n" in out
    assert "```" in out[-3:]
    assert "**Isoforms**" not in out
    assert "Events:" not in out


def test_cli_md_multiple_fields_order_and_blank_separator(tmp_path, capsys):
    raw = tmp_path / "in.json"
    raw.write_text(
        json.dumps(
            make_entry(comments=[_DISEASE_COMMENT], features=[_feat("Natural variant", 175, description="x")])
        )
    )
    code = uniprot_parse.main([str(raw), "--fields", "diseases,variants", "--format", "md"])
    assert code == 0
    out = capsys.readouterr().out
    assert out.index("**Diseases**") < out.index("**Variants**")
    assert "## Pathology\n\n**Diseases**" in out
    assert "A cancer predisposition syndrome.\n\n## Pathology\n\n**Variants**" in out


def test_cli_md_empty_field_empty_output_exit_zero(tmp_path, capsys):
    raw = tmp_path / "in.json"
    raw.write_text(json.dumps(make_entry()))
    for field in ("structure", "diseases", "variants", "disordered_regions", "polymorphism", "isoforms", "function"):
        capsys.readouterr()
        assert uniprot_parse.main([str(raw), "--fields", field, "--format", "md"]) == 0, field
        assert capsys.readouterr().out == "", field


def test_cli_md_skips_empty_fields_multi_no_blank_tail(tmp_path, capsys):
    raw = tmp_path / "in.json"
    raw.write_text(json.dumps(make_entry(comments=[_text_comment("FUNCTION", "Functions as a tumor suppressor.")])))
    func = uniprot_parse._section_function(make_entry(comments=[_text_comment("FUNCTION", "Functions as a tumor suppressor.")]))
    code = uniprot_parse.main([str(raw), "--fields", "function,structure", "--format", "md"])
    assert code == 0
    out = capsys.readouterr().out
    assert out == func
    assert not out.endswith("\n\n")


def test_cli_md_fields_mode_writes_no_files(tmp_path, capsys, monkeypatch):
    raw = tmp_path / "in.json"
    raw.write_text(json.dumps(make_entry(comments=[_text_comment("FUNCTION", "Functions as a tumor suppressor.")])))
    monkeypatch.chdir(tmp_path)
    code = uniprot_parse.main([str(raw), "--fields", "function", "--format", "md", "--out", str(tmp_path / "out")])
    assert code == 0
    assert set(tmp_path.iterdir()) == {raw}
