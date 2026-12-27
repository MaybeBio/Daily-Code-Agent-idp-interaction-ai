# Data sources

Third-party data used by the scripts, where each file sits in this archive, and under which license it is
redistributed. The MIT license of this archive covers the code only. Third-party files keep the license of
their source, and tables derived from them carry the same attribution requirement.

Dates are the retrieval month in the folder name where one is given, otherwise the date stamp of the file.

## Included in this archive

| Source | What is used | Location in this archive | Address | License | Retrieved |
|---|---|---|---|---|---|
| Notario Manzano et al., eLife 2024;13:RP99172, doi:10.7554/eLife.99172 | Supplementary file 1 (the 1,177 TNTome proteins with iBAQ values) | `01_protein_table/elife99172supp1v1.xlsx` | `https://cdn.elifesciences.org/articles/99172/elife-99172-supp1-v1.xlsx` | CC BY 4.0 | January 2026 |
| same | Supplementary files 2-8 (files 5 and 6 hold the comparison of tunneling nanotubes with extracellular vesicles and particles) | `external_data/elife_99172_supp_files/` | `https://cdn.elifesciences.org/articles/99172/elife-99172-supp<N>-v1.xlsx` | CC BY 4.0 | 14 December 2026 |
| UniProt | Sequences and annotations of the TNTome | `01_protein_table/sequences/`, `01_protein_table/results/uniprot/`, `external_data/uniprot_annotations_2026-01/` | `https://rest.uniprot.org` | CC BY 4.0 | January-March 2026 |
| UniProt | Sequences of the U2OS control proteins and of the membrane reference set | `02_analyses/server_inputs/u2os_control_*.fasta`, `01_protein_table/membrane_control/*.fasta` | `https://rest.uniprot.org` | CC BY 4.0 | December 2026; July 2026 |
| UniProt | Curated subcellular location of the 6,182 control proteins | `external_data/uniprot_location_u2os_control_2026-12/` | `https://rest.uniprot.org` | CC BY 4.0 | 14 December 2026 |
| UniProt | Keywords of the 1,177 TNTome and 6,182 control proteins | `external_data/uniprot_keywords_tntome_and_control_2026-12/` | `https://rest.uniprot.org` | CC BY 4.0 | 14 December 2026 |
| STRING v12.0 | Networks and functional enrichment of the predicted drivers and of the whole TNTome | `01_protein_table/string_results/`, `external_data/string_full_tntome_2026-01/`, `02_analyses/results/string_*_v12_0.tsv` (and `*_current.tsv`, the live version in December 2026, kept for comparison) | `https://version-12-0.string-db.org` | CC BY 4.0 | January, July and December 2026 |
| AlphaFold Protein Structure Database | 33 models (the 16 most disordered and the 17 most ordered proteins); model files dated 1 August 2025 | `01_protein_table/alphafold_structures/`, `01_protein_table/alphafold_ordered/`, rotated copies in `02_analyses/figures/alphafold_panels/` | `https://alphafold.ebi.ac.uk` | CC BY 4.0 | June and December 2026 |
| Human Protein Atlas | Search export for "cellular membrane" (2,805 genes), the starting list of the membrane reference set | `01_protein_table/atlas/atlas.tsv` | `https://www.proteinatlas.org` | CC BY-SA 4.0 | July 2026 |
| Human Protein Atlas | RNA expression in cell lines: the U2OS rows of `rna_celline.tsv` | `external_data/hpa_cell_line_rna/rna_celline_U2OS_only.tsv` | `https://www.proteinatlas.org/download/tsv/rna_celline.tsv.zip` | CC BY-SA 4.0 | 14 December 2026 |
| Human Protein Atlas (derived) | Expression of the TNTome genes across cell lines, computed by `18_u2os_expression.py` | `02_analyses/results/u2os_expression_*.tsv` | as above | CC BY-SA 4.0 | 14 December 2026 |

The eLife supplementary files are redistributed unchanged. As published, their internal workbook
properties contain a folder path from the computer of the original authors.

## Predictions computed for this study on public servers

The sequences submitted and the tables returned or parsed are included. The per-residue and
per-conformer raw outputs are in the separate raw-output archive (see `README.md`).

| Server | Address | How it was run | Result tables in this archive |
|---|---|---|---|
| RIDAO | `https://ridao.app` | manual upload, MDP mode | `01_protein_table/ridao_summary.tsv`, `02_analyses/results/u2os_control_ridao.tsv`, `02_analyses/results/ridao_rerun_tntome.tsv` |
| FuzDrop | `https://fuzdrop.bio.unipd.it` | `01_protein_table/08_run_fuzdrop.py`, which submits each sequence through Chrome | `01_protein_table/fuzdrop_drivers.csv`, `external_data/fuzdrop_first188_2026-01/`, `02_analyses/results/fuzdrop_remaining.csv`, `fuzdrop_u2os_control.csv`, `fuzdrop_glycine_check.csv` |
| D2P2 | `https://d2p2.pro` | `01_protein_table/06_run_d2p2.py`, `07_recover_d2p2_missing.py` | `01_protein_table/d2p2_output/`, `external_data/d2p2_full_tntome_2026-03/` |
| ELM | `http://elm.eu.org` | `01_protein_table/12_run_elm_analysis.py`, `13_recover_elm_missing.py` | `01_protein_table/elm_results/` |
| IUPred2A | `https://iupred2a.elte.hu` | `01_protein_table/membrane_control/step4_iupred_score.py` | `01_protein_table/membrane_control/membrane_iupred.tsv`, `tntome_iupred_api.tsv` |
| AFflecto | `https://moma.laas.fr/applications/AFflecto/` | manual upload of the AlphaFold models of the 17 most ordered proteins (1 July and 20 December 2026; UBL5 and ANXA3 have no flexible region and gave no ensemble) and of HMGB2 (20 conformers requested, 28 returned) | `01_protein_table/outputs/afflecto_summary.tsv`, `afflecto_rg.json` |

## Not included: download before running the scripts that need them

| Source | What is used | Where to put it | Address | Needed by | Why it is not included |
|---|---|---|---|---|---|
| Beck et al., Mol Syst Biol 2011;7:549, doi:10.1038/msb.2011.82 (PMC3261713) | Supplementary Table S2, sheet "Copies per cell" (protein copies per U2OS cell) | `external_data/beck_2011_u2os_proteome/extracted/msb201182-s2.xls` | `https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3261713/supplementaryFiles` | `01_u2os_control_fetch.py` | The article is distributed under the Creative Commons Attribution Noncommercial Share Alike 3.0 Unported License (statement on its PubMed Central page, read 17 December 2026); the supplementary files themselves carry no license statement, so the raw files are left out |
| ELM resource | Motif class definitions with regular expressions, download version 1.4, 353 classes | `external_data/elm_class_definitions/elms_index.tsv` | `http://elm.eu.org/elms/elms_index.tsv` | `17_motifs.py` | The ELM home page (read 21 December 2026) allows ELM data to be downloaded and distributed for non-commercial use only, under the ELM Software License Agreement; the other files of this archive are under open licenses, so this file is left out |
| Human Protein Atlas | Full table of RNA expression in cell lines (206 MB) | `external_data/hpa_cell_line_rna/rna_celline.tsv.zip` | `https://www.proteinatlas.org/download/tsv/rna_celline.tsv.zip` | `18_u2os_expression.py`, only if `results/u2os_expression_matrix_tntome.tsv` is deleted | Size |

Tables computed from these sources by the scripts are included with attribution:

- From Beck et al. 2011 (CC BY-NC-SA 3.0): `02_analyses/results/beck2011_copies_per_cell.tsv` (accession and copies per cell
  parsed from Table S2 by `01_u2os_control_fetch.py`) and the copies-per-cell columns of the per-protein
  tables (`S1_protein_table.tsv`, `u2os_control_strata_membership.tsv`, `abundance_*.tsv`,
  `fuzdrop_control_per_protein.tsv`, and the corresponding sheets of Supplementary Data 1).
- From ELM: `02_analyses/results/motif_*.tsv`. These tables hold counts and densities of motif matches per
  protein; the regular expressions of the ELM classes themselves are not in this archive.
