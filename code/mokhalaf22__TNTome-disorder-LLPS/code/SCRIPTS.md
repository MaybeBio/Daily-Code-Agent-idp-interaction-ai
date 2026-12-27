# Scripts

Every script of the archive; within each part the numbers give the order in which the scripts are run. Paths in the columns "Reads" and "Writes" are relative to the
folder the script is run from (`../` leads to the neighboring folder); a folder with many files is given with the number of files.
The lists were recorded while the scripts ran (21 December 2026; 17 December 2026 for the scripts that contact a server). For the scripts that query a slow server the test used a few
proteins; the paths shown are those of a full run.

"Needs" names what a script requires beyond the files of this archive: network access, the raw-output archive (the second archive of
the Zenodo record, unpacked over this folder), a separate download (see `DATA_SOURCES.md`), or Google Chrome.

`python3 check_reproduction.py` reruns every script that needs no network and compares its output with the stored files.

## Part 1: from the list of TNTome proteins to one table per protein (`01_protein_table/`)

Run each command from inside `01_protein_table/`.

| Command | What it does | Reads | Writes | Needs |
|---|---|---|---|---|
| `python3 01_extract_ids.py` | UniProt accessions of the TNTome from eLife supplementary file 1 | `elife99172supp1v1.xlsx` | `protein_ids.txt`, `protein_summary.csv` | nothing more |
| `python3 02_fetch_sequences.py` | Sequences and annotations of the TNTome proteins from UniProt | `protein_ids.txt` | `results/uniprot/annotations.tsv`, `sequences/tnt_proteins.fasta` | network |
| `python3 03_parse_ridao.py ridao_manual/MDP_MODE ridao_summary.tsv` | Per-protein disorder summary (PPIDR, class, CH-CDF) from the per-residue RIDAO output | `ridao_manual/MDP_MODE/` (1,178 files) | `ridao_summary.tsv` | the raw-output archive |
| `python3 04_filter_fasta_by_disorder.py ridao_summary.tsv sequences/tnt_proteins.fasta` | Sequences of the highly disordered proteins, for FuzDrop | `ridao_summary.tsv`, `sequences/tnt_proteins.fasta` | `top_disordered.fasta`, `top_disordered_ids.txt` | nothing more |
| `python3 05_extract_extremes.py` | The most disordered (PPIDR > 97%) and the most ordered (PPIDR < 0.5%) proteins | `ridao_summary.tsv` | `tnt_disorder_extremes.csv` | nothing more |
| `python3 06_run_d2p2.py top_disordered_ids.txt d2p2_output` | D2P2 consensus disorder of the highly disordered proteins | `top_disordered_ids.txt` | `d2p2_output/d2p2_analysis_log.txt`, `d2p2_output/d2p2_summary.tsv` | network |
| `python3 07_recover_d2p2_missing.py d2p2_output/d2p2_summary.tsv sequences/tnt_proteins.fasta d2p2_recovery` | D2P2 query by sequence for the proteins not found by accession | `d2p2_output/d2p2_summary.tsv`, `sequences/tnt_proteins.fasta` | `d2p2_recovery/d2p2_recovery_report.txt`, `d2p2_recovery/d2p2_summary_updated.tsv` | network |
| `python3 08_run_fuzdrop.py top_disordered.fasta` | FuzDrop submission through Chrome, one sequence at a time, with no input from a person | `top_disordered.fasta` | `fuzdrop_drivers.csv`, `fuzdrop_errors.csv` | network and Google Chrome |
| `python3 09_extract_drivers.py` | Accessions of the predicted LLPS drivers (pLLPS >= 0.60) | `fuzdrop_drivers.csv`, `top_disordered_ids.txt`, `../02_analyses/results/fuzdrop_remaining.csv`, `../external_data/fuzdrop_first188_2026-01/fuzdrop_pllps_results.csv` | `driver_ids.txt`, `fuzdrop_highly_disordered.csv` | nothing more |
| `python3 10_run_string_analysis.py driver_ids.txt string_results` | STRING network and enrichment of the drivers (fixed version 12.0) | `driver_ids.txt` | `string_results/` (7 files) | network |
| `python3 11_build_master_table.py` | Master table: one row per protein with every result of this part | `d2p2_output/d2p2_summary.tsv`, `elife99172supp1v1.xlsx`, `fuzdrop_errors.csv`, `fuzdrop_highly_disordered.csv`, `protein_summary.csv`, `ridao_summary.tsv`, `results/uniprot/annotations.tsv`, `string_results/` (4 files) | `tables_results/` (4 files) | nothing more |
| `python3 12_run_elm_analysis.py` | ELM motif search for the most disordered proteins | `tnt_disorder_extremes.csv` | `elm_results/elm_detailed_motifs.tsv`, `elm_results/elm_summary_counts.tsv` | network |
| `python3 13_recover_elm_missing.py` | ELM search repeated for the proteins that failed | `elm_results/elm_detailed_motifs.tsv`, `elm_results/elm_summary_counts.tsv`, `tnt_disorder_extremes.csv` | `elm_results/elm_detailed_motifs.tsv`, `elm_results/elm_summary_counts.tsv` | network |
| `python3 14_generate_elm_table.py` | Table of ELM motif counts of the most disordered proteins (Table 7) | `elm_results/elm_summary_counts.tsv`, `tables_results/master_integration_table.tsv`, `tnt_disorder_extremes.csv` | `Table_1_ELM_Enrichment.xlsx` | nothing more |
| `python3 14b_annotate_extremes.py` | Annotated list of the most disordered and most ordered proteins (Table 4) | `elm_results/elm_summary_counts.tsv`, `tables_results/master_integration_table.tsv`, `tnt_disorder_extremes.csv`, `../external_data/uniprot_annotations_2026-01/tnt_proteome_complete_analysis.tsv` | `extremes_annotated.csv` | nothing more |
| `python3 15_make_enrichment_table.py` | Table of the top STRING enrichment terms per category (Table 9) | `string_results/string_enrichment_significant.tsv` | `tables_results/STRING_enrichment_table.tsv`, `tables_results/STRING_enrichment_table.xlsx` | nothing more |
| `python3 16_fetch_alphafold.py` | AlphaFold Database models of the most disordered proteins | `tnt_disorder_extremes.csv` | `alphafold_structures/` (16 files) | network |
| `python3 17_fetch_alphafold_ordered.py` | AlphaFold Database models of the most ordered proteins | `tnt_disorder_extremes.csv` | `alphafold_ordered/` (17 files) | network |
| `python3 18_analyze_afflecto.py` | Radius of gyration and per-residue flexibility of the AFflecto ensembles (Figure 10) | `AFflecto/` (1,623 files), `tables_results/master_integration_table.tsv`, `tnt_disorder_extremes.csv` | `figures/afflecto_ensembles.png`, `outputs/afflecto_rg.json`, `outputs/afflecto_summary.tsv` | the raw-output archive |
| `python3 19_generate_figures.py` | Figures 1, 3-6, 11-14, S1 and S3, drawn from the master table | `extremes_annotated.csv`, `string_results/string_enrichment_significant.tsv`, `tables_results/master_integration_table.tsv` | `figures/` (11 files) | nothing more |
| `python3 membrane_control/step1_parse_atlas.py` | Membrane reference set from the Human Protein Atlas list, mapped to UniProt | `atlas/atlas.tsv` | `membrane_control/membrane_ids.tsv` | network |
| `python3 membrane_control/step2_fetch_seqs.py` | Sequences of the membrane reference set from UniProt | `membrane_control/membrane_ids.tsv` | `membrane_control/membrane.fasta`, `membrane_control/membrane_seq_lengths.tsv` | network |
| `python3 membrane_control/step3_tntome_from_ridao.py` | PPIDR of the TNTome by three predictors from the RIDAO output | `ridao_manual/MDP_MODE/` (1,177 files) | `membrane_control/tntome_ppidr_by_predictor.tsv` | the raw-output archive |
| `python3 membrane_control/step4_iupred_score.py membrane_control/tntome_accs.txt membrane_control/tntome_iupred_api.tsv` | IUPred2A scores from the IUPred server, as a cross-check of the RIDAO values | `membrane_control/tntome_accs.txt` | `membrane_control/iupred_cache/` (one file per protein), `membrane_control/tntome_iupred_api.tsv` | network |
| `python3 membrane_control/step5_final.py` | TNTome against the membrane reference set: classes, chi-square tests, figure | `membrane_control/membrane_control_ridao/MDP-MODE/` (2,790 files), `membrane_control/` (4 files) | `figures/membrane_disorder_control.png`, `membrane_control_chisquare.tsv`, `membrane_control_comparison.tsv`, `membrane_control_comparison.xlsx`, `membrane_disorder_classified.tsv` | the raw-output archive |
| `python3 membrane_control/step6_vsl2_paper_scheme.py` | TNTome, membrane reference set and whole proteome on the PONDR VSL2 scheme of the whole-proteome study (Figure 2A) | `membrane_control/membrane_control_ridao/MDP-MODE/` (2,789 files), `membrane_control/tntome_ppidr_by_predictor.tsv`, `ridao_summary.tsv`, `../02_analyses/results/control_membrane_set_annotated.tsv` | `vsl2_paper_scheme_comparison.tsv`, `vsl2_paper_scheme_tests.tsv` | the raw-output archive |

## Part 2: controls, statistics, networks, figures and Supplementary Data 1 (`02_analyses/`)

Run each command from inside `02_analyses/` (the scripts find their folders from their own location, so any folder works).

| Command | What it does | Reads | Writes | Needs |
|---|---|---|---|---|
| `python3 scripts/01_u2os_control_fetch.py` | U2OS control set (Beck et al. 2011 proteins not in the TNTome) and its sequences from UniProt | `../01_protein_table/tables_results/master_integration_table.tsv`, `../external_data/beck_2011_u2os_proteome/extracted/msb201182-s2.xls` | `results/beck2011_copies_per_cell.tsv`, `server_inputs/u2os_control_accessions.txt`, `server_inputs/u2os_control_beck2011.fasta`, `server_inputs/u2os_control_not_in_current_uniprot.txt` | network, a separate download |
| `python3 scripts/02_build_protein_table.py` | Per-protein table with every score, location and abundance | `../01_protein_table/` (1,183 files), `results/beck2011_copies_per_cell.tsv`, `results/fuzdrop_remaining.csv`, `../external_data/` (5 files) | `results/S1_protein_table.tsv` | the raw-output archive |
| `python3 scripts/03_make_server_inputs.py` | Sequence files for FuzDrop and RIDAO (the stored record is kept) | `../01_protein_table/sequences/tnt_proteins.fasta`, `results/S1_protein_table.tsv`, `server_inputs/fuzdrop_remaining.fasta`, `server_inputs/u2os_control_beck2011.fasta` | `server_inputs/` (5 files) | nothing more |
| `python3 scripts/04_parse_ridao_jobs.py` | Parses the RIDAO jobs of the U2OS control and of the repeat run | `../01_protein_table/tables_results/master_integration_table.tsv`, `RIDAO/` (6,957 files), `results/iupred_cache_u2os/` (3,977 files) | `results/ridao_rerun_report.txt`, `results/ridao_rerun_tntome.tsv`, `results/u2os_control_ridao.tsv` | the raw-output archive |
| `python3 scripts/05_controls.py` | TNT against vesicle fraction; variants of the membrane reference set | `../01_protein_table/atlas/atlas.tsv`, `../01_protein_table/membrane_control/membrane_ids.tsv`, `results/S1_protein_table.tsv`, `results/beck2011_copies_per_cell.tsv`, `results/membrane_control_ppidr.tsv`, `../external_data/hpa_cell_line_rna/rna_celline_U2OS_only.tsv` | `results/` (4 files) | nothing more |
| `python3 scripts/06_u2os_control_analysis.py` | TNTome against the rest of the U2OS proteome, unmatched and matched (Table 2) | `results/S1_protein_table.tsv`, `results/beck2011_copies_per_cell.tsv`, `results/u2os_control_ridao.tsv` | `results/` (7 files) | nothing more |
| `python3 scripts/07_fuzdrop_control.py make` | Stratified sample of the U2OS control for FuzDrop | `../01_protein_table/sequences/tnt_proteins.fasta`, `results/S1_protein_table.tsv`, `results/u2os_control_ridao.tsv`, `results/u2os_control_strata_membership.tsv`, `server_inputs/u2os_control_beck2011.fasta` | `server_inputs/fuzdrop_repeatability_set.tsv`, `server_inputs/fuzdrop_u2os_control_sample.fasta`, `server_inputs/fuzdrop_u2os_control_sample_design.tsv` | nothing more |
| `python3 scripts/07_fuzdrop_control.py analyse` | Driver fractions of TNTome and control, unmatched and matched (Table 5) | `results/` (4 files), `server_inputs/fuzdrop_repeatability_set.tsv`, `server_inputs/fuzdrop_u2os_control_sample_design.tsv` | `results/` (5 files) | nothing more |
| `python3 scripts/08_llps_and_distribution.py` | pLLPS by disorder class, sensitivity analyses, correlations | `results/S1_protein_table.tsv` | `results/` (8 files) | nothing more |
| `python3 scripts/09_glycine_check.py make` | Sequences for the test of the appended glycine | `../01_protein_table/sequences/tnt_proteins.fasta`, `results/S1_protein_table.tsv` | `server_inputs/fuzdrop_glycine_check.fasta` | nothing more |
| `python3 scripts/09_glycine_check.py analyse` | Effect of one appended glycine on the FuzDrop score | `../01_protein_table/sequences/tnt_proteins.fasta`, `results/S1_protein_table.tsv`, `results/fuzdrop_glycine_check.csv` | `results/glycine_check_controls.tsv`, `results/glycine_check_report.txt` | nothing more |
| `python3 scripts/10_coiled_coil.py` | Coiled-coil annotation from UniProt and its effect on the classes | `results/S1_protein_table.tsv` | `results/` (5 files) | network |
| `python3 scripts/11_string_api.py` | STRING networks and enrichment at the fixed version 12.0 | `results/S1_protein_table.tsv` | `results/` (6 files) | network |
| `python3 scripts/12_network.py` | Network thresholds, random and rewired controls, communities (STRING 12.0; Table S2) | `results/` (5 files) | `results/` (9 files) | nothing more |
| `python3 scripts/12_network.py current` | The same network analysis on the later STRING version (side check) | `results/` (5 files) | `results/` (9 files) | nothing more |
| `python3 scripts/13_compartments_enrichment.py` | Compartment tables, location-stratified disorder, GO enrichment against the TNTome (Table S3) | `../01_protein_table/string_results/string_enrichment_significant.tsv`, `results/S1_protein_table.tsv`, `results/string_enrichment_drivers_vs_tntome_v12_0.tsv` | `results/` (8 files) | nothing more |
| `python3 scripts/14_all_drivers.py` | Repeats the driver analyses for all 330 predicted drivers | `results/` (4 files) | `results/` (10 files) | nothing more |
| `python3 scripts/15_concordance_and_checks.py` | Agreement between classification schemes (Table 3); abundance checks | `results/S1_protein_table.tsv`, `results/beck2011_copies_per_cell.tsv`, `results/role_class_per_protein.tsv`, `../external_data/d2p2_full_tntome_2026-03/d2p2_recoverd/d2p2_summary_updated.tsv` | `results/` (8 files) | nothing more |
| `python3 scripts/16_rbp_fraction_checks.py` | Where the RNA-binding proteins and the network hubs sit | `results/S1_protein_table.tsv`, `results/abundance_tnt_vs_cell_per_protein.tsv`, `results/role_class_per_protein.tsv` | `results/rbp_fraction_report.txt`, `results/rbp_hubs_fraction.tsv`, `results/rbp_share_by_fraction.tsv` | nothing more |
| `python3 scripts/17_motifs.py` | Motif density, overlaps, ELM filters and the shuffled-sequence control (Table S1) | `../01_protein_table/` (18 files), `results/S1_protein_table.tsv`, `../external_data/elm_class_definitions/elms_index.tsv` | `results/` (5 files) | the raw-output archive and a separate download |
| `python3 scripts/18_u2os_expression.py` | Expression of TNTome genes in U2OS and other cell lines | `results/S1_protein_table.tsv`, `results/role_class_per_protein.tsv`, `results/u2os_expression_matrix_tntome.tsv` | `results/u2os_expression_by_group.tsv`, `results/u2os_expression_per_protein.tsv`, `results/u2os_expression_report.txt` | nothing more |
| `python3 scripts/19_fetch_control_locations.py` | Subcellular location of the control proteins from UniProt | `results/u2os_control_ridao.tsv` | `../external_data/uniprot_location_u2os_control_2026-12/uniprot_location_u2os_control.tsv` | network |
| `python3 scripts/20_location_role_table.py` | Disorder, phase separation and hubs by location and role (Table 6) | `results/` (4 files), `../external_data/uniprot_location_u2os_control_2026-12/uniprot_location_u2os_control.tsv` | `results/location_control_comparison.tsv`, `results/location_role_report.txt`, `results/location_role_table.tsv` | nothing more |
| `python3 scripts/21_fetch_keywords.py` | UniProt keywords of the TNTome and control proteins | `results/S1_protein_table.tsv`, `results/u2os_control_ridao.tsv` | `../external_data/uniprot_keywords_tntome_and_control_2026-12/uniprot_keywords_tntome_and_control.tsv` | network |
| `python3 scripts/22_tntome_membership.py` | Which U2OS proteins are found in the TNTome, at equal abundance | `results/S1_protein_table.tsv`, `results/role_class_per_protein.tsv`, `results/u2os_control_strata_membership.tsv`, `../external_data/uniprot_keywords_tntome_and_control_2026-12/uniprot_keywords_tntome_and_control.tsv`, `../external_data/uniprot_location_u2os_control_2026-12/uniprot_location_u2os_control.tsv` | `results/` (7 files) | nothing more |
| `python3 scripts/23_extreme_lists.py` | The two lists of Table 4 and the nearest proteins outside them | `../01_protein_table/extremes_annotated.csv`, `results/S1_protein_table.tsv` | `results/extreme_lists.tsv`, `results/extreme_lists_report.txt` | nothing more |
| `python3 scripts/24_render_alphafold_figures.py prepare` | Orients the AlphaFold models and writes the ChimeraX script | `../01_protein_table/alphafold_ordered/` (4 files), `../01_protein_table/alphafold_structures/` (4 files) | `figures/alphafold_panels/` (9 files), `results/alphafold_figure_models.tsv` | nothing more |
| `python3 scripts/24_render_alphafold_figures.py compose` | Assembles Figures 7 and 8 from the rendered panels | `../01_protein_table/alphafold_ordered/` (4 files), `../01_protein_table/alphafold_structures/` (4 files), `figures/alphafold_panels/` (8 files) | `figures/` (4 files) | nothing more |
| `python3 scripts/24b_alphafold_galleries.py` | Figures S4 and S5: AlphaFold models of all proteins of the two lists of Table 4 | `../01_protein_table/` (34 files) | `figures/alphafold_gallery_disordered.png`, `figures/alphafold_gallery_ordered.png`, `results/alphafold_gallery_models.tsv` | nothing more |
| `python3 scripts/24c_render_figure_9.py prepare` | Orients the AFflecto ensembles of HMGB2 and CD81 and writes the VMD script (Figure 9) | `../01_protein_table/AFflecto/P60033_AFflecto_results/P60033PDBs/` (27 files), `../01_protein_table/AFflecto_HMGB2/P26583_AFflecto_results/P26583PDBs/` (28 files) | `figures/` (56 files) | the raw-output archive |
| `python3 scripts/24c_render_figure_9.py compose` | Assembles Figure 9 from the two rendered pictures | `figures/ensemble_panels/A_HMGB2.png`, `figures/ensemble_panels/B_CD81.png` | `figures/afflecto_HMGB2_CD81.png` | nothing more |
| `python3 scripts/24d_afflecto_cleaved_segments.py fetch` | UniProt signal peptides, transit peptides and propeptides of the most ordered proteins | `../01_protein_table/outputs/afflecto_rg.json` | `../external_data/uniprot_cleaved_segments_2026-12/uniprot_cleaved_segments.tsv` | network |
| `python3 scripts/24d_afflecto_cleaved_segments.py analyse` | Flexibility of the AFflecto ensembles without the segments cut off in the mature proteins (Section 3.3) | `../01_protein_table/AFflecto/` (15 ensembles), `../01_protein_table/outputs/afflecto_rg.json`, `../external_data/uniprot_cleaved_segments_2026-12/uniprot_cleaved_segments.tsv` | `results/afflecto_mature_chain.tsv`, `results/afflecto_mature_chain_report.txt` | the raw-output archive |
| `python3 scripts/25_network_figure.py` | Figure S6: network of the whole TNTome | `results/S1_protein_table.tsv`, `results/network_full_degree_v12_0.tsv`, `results/string_edges_full_tntome_v12_0.tsv` | `figures/tntome_network.png`, `figures/tntome_network_300dpi.png`, `results/network_figure_layout.tsv` | nothing more |
| `python3 scripts/26_compartment_figure.py` | Figure 15: compartments of the drivers against the other proteins | `results/compartment_contingency_tables.tsv` | `figures/compartments_300dpi.png`, `figures/compartments_600dpi.png` | nothing more |
| `python3 scripts/27_figure_S2.py` | Figure S2: pLLPS against sequence length | `results/S1_protein_table.tsv` | `figures/pLLPS_vs_length_300dpi.png`, `figures/pLLPS_vs_length_600dpi.png` | nothing more |
| `python3 scripts/27b_figure_2.py` | Figure 2: disorder classes of the TNTome, the whole proteome and the membrane reference set | `../01_protein_table/membrane_control_comparison.tsv`, `../01_protein_table/vsl2_paper_scheme_comparison.tsv` | `figures/membrane_reference_set_300dpi.png`, `figures/membrane_reference_set_600dpi.png` | nothing more |
| `python3 scripts/28_export_figures.py` | Final figure files under the figure numbers of the paper | `../01_protein_table/figures/afflecto_ensembles.png`, `figures/` (9 files) | `figures/final/` (21 files) | nothing more |
| `python3 scripts/29_build_supplementary_data.py` | Supplementary Data 1: workbook and tab-separated tables | `../01_protein_table/elm_results/elm_detailed_motifs.tsv`, `../01_protein_table/string_results/string_enrichment_all.tsv`, `../01_protein_table/string_results/string_network_metrics.tsv`, `results/` (27 files), `../external_data/uniprot_location_u2os_control_2026-12/uniprot_location_u2os_control.tsv` | `supplementary/Supplementary_Data_1.xlsx`, `supplementary/tsv/` (21 files) | nothing more |

## Scripts that contact a server: tests of 17, 18 and 21 December 2026

Each script was run in a scratch copy and what it downloaded was compared with the stored file. Public databases
change, so a repeated download can differ from the stored file in a few entries. The stored files are the ones
the reported numbers rest on. The tests of 17 and 18 December were run on version 1.0.0; the scripts that version
1.1.0 changed and that contact a server were tested again on 21 December 2026.

| Script | Server | Scope of the test | Result |
|---|---|---|---|
| `02_fetch_sequences.py` | UniProt | all 1,177 proteins | 1,176 sequences identical to the stored file; 1 changed in UniProt since the download (P24928); protein or gene names changed in 35 annotation rows |
| `16_fetch_alphafold.py`, `17_fetch_alphafold_ordered.py` | AlphaFold Protein Structure Database | 16 + 17 models (21 December) | all 33 files identical |
| `24d_afflecto_cleaved_segments.py fetch` | UniProt | 17 proteins (21 December, version 1.2.0) | the stored file is this download |
| `10_run_string_analysis.py` | STRING, fixed version 12.0 | 220 drivers (21 December) | all 6 tables identical; the report differs only in the date of the run |
| `11_string_api.py` | STRING, fixed version 12.0 | full | all 6 files identical |
| `06_run_d2p2.py` | D2P2 | 3 proteins | values identical to the stored table |
| `07_recover_d2p2_missing.py` | D2P2 | the 9 proteins not found by accession | runs; none recovered, as in the stored table (the sequence queries ended in connection errors on that day) |
| `12_run_elm_analysis.py` | ELM | 2 proteins (21 December) | the 120 motif matches and the counts identical to the stored tables |
| `13_recover_elm_missing.py` | ELM | not tested | it repeats the search only for proteins that failed, and none failed |
| `membrane_control/step1_parse_atlas.py` | UniProt | full | 2,795 rows; one gene is now mapped to another UniProt accession |
| `membrane_control/step2_fetch_seqs.py` | UniProt | all 2,795 proteins | 2,794 sequences identical; 1 changed in UniProt (Q6IQ22) |
| `membrane_control/step4_iupred_score.py` | IUPred2A | 3 proteins | per-residue output and summary identical |
| `01_u2os_control_fetch.py` | UniProt | all 6,182 control proteins | all 4 files identical |
| `10_coiled_coil.py` | UniProt | full | all 5 files identical |
| `19_fetch_control_locations.py` | UniProt | full | identical |
| `21_fetch_keywords.py` | UniProt | full | identical |
| `08_run_fuzdrop.py` | FuzDrop | not part of this test | the script drives Chrome on a site that uses reCAPTCHA, so it was left out of the automated test; the authors ran it for the FuzDrop scores of this study (see `README.md`, "Steps run on web servers") |

The D2P2 server answered only part of the time in December 2026, and the ELM server did not answer on 17 and 18
December. The D2P2 and ELM scripts therefore test first whether their server answers, and stop with a message if
it does not.
