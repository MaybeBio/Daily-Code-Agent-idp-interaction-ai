# Connecting the Drops: Computational Dissection of Intrinsic Disorder and Phase-Separation Propensity in the U2OS Tunneling Nanotube Proteome

Mohamed A. Khalaf, Arjan van der Vaart, Vladimir N. Uversky

This archive holds the code, the input files and the result tables of the study named above. The study
analyzes the 1,177 proteins of the tunneling nanotube proteome (TNTome) of U2OS cells reported by
Notario Manzano et al. (eLife 2024;13:RP99172): intrinsic disorder (RIDAO, CH-CDF analysis, D2P2), predicted
liquid-liquid phase separation (FuzDrop), short linear motifs (ELM), protein-protein interaction networks
(STRING v12.0), structural models (AlphaFold Protein Structure Database, AFflecto), and comparisons with the
rest of the U2OS proteome (Beck et al., Mol Syst Biol 2011;7:549) and with a membrane reference set.

Main numbers, as reported in the paper: of 1,176 proteins, 260 (22.1%) are highly disordered; 330 of
the 1,174 proteins scored by FuzDrop (28.1%) are predicted phase-separation drivers (pLLPS >= 0.60), among
them 220 of the 258 scored highly disordered proteins (85.3%). All statements about phase separation are
predictions.

The consensus disorder score of a residue is the arithmetic mean of the scores of the six predictors that RIDAO
runs (PONDR VL-XT, VSL2B, VL3, IUPred-short, IUPred-long and PONDR-FIT); a residue with a mean of 0.5 or more
counts as disordered. The MDP column that the RIDAO server writes is not used: for 447 of the 1,176 proteins it
holds the sum of five of the scores divided by six (`03_parse_ridao.py` explains this, and the per-protein table
keeps the value from that column for comparison).

Version 1.2.0 of this archive goes with the revised paper. Version 1.0.0 had used the server's MDP column; see
"Changes in version 1.1.0" and "Changes in version 1.2.0" at the end.

## How the archive is organized

The analysis has two parts, and each part has one folder. The scripts are numbered in the order in which
they are run.

| Folder or file | Content |
|---|---|
| `01_protein_table/` | Part 1, from the list of TNTome proteins to one table per protein: 19 numbered scripts, `14b_annotate_extremes.py` and the 6 steps of the membrane reference set (`membrane_control/`), with their inputs, result tables and figures. Its main product is `tables_results/master_integration_table.tsv` |
| `02_analyses/` | Part 2, everything computed from that table: controls, statistics, networks, the final figures and Supplementary Data 1. `scripts/` (29 numbered scripts, four more with a letter after the number, and `common.py`), `results/`, `supplementary/` (Supplementary Data 1 as a workbook and as 21 tab-separated files), `figures/` (final figure files in `figures/final/`), `server_inputs/` (the sequence files submitted to the servers) |
| `external_data/` | Downloaded files read by the scripts of part 2 |
| `SCRIPTS.md` | Every script: the command, what it does, what it reads and writes, and what it needs |
| `check_reproduction.py` | Reruns every script that needs no network access and compares the outputs with the stored results |
| `DATA_SOURCES.md` | Every third-party source: what is used, address, license, date, and whether the file is included |
| `requirements.txt` | Python version and package versions |
| `LICENSE` | MIT license (code) |

The folder names are fixed: `02_analyses/scripts/common.py` finds the three folders from its own location,
and the scripts of `01_protein_table/` use paths relative to that folder.

## Requirements

Python 3.12.12 with the packages in `requirements.txt`:

```
python3 -m pip install -r requirements.txt
```

`01_protein_table/08_run_fuzdrop.py` also needs Google Chrome. `24_render_alphafold_figures.py` needs UCSF
ChimeraX (version 1.11 was used) and `24c_render_figure_9.py` needs VMD with its Tachyon renderer for the steps
that render the structure pictures; the rendered pictures are included, so the figures can be assembled without
these programs.

## Check that the results reproduce

```
python3 check_reproduction.py
```

This reruns, in a temporary copy of the archive, every script that needs no network access and compares each
file a script writes with the stored one (47 runs, about 5 minutes; 37 runs when the raw-output archive is not
unpacked). The stored files are not touched. Each run is reported as

- `identical`: every written file equals the stored one byte for byte;
- `same content`: the files differ only in packaging (the date line or the embedded font files of a PDF, the
  container of a workbook with identical cells, numbers that agree to 9 significant digits);
- `DIFFERENT` or `FAILED`: a result differs or the script stopped with an error;
- `skipped`: an input that is not in this archive is missing (the raw-output archive or a separate download);
  the message names it.

`python3 check_reproduction.py --list` lists all scripts with what each needs, and a word given as argument
limits the run to the matching scripts (`python3 check_reproduction.py network`).

## How to run a script

Part 1, from inside `01_protein_table/`:

```
cd 01_protein_table
python3 <name>.py
```

The membrane scripts are run from the same folder as `python3 membrane_control/<name>.py`.

Part 2, from inside `02_analyses/`:

```
cd 02_analyses
python3 scripts/<name>.py
```

Within each part, run the scripts in the order of their numbers; part 2 needs the master table of part 1.
The files that every step produced are included, so any single script can be run without repeating the ones
before it. `SCRIPTS.md` gives the exact command of every script, with its arguments.

Three kinds of steps cannot be repeated offline. They are marked below as

- (network): the script contacts a public server;
- (server): the step was submitted by hand to a web server, and a script reads what the server returned;
- (raw): the script reads raw server output, which is in the second archive of the Zenodo record (see
  "Raw server outputs").

## The analysis, step by step

The steps follow the sections of the paper. A number in front of a script name is its place in the run order
of its part.

### The protein set (Methods 2.1)

In `01_protein_table/`:

- `01_extract_ids.py` reads `elife99172supp1v1.xlsx` (supplementary file 1 of the source study) and writes
  `protein_ids.txt` and `protein_summary.csv`.
- `02_fetch_sequences.py` (network, UniProt) writes `sequences/tnt_proteins.fasta` and
  `results/uniprot/annotations.tsv`.

### Disorder across the TNTome (Results 3.1: Tables 1 to 3, Figures 1 to 5, Figure S1)

In `01_protein_table/`:

- RIDAO (server), MDP mode, on `sequences/tnt_proteins.fasta`. `03_parse_ridao.py` (raw) turns the per-residue
  files of the job into the per-protein summary `ridao_summary.tsv`: percentage of disordered residues (PPIDR),
  disorder class and CH-CDF quadrant.
- `04_filter_fasta_by_disorder.py` writes the sequences and accessions of the highly disordered proteins
  (`top_disordered.fasta`, `top_disordered_ids.txt`).
- `06_run_d2p2.py` (network, D2P2) writes `d2p2_output/d2p2_summary.tsv` for the highly disordered proteins;
  `07_recover_d2p2_missing.py` (network) repeats the query by sequence for the proteins that D2P2 does not hold
  under their accession.
- `11_build_master_table.py` merges the results of part 1 into `tables_results/master_integration_table.tsv`
  (one row per protein), `master_compact.tsv`, `TNTome_Master_Integration.xlsx` and `statistical_report.txt`.
  It is run after steps 08 to 10, which add the phase-separation scores and the network.
- Membrane reference set (Figure 2), in `membrane_control/`: `step1_parse_atlas.py` (network, UniProt; reads
  `atlas/atlas.tsv`), `step2_fetch_seqs.py` (network, UniProt), RIDAO (server) on the membrane sequences,
  `step3_tntome_from_ridao.py` (raw), `step4_iupred_score.py` (network, IUPred2A; a cross-check of the RIDAO
  values) and `step5_final.py` (raw), which compares the TNTome with the reference set and writes
  `membrane_control_comparison.tsv` and `.xlsx`, `membrane_disorder_classified.tsv` and
  `membrane_control_chisquare.tsv`. `step6_vsl2_paper_scheme.py` (raw) classifies the TNTome and the reference set
  with the PONDR VSL2 scheme of the whole-proteome study (Mohammed and Uversky, Biology 2022;11:1704: PPIDR and
  mean VSL2 score together) and compares the three sets (`vsl2_paper_scheme_comparison.tsv`,
  `vsl2_paper_scheme_tests.tsv`; Figure 2A).

In `02_analyses/scripts/`:

- `01_u2os_control_fetch.py` (network, UniProt) builds the U2OS control: the proteins of the U2OS proteome of
  Beck et al. 2011 that are not in the TNTome, with their sequences.
- `02_build_protein_table.py` (raw) writes `results/S1_protein_table.tsv`: one row per TNTome protein with
  every score, the curated location and the abundance. All later scripts of part 2 read this table.
- `03_make_server_inputs.py` writes the sequence files for the servers: the control proteins for RIDAO and the
  TNTome proteins without a FuzDrop score for FuzDrop. RIDAO (server) was then run on the control, and a second
  time on 771 TNTome proteins as a repeatability check.
- `04_parse_ridao_jobs.py` (raw) parses these two RIDAO jobs with the rules of part 1.
- `05_controls.py` compares the TNT fraction with the vesicle fraction of the source study and tests variants
  of the membrane reference set.
- `06_u2os_control_analysis.py` compares the TNTome with the U2OS control, unmatched and matched on whole-cell
  abundance (Table 2).
- `15_concordance_and_checks.py` crosses the disorder classes with the CH-CDF quadrants (Table 3) and checks
  predictor dependence, redundant entries and abundance.

### The disorder extremes (Results 3.2: Figure 6, Table 4)

- `01_protein_table/05_extract_extremes.py` writes `tnt_disorder_extremes.csv`: the most disordered proteins
  (PPIDR above 97%, 16 proteins) and the most ordered proteins (PPIDR below 0.5%, 17 proteins). The lists are
  defined by these thresholds, so no choice has to be made between proteins with the same value.
  `14b_annotate_extremes.py` adds names, CH-CDF distances, FuzDrop scores, ELM counts and the UniProt function
  (`extremes_annotated.csv`, Table 4); it is run after step 14.
- `02_analyses/scripts/23_extreme_lists.py` shows that no protein with the same value as a listed one is left
  out, names the nearest proteins outside each list, and gives their scores, quadrants and locations.

### Structural models and ensembles (Results 3.3: Figures 7 to 10, Figures S4 and S5)

- `01_protein_table/16_fetch_alphafold.py` and `17_fetch_alphafold_ordered.py` (network, AlphaFold Protein
  Structure Database) write `alphafold_structures/` and `alphafold_ordered/`.
- AFflecto (server) on the 17 most ordered proteins; 15 returned an ensemble, and UBL5 and ANXA3 have no flexible
  region and gave none. `01_protein_table/18_analyze_afflecto.py` (raw) reads the ensembles and writes
  `outputs/afflecto_summary.tsv`, `outputs/afflecto_rg.json` and Figure 10.
- `02_analyses/scripts/24_render_alphafold_figures.py` draws Figures 7 and 8, `24b_alphafold_galleries.py`
  Figures S4 and S5, and `24c_render_figure_9.py` Figure 9 from the AFflecto ensembles of HMGB2
  (`01_protein_table/AFflecto_HMGB2/`) and CD81 (see "Structure pictures").
- `02_analyses/scripts/24d_afflecto_cleaved_segments.py` (raw) repeats the ensemble measures of script 18 on the
  mature chains, without the signal peptides, transit peptides and propeptides annotated in UniProt
  (`fetch` stores that annotation in `external_data/uniprot_cleaved_segments_2026-12/`; `analyse` writes
  `results/afflecto_mature_chain.tsv` and its report).

### Predicted phase separation (Results 3.4: Table 5, Figures 11 and 12, Figures S2 and S3)

- `01_protein_table/08_run_fuzdrop.py` (network, FuzDrop) submits the highly disordered proteins to the
  FuzDrop site through Chrome, one sequence at a time and with no input from a person, and writes
  `fuzdrop_drivers.csv` and `fuzdrop_errors.csv`; `09_extract_drivers.py` writes `driver_ids.txt`, the
  predicted drivers (pLLPS >= 0.60).
- The same FuzDrop script was run on the sequence files of `02_analyses/server_inputs/`: the remaining TNTome
  proteins, a sample of the U2OS control, and the glycine test. Its options `--out` and `--err` name the two
  tables it writes; the returned tables are `results/fuzdrop_*.csv`.
- `07_fuzdrop_control.py make` draws the stratified sample of the control; `07_fuzdrop_control.py analyse`
  compares the driver fractions of TNTome and control (Table 5).
- `08_llps_and_distribution.py` gives pLLPS by disorder class, sensitivity analyses, correlations and the shape
  of the disorder distribution.
- `09_glycine_check.py make` and `analyse` test what one appended glycine does to a FuzDrop score (two proteins
  were scored with it).
- `10_coiled_coil.py` (network, UniProt) repeats the driver fraction without the proteins annotated as largely
  coiled coil.
- `14_all_drivers.py` repeats the driver analyses for all 330 predicted drivers of the TNTome.

In `results/S1_protein_table.tsv` and in Supplementary Data 1, the column `pLLPS_source` names the FuzDrop run
a score comes from: `final run (highly disordered set)` is the run on the proteins that were highly disordered
in the first analysis (with the RIDAO MDP column; see version 1.0.0),
`January 2026 run` an earlier run (`external_data/fuzdrop_first188_2026-01/`), used for 152 proteins, and
`revision run` the run of December 2026 on the remaining proteins (769 scores).

### Location and role (Results 3.5: Table 6)

In `02_analyses/scripts/`:

- `13_compartments_enrichment.py` assigns the role classes and writes the compartment tables.
- `19_fetch_control_locations.py` (network, UniProt) downloads the curated location of the control proteins.
- `20_location_role_table.py` gives disorder, predicted phase separation and network hubs by location and by
  role (Table 6), and the comparison with the control by location.
- `18_u2os_expression.py` relates the TNTome genes to RNA expression in U2OS and other cell lines.
- `21_fetch_keywords.py` (network, UniProt) and `22_tntome_membership.py` ask which U2OS proteins are found in
  the TNTome at equal abundance.
- `16_rbp_fraction_checks.py` locates the RNA-binding proteins and the network hubs in the fractions of the
  source study.

### Short linear motifs (Results 3.6: Table 7, Table S1)

- `01_protein_table/12_run_elm_analysis.py` and `13_recover_elm_missing.py` (network, ELM) write
  `elm_results/` for the most disordered proteins; `14_generate_elm_table.py` (network, UniProt) writes
  `Table_1_ELM_Enrichment.xlsx`, the counts of Table 7 (the file keeps its working name).
- `02_analyses/scripts/17_motifs.py` (raw) adds motif density, overlaps, the ELM filters and a shuffled-sequence
  control (Table S1).

### Interaction network and enrichment (Results 3.7: Figures 13 to 15, Tables 8 and 9, Tables S2 and S3, Figure S6)

- `01_protein_table/10_run_string_analysis.py` (network, STRING) writes `string_results/`: the network of the
  predicted drivers with degrees and hubs (Table 8) and the functional enrichment.
  `15_make_enrichment_table.py` writes `tables_results/STRING_enrichment_table.tsv` and `.xlsx` (Table 9).
- `02_analyses/scripts/11_string_api.py` (network, STRING) downloads the networks of the drivers and of the
  whole TNTome at the fixed version 12.0, and the enrichment with the TNTome as background.
- `12_network.py` tests score thresholds, random and rewired controls, and finds the communities (Table S2).
  `12_network.py current` repeats this on the STRING version that was live in December 2026, as a side check.
- `13_compartments_enrichment.py` writes the compartment tables of Figure 15 and the enrichment against the
  TNTome (Table S3).

`10_run_string_analysis.py` queries the live STRING address, which now serves a later version than the one
used. `11_string_api.py` queries the fixed address of version 12.0 (`https://version-12-0.string-db.org`) and
is the script to use to obtain the networks of the paper again.

### Figures and Supplementary Data 1

- `01_protein_table/19_generate_figures.py` draws Figures 1, 3 to 6, 11 to 14, S1 and S3 into
  `01_protein_table/figures/` (300 dpi).
- `02_analyses/scripts/25_network_figure.py` (Figure S6), `26_compartment_figure.py` (Figure 15),
  `27_figure_S2.py` (Figure S2) and `27b_figure_2.py` (Figure 2) write into `02_analyses/figures/`.
- `28_export_figures.py` collects all figures in `02_analyses/figures/final/` as `Figure_NN.png`, at 600 dpi
  wherever the figure can be drawn again.
- `29_build_supplementary_data.py` assembles Supplementary Data 1 (`supplementary/Supplementary_Data_1.xlsx`,
  with the same tables as tab-separated files in `supplementary/tsv/`) from the files in `results/`.

## Where each figure and table comes from

Every final figure file is `02_analyses/figures/final/Figure_NN.png`. The table gives the script that draws the
figure and the file that script writes.

| Figure | Drawn by | File written by that script |
|---|---|---|
| 1 Disorder classes | `01_protein_table/19_generate_figures.py` | `01_protein_table/figures/disorder_overview.png` |
| 2 TNTome, membrane reference set and whole proteome | `02_analyses/scripts/27b_figure_2.py`, from `01_protein_table/membrane_control/step6_vsl2_paper_scheme.py` (A) and `step5_final.py` (B) | `02_analyses/figures/membrane_reference_set_600dpi.png` |
| 3 Distribution of PPIDR | `01_protein_table/19_generate_figures.py` | `01_protein_table/figures/disorder_histogram.png` |
| 4 CH-CDF plot | same | `01_protein_table/figures/CH_CDF_plot.png` |
| 5 RIDAO against D2P2 | same | `01_protein_table/figures/RIDAO_vs_D2P2.png` |
| 6 Disorder extremes | same | `01_protein_table/figures/disorder_extremes.png` |
| 7 AlphaFold models, disordered | `02_analyses/scripts/24_render_alphafold_figures.py` | `02_analyses/figures/alphafold_disordered.png` |
| 8 AlphaFold models, ordered | same | `02_analyses/figures/alphafold_ordered.png` |
| 9 AFflecto ensembles of HMGB2 and CD81 | `02_analyses/scripts/24c_render_figure_9.py` | `02_analyses/figures/afflecto_HMGB2_CD81.png` |
| 10 AFflecto ensembles of the ordered proteins | `01_protein_table/18_analyze_afflecto.py` | `01_protein_table/figures/afflecto_ensembles.png` |
| 11 Distribution of pLLPS | `01_protein_table/19_generate_figures.py` | `01_protein_table/figures/pLLPS_distribution.png` |
| 12 pLLPS against disorder | same | `01_protein_table/figures/pLLPS_vs_disorder.png` |
| 13 Network degree | same | `01_protein_table/figures/network_degree.png` |
| 14 Enrichment dot plot | same | `01_protein_table/figures/enrichment_dotplot.png` |
| 15 Compartments of the drivers | `02_analyses/scripts/26_compartment_figure.py` | `02_analyses/figures/compartments_600dpi.png` |
| S1 Disorder against abundance | `01_protein_table/19_generate_figures.py` | `01_protein_table/figures/disorder_vs_iBAQ.png` |
| S2 pLLPS against length | `02_analyses/scripts/27_figure_S2.py` | `02_analyses/figures/pLLPS_vs_length_600dpi.png` |
| S3 CH-CDF quadrants by driver status | `01_protein_table/19_generate_figures.py` | `01_protein_table/figures/quadrant_LLPS.png` |
| S4, S5 AlphaFold galleries | `02_analyses/scripts/24b_alphafold_galleries.py` | `02_analyses/figures/alphafold_gallery_disordered.png`, `alphafold_gallery_ordered.png` |
| S6 Network of the whole TNTome | `02_analyses/scripts/25_network_figure.py` | `02_analyses/figures/tntome_network.png` |

Every figure has a drawing script. `step5_final.py` also draws the four-group comparison of the TNTome and the
membrane reference set in another layout (`01_protein_table/figures/membrane_disorder_control.png`).

| Table | Computed by | Result file | Sheet of Supplementary Data 1 |
|---|---|---|---|
| 1 Disorder classes | `01_protein_table/11_build_master_table.py` | `01_protein_table/tables_results/statistical_report.txt`, `master_integration_table.tsv` | S1 (per protein) |
| 2 TNTome against the U2OS control; TNT and vesicle fractions | `02_analyses/scripts/06_u2os_control_analysis.py`, `05_controls.py` | `02_analyses/results/u2os_control_comparisons.tsv`, `control_vesicle_fractions.tsv` | S1, S11 (per protein) |
| 3 Disorder classes by CH-CDF quadrant | `02_analyses/scripts/15_concordance_and_checks.py` | `02_analyses/results/concordance_class_by_quadrant_table.tsv` | S21 |
| 4 The most disordered and the most ordered proteins | `01_protein_table/05_extract_extremes.py`, `14b_annotate_extremes.py` | `01_protein_table/extremes_annotated.csv` | S2 |
| 5 Predicted drivers by disorder class, TNTome and control | `02_analyses/scripts/07_fuzdrop_control.py analyse` | `02_analyses/results/fuzdrop_control_by_disorder_class.tsv` | S1, S11 (per protein) |
| 6 Disorder, phase separation and hubs by location and role | `02_analyses/scripts/20_location_role_table.py` | `02_analyses/results/location_role_table.tsv` | S13 |
| 7 ELM motifs of the most disordered proteins | `01_protein_table/12_run_elm_analysis.py`, `13_recover_elm_missing.py`, `14_generate_elm_table.py` | `01_protein_table/elm_results/elm_summary_counts.tsv`, `Table_1_ELM_Enrichment.xlsx` | S3 |
| 8 Hubs of the driver network | `01_protein_table/10_run_string_analysis.py` | `01_protein_table/string_results/string_hub_proteins.tsv` | S5 |
| 9 Top enrichment terms of the driver network | `01_protein_table/15_make_enrichment_table.py` | `01_protein_table/tables_results/STRING_enrichment_table.tsv` | S7 |
| S1 Motif density and shuffled-sequence control | `02_analyses/scripts/17_motifs.py` | `02_analyses/results/motif_density_most_disordered.tsv`, `motif_shuffled_control_most_disordered.tsv` | S4 |
| S2 Communities of the two networks | `02_analyses/scripts/12_network.py` | `02_analyses/results/network_communities_drivers_v12_0.tsv`, `network_communities_full_v12_0.tsv` | S17 |
| S3 Enrichment with the TNTome as background | `02_analyses/scripts/11_string_api.py`, `13_compartments_enrichment.py` | `02_analyses/results/string_enrichment_drivers_vs_tntome_v12_0.tsv`, `enrichment_STRING_background_comparison.tsv` | S8 |

The first sheet of Supplementary Data 1 defines every column of every sheet.

## Steps run on web servers

| Server | How | Input in this archive | Output in this archive |
|---|---|---|---|
| RIDAO (`https://ridao.app`, needs a login) | manual upload, MDP mode | `01_protein_table/sequences/tnt_proteins.fasta`, `01_protein_table/membrane_control/`, `02_analyses/server_inputs/u2os_control_ridao_part*.fasta` | `01_protein_table/ridao_summary.tsv`, `02_analyses/results/u2os_control_ridao.tsv`, `ridao_rerun_tntome.tsv` |
| FuzDrop (`https://fuzdrop.bio.unipd.it`) | `01_protein_table/08_run_fuzdrop.py <FASTA file>` opens the site in Chrome and submits one sequence at a time, with no input from a person. The site uses reCAPTCHA; the script does not answer it. If the site shows a verification notice, the script waits for it to clear and otherwise records the protein as "Timeout" | `01_protein_table/top_disordered.fasta` (the highly disordered proteins), `02_analyses/server_inputs/fuzdrop_*.fasta` (the remaining proteins, the control sample, the glycine test) | `01_protein_table/fuzdrop_drivers.csv`, `external_data/fuzdrop_first188_2026-01/`, `02_analyses/results/fuzdrop_*.csv` |
| D2P2 (`https://d2p2.pro`) | by script (`06_run_d2p2.py`, `07_recover_d2p2_missing.py`) | accession list given as argument (`01_protein_table/top_disordered_ids.txt`; `protein_ids.txt` for the whole TNTome) | `01_protein_table/d2p2_output/`, `external_data/d2p2_full_tntome_2026-03/` |
| ELM (`http://elm.eu.org`) | by script (`12_run_elm_analysis.py`, `13_recover_elm_missing.py`) | `01_protein_table/tnt_disorder_extremes.csv` | `01_protein_table/elm_results/` |
| AFflecto (`https://moma.laas.fr/applications/AFflecto/`) | manual submission of the AlphaFold models of the 17 most ordered proteins (default settings; 1 July and 20 December 2026) and of HMGB2 (default settings; 20 conformers requested, 28 returned) | the proteins are listed in `01_protein_table/outputs/afflecto_summary.tsv` | `01_protein_table/outputs/afflecto_summary.tsv`, `afflecto_rg.json` |

Details of the FuzDrop runs: of the 771 sequences of `fuzdrop_remaining.fasta`, 769 were scored (the two
thymosins, 44 residues each, returned no result in two separate submissions; TXNRD1 was not submitted because of its
selenocysteine). Of the control sample, all 1,227 sequences were scored: 1,197 control proteins and 30 TNTome
proteins that had been scored before, all 30 with the same score as before.

`03_make_server_inputs.py` keeps `server_inputs/fuzdrop_remaining.fasta`, the record of the sequences that were
submitted to FuzDrop, unless it is run with `--force`. `07_fuzdrop_control.py make` and `09_glycine_check.py make`
rewrite their sequence files; from the stored inputs they reproduce them exactly.

## Raw server outputs

The per-residue and per-conformer raw outputs of RIDAO, IUPred2A and AFflecto (about 1.1 GB) are in a separate
archive of the same Zenodo record (https://doi.org/10.5281/zenodo.25366588, which leads to the latest version). It has the same folder layout, so
unpacking it over this folder puts every file where the scripts look for it. These scripts read raw outputs
and cannot be rerun without that archive: in `01_protein_table/`, `03_parse_ridao.py`,
`18_analyze_afflecto.py`, `membrane_control/step3_tntome_from_ridao.py`, `membrane_control/step5_final.py` and
`membrane_control/step6_vsl2_paper_scheme.py`; `24c_render_figure_9.py prepare` and
`24d_afflecto_cleaved_segments.py analyse` read the AFflecto ensembles;
in `02_analyses/scripts/`, `02_build_protein_table.py`, `04_parse_ridao_jobs.py` and `17_motifs.py`. Without
the archive each of them stops with a message that names the missing folder, before anything is written. The
tables they write are included here.

## Structure pictures (Figures 7, 8 and 9)

`24_render_alphafold_figures.py prepare` turns each AlphaFold model onto its principal axes and writes a script
for ChimeraX; that script, run inside ChimeraX, renders one picture per protein; `24_render_alphafold_figures.py
compose` assembles the two figures. The rendered panels are in `02_analyses/figures/alphafold_panels/`
(descriptive file metadata removed, pixels unchanged), so `compose` rebuilds Figures 7 and 8 without ChimeraX.

`24c_render_figure_9.py prepare` rotates the two AFflecto ensembles as a whole and writes a VMD script; VMD and
its Tachyon renderer then draw one picture per ensemble (the commands are printed by `prepare`), and
`24c_render_figure_9.py compose` assembles Figure 9. The two rendered pictures are in
`02_analyses/figures/ensemble_panels/` as lossless PNG files, so `compose` rebuilds Figure 9 without VMD.

## Scripts that need network access

- `01_protein_table/`: `02_fetch_sequences.py`, `14_generate_elm_table.py`,
  `membrane_control/step1_parse_atlas.py`, `membrane_control/step2_fetch_seqs.py` (UniProt);
  `16_fetch_alphafold.py`, `17_fetch_alphafold_ordered.py` (AlphaFold Protein Structure Database);
  `06_run_d2p2.py`, `07_recover_d2p2_missing.py` (D2P2); `12_run_elm_analysis.py`, `13_recover_elm_missing.py`
  (ELM); `10_run_string_analysis.py` (STRING); `membrane_control/step4_iupred_score.py` (IUPred2A);
  `08_run_fuzdrop.py` (FuzDrop).
- `02_analyses/scripts/`: `01_u2os_control_fetch.py` (UniProt; IUPred2A with `--iupred`), `10_coiled_coil.py`,
  `19_fetch_control_locations.py`, `21_fetch_keywords.py` (UniProt); `11_string_api.py` (STRING).

Public databases change. A repeated download can therefore differ from the stored file in a few entries
(tested on 17 December 2026: see `SCRIPTS.md`); the stored files are the ones the reported numbers rest on. The
D2P2 and ELM scripts first test whether their server answers and stop with a message if it does not.

All other scripts run offline.

## Inputs to download separately

Three downloads are not redistributed here (see `DATA_SOURCES.md` for addresses and target folders):
Supplementary Table S2 of Beck et al. 2011 (needed only by `01_u2os_control_fetch.py`), the ELM class
definitions (needed only by `17_motifs.py`), and the full Human Protein Atlas table of RNA expression in
cell lines (206 MB; `18_u2os_expression.py` runs without it from the included matrix
`02_analyses/results/u2os_expression_matrix_tntome.tsv`).

## Using the scripts on other proteins

The scripts were written for this dataset: file names are fixed and thresholds are set inside the scripts. To
apply part 1 to another protein list, copy `01_protein_table/`, replace `protein_ids.txt` (one UniProt
accession per line) and run the scripts from `02_fetch_sequences.py` on, in the order of their numbers. The
RIDAO, FuzDrop and AFflecto steps need the web servers named above; the scripts that follow them read the
files those servers return. Every script that needs an input from a server or from the raw-output archive
checks for it first and stops with a message that names the missing file, before anything is written.

## License

The code is released under the MIT license (`LICENSE`). Third-party data keep the license of their source:
CC BY 4.0 for eLife, UniProt, STRING and the AlphaFold Protein Structure Database, CC BY-SA 4.0 for the
Human Protein Atlas, and CC BY-NC-SA 3.0 for the protein copy numbers taken from Beck et al. 2011
(`02_analyses/results/beck2011_copies_per_cell.tsv` and the copies-per-cell columns of other tables). Tables
derived from Human Protein Atlas data (`01_protein_table/atlas/`, `external_data/hpa_cell_line_rna/`,
`02_analyses/results/u2os_expression_*.tsv`) are shared under CC BY-SA 4.0. `DATA_SOURCES.md` gives the details.

## How to cite

Khalaf MA, van der Vaart A, Uversky VN. Connecting the Drops: Computational Dissection of Intrinsic Disorder
and Phase-Separation Propensity in the U2OS Tunneling Nanotube Proteome. Scientific Reports [journal
reference to be added]. Code and data: Zenodo, https://doi.org/10.5281/zenodo.25366588 (all versions; version
1.2.0 goes with the revised paper).

## Changes in version 1.1.0

- Consensus disorder score: the mean of the six predictor scores, computed from the per-residue RIDAO output, in
  place of the MDP column of the server (see the top of this file). The disorder classes are now 358, 364, 194
  and 260 proteins (they were 443, 304, 174 and 255), and every result that depends on them was computed again.
- Disorder extremes: the most disordered (PPIDR above 97%) and the most ordered (PPIDR below 0.5%) proteins
  are defined by a threshold, in place of a fixed 15 of each (`05_extract_extremes.py`, `14b_annotate_extremes.py`,
  `23_extreme_lists.py`, which replaces `23_ordered_ties.py`). AlphaFold models and AFflecto ensembles were added
  for the new members of the two lists and removed for the proteins that left them.
- Figure 2A classifies the TNTome and the membrane reference set with the scheme of the whole-proteome study
  (`membrane_control/step6_vsl2_paper_scheme.py`).
- Figures 2, 9, S4 and S5 are now drawn by scripts (`27b_figure_2.py`, `24c_render_figure_9.py`,
  `24b_alphafold_galleries.py`).
- `12_network.py`: the modularity compared with the rewired networks is computed without edge weights for both
  the partition and the score, as for the rewired networks (it had been labelled unweighted but used the
  weights).
- `01_protein_table/elife99172supp1v1.xlsx` is now the file as published by eLife (MD5
  619a84d7ce92f89f34b4ed316b1e2ed1). Version 1.0.0 held a copy that had been opened and saved again: every cell
  value and formula was the same, only the workbook properties, styles and view settings differed.

## Changes in version 1.2.0

No result changed; the changes concern labels, two figures and one added analysis.
- CH-CDF quadrants are numbered as in the work of Uversky and co-workers: Q1, ordered by both criteria; Q2, mixed;
  Q3, disordered by both; Q4, unusual (version 1.1.0 had Q1 and Q3 the other way round). The values of the column
  `CH_CDF_Quadrant`, the columns of sheet S21 and the labels of Figure 4 changed accordingly (`11_build_master_table.py`,
  `04_parse_ridao_jobs.py`, `06_u2os_control_analysis.py`, `15_concordance_and_checks.py`, `19_generate_figures.py`,
  `29_build_supplementary_data.py`).
- Figure 6: overlapping numbers in panel B are moved apart, with a dot and a thin line to the true position; the
  dashed line in panel A is labelled "30%". Figure S5: labels enlarged, so that they print at the size of those of
  Figure S4.
- Supplementary Data 1: the network sheets S5, S6 and S16 give the UniProt gene names of sheet S1 (sheet S5 keeps
  the STRING name in a column of its own); sheet S6 uses for TPM1 and EEF1D the accessions of sheet S5 (P09493,
  E9PL71), which represent the second TNTome entry of each (H7BYY1, P29692) that maps to the same STRING protein;
  the gene name of P69905 is HBA1 (it was "HBA1;"); the definitions of two columns of sheet S4 are corrected
  (`empirical_p` is (k + 1)/(200 + 1); `instances_after_taxon_filter` counts the instances not flagged by the
  taxonomic filter).
- Added `24d_afflecto_cleaved_segments.py` (flexibility of the AFflecto ensembles on the mature chains).

