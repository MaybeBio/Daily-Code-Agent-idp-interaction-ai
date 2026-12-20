# Connecting the Drops: Computational Dissection of Intrinsic Disorder and Phase-Separation Propensity in the U2OS Tunneling Nanotube Proteome

Mohamed A. Khalaf, Arjan van der Vaart, Vladimir N. Uversky

This archive holds the code, the input files and the result tables of the study named above. The study
analyzes the 1,177 proteins of the tunneling nanotube proteome (TNTome) of U2OS cells reported by
Notario Manzano et al. (eLife 2024;13:RP99172): intrinsic disorder (RIDAO, CH-CDF analysis, D2P2), predicted
liquid-liquid phase separation (FuzDrop), short linear motifs (ELM), protein-protein interaction networks
(STRING v12.0), structural models (AlphaFold Protein Structure Database, AFflecto), and comparisons with the
rest of the U2OS proteome (Beck et al., Mol Syst Biol 2011;7:549) and with a membrane reference set.

Main numbers, as reported in the paper: of 1,176 proteins, 255 (21.7%) are highly disordered; 330 of
the 1,174 proteins scored by FuzDrop (28.1%) are predicted phase-separation drivers (pLLPS >= 0.60), among
them 219 of the 253 scored highly disordered proteins (86.6%). All statements about phase separation are
predictions.

## How the archive is organized

The analysis has two parts, and each part has one folder. The scripts are numbered in the order in which
they are run.

| Folder or file | Content |
|---|---|
| `01_protein_table/` | Part 1, from the list of TNTome proteins to one table per protein: 19 numbered scripts and the 5 steps of the membrane reference set (`membrane_control/`), with their inputs, result tables and figures. Its main product is `tables_results/master_integration_table.tsv` |
| `02_analyses/` | Part 2, everything computed from that table: controls, statistics, networks, the final figures and Supplementary Data 1. `scripts/` (29 numbered scripts and `common.py`), `results/`, `supplementary/` (Supplementary Data 1 as a workbook and as 21 tab-separated files), `figures/` (final figure files in `figures/final/`), `server_inputs/` (the sequence files submitted to the servers) |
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
ChimeraX (version 1.11 was used) for the step that renders the structure panels.

## Check that the results reproduce

```
python3 check_reproduction.py
```

This reruns, in a temporary copy of the archive, every script that needs no network access and compares each
file a script writes with the stored one (39 runs, about 4 minutes; 32 runs when the raw-output archive is not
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
  `membrane_control_chisquare.tsv`.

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

- `01_protein_table/05_extract_extremes.py` writes `tnt_15_extremes.csv`, the 15 most disordered and the 15
  most ordered proteins. `extremes_annotated.csv` is this list with annotations; it is an input file, not
  written by a script.
- `02_analyses/scripts/23_ordered_ties.py` lists the 26 proteins without any predicted disorder, of which 15
  were analyzed, and compares the 15 with the other 11.

### Structural models and ensembles (Results 3.3: Figures 7 to 10, Figures S4 and S5)

- `01_protein_table/16_fetch_alphafold.py` and `17_fetch_alphafold_ordered.py` (network, AlphaFold Protein
  Structure Database) write `alphafold_structures/` and `alphafold_ordered/`.
- AFflecto (server) on 12 ordered proteins; `01_protein_table/18_analyze_afflecto.py` (raw) reads the ensembles
  and writes `outputs/afflecto_summary.tsv`, `outputs/afflecto_rg.json` and Figure 10.
- `02_analyses/scripts/24_render_alphafold_figures.py` draws Figures 7 and 8 (see "Structure panels").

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
a score comes from: `final run (highly disordered set)` is the run on the highly disordered proteins,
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
  `elm_results/` for the 15 most disordered proteins; `14_generate_elm_table.py` (network, UniProt) writes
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
- `02_analyses/scripts/25_network_figure.py` (Figure S6), `26_compartment_figure.py` (Figure 15) and
  `27_figure_S2.py` (Figure S2) write into `02_analyses/figures/`.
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
| 2 TNTome, membrane reference set and whole proteome | stored picture; the numbers come from `01_protein_table/membrane_control/step5_final.py` (`membrane_control_comparison.tsv`) | `02_analyses/figures/stored/membrane_reference_set.png` |
| 3 Distribution of PPIDR | `01_protein_table/19_generate_figures.py` | `01_protein_table/figures/disorder_histogram.png` |
| 4 CH-CDF plot | same | `01_protein_table/figures/CH_CDF_plot.png` |
| 5 RIDAO against D2P2 | same | `01_protein_table/figures/RIDAO_vs_D2P2.png` |
| 6 Disorder extremes | same | `01_protein_table/figures/disorder_extremes.png` |
| 7 AlphaFold models, disordered | `02_analyses/scripts/24_render_alphafold_figures.py` | `02_analyses/figures/alphafold_disordered.png` |
| 8 AlphaFold models, ordered | same | `02_analyses/figures/alphafold_ordered.png` |
| 9 AFflecto ensembles of HMGB2 and CD81 | stored picture, as embedded in the manuscript | `02_analyses/figures/stored/afflecto_HMGB2_CD81_as_in_manuscript.png` |
| 10 AFflecto ensembles of the ordered proteins | `01_protein_table/18_analyze_afflecto.py` | `01_protein_table/figures/afflecto_ensembles.png` |
| 11 Distribution of pLLPS | `01_protein_table/19_generate_figures.py` | `01_protein_table/figures/pLLPS_distribution.png` |
| 12 pLLPS against disorder | same | `01_protein_table/figures/pLLPS_vs_disorder.png` |
| 13 Network degree | same | `01_protein_table/figures/network_degree.png` |
| 14 Enrichment dot plot | same | `01_protein_table/figures/enrichment_dotplot.png` |
| 15 Compartments of the drivers | `02_analyses/scripts/26_compartment_figure.py` | `02_analyses/figures/compartments_600dpi.png` |
| S1 Disorder against abundance | `01_protein_table/19_generate_figures.py` | `01_protein_table/figures/disorder_vs_iBAQ.png` |
| S2 pLLPS against length | `02_analyses/scripts/27_figure_S2.py` | `02_analyses/figures/pLLPS_vs_length_600dpi.png` |
| S3 CH-CDF quadrants by driver status | `01_protein_table/19_generate_figures.py` | `01_protein_table/figures/quadrant_LLPS.png` |
| S4, S5 AlphaFold galleries | stored pictures | `02_analyses/figures/stored/alphafold_gallery_disordered15.png`, `alphafold_gallery_ordered15.png` |
| S6 Network of the whole TNTome | `02_analyses/scripts/25_network_figure.py` | `02_analyses/figures/tntome_network.png` |

Four pictures (Figures 2, 9, S4 and S5) have no drawing script in this archive; the stored files are identical,
pixel for pixel, to those in the manuscript. `step5_final.py` also draws the comparison of Figure 2 in another
layout (`01_protein_table/figures/membrane_disorder_control.png`).

| Table | Computed by | Result file | Sheet of Supplementary Data 1 |
|---|---|---|---|
| 1 Disorder classes | `01_protein_table/11_build_master_table.py` | `01_protein_table/tables_results/statistical_report.txt`, `master_integration_table.tsv` | S1 (per protein) |
| 2 TNTome against the U2OS control; TNT and vesicle fractions | `02_analyses/scripts/06_u2os_control_analysis.py`, `05_controls.py` | `02_analyses/results/u2os_control_comparisons.tsv`, `control_vesicle_fractions.tsv` | S1, S11 (per protein) |
| 3 Disorder classes by CH-CDF quadrant | `02_analyses/scripts/15_concordance_and_checks.py` | `02_analyses/results/concordance_class_by_quadrant_table.tsv` | S21 |
| 4 The 15 most disordered and 15 most ordered proteins | `01_protein_table/05_extract_extremes.py`, `11_build_master_table.py` | `01_protein_table/extremes_annotated.csv`, `tables_results/master_integration_table.tsv` | S2 |
| 5 Predicted drivers by disorder class, TNTome and control | `02_analyses/scripts/07_fuzdrop_control.py analyse` | `02_analyses/results/fuzdrop_control_by_disorder_class.tsv` | S1, S11 (per protein) |
| 6 Disorder, phase separation and hubs by location and role | `02_analyses/scripts/20_location_role_table.py` | `02_analyses/results/location_role_table.tsv` | S13 |
| 7 ELM motifs of the 15 most disordered proteins | `01_protein_table/12_run_elm_analysis.py`, `13_recover_elm_missing.py`, `14_generate_elm_table.py` | `01_protein_table/elm_results/elm_summary_counts.tsv`, `Table_1_ELM_Enrichment.xlsx` | S3 |
| 8 Hubs of the driver network | `01_protein_table/10_run_string_analysis.py` | `01_protein_table/string_results/string_hub_proteins.tsv` | S5 |
| 9 Top enrichment terms of the driver network | `01_protein_table/15_make_enrichment_table.py` | `01_protein_table/tables_results/STRING_enrichment_table.tsv` | S7 |
| S1 Motif density and shuffled-sequence control | `02_analyses/scripts/17_motifs.py` | `02_analyses/results/motif_density_15_proteins.tsv`, `motif_shuffled_control_15_proteins.tsv` | S4 |
| S2 Communities of the two networks | `02_analyses/scripts/12_network.py` | `02_analyses/results/network_communities_drivers_v12_0.tsv`, `network_communities_full_v12_0.tsv` | S17 |
| S3 Enrichment with the TNTome as background | `02_analyses/scripts/11_string_api.py`, `13_compartments_enrichment.py` | `02_analyses/results/string_enrichment_drivers_vs_tntome_v12_0.tsv`, `enrichment_STRING_background_comparison.tsv` | S8 |

The first sheet of Supplementary Data 1 defines every column of every sheet.

## Steps run on web servers

| Server | How | Input in this archive | Output in this archive |
|---|---|---|---|
| RIDAO (`https://ridao.app`, needs a login) | manual upload, MDP mode | `01_protein_table/sequences/tnt_proteins.fasta`, `01_protein_table/membrane_control/`, `02_analyses/server_inputs/u2os_control_ridao_part*.fasta` | `01_protein_table/ridao_summary.tsv`, `02_analyses/results/u2os_control_ridao.tsv`, `ridao_rerun_tntome.tsv` |
| FuzDrop (`https://fuzdrop.bio.unipd.it`) | `01_protein_table/08_run_fuzdrop.py <FASTA file>` opens the site in Chrome and submits one sequence at a time, with no input from a person. The site uses reCAPTCHA; the script does not answer it. If the site shows a verification notice, the script waits for it to clear and otherwise records the protein as "Timeout" | `01_protein_table/top_disordered.fasta` (the highly disordered proteins), `02_analyses/server_inputs/fuzdrop_*.fasta` (the remaining proteins, the control sample, the glycine test) | `01_protein_table/fuzdrop_drivers.csv`, `external_data/fuzdrop_first188_2026-01/`, `02_analyses/results/fuzdrop_*.csv` |
| D2P2 (`https://d2p2.pro`) | by script (`06_run_d2p2.py`, `07_recover_d2p2_missing.py`) | accession list given as argument (`01_protein_table/top_disordered_ids.txt`; `protein_ids.txt` for the whole TNTome) | `01_protein_table/d2p2_output/`, `external_data/d2p2_full_tntome_2026-03/` |
| ELM (`http://elm.eu.org`) | by script (`12_run_elm_analysis.py`, `13_recover_elm_missing.py`) | `01_protein_table/tnt_15_extremes.csv` | `01_protein_table/elm_results/` |
| AFflecto (`https://moma.laas.fr/applications/AFflecto/`) | manual submission of 12 ordered proteins | the proteins are listed in `01_protein_table/outputs/afflecto_summary.tsv` | `01_protein_table/outputs/afflecto_summary.tsv`, `afflecto_rg.json` |

Details of the FuzDrop runs: of the 771 sequences of `fuzdrop_remaining.fasta`, 769 were scored (the two
thymosins, 44 residues, are below the length FuzDrop accepts; TXNRD1 was not submitted because of its
selenocysteine). Of the control sample, all 1,227 sequences were scored: 1,197 control proteins and 30 TNTome
proteins that had been scored before, all 30 with the same score as before.

`03_make_server_inputs.py` keeps `server_inputs/fuzdrop_remaining.fasta`, the record of the sequences that were
submitted to FuzDrop, unless it is run with `--force`. `07_fuzdrop_control.py make` and `09_glycine_check.py make`
rewrite their sequence files; from the stored inputs they reproduce them exactly.

## Raw server outputs

The per-residue and per-conformer raw outputs of RIDAO, IUPred2A and AFflecto (about 1.1 GB) are in a separate
archive of the same Zenodo record (https://doi.org/10.5281/zenodo.25366589). It has the same folder layout, so
unpacking it over this folder puts every file where the scripts look for it. These scripts read raw outputs
and cannot be rerun without that archive: in `01_protein_table/`, `03_parse_ridao.py`,
`18_analyze_afflecto.py`, `membrane_control/step3_tntome_from_ridao.py` and `membrane_control/step5_final.py`;
in `02_analyses/scripts/`, `02_build_protein_table.py`, `04_parse_ridao_jobs.py` and `17_motifs.py`. Without
the archive each of them stops with a message that names the missing folder, before anything is written. The
tables they write are included here.

## Structure panels (Figures 7 and 8)

`24_render_alphafold_figures.py prepare` turns each AlphaFold model onto its principal axes and writes a script
for ChimeraX; that script, run inside ChimeraX, renders one picture per protein; `24_render_alphafold_figures.py
compose` assembles the two figures. The eight rendered panels are in `02_analyses/figures/alphafold_panels/`
(descriptive file metadata removed, pixels unchanged), so `compose` rebuilds Figures 7 and 8 without ChimeraX.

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
reference to be added]. Code and data: Zenodo, https://doi.org/10.5281/zenodo.25366589.
