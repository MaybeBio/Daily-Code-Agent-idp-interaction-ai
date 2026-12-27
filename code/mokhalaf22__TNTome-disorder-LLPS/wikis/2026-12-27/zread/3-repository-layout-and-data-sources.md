

This page is your map of the archive before you run anything. The repository holds the complete computational study *"Connecting the Drops"*, which analyzes the 1,177 proteins of the U2OS tunneling nanotube proteome (TNTome) for intrinsic disorder, liquid–liquid phase separation (LLPS) propensity, short linear motifs, interaction networks, and structural models. Everything is organized around one deliberate design: a **two-part numbered pipeline**, a dated **external data layer**, and three small documentation files that tell you exactly what every script and every third-party file does. Master this layout first, and every later page becomes easier to navigate.

Sources: [README.md](README.md#L1-L10)

## The Two-Part Layout at a Glance

The analysis is split into two sequential parts, and each part owns exactly one folder. Scripts inside each part carry two-digit number prefixes that define their run order. Part 1 (`01_protein_table/`) starts from the list of TNTome proteins and produces one summary table per protein; its main product is `tables_results/master_integration_table.tsv`. Part 2 (`02_analyses/`) computes everything downstream of that table: controls, statistics, networks, final figures, and Supplementary Data 1. A third folder, `external_data/`, stores downloaded files that Part 2 reads. This makes `master_integration_table.tsv` the single contract between the two halves — every Part 2 script ultimately descends from it.

Sources: [README.md](README.md#L14-L36), [SCRIPTS.md](SCRIPTS.md#L1-L7)

```mermaid
flowchart TD
    XLS["elife99172supp1v1.xlsx<br/>(source study, 1,177 proteins)"] --> P1

    subgraph P1["Part 1 · 01_protein_table/"]
        S1["Scripts 01–19<br/>+ membrane_control/ 5 steps"]
        M["tables_results/<br/>master_integration_table.tsv"]
        S1 --> M
    end

    subgraph P2["Part 2 · 02_analyses/"]
        S2["scripts/ 01–29<br/>+ common.py"]
        HUB["results/S1_protein_table.tsv"]
        OUT["figures/ + supplementary/"]
        S2 --> HUB --> OUT
    end

    EXT["external_data/<br/>dated downloads"] --> S2
    M --> S2
    RAW["Raw server outputs<br/>separate Zenodo archive, ~1.1 GB"] -.-> P1
```

The complete top-level inventory, verified against the README's own organization table:

| Path | Content |
|---|---|
| `01_protein_table/` | Part 1: 19 numbered scripts, the 5-step `membrane_control/`, inputs, result tables, figures |
| `02_analyses/` | Part 2: `scripts/` (29 numbered scripts + `common.py`), `results/`, `figures/`, `supplementary/` |
| `external_data/` | Downloaded files read by Part 2 scripts |
| `SCRIPTS.md` | Every script: command, what it does, what it reads/writes, what it needs |
| `check_reproduction.py` | Reruns every offline script and compares outputs with stored results |
| `DATA_SOURCES.md` | Every third-party source: address, license, retrieval date, inclusion status |
| `requirements.txt` | Python version and pinned package versions |
| `LICENSE` | MIT license (covers code only) |

Sources: [README.md](README.md#L14-L36), [requirements.txt](requirements.txt#L1-L22)

## Part 1: `01_protein_table/` — From Protein List to Master Table

This folder follows one seed input, `elife99172supp1v1.xlsx` (Supplementary file 1 of the source eLife study), through 19 numbered scripts. The numbering encodes a strict data flow: `01_extract_ids.py` pulls UniProt accessions into `protein_ids.txt`; `02_fetch_sequences.py` downloads sequences into `sequences/`; `03_parse_ridao.py` parses server output into `ridao_summary.tsv`; `04_filter_fasta_by_disorder.py` and `05_extract_extremes.py` select the highly disordered set and the 15+15 disorder extremes; scripts 06–14 add D2P2, FuzDrop, STRING, and ELM results; `11_build_master_table.py` merges everything into the master table; scripts 15–19 produce enrichment tables, AlphaFold models, and figures.

Sources: [SCRIPTS.md](SCRIPTS.md#L8-L45), [README.md](README.md#L14-L16)

Each analysis service has a dedicated output subfolder, so you can tell at a glance which tool produced which files: `d2p2_output/`, `elm_results/`, `string_results/`, `alphafold_structures/`, `alphafold_ordered/`, plus `results/uniprot/`, `tables_results/`, `figures/`, and `outputs/`. The `membrane_control/` subfolder holds a self-contained five-step reference-set comparison (`step1_parse_atlas.py` through `step5_final.py`) built from a Human Protein Atlas export in `atlas/atlas.tsv`. Part 1 scripts always run from inside the folder itself (`cd 01_protein_table` then `python3 <name>.py`) and use paths relative to it.

Sources: [README.md](README.md#L66-L77), [DATA_SOURCES.md](DATA_SOURCES.md#L9-L14)

## Part 2: `02_analyses/` — Statistics, Controls, and Final Deliverables

Part 2 has five subfolders with fixed roles: `scripts/` (29 numbered scripts plus the shared `common.py`), `results/` (all derived tables), `server_inputs/` (sequence files kept as a record of what was submitted to web servers), `figures/` (including `final/`, where every paper figure lands as `Figure_NN.png`), and `supplementary/` (Supplementary Data 1 as a workbook plus 21 tab-separated files). The hub of the whole part is `results/S1_protein_table.tsv`, built by `02_build_protein_table.py`: one row per protein with every score, curated location, and abundance — and all later Part 2 scripts read it.

Sources: [README.md](README.md#L14-L36), [SCRIPTS.md](SCRIPTS.md#L48-L90)

Unlike Part 1, Part 2 scripts run from inside `02_analyses/` but resolve all paths from `common.py`'s own location, so they work regardless of your working directory. The scripts still execute in number order, and Part 2 needs the Part 1 master table to start. One practical detail for beginners: every step's outputs are already included, so you can run any single script without repeating the ones before it.

Sources: [02_analyses/scripts/common.py](02_analyses/scripts/common.py#L1-L15), [README.md](README.md#L66-L107)

> [!TIP]
> Treat `tables_results/master_integration_table.tsv` and `results/S1_protein_table.tsv` as the two "load-bearing" files of the archive. If you only inspect two files to understand the dataset, inspect these — nearly every script in Part 2 reads the second one.

## `external_data/` — The Provenance Layer

The eight subfolders under `external_data/` preserve downloads from third-party services, and their names embed the retrieval date as `YYYY-MM`. This convention is deliberate: public databases change over time, so the archive pins the exact data the reported numbers rest on. Scripts refer to these folders by their literal names, so renaming any of them will break the pipeline.

Sources: [DATA_SOURCES.md](DATA_SOURCES.md#L1-L5), [README.md](README.md#L324-L339)

| Folder | Source | What it holds | License |
|---|---|---|---|
| `elife_99172_supp_files/` | eLife 2024 study | Supplementary files 2–8 (unchanged) | CC BY 4.0 |
| `uniprot_annotations_2026-01/` | UniProt REST | TNTome sequences and annotations | CC BY 4.0 |
| `uniprot_location_u2os_control_2026-12/` | UniProt REST | Curated location of 6,182 control proteins | CC BY 4.0 |
| `uniprot_keywords_tntome_and_control_2026-12/` | UniProt REST | Keywords of TNTome + control proteins | CC BY 4.0 |
| `string_full_tntome_2026-01/` | STRING v12.0 | Networks and enrichment of the whole TNTome | CC BY 4.0 |
| `d2p2_full_tntome_2026-03/` | D2P2 server | Consensus disorder for the full TNTome | server output |
| `fuzdrop_first188_2026-01/` | FuzDrop server | Earlier prediction run (used for 152 proteins) | server output |
| `hpa_cell_line_rna/` | Human Protein Atlas | U2OS rows of the cell-line RNA table | CC BY-SA 4.0 |

Sources: [DATA_SOURCES.md](DATA_SOURCES.md#L7-L27)

## Data Sources: Three Categories, One Rule

`DATA_SOURCES.md` organizes all third-party data into exactly three categories, and the category determines what you must do before running a script. The rule to remember: **everything the reported numbers depend on is already in the archive**, except three explicitly listed downloads and the ~1.1 GB raw-output archive.

| Category | Where it lives | Examples | Action you must take |
|---|---|---|---|
| Included in this archive | `01_protein_table/` inputs + `external_data/` | `elife99172supp1v1.xlsx`, UniProt FASTA files, `atlas/atlas.tsv` | none |
| Computed on public servers | result tables included; raw per-residue outputs in the separate Zenodo archive | `ridao_summary.tsv`, `fuzdrop_drivers.csv`, `d2p2_output/`, `elm_results/` | unpack the raw-output archive only if rerunning raw-reading scripts |
| Not included — download first | target folders under `external_data/` | Beck et al. 2011 Table S2 → `beck_2011_u2os_proteome/`; ELM class definitions → `elm_class_definitions/`; full HPA RNA zip (206 MB) | download before the one script that needs each |

Sources: [DATA_SOURCES.md](DATA_SOURCES.md#L7-L45), [README.md](README.md#L341-L347)

Six public servers produced predictions for the study — RIDAO, FuzDrop, D2P2, ELM, IUPred2A, and AFflecto — and `DATA_SOURCES.md` lists each with its address, how it was invoked (script, browser automation, or manual upload), and which result tables landed in the archive. The raw per-residue and per-conformer outputs (~1.1 GB) ship as a second archive in the same Zenodo record, with an identical folder layout: unpacking it over this repository puts every file exactly where the scripts look for it. Scripts that need it check first and stop with a message naming the missing folder, before anything is written.

Sources: [DATA_SOURCES.md](DATA_SOURCES.md#L29-L36), [README.md](README.md#L306-L315)

```mermaid
flowchart LR
    DS["Third-party data"] --> INC["1 · Included in archive<br/>external_data/ + inputs"]
    DS --> SRV["2 · Computed on servers<br/>RIDAO · FuzDrop · D2P2 · ELM · IUPred2A · AFflecto"]
    DS --> DL["3 · Separate downloads<br/>Beck 2011 · ELM defs · full HPA zip"]
```

## Licensing: Code vs. Data

The licensing model is split cleanly. The MIT license covers the code only; every third-party file keeps its source's license, and tables derived from such files carry the same attribution requirement. In practice: eLife, UniProt, STRING, and the AlphaFold Database files are CC BY 4.0; Human Protein Atlas material (including derived expression tables) is CC BY-SA 4.0; and protein copy numbers parsed from Beck et al. 2011 are CC BY-NC-SA 3.0. The fuller attribution discussion is covered on [Data Provenance and Licensing](18-data-provenance-and-licensing).

Sources: [README.md](README.md#L358-L365), [DATA_SOURCES.md](DATA_SOURCES.md#L47-L58)

## Layout Rules That Keep Everything Working

Two conventions hold the layout together, and both are enforced in code rather than by convention alone. First, the folder names `01_protein_table/`, `02_analyses/`, and `external_data/` are fixed: `02_analyses/scripts/common.py` derives `ROOT`, `PART1`, `EXTERNAL`, and `PART2` from its own file location (`parents[2]`), so Part 2 scripts find the neighboring folders wherever the archive sits. Second, Part 1 scripts use paths relative to their own folder. The archive even ships a self-test: `python3 check_reproduction.py` reruns every offline script in a temporary copy and compares each written file with the stored one, reporting `identical`, `same content`, `DIFFERENT`, `FAILED`, or `skipped` — without touching the stored files. Both mechanisms are explored further on [Shared Utilities and Path Conventions](17-shared-utilities-and-path-conventions) and [Reproducibility Verification Harness](16-reproducibility-verification-harness).

Sources: [02_analyses/scripts/common.py](02_analyses/scripts/common.py#L1-L23), [README.md](README.md#L37-L38), [check_reproduction.py](check_reproduction.py#L1-L32)

> [!TIP]
> If a script exits immediately with "Missing input: …" and writes nothing, that is by design — it is the `need()` guard in `common.py` protecting you from silently overwriting stored results with incomplete inputs. The message names the exact missing folder, usually meaning the raw-output archive or a separate download is absent.

## What the Results Look Like

To make the layout concrete, here are two stored outputs you can open directly from the folders described above — a Part 1 figure drawn from the master table, and a Part 2 network figure:

![Figure 1: disorder classes across the TNTome](https://github.com/mokhalaf22/TNTome-disorder-LLPS/blob/main/01_protein_table/figures/disorder_overview.png?raw=true)

![Figure S6: network of the whole TNTome](https://github.com/mokhalaf22/TNTome-disorder-LLPS/blob/main/02_analyses/figures/tntome_network.png?raw=true)

The README's provenance tables map every paper figure and table to the script that drew it and the file it wrote — a useful lookup when you want to trace any published number back to its source file.

Sources: [README.md](README.md#L238-L264)

## Suggested Reading Path

With the map in hand, a natural progression through the catalog is: continue with [Key Findings Summary](4-key-findings-summary) to see what the pipeline discovered, then study [Two-Part Numbered Pipeline Architecture](5-two-part-numbered-pipeline-architecture) for the stage-by-stage data flow. When you are ready to run things, [Reproducibility Verification Harness](16-reproducibility-verification-harness) explains the `check_reproduction.py` workflow, [Shared Utilities and Path Conventions](17-shared-utilities-and-path-conventions) details the path resolution you saw above, and [Data Provenance and Licensing](18-data-provenance-and-licensing) expands the source and license rules introduced here.
