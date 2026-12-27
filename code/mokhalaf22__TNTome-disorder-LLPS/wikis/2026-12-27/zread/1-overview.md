

This page introduces the **TNTome-disorder-LLPS** archive: what scientific question it answers, how its code is organized, how to run it, and how it guarantees that its results can be reproduced. It is written for developers who are new to the repository — no prior knowledge of the study is assumed. After reading it, you will know where everything lives, how the two halves of the pipeline connect, and which pages of this documentation to read next.

## What This Repository Is

This archive holds the code, input files, and result tables for the study *"Connecting the Drops: Computational Dissection of Intrinsic Disorder and Phase-Separation Propensity in the U2OS Tunneling Nanotube Proteome"* by Mohamed A. Khalaf, Arjan van der Vaart, and Vladimir N. Uversky. The study takes the **1,177 proteins** of the tunneling nanotube proteome (TNTome) of U2OS cells — reported by Notario Manzano et al. (eLife 2024;13:RP99172) — and asks three questions computationally: how intrinsically disordered these proteins are, how likely they are to drive **liquid-liquid phase separation (LLPS)**, and how they differ from the rest of the U2OS proteome. Each protein is scored for intrinsic disorder (RIDAO, CH-CDF analysis, D2P2), predicted phase separation (FuzDrop), short linear motifs (ELM), protein-protein interaction networks (STRING v12.0), and structural models (AlphaFold Database, AFflecto) [README.md](/README.md#L1-L11).

The headline results frame everything the pipeline computes: of the 1,176 analyzed proteins, **255 (21.7%) are highly disordered**; 330 of the 1,174 proteins scored by FuzDrop (**28.1%**) are predicted phase-separation drivers with pLLPS ≥ 0.60; and among the highly disordered proteins, **219 of 253 (86.6%)** are predicted drivers. The archive is careful to state that all phase-separation claims are *predictions*, not measurements [README.md](/README.md#L12-L14).

The two central measurements of the study — disorder and phase-separation propensity — are visualized in figures the pipeline itself generates:

![Figure 1 — Disorder classes across the TNTome](https://github.com/mokhalaf22/TNTome-disorder-LLPS/blob/main/01_protein_table/figures/disorder_overview.png?raw=true)

![Figure 11 — Distribution of predicted LLPS scores](https://github.com/mokhalaf22/TNTome-disorder-LLPS/blob/main/01_protein_table/figures/pLLPS_distribution.png?raw=true)

Sources: [README.md](/README.md#L1-L14), [README.md](/README.md#L245-L256)

## Repository at a Glance

The archive is deliberately flat: **two analysis folders**, a handful of top-level documentation files, and one `external_data/` folder. The folder names are fixed — `02_analyses/scripts/common.py` locates the three main folders from its own position on disk, and the scripts of Part 1 use paths relative to their own folder — so you should not rename them [README.md](/README.md#L16-L41).

| Entry | What it contains |
|---|---|
| `01_protein_table/` | **Part 1** — 19 numbered scripts plus the 5-step `membrane_control/`, going from a list of protein IDs to one master table per protein |
| `02_analyses/` | **Part 2** — 29 numbered scripts plus `common.py`: controls, statistics, networks, final figures, and Supplementary Data 1 |
| `external_data/` | Downloaded third-party files that the scripts of Part 2 read |
| `SCRIPTS.md` | Every script: its command, what it does, what it reads and writes, and what it needs |
| `check_reproduction.py` | Reruns every offline script and compares the outputs with the stored results |
| `DATA_SOURCES.md` | Every third-party source: address, license, retrieval date, and whether the file is included |
| `requirements.txt` | Python version and package versions |
| `LICENSE` | MIT license (covers the code only) |

Sources: [README.md](/README.md#L28-L41), [SCRIPTS.md](/SCRIPTS.md#L1-L8), [DATA_SOURCES.md](/DATA_SOURCES.md#L1-L5)

## Architecture: A Two-Part Numbered Pipeline

The entire analysis is split into **two parts, each with one folder**, and scripts are numbered in run order. Part 1 (`01_protein_table/`) turns a protein list into a single integration table; Part 2 (`02_analyses/`) computes everything else — controls, statistics, networks, and final figures — from that table. The hand-off point is `01_protein_table/tables_results/master_integration_table.tsv`, one row per protein holding every Part-1 result; every Part-2 script that needs protein-level data reads it (directly, or through the derived per-protein table `02_analyses/results/S1_protein_table.tsv`) [README.md](/README.md#L28-L37), [SCRIPTS.md](/SCRIPTS.md#L10-L115).

```mermaid
flowchart LR
    subgraph INPUTS["External inputs"]
        ELIFE["eLife supp. file 1<br/>1,177 TNTome proteins"]
        UNIPROT["UniProt<br/>sequences and annotations"]
        RAW["Raw-output archive<br/>~1.1 GB, separate Zenodo download"]
    end
    subgraph P1["Part 1 — 01_protein_table/"]
        S01["Scripts 01-02<br/>IDs and sequences"]
        S03["Scripts 03-05<br/>disorder classes, extremes"]
        S06["Scripts 06-10<br/>D2P2, FuzDrop, STRING"]
        MASTER["Script 11<br/>master_integration_table.tsv<br/>one row per protein"]
        S12["Scripts 12-19<br/>ELM, AlphaFold, AFflecto, figures"]
        MEM["membrane_control/<br/>5 steps"]
        S01 --> S03 --> S06 --> MASTER --> S12
        MEM --> MASTER
    end
    subgraph P2["Part 2 — 02_analyses/"]
        S1T["Script 02<br/>S1_protein_table.tsv"]
        STATS["Scripts 05-23<br/>controls, statistics, networks"]
        FIGS["Scripts 24-29<br/>figures, Supplementary Data 1"]
        S1T --> STATS --> FIGS
    end
    SERVERS["Public servers: RIDAO, D2P2,<br/>FuzDrop, ELM, STRING, IUPred2A,<br/>AlphaFold DB, AFflecto"]
    ELIFE --> S01
    UNIPROT --> S01
    RAW -.-> S03
    SERVERS -.-> S06
    SERVERS -.-> S12
    SERVERS -.-> STATS
    MASTER --> S1T
```

> [!TIP]
> The master table is the **contract between the two parts**. Everything in `02_analyses/` is derived from it, and since every step's output files are included in the archive, you can run any single Part-2 script without ever re-running Part 1.

Part 2 also has a small shared module, `02_analyses/scripts/common.py`, that every script imports. It resolves the archive's folder structure from its own location (`ROOT`, `PART1`, `PART2`, `EXTERNAL`), provides loaders for the two per-protein tables (`master()` and `protein_table()`), a shared four-class disorder classifier, and a Benjamini-Hochberg false-discovery helper — so all 29 scripts agree on paths and conventions without hard-coding them individually [common.py](/02_analyses/scripts/common.py#L1-L47). The deep mechanics of both parts are covered in [Two-Part Numbered Pipeline Architecture](5-two-part-numbered-pipeline-architecture) and [Shared Utilities and Path Conventions](17-shared-utilities-and-path-conventions).

Sources: [README.md](/README.md#L28-L41), [SCRIPTS.md](/SCRIPTS.md#L10-L115), [common.py](/02_analyses/scripts/common.py#L1-L47)

## How to Run the Scripts

Part 1 scripts are run from inside `01_protein_table/`, and Part 2 scripts from inside `02_analyses/`, always **in the order of their numbers** (Part 2 needs the master table that Part 1 produces). Because every step's output is included in the archive, any single script can be run on its own without repeating the ones before it — the files it expects are already there [README.md](/README.md#L62-L71). Every script that requires something not stored in this repository **checks for it first and stops with a named message before anything is written**, which makes partial reruns safe [README.md](/README.md#L349-L356).

Three kinds of steps cannot be repeated offline, and the documentation marks each script with one of these tags [README.md](/README.md#L73-L76):

| Tag | Meaning | Examples |
|---|---|---|
| `(network)` | The script contacts a public server itself | UniProt fetches, D2P2, ELM, STRING API |
| `(server)` | The step was submitted by hand to a web server; a script only reads what the server returned | RIDAO uploads, AFflecto ensembles |
| `(raw)` | The script reads raw server output stored in the separate raw-output archive | `03_parse_ridao.py`, `02_build_protein_table.py` |

The raw outputs of RIDAO, IUPred2A and AFflecto (about **1.1 GB** of per-residue and per-conformer files) live in a second archive of the same Zenodo record; unpacking it over this folder puts every file exactly where the scripts look for it. Seven scripts read from it and cannot run without it, but the tables they produce are included, so the reported results never depend on you having it [README.md](/README.md#L306-L315). Step-by-step commands for every script, with arguments and dependencies, are catalogued in [SCRIPTS.md](/SCRIPTS.md#L1-L8), and the practical walkthrough is in [Quick Start](2-quick-start).

Sources: [README.md](/README.md#L62-L76), [README.md](/README.md#L306-L315), [README.md](/README.md#L349-L356), [SCRIPTS.md](/SCRIPTS.md#L1-L8)

## Environment and Requirements

The archive targets **Python 3.12.12** with a pinned set of scientific packages: pandas, numpy, scipy, matplotlib, networkx, openpyxl, xlrd, requests, biopython, and pillow. Two extras sit outside the main environment: the FuzDrop browser-automation script (`08_run_fuzdrop.py`) needs **Google Chrome** plus selenium and webdriver-manager (kept in a separate conda environment), and `24_render_alphafold_figures.py` needs **UCSF ChimeraX 1.11** for one rendering step [README.md](/README.md#L42-L46), [requirements.txt](/requirements.txt#L1-L22).

Install everything with:

```bash
python3 -m pip install -r requirements.txt
```

Sources: [README.md](/README.md#L42-L46), [requirements.txt](/requirements.txt#L1-L22)

## Reproducibility by Design

The archive ships with `check_reproduction.py`, a verification harness that reruns **every script needing no network access** inside a temporary copy of the repository and compares each written file against the stored one — about 39 runs in roughly 4 minutes (32 if the raw-output archive is not unpacked). Nothing in the repository is modified; raw-output directories are linked into the working copy rather than copied [README.md](/README.md#L48-L56), [check_reproduction.py](/check_reproduction.py#L1-L24).

Each run is reported with one of five statuses [check_reproduction.py](/check_reproduction.py#L1-L15):

| Status | Meaning |
|---|---|
| `identical` | Every written file equals the stored one byte for byte |
| `same content` | Files differ only in packaging (date lines, embedded PDF fonts, workbook containers, or numbers agreeing to 9 significant digits) |
| `DIFFERENT` | At least one file has different content |
| `FAILED` | The script stopped with an error |
| `skipped` | An input not part of this archive is missing; the message names it |

Useful flags: `--list` shows every script with what it needs and runs nothing, and a word such as `network` limits the run to matching scripts. Because public databases change over time, scripts that query servers are excluded from the automated check and were validated separately in a recorded test round (see `SCRIPTS.md`) [README.md](/README.md#L56-L60), [SCRIPTS.md](/SCRIPTS.md#L107-L115). The harness internals are documented in [Reproducibility Verification Harness](16-reproducibility-verification-harness).

Sources: [README.md](/README.md#L48-L60), [check_reproduction.py](/check_reproduction.py#L1-L24), [SCRIPTS.md](/SCRIPTS.md#L107-L115)

## Data Provenance and Licensing

The MIT license covers the **code only**. Every third-party dataset keeps its source license and its attribution requirement: **CC BY 4.0** for eLife, UniProt, STRING and the AlphaFold Database; **CC BY-SA 4.0** for the Human Protein Atlas; and **CC BY-NC-SA 3.0** for the protein copy numbers taken from Beck et al. 2011. `DATA_SOURCES.md` records, for each source, what is used, where it sits in the archive, its address, its license, and its retrieval date — and separately lists three downloads that are *not* redistributed (for size or licensing reasons) and must be fetched before certain scripts will run [README.md](/README.md#L358-L365), [DATA_SOURCES.md](/DATA_SOURCES.md#L1-L5), [README.md](/README.md#L341-L347).

Sources: [README.md](/README.md#L341-L365), [DATA_SOURCES.md](/DATA_SOURCES.md#L1-L5)

## Suggested Reading Path

For a beginner, the recommended order builds from running the archive to understanding its design decisions:

1. **[Quick Start](2-quick-start)** — get the environment running and execute your first scripts.
2. **[Repository Layout and Data Sources](3-repository-layout-and-data-sources)** — a guided tour of every folder and file.
3. **[Key Findings Summary](4-key-findings-summary)** — the scientific results the pipeline produces.
4. **[Two-Part Numbered Pipeline Architecture](5-two-part-numbered-pipeline-architecture)** — how the master table anchors the two halves.
5. The **Disorder and LLPS Predictions** and **Controls and Statistical Comparisons** deep dives — the predictor workflow, from RIDAO parsing to FuzDrop browser automation and U2OS/membrane controls.
6. **[Reproducibility Verification Harness](16-reproducibility-verification-harness)** and **[Data Provenance and Licensing](18-data-provenance-and-licensing)** — the guarantees behind the archive.
7. **[Adapting Pipeline to Other Protein Sets](20-adapting-pipeline-to-other-protein-sets)** — when you want to run the same machinery on your own protein list.

Each page picks up exactly where this overview ends, so you can follow the catalog top-to-bottom without gaps.
