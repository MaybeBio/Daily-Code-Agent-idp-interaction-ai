

This page takes you from a fresh clone to a **verified, reproducible run** in about five minutes, without touching any public server. The repository ships with every input and every result file already stored, so you can (1) install one pinned Python environment, (2) prove the whole 39-script pipeline still reproduces its published outputs with a single command, and (3) run your first script offline in under a minute. Everything else in the documentation builds on these three steps.

The archive documents a study of the 1,177-protein tunneling nanotube proteome (TNTome) of U2OS cells: intrinsic disorder, predicted liquid-liquid phase separation, motifs, networks and structural models [README.md](/README.md#L1-L15). You do not need to understand the biology to follow this page — only that the analysis is split into two numbered script folders, `01_protein_table/` and `02_analyses/`, and that scripts are executed in number order within each folder [README.md](/README.md#L17-L20).

## Prerequisites and Environment Setup

The only hard requirement is **Python 3.12.12** with the exact package versions pinned in `requirements.txt`. A single command installs everything the scripts import:

```bash
python3 -m pip install -r requirements.txt
```

Two extras are **optional and never needed for this Quick Start**: `01_protein_table/08_run_fuzdrop.py` drives Google Chrome through Selenium, and the structure-panel step of `24_render_alphafold_figures.py` calls UCSF ChimeraX 1.11 [README.md](/README.md#L36-L45). Note that the Selenium packages were installed in a *separate* conda environment (Python 3.11.14), not the main one [requirements.txt](/requirements.txt#L12-L17).

| Component | Version / requirement | Used by | Needed for Quick Start? |
|---|---|---|---|
| Python | 3.12.12 | all scripts | **Yes** |
| pandas, numpy, scipy, matplotlib, networkx, openpyxl, xlrd, requests, biopython, pillow | pinned in `requirements.txt` | analysis scripts | **Yes** — one `pip install` covers all |
| Google Chrome + `selenium` + `webdriver-manager` | separate conda env (Python 3.11.14) | FuzDrop browser automation only | No |
| UCSF ChimeraX | 1.11 | structure-panel rendering only | No |

Sources: [README.md](/README.md#L36-L45), [requirements.txt](/requirements.txt#L1-L22)

## Step 1 — Verify the Whole Pipeline Before Touching It

The safest first action in this repository is also its headline feature: **`check_reproduction.py` reruns every offline script and compares its output byte-for-byte (or content-wise) against the stored results** — about 4 minutes for 39 runs. Crucially, it does this inside a temporary copy of the archive, so nothing in your checkout is ever modified [check_reproduction.py](/check_reproduction.py#L9-L10).

> [!TIP]
> Because `check_reproduction.py` copies everything into a temp directory before running, it is genuinely side-effect-free for your working tree. Run it first — if it reports `identical` or `same content` for every script, your environment is provably correct before you experiment with anything.

```bash
python3 check_reproduction.py --list   # inspect what would run, without running
python3 check_reproduction.py          # verify all offline scripts (~4 min)
```

Each script is graded: `identical` (byte-for-byte), `same content` (differs only in packaging — dates, PDF fonts, workbook containers, numbers agreeing to 9 significant digits), `DIFFERENT`/`FAILED`, or `skipped` when an input outside this archive (e.g., the raw-output archive) is missing [check_reproduction.py](/check_reproduction.py#L12-L19). The exit status is 0 only when nothing is `DIFFERENT` or `FAILED`; scripts that contact public servers are never run by the checker [check_reproduction.py](/check_reproduction.py#L21-L22).

| Command | Behavior |
|---|---|
| `python3 check_reproduction.py` | Rerun all offline scripts in a temp copy and compare outputs |
| `python3 check_reproduction.py --list` | List every script with what it needs — runs nothing |
| `python3 check_reproduction.py network` | Word filter: run only scripts whose command contains "network" |
| `python3 check_reproduction.py --keep` | Keep the temporary working copy (its path is printed) for inspection |

Sources: [check_reproduction.py](/check_reproduction.py#L4-L7), [README.md](/README.md#L47-L65)

The verification flow, step by step:

```mermaid
flowchart TD
    A["python3 check_reproduction.py"] --> B["Create a temporary working copy of the archive"]
    B --> C["Pick the next offline script in run order"]
    C --> D{"Are all its inputs present?"}
    D -->|"Missing (raw archive / separate download)"| E["Report: skipped, name the input"]
    D -->|"Yes"| F["Run the script inside the copy"]
    F --> G["Compare each written file with the stored file"]
    G --> H{"Verdict"}
    H --> I["identical / same content / DIFFERENT / FAILED"]
    G --> J["Reset the copy before the next script"]
    J --> C
    I --> K["Exit status 0 unless any DIFFERENT or FAILED"]
```

Sources: [check_reproduction.py](/check_reproduction.py#L12-L22), [README.md](/README.md#L53-L65)

## Step 2 — Run Your First Script Offline

With the environment verified, run the pipeline's very first script. It is completely offline and reads only a file already stored in the archive:

```bash
cd 01_protein_table
python3 01_extract_ids.py
```

This script opens `elife99172supp1v1.xlsx` (supplementary file 1 of the source eLife study), extracts the UniProt accessions — preferring the clean `Entry` column, with a fallback parser for `sp|P04406|G3P_HUMAN`-style IDs — and writes two files: `protein_ids.txt` (one accession per line) and `protein_summary.csv` (accession, protein name, abundance) [01_extract_ids.py](/01_protein_table/01_extract_ids.py#L1-L6). You will see a progress printout listing the first 10 IDs, then confirmation that both files were saved [01_extract_ids.py](/01_protein_table/01_extract_ids.py#L14-L70).

**Important**: `cd` matters here. Part 1 scripts use paths *relative to their own folder*, so they must be launched from inside `01_protein_table/` [README.md](/README.md#L67-L76).

> [!TIP]
> The same rule does *not* apply to Part 2. Scripts under `02_analyses/scripts/` import `common.py`, which resolves the archive root from its own file location (`parents[2]`), so you can launch them from anywhere — though `cd 02_analyses && python3 scripts/<name>.py` remains the documented convention.

Sources: [01_extract_ids.py](/01_protein_table/01_extract_ids.py#L1-L70), [common.py](/02_analyses/scripts/common.py#L1-L16)

## The Two-Folder Run Convention

The entire pipeline follows one mental model: **Part 1 builds one master table per protein; Part 2 computes everything downstream from that table.** Within each part, run scripts in numeric order — but since every step's output files are already included in the archive, *any single script can be run without repeating the ones before it* [README.md](/README.md#L85-L87). The master table produced by script `11_build_master_table.py` (`tables_results/master_integration_table.tsv`, one row per protein) is the bridge between the two parts, and the central loader `common.py::master()` reads exactly that file [SCRIPTS.md](/SCRIPTS.md#L13-L20), [common.py](/02_analyses/scripts/common.py#L40-L47).

```mermaid
flowchart LR
    subgraph P1["01_protein_table — Part 1"]
        direction TB
        A1["scripts 01–19 + membrane_control steps"] --> M["tables_results/master_integration_table.tsv"]
    end
    subgraph P2["02_analyses — Part 2"]
        direction TB
        B1["scripts/01–29 + common.py"] --> S["results/, figures/, supplementary/"]
    end
    M -->|"read by scripts 01, 02, 04, ... of part 2"| B1
```

| Convention | Part 1 (`01_protein_table/`) | Part 2 (`02_analyses/`) |
|---|---|---|
| Working directory | Must `cd` into `01_protein_table/` | Documented as `cd 02_analyses/`; `common.py` also allows running from anywhere |
| Path resolution | Relative to the folder | Resolved from `common.py`'s own location |
| Script count | 19 numbered + 5 membrane-control steps | 29 numbered + `common.py` |
| Key product | `master_integration_table.tsv` | Final figures and Supplementary Data 1 |

Sources: [README.md](/README.md#L67-L87), [SCRIPTS.md](/SCRIPTS.md#L13-L20), [common.py](/02_analyses/scripts/common.py#L8-L16)

## Which Scripts Need More Than This Archive?

Not every script can be rerun on a fresh machine. The archive classifies each step, and `check_reproduction.py` encodes the same classification in its registry — `run`, `network`, or `browser` — with a fourth and fifth category documented in the README for steps whose raw server output lives in a second Zenodo archive [check_reproduction.py](/check_reproduction.py#L35-L40), [README.md](/README.md#L89-L94).

| Tag | Meaning | Runnable by a beginner right now? |
|---|---|---|
| `run` | Fully offline | **Yes** — e.g., `01_extract_ids.py`, `11_build_master_table.py` |
| `network` | Contacts a public server (UniProt, D2P2, STRING, AlphaFold DB) | Yes, with internet; outputs will reflect the live server |
| `browser` | Drives Google Chrome against a web server (FuzDrop) | Needs Chrome + the Selenium conda env |
| `server` | Submitted by hand to a web server; a script only parses what it returned | Requires the raw-output archive |
| `raw` | Reads raw server output from the second Zenodo archive | Requires unpacking that archive first |

Sources: [check_reproduction.py](/check_reproduction.py#L35-L40), [README.md](/README.md#L89-L94), [SCRIPTS.md](/SCRIPTS.md#L3-L11)

If a script reports `skipped`, that is expected behavior, not a bug: the checker stops *before writing anything* and names the missing input — typically a directory such as `01_protein_table/ridao_manual/` that belongs to the raw-output archive rather than this repository [check_reproduction.py](/check_reproduction.py#L12-L19).

## Seeing the Results You Just Reproduced

Every figure and table of the paper is already stored, so verification success means your machine regenerated outputs like these. The first plot below is drawn by `19_generate_figures.py` directly from the master table — the same table whose construction you exercised in Step 2. For a beginner, this closes the loop: *scripts in numeric order → one master table → every figure of the paper*.

![Disorder overview of the TNTome, produced by 19_generate_figures.py](https://github.com/mokhalaf22/TNTome-disorder-LLPS/blob/main/01_protein_table/figures/disorder_overview.png?raw=true)

![pLLPS score against disorder percentage, linking the two central predictors of the study](https://github.com/mokhalaf22/TNTome-disorder-LLPS/blob/main/01_protein_table/figures/pLLPS_vs_disorder.png?raw=true)

Headline numbers to sanity-check your reproduced tables against: of 1,176 proteins, 255 (21.7%) are highly disordered, and 330 of 1,174 FuzDrop-scored proteins (28.1%) are predicted phase-separation drivers [README.md](/README.md#L12-L15).

Sources: [SCRIPTS.md](/SCRIPTS.md#L13-L20), [README.md](/README.md#L12-L15)

## Where to Go Next

With the environment installed, reproduction verified, and one script executed, you have completed everything this page promises. Continue in this order:

1. **[Overview](1-overview)** — the study's scientific context and headline findings, if you have not read it yet.
2. **[Repository Layout and Data Sources](3-repository-layout-and-data-sources)** — a guided tour of every folder, plus licensing and provenance of the third-party data.
3. **[Key Findings Summary](4-key-findings-summary)** — what the reproduced tables actually say.
4. **[Two-Part Numbered Pipeline Architecture](5-two-part-numbered-pipeline-architecture)** — the deep dive behind the two-folder diagram above.
5. **[Reproducibility Verification Harness](16-reproducibility-verification-harness)** — internals of `check_reproduction.py`: the comparison rules, the temp-copy mechanics, and the exit-code contract.
6. **[Shared Utilities and Path Conventions](17-shared-utilities-and-path-conventions)** — everything `common.py` gives you (`master()`, `classify()`, Benjamini–Hochberg FDR) before you write your own Part 2 script.
7. **[Adapting Pipeline to Other Protein Sets](20-adapting-pipeline-to-other-protein-sets)** — when you are ready to replace the TNTome input with your own protein list.

For the exact command line, inputs and outputs of *any* of the 48+ scripts, consult `SCRIPTS.md` — it is the authoritative per-script reference this Quick Start only samples [SCRIPTS.md](/SCRIPTS.md#L1-L11).