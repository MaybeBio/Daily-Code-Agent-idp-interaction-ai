

This page explains the structural backbone of the TNTome-disorder-LLPS archive: a strict two-part organization (`01_protein_table/` and `02_analyses/`) in which every script's numeric prefix encodes its position in the run order. We examine why the split exists, how the two parts exchange data across a single artifact boundary, and which conventions (run location, path resolution, sub-command granularity) hold the architecture together. The page covers structure and conventions only — predictor mechanics and statistical comparisons are covered by their dedicated catalog pages.

## Two Folders, One Boundary

The repository states its own architecture in one sentence: "The analysis has two parts, and each part has one folder. The scripts are numbered in the order in which they are run." Part 1 (`01_protein_table/`) is the data-acquisition and integration stage — 19 numbered scripts plus a 5-step membrane reference sub-pipeline — whose main product is a single merged table. Part 2 (`02_analyses/`) is the pure computation stage — 29 numbered scripts plus one shared module — which derives every control, statistic, network, figure, and supplementary table from that product. A third top-level folder, `external_data/`, holds downloaded files that only Part 2 reads.

Sources: [README.md](README.md#L17-L26)

The split follows a clean producer/consumer contract. Part 1's terminal artifact, `tables_results/master_integration_table.tsv`, is the *only* channel through which the two parts exchange the core per-protein results — but Part 2 also reaches back into Part 1's folders for raw inputs and side outputs, so the boundary is a directed acyclic dependency: everything flows from Part 1 into Part 2, never the reverse.

```mermaid
flowchart TB
    subgraph P1["Part 1 · 01_protein_table/ — 19 numbered scripts"]
        direction LR
        A["01–02<br/>IDs, sequences"] --> B["03–05<br/>RIDAO parse, filter, extremes"]
        B --> C["06–09<br/>D2P2, FuzDrop + recovery"]
        C --> E["10<br/>STRING network"]
        E --> M["11<br/>MASTER TABLE"]
        M --> G["12–19<br/>ELM, AlphaFold, AFflecto, figures"]
    end
    subgraph P2["Part 2 · 02_analyses/scripts/ — 29 numbered scripts + common.py"]
        direction LR
        F["01–02<br/>U2OS control,<br/>S1 protein table"] --> H["03–29<br/>controls, statistics,<br/>networks, figures, supplement"]
    end
    MC["membrane_control/<br/>step1 → step5 (side pipeline)"]
    EXT["external_data/"]
    RAW["raw-output archive (Zenodo)"]
    M -->|"master_integration_table.tsv<br/>1,177 × 43"| F
    MC -.->|"membrane comparison tables"| H
    EXT -.->|"downloaded inputs"| F
    RAW -.->|"RIDAO per-residue files"| F
```

Sources: [README.md](README.md#L19-L24), [SCRIPTS.md](SCRIPTS.md#L13-L15), [SCRIPTS.md](SCRIPTS.md#L44-L46)

The two parts differ along every operational dimension — where you stand when you run them, how they find their files, and what they hand downstream:

| Dimension | Part 1 — `01_protein_table/` | Part 2 — `02_analyses/` |
|---|---|---|
| Scope | From the protein list to one table per protein | Everything computed from that table |
| Numbered scripts | 19 (`01_`–`19_`) + `membrane_control/step1`–`step5` | 29 (`01_`–`29_`) + `common.py` |
| Run location | From *inside* `01_protein_table/` | From inside `02_analyses/`, but any directory works |
| Path convention | Paths relative to the folder | Roots resolved from `common.py`'s own location |
| Boundary artifact produced | `tables_results/master_integration_table.tsv` | `supplementary/Supplementary_Data_1.xlsx`, `figures/final/` |
| Reads across the boundary | None (only archives and downloads) | `../01_protein_table/…` and `../external_data/…` |
| Extra tooling | Google Chrome (FuzDrop), ChimeraX (one figure step) | Network access for the fetch scripts |

Sources: [SCRIPTS.md](SCRIPTS.md#L3-L9), [SCRIPTS.md](SCRIPTS.md#L26-L27), [SCRIPTS.md](SCRIPTS.md#L46), [SCRIPTS.md](SCRIPTS.md#L50-L51)

Note the figure ownership split, which explains why steps 12–19 remain in Part 1 even though they run *after* the master table is built: Part 1 owns the manuscript's early figures (Figures 1, 3–6, 11–14, S1, S3, drawn by `19_generate_figures.py` from the master table), while Part 2 owns the later ones (Figures 7–8, 15, S2, S6) and the final export. The numbering therefore encodes a two-stage narrative, not just a dependency graph.

Sources: [README.md](README.md#L122-L124), [README.md](README.md#L227-L236)

## The Numbering Convention: Run Order Encoded in File Names

Within each part, the numeric prefix is the execution contract: "run the scripts in the order of their numbers; part 2 needs the master table of part 1." Both parts restart numbering at `01`, so the two-digit prefix is only meaningful together with the folder — the stage is the directory, the order is the number. `SCRIPTS.md` formalizes this by listing, for every numbered entry, the exact command, its inputs, its outputs, and what it needs beyond the archive.

Sources: [README.md](README.md#L85-L87), [SCRIPTS.md](SCRIPTS.md#L1-L9)

The order is a genuine dependency chain, not a suggestion. `11_build_master_table.py` is explicitly documented as being "run after steps 08 to 10, which add the phase-separation scores and the network" — its `load_all_data()` function merges the source proteomics spreadsheet, the protein summary, UniProt annotations, the RIDAO summary, the D2P2 consensus, the FuzDrop drivers, and the STRING results into one 1,177-row × 43-column table. Skipping ahead past the predictors it merges would produce an empty or partial integration.

Sources: [README.md](README.md#L122-L124), [11_build_master_table.py](01_protein_table/11_build_master_table.py#L4-L16), [11_build_master_table.py](01_protein_table/11_build_master_table.py#L38-L78)

Two design choices soften the strictness of the order. First, *resumability*: because every step's outputs are included in the archive, "any single script can be run without repeating the ones before it" — the numbering describes a from-scratch order, not a mandatory replay. Second, *recovery pairs woven into the sequence*: `06_run_d2p2.py` is followed by `07_recover_d2p2_missing.py` (sequence-based retry for proteins D2P2 does not hold by accession), and `12_run_elm_analysis.py` by `13_recover_elm_missing.py` — failure handling is given its own number in the run order rather than being hidden inside the fetch scripts.

Sources: [README.md](README.md#L86-L87), [README.md](README.md#L119-L121), [README.md](README.md#L205-L207)

> [!TIP]
> Treat the numeric prefixes as a dependency contract, not a convention: `11_build_master_table.py` silently integrates whatever predictor outputs exist, so running it out of order yields a partially populated master table rather than an error. When adapting the pipeline, the safe entry point is `02_fetch_sequences.py` — the README's own guidance for a new protein set is to replace `protein_ids.txt` and "run the scripts from 02_fetch_sequences.py on, in the order of their numbers."

Sources: [README.md](README.md#L349-L356)

## The Master Table as the Part Boundary Contract

Part 1 funnels into one artifact. `11_build_master_table.py` writes four files — the flat `master_integration_table.tsv` (one row per protein), a compact subset, a formatted four-sheet workbook, and a statistical report — and this table is what the README names as Part 1's "main product." Every downstream consumer starts here.

Sources: [01_protein_table/11_build_master_table.py](01_protein_table/11_build_master_table.py#L9-L16), [README.md](README.md#L24)

Part 2 opens with a bridge script rather than reading the master table directly everywhere. `02_build_protein_table.py` calls `common.master()` to load the Part 1 table, then enriches it: it re-derives per-predictor disorder percentages from the raw RIDAO per-residue files, merges the three FuzDrop scoring runs into a single `pLLPS` column with a `pLLPS_source` provenance column, and adds location flags — producing `results/S1_protein_table.tsv`. Per the repository's own description, "all later scripts of part 2 read this table," making S1 the *internal* fact base and the master table the *external* boundary contract.

Sources: [README.md](README.md#L136-L137), [02_build_protein_table.py](02_analyses/scripts/02_build_protein_table.py#L1-L9), [02_build_protein_table.py](02_analyses/scripts/02_build_protein_table.py#L47-L65)

The full data flow across the boundary looks like this — note that the bridge script also pulls from outside both parts (the raw-output archive and `external_data/`), which is why the boundary is wider than just the master table:

```mermaid
flowchart TD
    subgraph IN["Inputs merged by 11_build_master_table.py"]
        XL["elife99172supp1v1.xlsx<br/>(source proteomics)"]
        PS["protein_summary.csv"]
        AN["results/uniprot/annotations.tsv"]
        RD["ridao_summary.tsv"]
        DP["d2p2_output/d2p2_summary.tsv"]
        FZ["fuzdrop_drivers.csv"]
        ST["string_results/"]
    end
    IN --> MERGE["11_build_master_table.py<br/>load_all_data()"]
    MERGE --> MT[("tables_results/<br/>master_integration_table.tsv<br/>1,177 rows × 43 columns")]
    MT -->|"common.master()"| B["02_build_protein_table.py<br/>(Part 2 bridge)"]
    RAW["RIDAO per-residue .dat files<br/>(raw-output archive)"] --> B
    OLD["external_data/<br/>fuzdrop_first188_2026-01/"] -->|"January 2026 scores"| B
    B --> S1[("results/S1_protein_table.tsv")]
    S1 --> REST["later Part 2 scripts (03–29)<br/>controls · statistics · networks · figures"]
```

Sources: [11_build_master_table.py](01_protein_table/11_build_master_table.py#L38-L78), [02_build_protein_table.py](02_analyses/scripts/02_build_protein_table.py#L12-L16), [common.py](02_analyses/scripts/common.py#L41-L46)

The provenance column deserves emphasis for anyone extending Part 2: because FuzDrop was scored in three separate campaigns, `02_build_protein_table.py` resolves conflicts in a fixed priority — the final run on the highly disordered set wins, then the January 2026 run from `external_data/`, then the revision run whose results are merged only if `results/fuzdrop_remaining.csv` exists at run time. The same script's docstring instructs re-running it after the revision FuzDrop run completes, making the bridge an idempotent integration point rather than a one-shot transform.

Sources: [02_build_protein_table.py](02_analyses/scripts/02_build_protein_table.py#L1-L9), [02_build_protein_table.py](02_analyses/scripts/02_build_protein_table.py#L53-L65)

## Path Resolution: Two Conventions, One Fixed Layout

Part 1 uses the simplest possible convention: scripts are run from inside `01_protein_table/` and use paths relative to that folder (membrane scripts likewise, as `python3 membrane_control/<name>.py`). Part 2 uses the opposite design: `common.py` declares `ROOT = Path(__file__).resolve().parents[2]` — the archive root, two levels up from `scripts/` — and derives `PART1`, `EXTERNAL`, `PART2`, `RES`, and `SERVER` from it, creating the results and server-input directories on import. This is why its docstring can promise "Run every script from anywhere: paths are resolved from this file's location."

Sources: [README.md](README.md#L33-L34), [README.md](README.md#L69-L83), [common.py](02_analyses/scripts/common.py#L1-L2), [common.py](02_analyses/scripts/common.py#L8-L15)

The asymmetry has a stated architectural consequence: "The folder names are fixed." Part 2's path resolution bakes the top-level names `01_protein_table`, `02_analyses`, and `external_data` into code, while Part 1's relative paths bake in the run directory instead. `common.py` also supplies the `need()` guard, which every raw-input-consuming script calls first — if a raw-archive folder is missing, the script exits with a message naming the missing input *before anything is written*, protecting stored outputs from partial overwrites.

Sources: [README.md](README.md#L33-L34), [common.py](02_analyses/scripts/common.py#L20-L23), [02_build_protein_table.py](02_analyses/scripts/02_build_protein_table.py#L14)

> [!TIP]
> The two conventions fail differently: renaming or moving the top-level folders breaks every Part 2 script at import time (in `common.py`'s `ROOT` computation), while breaking Part 1 only if you also change the working directory you run from. When restructuring, keep the three fixed names; the loader utilities are detailed in [Shared Utilities and Path Conventions](17-shared-utilities-and-path-conventions).

Sources: [common.py](02_analyses/scripts/common.py#L8-L15)

## Sub-Pipelines and Step Granularity

Part 1 contains one nested pipeline that follows the same numbered convention at smaller scale: `membrane_control/`, the membrane reference set, runs as `step1_parse_atlas.py` → `step2_fetch_seqs.py` → `step3_tntome_from_ridao.py` → `step4_iupred_score.py` → `step5_final.py`, ending in the comparison tables and chi-square test that Part 2's control analyses later reuse. The five steps are invoked from the Part 1 root (`python3 membrane_control/<name>.py`), preserving the single-run-directory rule.

Sources: [README.md](README.md#L24), [README.md](SCRIPTS.md#L38-L42), [SCRIPTS.md](SCRIPTS.md#L76)

The other granularity mechanism is the *sub-command*: one numbered script can expose multiple steps, each listed as a separate row in the run-order catalog. This keeps the numbering dense (one concept per number) while separating preparation from analysis — a pattern that matters because the preparation steps write server-input files while the analysis steps are offline:

| Script | Sub-commands | Step split |
|---|---|---|
| `07_fuzdrop_control.py` | `make` / `analyse` | Stratified control sample construction vs. driver-fraction comparison (Table 5) |
| `09_glycine_check.py` | `make` / `analyse` | Glycine-appended sequence preparation vs. score-effect analysis |
| `12_network.py` | *(default)* / `current` | STRING 12.0 network analysis vs. live-version side check |
| `24_render_alphafold_figures.py` | `prepare` / `compose` | ChimeraX render-script generation vs. figure assembly (no ChimeraX needed for `compose`) |

Sources: [SCRIPTS.md](SCRIPTS.md#L56-L64), [SCRIPTS.md](SCRIPTS.md#L76-L77)

## What Holds the Boundary Together Offline

Three kinds of steps in this architecture cannot be repeated offline, and the repository tags each script accordingly: `(network)` scripts contact a public server, `(server)` steps were submitted by hand and a script reads what the server returned, and `(raw)` scripts read raw server output shipped in a second Zenodo archive. That archive uses "the same folder layout" as the repository, so unpacking it over the tree places every file exactly where the `need()`-guarded scripts look for it — the layout convention is what makes the two-part structure verifiable offline. The full taxonomy and its implications are covered in [Network and Offline Script Separation](19-network-and-offline-script-separation).

Sources: [README.md](README.md#L89-L95), [README.md](README.md#L306-L315)

This architecture is also what makes the archive's reproduction claim cheap to verify: `check_reproduction.py` can re-run each numbered step in isolation precisely because every step declares fixed reads and writes, and because stored outputs let any single script run without its predecessors. The harness that exploits this property is described in [Reproducibility Verification Harness](16-reproducibility-verification-harness).

Sources: [README.md](README.md#L28), [README.md](README.md#L53-L54), [README.md](README.md#L86-L87)

## Where to Go Next

The natural progression from here follows the data flow. To see what happens inside the boundary artifact, continue to [Master Integration Table Construction](9-master-integration-table-construction); for the predictors that feed it, see [Disorder Scoring and CH-CDF Classification](6-disorder-scoring-and-ch-cdf-classification), [D2P2 Consensus and Missing Recovery](7-d2p2-consensus-and-missing-recovery), and [FuzDrop Selenium Browser Automation](8-fuzdrop-selenium-browser-automation). To go deeper on the conventions introduced above, read [Shared Utilities and Path Conventions](17-shared-utilities-and-path-conventions), then see how the numbering contract is exercised end-to-end in [Reproducibility Verification Harness](16-reproducibility-verification-harness). If your goal is practical, start instead from [Quick Start](2-quick-start), or learn how to re-point the numbered chain at a new protein list in [Adapting Pipeline to Other Protein Sets](20-adapting-pipeline-to-other-protein-sets).