

This page is the operational guide for re-pointing part 1 of the two-part pipeline at a protein set other than the 1,177-protein U2OS TNTome. The repository documents this scenario explicitly: file names are fixed and analysis thresholds live inside the scripts, so adaptation is a mixture of **file substitution**, **argument passing**, and **conscious edits to hardcoded constants** — not a configuration system. Part 2 (`02_analyses/`) is excluded from the official adaptation path because its control machinery is bound to the U2OS/Beck-2011 comparison; adapting it means supplying a new control proteome. This page covers the contract, the step-by-step rerun, the configurable surface, the constants you must decide about, server dependencies, validation, and troubleshooting.

Sources: [README.md](README.md#L349-L356), [SCRIPTS.md](SCRIPTS.md#L13-L15)

## The Adaptation Contract

The canonical rule is stated in the README's "Using the scripts on other proteins" section: to apply part 1 to another protein list, **copy `01_protein_table/`, replace `protein_ids.txt` (one UniProt accession per line), and run the scripts from `02_fetch_sequences.py` on, in the order of their numbers**. The RIDAO, FuzDrop and AFflecto steps require the web servers they were built for, and the scripts that follow them read the files those servers return. Critically, every script that needs an input from a server or from the raw-output archive **checks for it first and stops with a message naming the missing file, before anything is written** — an adapted rerun cannot silently produce partial or corrupt state.

Sources: [README.md](README.md#L349-L356)

The only script that is inherently TNTome-bound is the entry point, `01_extract_ids.py`: it parses `elife99172supp1v1.xlsx` (supplementary file 1 of the source study) via its `Entry` column, falling back to splitting `sp|P04406|G3P_HUMAN`-style identifiers from the `Majority protein IDs` column, and writes `protein_ids.txt` plus `protein_summary.csv`. When adapting, you skip this script entirely and author `protein_ids.txt` yourself — but note that `protein_summary.csv`, which it also produces, is consumed downstream by the master-table builder, so you must decide how to replace its abundance content (see the master-table section below).

Sources: [01_extract_ids.py](01_protein_table/01_extract_ids.py#L12-L40), [01_extract_ids.py](01_protein_table/01_extract_ids.py#L48-L60)

## Step-by-Step Adaptation Workflow

The rerun proceeds along the same numbered spine as the original study, with three manual interventions (RIDAO upload, FuzDrop supervision, AFflecto submission) and one replaced data source (the proteomics Excel):

```mermaid
flowchart TD
    A["Your protein list<br/>(one UniProt accession per line)"] -->|"replace file"| B["protein_ids.txt"]
    B --> C["02_fetch_sequences.py<br/>UniProt ID-mapping — network"]
    C --> D["sequences/tnt_proteins.fasta<br/>results/uniprot/annotations.tsv"]
    D --> E["RIDAO server<br/>manual upload, MDP mode, login"]
    E --> F["03_parse_ridao.py<br/>&lt;job-folder&gt; ridao_summary.tsv"]
    F --> G["ridao_summary.tsv<br/>PPIDR · class · CH-CDF quadrant"]
    G --> H["04_filter_fasta_by_disorder.py<br/>--category or --min_disorder"]
    H --> I["top_disordered.fasta<br/>top_disordered_ids.txt"]
    I --> J["06/07 D2P2 scripts<br/>network"]
    I --> K["08_run_fuzdrop.py<br/>Selenium + Chrome — network"]
    I --> L["10_run_string_analysis.py<br/>STRING — network"]
    K --> M["09_extract_drivers.py<br/>is_LLPS_driver == true"]
    M --> L
    G --> N["05_extract_extremes.py<br/>fixed 15 + 15"]
    N --> O["12–14 ELM scripts — network"]
    N --> P["16/17 AlphaFold fetch — network"]
    J --> Q["11_build_master_table.py<br/>--project_dir . --out_dir tables_results/"]
    L --> Q
    O --> Q
    P --> Q
    Q --> R["master_integration_table.tsv<br/>→ 19_generate_figures.py"]
    style E fill:#fff3cd
    style K fill:#fff3cd
```

The concrete command sequence, using the stored command contracts from `SCRIPTS.md`:

1. Copy the folder and write your accessions into `protein_ids.txt` (skip `01_extract_ids.py`).
2. `python3 02_fetch_sequences.py` — or `python3 02_fetch_sequences.py my_ids.txt`; the script takes the input file as `sys.argv[1]` with `protein_ids.txt` as the default. It submits a UniProt ID-mapping job, polls it, and writes the FASTA and a four-field annotation TSV (`accession,id,gene_names,protein_name,length`).
3. Upload `sequences/tnt_proteins.fasta` to RIDAO in MDP mode (login required), then parse your job folder: `python3 03_parse_ridao.py <your_ridao_folder> ridao_summary.tsv`.
4. `python3 04_filter_fasta_by_disorder.py ridao_summary.tsv sequences/tnt_proteins.fasta` — produces the highly disordered subset under its default output names.
5. `python3 05_extract_extremes.py` — the fixed 15/15 extremes list.
6. `python3 06_run_d2p2.py top_disordered_ids.txt d2p2_output`, then `python3 07_recover_d2p2_missing.py d2p2_output/d2p2_summary.tsv sequences/tnt_proteins.fasta d2p2_recovery`.
7. `python3 08_run_fuzdrop.py top_disordered.fasta` (Chrome open; script drives the site unattended), then `python3 09_extract_drivers.py`.
8. `python3 10_run_string_analysis.py driver_ids.txt string_results`.
9. `python3 11_build_master_table.py --project_dir . --out_dir tables_results/`.
10. The motif/structure branch: `12`–`14` (ELM), `16`/`17` (AlphaFold), manual AFflecto submission + `18_analyze_afflecto.py`, then `19_generate_figures.py`.

The repository itself demonstrates that this pattern transfers to a second protein set: the `membrane_control/` steps run the 2,795-protein membrane reference set through the identical fetch-sequence → server → parse → classify chain (`step1_parse_atlas.py` maps the HPA list to UniProt, `step2_fetch_seqs.py` fetches `membrane.fasta`, a separate RIDAO job is parsed, and `step5_final.py` compares the two sets statistically).

Sources: [SCRIPTS.md](SCRIPTS.md#L19-L42), [02_fetch_sequences.py](01_protein_table/02_fetch_sequences.py#L13-L14), [02_fetch_sequences.py](01_protein_table/02_fetch_sequences.py#L83-L101), [SCRIPTS.md](SCRIPTS.md#L38-L42)

> [!TIP]
> The output file names form the adaptation contract. Scripts like `04_filter_fasta_by_disorder.py` even print the next command at completion (`"Next step: Run FuzDrop on the new .fasta file and D2P2 on the new .txt file!"`). If you keep every default name (`top_disordered.fasta`, `top_disordered_ids.txt`, `driver_ids.txt`, `ridao_summary.tsv`), every downstream script runs unmodified; renaming anything means auditing all consumers.

## Configurable Surface: CLI Parameters

Part 1's scripts split into three configurability tiers — fully parameterized, partially parameterized with defaults, and hardcoded. Knowing the tier of each script tells you where an adaptation is a one-liner and where it is a source edit:

| Script | Arguments | Defaults | Tier | Adaptation relevance |
|---|---|---|---|---|
| `01_extract_ids.py` | none | fixed `elife99172supp1v1.xlsx` | Hardcoded input | Skip; author `protein_ids.txt` manually |
| `02_fetch_sequences.py` | `[ids file]` (`sys.argv[1]`) | `protein_ids.txt` | Parameterized | Point at any accession list |
| `03_parse_ridao.py` | `<ridao_dir> <output_file>` (required) | none | Parameterized | Parse your own RIDAO job folder |
| `04_filter_fasta_by_disorder.py` | `tsv_file fasta_file`, `--category`, `--min_disorder`, `--out_fasta`, `--out_ids` | `"Highly Disordered"`, `top_disordered.fasta`, `top_disordered_ids.txt` | Parameterized | Retune the disordered subset without editing code |
| `05_extract_extremes.py` | none | reads `ridao_summary.tsv`, writes `tnt_15_extremes.csv`, fixed `head(15)`/`tail(15)` | Hardcoded | Edit constants to change N |
| `06_run_d2p2.py` | `<ids_file> <output_dir>` | none | Parameterized | Pass your ID list |
| `07_recover_d2p2_missing.py` | `<summary> <fasta> <recovery_dir>` | none | Parameterized | Pass your files |
| `08_run_fuzdrop.py` | `<FASTA file>` plus `--out`/`--err` | `fuzdrop_drivers.csv`, `fuzdrop_errors.csv` | Partially parameterized | Any FASTA; threshold is internal |
| `09_extract_drivers.py` | `--input`, `--output` | `fuzdrop_drivers.csv` → `driver_ids.txt` | Parameterized | Defaults fine if names kept |
| `10_run_string_analysis.py` | `<ids_file> <output_dir>` | none | Parameterized | Your driver list |
| `11_build_master_table.py` | `--project_dir`, `--out_dir` | `.` and `tables_results/` | Partially parameterized | Schema and inputs fixed |

Sources: [02_fetch_sequences.py](01_protein_table/02_fetch_sequences.py#L13-L14), [03_parse_ridao.py](01_protein_table/03_parse_ridao.py#L242-L248), [04_filter_fasta_by_disorder.py](01_protein_table/04_filter_fasta_by_disorder.py#L19-L35), [05_extract_extremes.py](01_protein_table/05_extract_extremes.py#L14-L26), [09_extract_drivers.py](01_protein_table/09_extract_drivers.py#L14-L17), [11_build_master_table.py](01_protein_table/11_build_master_table.py#L15-L16), [SCRIPTS.md](SCRIPTS.md#L24-L28)

## Hardcoded Thresholds: Constants You Must Decide About

The analysis thresholds are not configuration — they are the published method. If your new protein set requires different biology, these are the exact locations to edit, and each edit changes what "highly disordered" or "driver" means for your study:

| Constant | Value | Location | Effect on a new protein set |
|---|---|---|---|
| Per-residue disorder cutoff (MDP) | `threshold = 0.5` | `03_parse_ridao.py` (L151, applied L169) | A residue counts as disordered when MDP ≥ 0.5; PPIDR derives from this mask |
| IDR minimum span | 4 residues | `03_parse_ridao.py` (L188, L195-L196) | IDR segmentation granularity |
| Long-IDR definition | ≥ 30 residues | `03_parse_ridao.py` (L205) | `N_Long_IDRs` column |
| Disorder classes | ≥ 50 / ≥ 30 / ≥ 10 % PPIDR | `03_parse_ridao.py` (L220-L227) | Highly / Moderately / Partially Disordered / Mostly Ordered — the class label that `04` filters on |
| Extremes count | 15 most disordered + 15 most ordered | `05_extract_extremes.py` (L17-L21) | Drives the ELM, AlphaFold and AFflecto branches |
| LLPS driver cutoff | `score >= 0.60` | `08_run_fuzdrop.py` (L90; docstring L6) | Sets the `is_LLPS_driver` column consumed by `09` and the master table |
| Master table shape | 43 columns, 1,177-row design | `11_build_master_table.py` (L10) | Output schema; row count follows your input |

Sources: [03_parse_ridao.py](01_protein_table/03_parse_ridao.py#L147-L173), [03_parse_ridao.py](01_protein_table/03_parse_ridao.py#L217-L229), [05_extract_extremes.py](01_protein_table/05_extract_extremes.py#L14-L26), [08_run_fuzdrop.py](01_protein_table/08_run_fuzdrop.py#L1-L9), [08_run_fuzdrop.py](01_protein_table/08_run_fuzdrop.py#L87-L90), [11_build_master_table.py](01_protein_table/11_build_master_table.py#L9-L16)

Note the two filter entry points in `04`: the class-name filter (`--category`, default `"Highly Disordered"`) and the numeric override (`--min_disorder`, e.g. `40.0`). For a new set, the numeric override is the safer knob, because the class labels themselves come from the 50/30/10 cutoffs above. The script also exits deliberately when no proteins match, and tolerates both `Protein_ID` and `UniProt_ID` column names plus `sp|...|...` FASTA headers.

Sources: [04_filter_fasta_by_disorder.py](01_protein_table/04_filter_fasta_by_disorder.py#L46-L62), [04_filter_fasta_by_disorder.py](01_protein_table/04_filter_fasta_by_disorder.py#L74-L84)

## Fixed File Names and the Master Table's Study-Bound Inputs

The master-table builder is the convergence point, and it is where adaptation needs the most care. Its loader reads a fixed manifest: the source-study Excel (`elife99172supp1v1.xlsx`), `protein_summary.csv`, `results/uniprot/annotations.tsv`, `ridao_summary.tsv`, `d2p2_output/d2p2_summary.tsv`, `fuzdrop_drivers.csv`, `fuzdrop_errors.csv`, and the STRING metrics. Six of these are regenerated identically by the rerun; two are TNTome-bound:

| Input of `11_build_master_table.py` | Origin | Status in an adapted run |
|---|---|---|
| `ridao_summary.tsv`, `d2p2_output/d2p2_summary.tsv`, `fuzdrop_drivers.csv`, `results/uniprot/annotations.tsv` | Your rerun of steps 02–09 | Regenerated automatically |
| `protein_summary.csv` | Written by `01_extract_ids.py` from the eLife Excel (`Entry`, `Protein names`, `Mean iBAC`) | **Must be authored by hand or by a replacement extraction script** — it carries the abundance column |
| `elife99172supp1v1.xlsx` | Source-study proteomics, read directly at L43–L46 | **No generic substitute exists** — supply your own proteomics table in an equivalent schema, or edit the loader |

Sources: [11_build_master_table.py](01_protein_table/11_build_master_table.py#L38-L78), [01_extract_ids.py](01_protein_table/01_extract_ids.py#L55-L60)

> [!TIP]
> Decide the abundance question before running anything: `protein_summary.csv` and the eLife Excel are the only part-1 inputs with no mechanical replacement from the rerun. `11_build_master_table.py` merges source proteomics into the master table and computes abundance quartiles from it, so a new protein set without a proteomics source will produce a master table missing its abundance semantics unless you edit the loader.

The before/after comparison for the whole rerun, TNTome versus adapted set:

| Stage | TNTome run | Adapted run |
|---|---|---|
| ID source | `elife99172supp1v1.xlsx` via `01_extract_ids.py` | Your `protein_ids.txt`; step 01 skipped |
| Sequence fetch | `sequences/tnt_proteins.fasta` (fixed name) | Same name, new content; or pass a custom ID file to `02` |
| RIDAO job | `ridao_manual/MDP_MODE` | Your own job folder, passed as argument to `03` |
| Disordered subset | default filter, default names | Optional `--min_disorder` / `--category` retuning |
| Extremes | fixed 15 + 15 | Same code; edit constants for different N |
| FuzDrop / driver cutoff | `top_disordered.fasta`, 0.60 in code | Your subset; threshold edit optional |
| Master table inputs | eLife Excel + `protein_summary.csv` | Requires your proteomics equivalents or a loader edit |

Sources: [SCRIPTS.md](SCRIPTS.md#L19-L29), [11_build_master_table.py](01_protein_table/11_build_master_table.py#L38-L50)

## Server-Dependent Steps During Adaptation

Seven external services sit on the rerun path. Four are script-driven (no manual work), two are manual submissions, and one is browser-automated:

| Server | Scripts | Mode | What you must do when adapting |
|---|---|---|---|
| RIDAO (`ridao.app`) | — (manual) + `03_parse_ridao.py` | Manual upload, MDP mode, login required | Upload your `sequences/tnt_proteins.fasta`; download the per-residue job; pass its folder to `03` |
| D2P2 (`d2p2.pro`) | `06`, `07` | Script, GET API with retries | Nothing manual; scripts pre-test server availability and stop with a message if it does not answer |
| FuzDrop (`fuzdrop.bio.unipd.it`) | `08` | Selenium + Chrome, one sequence at a time, unattended | Keep Chrome available; the script does not answer reCAPTCHA and waits if a verification notice appears |
| ELM (`elm.eu.org`) | `12`, `13` | Script | Runs on your extremes CSV; same pre-test behavior as D2P2 |
| STRING (`string-db.org`) | `10` | Script, live address | Choose whether to accept version drift or pin a version (see below) |
| AlphaFold DB | `16`, `17` | Script | Fetch models for your extremes |
| AFflecto (`moma.laas.fr`) | manual + `18_analyze_afflecto.py` | Manual submission | Submit your ordered proteins; the parser reads the returned ensembles |

Sources: [README.md](README.md#L287-L295), [README.md](README.md#L324-L333), [README.md](README.md#L335-L337)

Two server realities matter for a new protein set. First, **FuzDrop has biological rejection modes**: in the original run, 769 of 771 remaining sequences scored — the two 44-residue thymosins fell below the accepted length and TXNRD1 was excluded for its selenocysteine — and such exclusions land in `fuzdrop_errors.csv` rather than vanishing. Second, **STRING version drift is real and measured**: the live address served a later version than the study's, changing the driver network from 2,200 to 2,713 interactions; for reproducible cross-study comparisons, pin the version the way part 2's `11_string_api.py` pins `https://version-12-0.string-db.org`.

Sources: [README.md](README.md#L297-L304), [SCRIPTS.md](SCRIPTS.md#L95), [README.md](README.md#L223-L225)

## Validating an Adapted Run

The pipeline's failure-first discipline is your primary safety net during adaptation. `02_fetch_sequences.py` aborts before writing if UniProt returns zero sequences or no annotations; `03_parse_ridao.py` verifies the directory exists and rejects a job folder passed instead of the `.dat` folder; `04` exits when the filter matches nothing; `09` exits cleanly when no drivers are found; and the master-table loader fails fast on any missing manifest entry. None of these write partial output.

Sources: [02_fetch_sequences.py](01_protein_table/02_fetch_sequences.py#L64-L92), [03_parse_ridao.py](01_protein_table/03_parse_ridao.py#L253-L260), [04_filter_fasta_by_disorder.py](01_protein_table/04_filter_fasta_by_disorder.py#L38-L62), [09_extract_drivers.py](01_protein_table/09_extract_drivers.py#L40-L42), [README.md](README.md#L355-L356)

For systematic verification, the repository ships `check_reproduction.py`, which reruns every offline script in a temporary copy and classifies each result as `identical`, `same content` (packaging-only differences), `DIFFERENT`/`FAILED`, or `skipped` (missing input, named in the message). The TNTome study uses it against the stored archive, but the pattern is the recommended harness for an adaptation: rerun your pipeline, store the outputs, and let the same comparison mechanism certify your new results the way it certifies the original 39 runs.

Sources: [README.md](README.md#L55-L71)

## Troubleshooting an Adapted Rerun

| Symptom | Cause | Remedy |
|---|---|---|
| `03_parse_ridao.py` stops with "Pass the folder that holds the .dat files" | You passed the RIDAO job root containing `MDP_MODE` instead of its inner folder | Pass the subfolder holding `seq.dat` and the per-residue `.dat` files |
| `04_filter_fasta_by_disorder.py` reports "No proteins matched your filter" | Your set's PPIDR distribution differs from the TNTome's | Switch to `--min_disorder`, or re-examine the 50/30/10 class cutoffs in `03` |
| FuzDrop rows missing for specific proteins | Sequence below the accepted length, or non-standard residues (selenocysteine) | Check `fuzdrop_errors.csv`; scores are genuinely unavailable for those proteins |
| D2P2/ELM scripts stop with a server message | Server not answering — by design, scripts pre-test availability and write nothing | Retry later; this behavior is intentional, not a bug |
| `11_build_master_table.py` aborts on a missing file | A fixed-name manifest entry was not regenerated | Supply each named file; remember `protein_summary.csv` and the proteomics Excel are not produced by the rerun |
| STRING network far larger/smaller than expected | The live address serves a newer STRING version than the study's | Pin a version address as `11_string_api.py` does for v12.0 |
| Figure script fails on `extremes_annotated.csv` | This annotated extremes file is an input, not a script product | Hand-annotate your own extremes list, or edit `19_generate_figures.py`'s inputs |
| Rerun annotations differ slightly from a previous fetch | UniProt entries changed (e.g., one sequence and 35 annotation rows drifted between the study download and the December 2026 test) | Expected; the stored files are what the published numbers rest on |

Sources: [03_parse_ridao.py](01_protein_table/03_parse_ridao.py#L253-L260), [04_filter_fasta_by_disorder.py](01_protein_table/04_filter_fasta_by_disorder.py#L60-L62), [README.md](README.md#L297-L304), [README.md](README.md#L335-L337), [SCRIPTS.md](SCRIPTS.md#L37), [SCRIPTS.md](SCRIPTS.md#L92-L95), [README.md](README.md#L127-L131)

## Scope Boundary: Part 2 Requires a New Control Set

The official adaptation guidance ends at part 1, and the boundary is structural rather than incidental. Part 2's per-protein table (`results/S1_protein_table.tsv`) is built by `02_build_protein_table.py` from `../01_protein_table/` plus the Beck 2011 abundance data and five `external_data/` files, and the U2OS control proteome itself is constructed by `01_u2os_control_fetch.py` from the Beck et al. supplement — a different species, tissue, or condition invalidates every comparison script downstream (abundance matching, location, keywords, expression). Adapting part 2 therefore means selecting and ingesting a new control proteome through the same scripts, not merely substituting IDs. The one part-2 pattern that does transfer directly is the verification workflow: `check_reproduction.py`'s rerun-and-compare design applies unchanged to any set you store.

Sources: [README.md](README.md#L349-L356), [SCRIPTS.md](SCRIPTS.md#L50-L51), [README.md](README.md#L55-L71)

## Next Steps

For the machinery you are re-running, continue with the pipeline internals: [Two-Part Numbered Pipeline Architecture](5-two-part-numbered-pipeline-architecture) for the run-order model, [Disorder Scoring and CH-CDF Classification](6-disorder-scoring-and-ch-cdf-classification) for the thresholds you may retune, [FuzDrop Selenium Browser Automation](8-fuzdrop-selenium-browser-automation) before your supervised server run, and [Master Integration Table Construction](9-master-integration-table-construction) for the merge schema. If your adaptation includes a comparison set, study [U2OS Control and Abundance Matching](10-u2os-control-and-abundance-matching) and [Membrane Reference Set Comparison](11-membrane-reference-set-comparison) as the two worked control patterns, and use [Reproducibility Verification Harness](16-reproducibility-verification-harness) to certify your new results.