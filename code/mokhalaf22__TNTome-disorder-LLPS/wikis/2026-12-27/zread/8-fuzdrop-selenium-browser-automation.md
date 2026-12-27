

This page explains how the TNTome study obtains liquid–liquid phase separation (LLPS) predictions from the FuzDrop web service despite the service offering no public batch API. The mechanism is a Selenium-driven Google Chrome session, implemented in `01_protein_table/08_run_fuzdrop.py`, that submits one sequence at a time, scrapes the resulting pLLPS score, and logs every outcome to disk. A companion script, `01_protein_table/09_extract_drivers.py`, distills the raw scores into a driver accession list. Together they form the step 08 → 09 segment of the Part 1 pipeline, positioned between the disorder-filtered FASTA input and the STRING network analysis.

Sources: [08_run_fuzdrop.py](/01_protein_table/08_run_fuzdrop.py#L1-L7), [SCRIPTS.md](/SCRIPTS.md#L14-L36)

## Why Browser Automation: The No-API Constraint

FuzDrop (`https://fuzdrop.bio.unipd.it/predictor`) is a form-based web predictor protected by reCAPTCHA, with no documented programmatic interface. The study's own verification harness acknowledges this explicitly: when the reproducibility tests of 17 December 2026 were run, `08_run_fuzdrop.py` was excluded because "the script drives Chrome on a site that uses reCAPTCHA," and the stored scores are the authoritative outputs the reported numbers rest on. `DATA_SOURCES.md` classifies FuzDrop among the "predictions computed for this study on public servers," naming `08_run_fuzdrop.py` as the mechanism and enumerating the result tables it produced across the whole study. This makes the script one of the few pipeline components whose outputs cannot be regenerated on demand — a deliberate, documented trade-off rather than an oversight.

Sources: [SCRIPTS.md](/SCRIPTS.md#L94-L115), [DATA_SOURCES.md](/DATA_SOURCES.md#L36-L47)

## Automation Architecture

The script is organized as a single stateful class, `FuzDropLLPS`, whose constructor wires together every environmental concern before any submission begins. It resolves and installs a matching ChromeDriver via `webdriver_manager.chrome.ChromeDriverManager`, launches a **real, visible Chrome window** (the `--headless` option is present but commented out), pins the window to 1280×1024, and initializes both output CSVs with their headers only if they do not already exist — making the script resumable across interrupted runs. Two counters (`success_count`, `fail_count`) and a file-only logger writing to `fuzdrop_debug.log` complete the setup. The per-protein work is split into three focused methods: `process_protein()` (navigate, inject, poll), `extract_pllps()` (score harvesting), and the append-only persistence pair `save_data()`/`save_error()`.

The downstream data flow looks like this:

```mermaid
graph LR
    A["top_disordered.fasta<br/>from 04_filter_fasta_by_disorder.py"] --> B["FuzDropLLPS<br/>08_run_fuzdrop.py"]
    B --> C["Chrome via<br/>webdriver-manager"]
    C --> D["fuzdrop.bio.unipd.it/predictor"]
    D --> E["extract_pllps()<br/>regex on body text"]
    E --> F["fuzdrop_drivers.csv"]
    B --> G["fuzdrop_errors.csv"]
    B -.-> L["fuzdrop_debug.log"]
    F --> H["09_extract_drivers.py"]
    H --> I["driver_ids.txt"]
    I --> J["10_run_string_analysis.py"]
```

> [!TIP]
> The `--headless` flag is deliberately commented out. A visible browser lets the operator answer reCAPTCHA challenges mid-run — the same interactivity that excludes this script from `check_reproduction.py`. Running it truly unattended requires either a solved-challenge session or accepting the timeout rate on challenged submissions.

Sources: [08_run_fuzdrop.py](/01_protein_table/08_run_fuzdrop.py#L28-L52), [requirements.txt](/requirements.txt#L10-L14)

## The Per-Protein Submission Loop

Each FASTA record is treated as an independent transaction against a freshly loaded page. The record ID is normalized first: for UniProt-style headers the second pipe-delimited field becomes the accession (`record.id.split("|")[1]`), otherwise the raw header ID is used. The input is then injected in FASTA form — a `>UID` line followed by the sequence — into the page's `<textarea>`, after a wait of up to 20 seconds for the element to appear. Submission targets a deliberately loose XPath (`//button[@type='submit' or contains(., 'Submit')]`), is scrolled into view via injected JavaScript, and clicked after a 0.5-second settle delay.

Retrieval is a **polling loop of up to 60 one-second iterations**: every cycle the script reads the entire `<body>` text and applies the regex `pLLPS\s*[:=]?\s*(\d+\.\d+)`. A match immediately yields the score and the classification `is_LLPS_driver = score >= 0.60` — FuzDrop's canonical droplet-promoting threshold. Between proteins the script enforces a 2-second politeness delay, and a global ETA timer (`avg_time × remaining_items`) renders a single-carriage-return progress line showing completed count, success/fail tallies, remaining time, and the last accession processed.

```mermaid
flowchart TD
    S["Parse FASTA with Bio.SeqIO"] --> N["Next record<br/>UID = second field of header"]
    N --> G["driver.get target_url<br/>fresh page per protein"]
    G --> W["Wait up to 20 s for textarea<br/>inject FASTA payload"]
    W --> SUB["XPath submit button<br/>scrollIntoView + click"]
    SUB --> P["Poll up to 60 iterations"]
    P --> Q{"pLLPS match in body?"}
    Q -- "yes" --> OK["score >= 0.60 is driver<br/>append Success row"]
    Q -- "no" --> E1{"Internal Server Error?"}
    E1 -- "yes" --> ERR["record Server Error"]
    E1 -- "no" --> E2{"reCAPTCHA shown?"}
    E2 -- "yes" --> R2["sleep 2 s, keep polling"]
    E2 -- "no" --> R1["sleep 1 s, keep polling"]
    R1 --> P
    R2 --> P
    P -- "exhausted" --> TO["record Timeout"]
    OK --> ETA["ETA line + 2 s delay"]
    ERR --> ETA
    TO --> ETA
    ETA --> N
```

> [!TIP]
> Score harvesting by whole-body regex — rather than binding to a specific result element — makes extraction resilient to FuzDrop's markup changes. The trade-off is that the regex matches the *first* occurrence of the pattern anywhere in the page text, so it depends on the score being the only `pLLPS: <float>` string rendered per result page.

Sources: [08_run_fuzdrop.py](/01_protein_table/08_run_fuzdrop.py#L54-L93), [08_run_fuzdrop.py](/01_protein_table/08_run_fuzdrop.py#L109-L145)

## Resilience and Failure Taxonomy

The loop distinguishes five terminal conditions, each with its own detection mechanism and audit trail. Successes append one row to the main CSV; every failure additionally appends a diagnostic row to the error CSV, so the two files jointly reconstruct the complete disposition of the input set. In the stored archive, `fuzdrop_drivers.csv` holds 256 scored proteins while `fuzdrop_errors.csv` records 5 failures — and the visible failure entries are all `Timeout` cases on short sequences (44, 44, 111, and 195 residues), suggesting results for compact sequences can fail to render within the polling window rather than being rejected outright.

| Condition | Detection mechanism | In-loop response | Recorded outcome |
|---|---|---|---|
| Score rendered | Regex `pLLPS\s*[:=]?\s*(\d+\.\d+)` on `<body>` text | Return immediately | `Success` + score row |
| Server-side failure | Substring `Internal Server Error` | Abort this protein | `Server Error` + error row |
| reCAPTCHA challenge | `Recaptcha` and `verify` in body text | Sleep 2 s, resume polling | Eventually `Success` or `Timeout` |
| No score within 60 polls | Loop exhaustion | Abort | `Timeout` + error row |
| Any DOM/Selenium exception | Bare `except` in `process_protein` | Log detail to `fuzdrop_debug.log` | `Error: <first 30 chars>` |

Sources: [08_run_fuzdrop.py](/01_protein_table/08_run_fuzdrop.py#L82-L97), [fuzdrop_drivers.csv](/01_protein_table/fuzdrop_drivers.csv#L1-L8), [fuzdrop_errors.csv](/01_protein_table/fuzdrop_errors.csv#L1-L6)

## Data Contracts: Output Schemas

The automation writes two append-mode CSVs whose schemas are fixed at construction time. The main file carries the prediction itself, with the driver verdict precomputed at capture time so downstream scripts never need to re-apply the threshold. The stored archive shows scores at 4-decimal precision, including a perfect 1.0 for P35527 (KRT5) and a borderline 0.6066 for P83731, with the `is_LLPS_driver` boolean flipping at exactly 0.60.

| File | Columns | Semantics |
|---|---|---|
| `fuzdrop_drivers.csv` | `UniProt_ID, pLLPS_Score, is_LLPS_driver, Status` | One row per submission; boolean derived from `pLLPS ≥ 0.60`; `Status` confirms `Success` |
| `fuzdrop_errors.csv` | `UniProt_ID, Error_Reason, Sequence_Length` | One row per failure; length aids diagnosis (e.g., timeout-vs-length correlation) |

Sources: [08_run_fuzdrop.py](/01_protein_table/08_run_fuzdrop.py#L41-L52), [fuzdrop_drivers.csv](/01_protein_table/fuzdrop_drivers.csv#L1-L8)

## CLI Surface and Invocation

The script's interface is minimal by design: a positional FASTA plus two output paths and a safety cap. The `--max` flag exists specifically for smoke-testing the automation on a handful of sequences before committing to a full overnight run.

| Argument | Default | Purpose |
|---|---|---|
| `fasta_file` (positional) | — | FASTA whose records are submitted one at a time |
| `--out` | `fuzdrop_drivers.csv` | Per-protein score CSV |
| `--err` | `fuzdrop_errors.csv` | Failure log CSV |
| `--max` | unlimited | Cap submissions (smoke tests) |

The canonical production invocation, per `SCRIPTS.md`, is `python3 08_run_fuzdrop.py top_disordered.fasta`, run from inside `01_protein_table/` with network access and Google Chrome available.

Sources: [08_run_fuzdrop.py](/01_protein_table/08_run_fuzdrop.py#L156-L172), [SCRIPTS.md](/SCRIPTS.md#L14-L36)

## Downstream: Extracting the Driver Set

`09_extract_drivers.py` is a deliberately trivial, fully offline filter — the exact opposite of its upstream sibling. It reads `fuzdrop_drivers.csv` with pandas, validates the required columns, and selects rows where `is_LLPS_driver` equals `'true'` after `.astype(str).str.strip().str.lower()` normalization — a defensive idiom that tolerates both native `True` and the string `"True"` pandas may emit on round-trips. The surviving accessions are deduplicated, sorted, and written one per line to `driver_ids.txt`, which `10_run_string_analysis.py` consumes directly (the script even prints that next command on success). If no protein clears 0.60, it exits cleanly with a diagnostic message rather than writing an empty list.

Sources: [09_extract_drivers.py](/01_protein_table/09_extract_drivers.py#L1-L6), [09_extract_drivers.py](/01_protein_table/09_extract_drivers.py#L26-L50)

## Environment Isolation and Reproducibility Status

The Selenium stack is quarantined from the rest of the pipeline. `requirements.txt` documents that `selenium==4.40.0` and `webdriver-manager==4.0.2` were installed in a *separate conda environment* (Python 3.11.14) because only `08_run_fuzdrop.py` needs them, while the analyses, figures, and Supplementary Data 1 were produced under Python 3.12.12. This isolation means reproducing the FuzDrop scores requires provisioning a dedicated environment, a Chrome installation, and patience — and it is why the reproducibility harness's server-test table lists this script as "not part of this test," pointing readers to the stored outputs as the source of truth.

| Concern | Main pipeline environment | FuzDrop automation environment |
|---|---|---|
| Python version | 3.12.12 | 3.11.14 (separate conda env) |
| Distinctive packages | pandas, Biopython, scipy, matplotlib | `selenium==4.40.0`, `webdriver-manager==4.0.2` |
| External requirement | None | Google Chrome (user-visible) |
| Reproducibility harness | Verified by `check_reproduction.py` | Excluded — reCAPTCHA-protected site; stored outputs authoritative |

Sources: [requirements.txt](/requirements.txt#L1-L14), [SCRIPTS.md](/SCRIPTS.md#L94-L115)

## Provenance and Reuse Across the Study

Two provenance artifacts matter for interpreting the stored FuzDrop data. First, `external_data/fuzdrop_first188_2026-01/fuzdrop_pllps_results.csv` preserves an earlier January 2026 run under a **leaner schema** — `UniProt_ID, pLLPS_Score, Status` with no `is_LLPS_driver` column — evidencing that the automation predates the schema enrichment of the final `fuzdrop_drivers.csv`. Second, the same Chrome-driven scoring was reused beyond Part 1: `DATA_SOURCES.md` attributes three further result tables (`fuzdrop_remaining.csv`, `fuzdrop_u2os_control.csv`, `fuzdrop_glycine_check.csv`) to this mechanism, fed by FASTA inputs staged in `02_analyses/server_inputs/` (`fuzdrop_remaining.fasta`, `fuzdrop_u2os_control_sample.fasta`, `fuzdrop_glycine_check.fasta`). Those control applications — the stratified U2OS control and the appended-glycine sensitivity test — are analyzed on the [Sensitivity and Robustness Checks](12-sensitivity-and-robustness-checks) page, while the merged view of all scores lands in the master table described on [Master Integration Table Construction](9-master-integration-table-construction).

Sources: [fuzdrop_pllps_results.csv](/external_data/fuzdrop_first188_2026-01/fuzdrop_pllps_results.csv#L1-L5), [DATA_SOURCES.md](/DATA_SOURCES.md#L36-L47), [SCRIPTS.md](/SCRIPTS.md#L14-L36)

## Where to Go Next

The automation sits at the hinge between disorder classification and network biology. Upstream, see how its input FASTA is produced on [Disorder Scoring and CH-CDF Classification](6-disorder-scoring-and-ch-cdf-classification); downstream, follow `driver_ids.txt` into the interaction analysis on [STRING Network Analysis and Enrichment](13-string-network-analysis-and-enrichment). For how the scores from this script and its control-run reuse are statistically compared, continue to [Sensitivity and Robustness Checks](12-sensitivity-and-robustness-checks).
