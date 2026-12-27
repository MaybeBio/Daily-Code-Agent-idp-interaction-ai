

The TNTome-disorder-LLPS archive contains 57 registered script invocations, of which 18 must talk to a public server (17 over HTTP, 1 through a real Chrome browser) and 39 run entirely offline. This page documents the architecture that keeps those two worlds apart: a single declared classification shared by three artifacts (`SCRIPTS.md`, `README.md`, `check_reproduction.py`), a fetch-once/compute-offline dataflow in which server output is always persisted before it is consumed, and a verification harness that refuses to execute anything network-bound. The result is that every computable claim in the paper can be re-verified without a single network packet, while server-dependent steps are isolated, logged, and tested separately.

Sources: [check_reproduction.py](check_reproduction.py#L34-L102), [SCRIPTS.md](SCRIPTS.md#L8-L11)

## The Three-Kind Taxonomy: run, network, browser

The classification is not a convention — it is a typed field in a central registry. Every entry in the `SCRIPTS` list of `check_reproduction.py` carries a `kind` value with exactly three legal states, defined at the registry header: `run` (executes with only archive files present), `network` (contacts a public server over HTTP), and `browser` (contacts a public server through Google Chrome — used solely for the FuzDrop submission, whose target site sits behind reCAPTCHA). The same triad surfaces in human-readable form in `SCRIPTS.md`'s "Needs" column and in `README.md`'s marker taxonomy, where the `(server)` and `(raw)` markers describe a related but distinct axis: steps whose *inputs* came from a server by hand or whose *outputs* were shipped as the raw-output Zenodo archive. Note that a `(raw)` script is still offline — it reads stored server output from disk; the marker flags an external dependency, not a network call.

| Kind | Count | Meaning | Runs in `check_reproduction.py`? | Example |
|---|---|---|---|---|
| `run` | 39 | Pure local computation; no server contact | Yes — the only kind executed | `11_build_master_table.py` |
| `network` | 17 | `requests`-based calls to UniProt, D2P2, ELM, STRING, AlphaFold, IUPred2A | Never — counted as "not run" | `11_string_api.py` |
| `browser` | 1 | Drives Chrome against a reCAPTCHA-protected site | Never — counted as "not run" | `08_run_fuzdrop.py` |
| `run` + raw input | 7 (subset of `run`) | Offline, but requires the raw-output archive (RIDAO jobs, AFflecto ensembles, IUPred caches) | Yes, if archive is unpacked; otherwise `skipped` | `03_parse_ridao.py` |

The 39/7 split matters operationally: with the raw-output archive unpacked, all 39 offline runs are verifiable (~4 minutes); without it, 32 runs remain verifiable and the 7 raw-dependent ones are reported as `skipped` with the missing path named — never silently ignored.

Sources: [check_reproduction.py](check_reproduction.py#L34-L47), [check_reproduction.py](check_reproduction.py#L36-L102), [README.md](README.md#L89-L94), [SCRIPTS.md](SCRIPTS.md#L8-L9), [README.md](README.md#L50-L62)

## One Registry, Three Projections

A deliberate design property is that the classification lives in exactly one machine-readable place and is *projected* into the documentation, rather than duplicated. `check_reproduction.py`'s `SCRIPTS` tuples are the source of truth; `--list` renders them (mapping `run` → "runs offline", `network` → "contacts a public server", `browser` → "…through Google Chrome") so a developer can audit the boundary without reading code:

```mermaid
flowchart LR
    REG["check_reproduction.py<br/>SCRIPTS registry<br/>(folder, cmd, kind, needs, what)"]
    LIST["python3 check_reproduction.py --list<br/>→ per-script requirement report"]
    FILTER["python3 check_reproduction.py network<br/>→ subset selection by keyword"]
    RUNS["Execution gate:<br/>if kind != 'run': skip"]
    DOC["SCRIPTS.md 'Needs' column<br/>(network / nothing more / raw-output archive / Chrome)"]
    MARK["README.md markers<br/>(network) / (server) / (raw)"]
    REG --> LIST
    REG --> RUNS
    REG --> DOC
    REG --> MARK
```

The keyword filter is intentionally simple — it matches substrings of the command line — so `python3 check_reproduction.py network` limits the audit to matching scripts. The exit status encodes the contract: `0` only when nothing came out `DIFFERENT` or `FAILED`, making the harness usable in CI.

Sources: [check_reproduction.py](check_reproduction.py#L177-L188), [check_reproduction.py](check_reproduction.py#L194-L198), [check_reproduction.py](check_reproduction.py#L245), [README.md](README.md#L64-L65)

## The Fetch-Once, Compute-Offline Dataflow

The core dataflow rule: **a network script's only job is to produce files; every file it produces becomes the offline tier's input.** Server responses are never consumed in-memory by downstream analysis — they land in named artifacts that are stored in the repository itself. The archive's own files therefore form a hard boundary between the two tiers:

```mermaid
flowchart TB
    subgraph NET["Network tier — talks to a server, writes once"]
        U["02_fetch_sequences.py<br/>UniProt async job: submit → poll → download"]
        D["06_run_d2p2.py<br/>D2P2 with retry/backoff"]
        S["11_string_api.py<br/>STRING pinned to v12.0"]
        F["19_fetch_control_locations.py"]
    end
    subgraph BOUNDARY["Boundary artifacts — stored in the archive"]
        B1["sequences/tnt_proteins.fasta"]
        B2["d2p2_output/d2p2_summary.tsv"]
        B3["results/string_edges_full_tntome_v12_0.tsv"]
        B4["external_data/uniprot_location_u2os_control_2026-12/"]
    end
    subgraph OFF["Offline tier — reads files only"]
        O1["02_build_protein_table.py → S1_protein_table.tsv"]
        O2["20_location_role_table.py"]
        O3["12_network.py, 25_network_figure.py"]
    end
    U --> B1 --> O1
    D --> B2 --> O1
    S --> B3 --> O3
    F --> B4 --> O2
    RAW["Raw-output archive (Zenodo 2):<br/>ridao_manual/, AFflecto/, iupred caches"] -.->|"symlinked, read-only"| O1
```

Two boundary mechanisms deserve attention. First, **date-stamped download folders**: fetch scripts write into `external_data/<source>_<date>/` (e.g., `uniprot_keywords_tntome_and_control_2026-12/`), and the consuming offline scripts read those exact paths — so the provenance date is encoded in the directory name rather than lost in a log. Second, **raw outputs are linked, not copied**: `RAW_DIRS` in the harness lists six large read-only input trees (1,178 RIDAO residue files, 1,304 AFflecto ensemble files, IUPred caches), which `make_copy()` symlinks into the temporary working copy instead of duplicating them.

Sources: [SCRIPTS.md](SCRIPTS.md#L48-L82), [SCRIPTS.md](SCRIPTS.md#L71-L72), [check_reproduction.py](check_reproduction.py#L27-L32), [check_reproduction.py](check_reproduction.py#L165-L174)

> [!TIP]
> The offline scripts never guess a download's location — `20_location_role_table.py` reads `../external_data/uniprot_location_u2os_control_2026-12/…` by exact path, which is why the harness can classify its inputs as "a separate download, see DATA_SOURCES.md" when missing. When adapting this pattern, keep fetch output paths inside the registry's `needs` field so missing data degrades to an explicit `skipped` verdict.

## Defensive Patterns in the Network Tier

Because public servers drift, the network scripts share a common defensive vocabulary, applied in proportion to how fragile each server proved to be during the December 2026 verification test. The D2P2 and ELM servers failed intermittently, so those scripts gained a **pre-flight health check**: `check_server()` fires one probe request against the server root and raises `SystemExit` with an actionable message ("Nothing was written. Try again later.") *before* the per-protein loop begins — converting a slow, partial failure into a fast, clean one.

| Pattern | Implementation | Rationale |
|---|---|---|
| Pre-flight health gate | `check_server()` probes `elm.eu.org` with a 30 s timeout before the loop | Stop at once instead of timing out per protein |
| Retry with reduced batch / backoff | `D2P2Analyzer.fetch_d2p2_batch()` — up to 3 attempts, 120 s timeout, `ConnectionResetError` and JSON-decode failures logged | D2P2 answered only part of the time during testing |
| Atomic failure semantics | `02_fetch_sequences.py` exits before any write if zero sequences return; docstring: "If the download fails, nothing is written" | No half-written boundary artifacts |
| Rate-limit respect | ELM script handles HTTP 429 and self-describes as "Running slowly to respect server limits" | Public service etiquette; avoids bans |
| Version pinning | `11_string_api.py` queries fixed STRING v12.0; `10_run_string_analysis.py` hits the live address | Fixed version reproduces byte-for-byte; live version serves a later release |
| Browser fallback | `08_run_fuzdrop.py` drives Chrome via Selenium against reCAPTCHA-protected FuzDrop | No API exists; requires real browser session |

The version-pinning contrast is the starkest evidence for why the separation exists: during the verification test, the live STRING address returned 2,713 interactions where the stored v12.0 network has 2,200, while the pinned-API script reproduced all 6 of its files identically. Similarly, UniProt had mutated one protein (P24928) and renamed annotations in 35 rows since the original fetch. The stored boundary artifacts — not a fresh download — are what the reported numbers rest on, and every re-fetch is framed as a *verification exercise against* them.

Sources: [12_run_elm_analysis.py](01_protein_table/12_run_elm_analysis.py#L14-L19), [06_run_d2p2.py](01_protein_table/06_run_d2p2.py#L3-L9), [06_run_d2p2.py](01_protein_table/06_run_d2p2.py#L49-L70), [02_fetch_sequences.py](01_protein_table/02_fetch_sequences.py#L6), [02_fetch_sequences.py](01_protein_table/02_fetch_sequences.py#L63-L67), [12_run_elm_analysis.py](01_protein_table/12_run_elm_analysis.py#L42-L60), [SCRIPTS.md](SCRIPTS.md#L28), [SCRIPTS.md](SCRIPTS.md#L62), [SCRIPTS.md](SCRIPTS.md#L84-L107)

> [!TIP]
> The browser script is deliberately excluded from automated verification — SCRIPTS.md states the FuzDrop Chrome automation "was left out of the automated test" because reCAPTCHA cannot be scripted reliably. When a site has no API and bot defenses, the honest engineering choice is to quarantine it in the `browser` kind and document the manual step, rather than pretend it is reproducible.

## How the Harness Enforces the Boundary

The execution gate is four lines of logic with strict semantics. The harness builds a fresh temporary copy of the archive (only `01_protein_table/`, `02_analyses/`, `external_data/`; `__pycache__` excluded; the six `RAW_DIRS` symlinked in), then iterates the registry. Anything with `kind != 'run'` is skipped immediately and tallied as `not run` — the network tier is never given the chance to touch the network. For each offline run it snapshots the working tree, executes the script via `subprocess` with a hermetic environment (`MPLBACKEND=Agg`, bytecode writing disabled), diffs the snapshot, compares every changed file against the stored counterpart, and **resets the copy before the next script** so runs cannot contaminate each other:

```mermaid
flowchart LR
    A["make_copy()<br/>temp copy + RAW symlinks"] --> B{"kind == 'run'?"}
    B -->|"network / browser"| X["count 'not run'<br/>never executed"]
    B -->|run| C{"inputs present?"}
    C -->|missing| Y["skipped:<br/>names raw archive or DATA_SOURCES.md"]
    C -->|yes| D["subprocess run<br/>snapshot before / after"]
    D --> E["compare() per file:<br/>identical / same content / DIFFERENT"]
    E --> F["reset working copy<br/>for the next script"]
    F --> G["exit 0 only if<br/>nothing DIFFERENT / FAILED"]
```

The comparison layer is itself tolerant of legitimate non-determinism without tolerating content drift: byte equality → `identical`; workbook cell equality, pixel-equal PNGs, PDFs minus creation dates and font binaries, or numbers agreeing to 9 significant digits → `same content`; anything else → `DIFFERENT` with the offending files listed. This graded verdict is what lets 39 runs — including figure rendering and workbook generation — be meaningfully re-verified offline at all.

Sources: [check_reproduction.py](check_reproduction.py#L165-L174), [check_reproduction.py](check_reproduction.py#L194-L206), [check_reproduction.py](check_reproduction.py#L207-L237), [check_reproduction.py](check_reproduction.py#L108-L151), [README.md](README.md#L53-L62)

## Offline Script Anatomy: What "runs offline" Guarantees

The offline tier's contract is visible in its smallest member. `09_extract_drivers.py` imports only `pandas`, `argparse`, `pathlib`, and `sys` — no `requests`, no browser driver, no server URL anywhere in the file. It reads a boundary artifact (`fuzdrop_drivers.csv` produced by the browser-tier script), validates required columns, filters, writes `driver_ids.txt`, and even prints the *next offline command* to run. This is the tier-wide pattern: pure file-to-file transformation, explicit failure when an input is missing, and no hidden environmental dependence — which is precisely the property that makes the 39-run verification possible in a sandboxed temporary copy.

Sources: [09_extract_drivers.py](01_protein_table/09_extract_drivers.py#L8-L17), [09_extract_drivers.py](01_protein_table/09_extract_drivers.py#L44-L51), [SCRIPTS.md](SCRIPTS.md#L26-L28)

## Verification of the Network Tier Itself

The separation does not mean the network scripts are unverified — they get their own protocol. `SCRIPTS.md` closes with a recorded test (17 December 2026, repeated 18 December with final filenames) in which each server-contacting script was run in a scratch copy and its download compared against the stored artifact. The results justify the tiering: AlphaFold (30/30 models identical), fixed-version STRING (6/6 files identical), UniProt fetches (identical except documented upstream edits), live STRING (diverges by design), D2P2 and ELM (server availability flapping — hence the health gates). This table is the practical answer to "can I trust a re-download?" — consult it before treating a fresh fetch as ground truth.

| Script | Server | Test outcome |
|---|---|---|
| `16/17_fetch_alphafold*.py` | AlphaFold DB | All 30 files identical |
| `11_string_api.py` | STRING v12.0 (pinned) | All 6 files identical |
| `10_run_string_analysis.py` | STRING live | 2,713 vs stored 2,200 interactions (later version served) |
| `02_fetch_sequences.py` | UniProt | 1,176/1,177 sequences identical; 1 changed upstream |
| `06/07 D2P2 scripts` | D2P2 | Flaky availability; values identical when answered |
| `08_run_fuzdrop.py` | FuzDrop via Chrome | Excluded — reCAPTCHA |

Sources: [SCRIPTS.md](SCRIPTS.md#L84-L115)

## Where to Go Next

This page sits between the provenance story and the adaptation guide. For how the verification verdicts (`identical` / `same content` / `DIFFERENT`) are produced in depth, continue to [Reproducibility Verification Harness](16-reproducibility-verification-harness). For the shared module that resolves the fixed folder names the offline tier relies on, see [Shared Utilities and Path Conventions](17-shared-utilities-and-path-conventions). For the single `browser`-kind outlier in detail, see [FuzDrop Selenium Browser Automation](8-fuzdrop-selenium-browser-automation), and for the pinned-versus-live STRING strategy, [STRING Network Analysis and Enrichment](13-string-network-analysis-and-enrichment). To learn how to preserve this network/offline discipline while swapping in your own protein set, read [Adapting Pipeline to Other Protein Sets](20-adapting-pipeline-to-other-protein-sets).