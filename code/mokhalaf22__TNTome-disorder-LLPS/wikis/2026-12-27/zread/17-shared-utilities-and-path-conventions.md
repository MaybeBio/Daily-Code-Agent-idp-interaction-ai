

This page documents the two utility layers that hold the TNTome-disorder-LLPS archive together: the `common.py` module that every Part 2 script imports for paths and shared scientific logic, and the root-level `check_reproduction.py` that serves as a declarative registry and tolerance-aware comparator for the whole pipeline. It also explains the two distinct path regimes — CWD-relative execution in Part 1 versus location-free resolution in Part 2 — and the `../` neighbor-folder convention that connects them. Mastery of these conventions is the prerequisite for adapting the pipeline to new protein sets.

Sources: [common.py](/02_analyses/scripts/common.py#L1-L2), [SCRIPTS.md](/SCRIPTS.md#L3-L4)

## The Two Utility Layers of the Archive

The archive deliberately avoids a shared package installed via pip; instead it concentrates reuse in exactly two files. **`common.py`** lives inside `02_analyses/scripts/` and is imported by the Part 2 scripts as a plain sibling module, providing path anchors and single definitions of scientific concepts (disorder classes, location classes, the master tables). **`check_reproduction.py`** sits at the archive root and encodes a machine-readable index of every pipeline command — its folder, command line, network requirements, and external inputs — plus the content comparators used to verify stored results. Part 1 scripts import neither; they follow a self-contained, CWD-relative convention instead.

```mermaid
graph TD
    subgraph ROOT["Archive root"]
        CR["check_reproduction.py<br/>SCRIPTS registry + comparators"]
    end
    subgraph P1["01_protein_table — Part 1"]
        S1["11_build_master_table.py<br/>(CWD-relative, argparse)"]
    end
    subgraph P2S["02_analyses/scripts — Part 2"]
        C["common.py<br/>ROOT anchors + shared logic"]
        A["02_build_protein_table.py"]
        B["12_network.py"]
        D["29_build_supplementary_data.py"]
    end
    C -->|"Path(__file__).resolve().parents[2]"| R[("archive root")]
    A -->|"from common import …"| C
    B -->|"from common import …"| C
    D -->|"from common import …"| C
    S1 -->|"os.path.join(proj, …), proj = '.'"| P1DIR[("01_protein_table/")]
    CR -->|"copies, runs, resets"| S1
    CR -->|"copies, runs, resets"| A
    CR -->|"byte/object comparison vs stored files"| STORED[("stored results")]
```

This split means a reader can trace any Part 2 script's data dependencies by reading one import line, while Part 1 scripts remain runnable as isolated units with explicit CLI arguments.

Sources: [common.py](/02_analyses/scripts/common.py#L1-L2), [check_reproduction.py](/check_reproduction.py#L1-L22), [11_build_master_table.py](/01_protein_table/11_build_master_table.py#L16-L20), [SCRIPTS.md](/SCRIPTS.md#L11)

## common.py: Path Anchors Resolved from `__file__`

The foundational idiom of `common.py` is that **all paths derive from the module's own location**, never from the current working directory. Line 8 computes `ROOT = Path(__file__).resolve().parents[2]` — two levels up from `02_analyses/scripts/` — and every other anchor is built from it. This is what makes the SCRIPTS.md guarantee possible: "the scripts find their folders from their own location, so any folder works". The anchors create a closed vocabulary for cross-part references: a Part 2 script reads the master table via `PART1 / 'tables_results' / 'master_integration_table.tsv'` rather than a fragile `../../01_protein_table/...` traversal.

| Anchor | Resolves to | Typical use in Part 2 scripts |
|---|---|---|
| `ROOT` | archive top folder | base for all other anchors |
| `PART1` | `01_protein_table/` | `ridao_manual/MDP_MODE`, `elife99172supp1v1.xlsx`, master table |
| `EXTERNAL` | `external_data/` | FuzDrop January-2026 scores, ELM class definitions |
| `PART2` | `02_analyses/` | `supplementary/` output tree |
| `RES` | `02_analyses/results/` | `S1_protein_table.tsv` and every result TSV |
| `SERVER` | `02_analyses/server_inputs/` | FASTA inputs for server submissions |

```mermaid
flowchart LR
    F["02_analyses/scripts/common.py"] -->|"resolve().parents[2]"| R["ROOT"]
    R --> P1["PART1<br/>01_protein_table/"]
    R --> E["EXTERNAL<br/>external_data/"]
    R --> P2["PART2<br/>02_analyses/"]
    P2 --> RES["RES<br/>results/"]
    P2 --> SRV["SERVER<br/>server_inputs/"]
```

Two side effects matter at import time: `common.py` creates `RES` and `SERVER` with `mkdir(parents=True, exist_ok=True)` the moment any script imports it, so no script needs its own output-directory bootstrap (lines 14–15). It also defines `RAW_NOTE`, the standard message used when an input outside the repository is absent — one sentence pointing to the Zenodo raw-output archive.

Sources: [common.py](/02_analyses/scripts/common.py#L8-L17), [SCRIPTS.md](/SCRIPTS.md#L46), [02_build_protein_table.py](/02_analyses/scripts/02_build_protein_table.py#L35-L48)

## The Fail-Fast `need()` Guard

Every input that is not part of the Git archive — the RIDAO per-residue files, the AFflecto ensembles, separately downloaded datasets — is checked with `need(path, what)` **before any computation begins**. The function raises `SystemExit` with a three-line message: the missing path, a human description of what it contains, and the `RAW_NOTE` telling the reader to unpack the Zenodo raw-output archive over the folder. Crucially, the message ends with "Nothing was written", preserving the invariant that a failed run leaves no partial outputs behind.

> [!TIP]
> The `need()` guard is what makes `check_reproduction.py`'s "skipped" status possible: the harness lists missing inputs per script (lines 199–206) using the same registry, so a partial archive degrades into an explicit, per-script skip report rather than a mid-run crash.

Usage is uniform: `02_build_protein_table.py` opens with `need(PART1 / 'ridao_manual' / 'MDP_MODE', 'Per-residue RIDAO output of the TNTome')` on line 14, before `master()` or any pandas call. This discipline — validate external inputs first, write nothing until all are present — is the archive's most transferable convention.

Sources: [common.py](/02_analyses/scripts/common.py#L17-L23), [02_build_protein_table.py](/02_analyses/scripts/02_build_protein_table.py#L12-L16), [check_reproduction.py](/check_reproduction.py#L199-L206)

## Shared Domain Logic: One Definition per Scientific Concept

Beyond paths, `common.py` centralizes the scientific vocabulary so that all 29 Part 2 scripts classify and load data identically. A disagreement here would silently corrupt cross-table comparisons, so each concept has exactly one implementation.

| Symbol | Signature | Role |
|---|---|---|
| `CLASS_ORDER` / `classify(ppidr)` | `float → str or None` | The manuscript's four disorder classes (<10, 10–30, 30–50, ≥50 % PPIDR); `None` for missing scores |
| `master()` | `→ DataFrame` | Loads `PART1/tables_results/master_integration_table.tsv` (low-memory, tab-separated) |
| `protein_table()` | `→ DataFrame` | Loads `RES/S1_protein_table.tsv`, the Part 2 per-protein table |
| `bh(p)` | `array → array` | Benjamini–Hochberg FDR correction via `scipy.stats.false_discovery_control` |
| `uniprot_primary(txt)` | `str → str` | Exclusive one-label-per-protein location from curated UniProt text, with a fixed priority ladder |
| `clean_location(col)` | `Series → Series` | Strips the `SUBCELLULAR LOCATION:` prefix and `{evidence…}` tags from the UniProt column |

The `uniprot_primary()` ladder deserves attention because it encodes biological curation rules as code: mitochondrion first, then membrane/junction, then ER–Golgi–endo-lysosomal system, then secreted, then cytoskeleton, with the special case that **nucleus plus cytoplasm together become their own "Nucleus and cytoplasm" shuttling class** rather than collapsing into either. The decision is driven by the *first-listed* location in the UniProt sentence, matching how curators order annotations by prominence (lines 64–92).

Scripts combine these freely depending on their scope: `12_network.py` needs only `RES`, `protein_table`, and `bh`; `29_build_supplementary_data.py` needs all four anchors plus both location helpers; `02_build_protein_table.py` is the only consumer of `classify()` among those examined. Part 2 scripts also share a reporting idiom — a local `say()` function that prints and appends to a list, so every script's console output becomes a stored `*_report.txt` in `results/`.

Sources: [common.py](/02_analyses/scripts/common.py#L25-L99), [12_network.py](/02_analyses/scripts/12_network.py#L11-L28), [29_build_supplementary_data.py](/02_analyses/scripts/29_build_supplementary_data.py#L8-L11), [02_build_protein_table.py](/02_analyses/scripts/02_build_protein_table.py#L12-L14)

## Two Path Regimes: CWD-Relative (Part 1) vs Location-Free (Part 2)

The archive's most important structural convention is that **the two parts intentionally use different path regimes**, documented explicitly in SCRIPTS.md. Part 1 commands are run from inside `01_protein_table/` and address files relative to that directory, passing inputs and outputs as explicit CLI arguments (`python3 03_parse_ridao.py ridao_manual/MDP_MODE ridao_summary.tsv`). Part 2 commands are run from inside `02_analyses/` but would work from anywhere, because `common.py` resolves everything from `__file__`. The sub-pipeline in `membrane_control/` uses a `stepN_` prefix instead of numbers to keep its ordering distinct from the parent part's `NN_` scheme.

| Dimension | Part 1 (`01_protein_table/`) | Part 2 (`02_analyses/scripts/`) |
|---|---|---|
| Path resolution | CWD-relative, `os.path.join(proj, …)` with `--project_dir .` | `Path(__file__).resolve().parents[2]` in `common.py` |
| Input/output specification | Explicit CLI arguments per script | Fixed anchors (`PART1`, `RES`, `SERVER`); rarely any path arguments |
| Run-from directory | Must be `01_protein_table/` | `02_analyses/` recommended, any directory works |
| Shared module | None (self-contained scripts) | `common.py` import |
| Sub-pipeline naming | `membrane_control/stepN_*.py` | single flat `NN_*.py` sequence |
| Cross-part reads | rare | via `../` in SCRIPTS.md, via `PART1` in code |

In the SCRIPTS.md tables, a `../` prefix in the "Reads"/"Writes" columns is the shared notation for the neighboring part's files — for example, `scripts/01_u2os_control_fetch.py` reads `../01_protein_table/tables_results/master_integration_table.tsv`. This is a documentation convention layered on top of the code convention: the tables describe commands "relative to the folder the script is run from", which is exactly the regime of the part they belong to.

> [!TIP]
> When porting the pipeline to another protein set, preserve the regime split: making Part 2 scripts location-free via a `common.py`-style anchor module is what allows the verification harness to run them with `cwd=work/'02_analyses'` from an arbitrary temporary copy, without path rewrites.

Sources: [SCRIPTS.md](/SCRIPTS.md#L3-L15), [SCRIPTS.md](/SCRIPTS.md#L44-L50), [11_build_master_table.py](/01_protein_table/11_build_master_table.py#L16-L20), [check_reproduction.py](/check_reproduction.py#L36-L65)

## The SCRIPTS Registry: Declarative Metadata and Shared Comparators

At the root, `check_reproduction.py` holds a 50-entry `SCRIPTS` list that doubles as the archive's executable index. Each entry is a five-tuple `(folder, command line, kind, external inputs, description)` where **kind** is one of `run` (offline), `network` (public server), or `browser` (public server through Chrome) — the same three-way classification SCRIPTS.md renders in its "Needs" column. Two auxiliary registries complete the metadata: `RAW_DIRS` names the large read-only input directories that the harness symlinks instead of copies, and `EXPECTED_NEW` lists files a script legitimately writes that are deliberately not stored (a generated ChimeraX script containing machine-specific paths).

| Registry element | Type | Purpose |
|---|---|---|
| `SCRIPTS` | list of 5-tuples | ordered index of every command: folder, CLI, kind, non-archive inputs, description |
| `RAW_DIRS` | list of paths | symlinked read-only inputs from the Zenodo raw-output archive |
| `EXPECTED_NEW` | set of paths | written-but-not-stored files excluded from comparison |
| `NUM` + `same_numbers()` | regex + function | numeric equality at 9 significant digits, relative tolerance `1e-9` |
| `compare()` | dispatcher | extension-aware file comparison (see table below) |

The comparator layer is a shared utility in its own right, encoding the archive's tolerance philosophy: what counts as "the same result" depends on the file type. `same_numbers()` first masks every numeric literal with a placeholder and then checks each pair numerically, so a report that prints `0.1234567891` instead of `0.1234567890` still matches.

| Extension | Comparison method | Tolerance rationale |
|---|---|---|
| `.xlsx` | openpyxl cell-by-cell values | container/zip metadata may differ, cells may not |
| `.png` | pixel-wise RGBA array equality | rendering must be deterministic |
| `.pdf` | per-object comparison, date fields and embedded font programs stripped | font library bytes vary by environment, figure content does not |
| text/TSV | numeric masking + 9-digit tolerance, then sorted-lines fallback | floating-point noise and row ordering are not scientific differences |

The execution loop then treats the registry as data: it copies `01_protein_table/`, `02_analyses/`, and `external_data/` into a temporary directory, symlinks the `RAW_DIRS`, runs each offline script with `cwd=work/folder`, snapshots which files changed (mtime + size walk), compares each against the stored copy, and resets changed files before the next script. Environment normalization is part of the convention — `MPLBACKEND='Agg'` and `PYTHONDONTWRITEBYTECODE=1` force headless, cache-free execution. The loop is driven entirely by the registry, which is why `--list` can print a complete, annotated catalog of the pipeline without running anything. A full walkthrough of the verification semantics belongs to the dedicated harness page.

Sources: [check_reproduction.py](/check_reproduction.py#L26-L35), [check_reproduction.py](/check_reproduction.py#L104-L117), [check_reproduction.py](/check_reproduction.py#L120-L151), [check_reproduction.py](/check_reproduction.py#L165-L191), [check_reproduction.py](/check_reproduction.py#L194-L245), [SCRIPTS.md](/SCRIPTS.md#L8-L11)

## Applying the Conventions to New Work

The conventions compose into a simple contract for extending the archive. To add a Part 2 script: import from `common`, anchor every path on `PART1`/`RES`/`EXTERNAL`/`SERVER`, open with a `need()` guard for non-archive inputs, write results only into `RES` or the output tree of your choice, and emit a `*_report.txt` through the print-and-append idiom. Then register the command in `SCRIPTS` with the correct `kind` — offline work stays in the automated verification set, server work is marked `network` or `browser` and documented in SCRIPTS.md's server-test table instead. For background on why the parts are separated this way, continue with [Two-Part Numbered Pipeline Architecture](5-two-part-numbered-pipeline-architecture) and [Network and Offline Script Separation](19-network-and-offline-script-separation); to see the harness semantics in depth, read [Reproducibility Verification Harness](16-reproducibility-verification-harness); and to apply the whole pattern to a different protein set, follow [Adapting Pipeline to Other Protein Sets](20-adapting-pipeline-to-other-protein-sets).
