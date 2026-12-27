

The Reproducibility Verification Harness is a single-file execution engine — `check_reproduction.py` at the repository root — that reruns every pipeline script that needs no network access inside a disposable copy of the archive and verifies each written file against the stored result. It is the mechanism behind the guarantee stated in the README: that the tables and figures shipped in this repository are what the code actually produces, not artifacts of a lost environment. The harness covers **57 registered script invocations** — 39 offline runs, 17 network-bound scripts, and 1 browser-automation script — and completes the 39 offline runs in roughly four minutes. Nothing in the repository is modified during a check; the working copy lives in a temporary directory and is destroyed afterward unless `--keep` is passed.

Sources: [check_reproduction.py](check_reproduction.py#L1-L22), [README.md](README.md#L47-L55)

## Design Rationale: Equivalence Classes Over Byte Identity

The harness rejects naive checksum comparison as its foundation, and the docstring makes the reason explicit: a rerun can produce output that is *different in bytes but identical in meaning*. A PDF embeds a creation date and font programs whose bytes depend on the local font library version; an `.xlsx` file is a zip container whose compression layout varies while the cells stay identical; floating-point text can differ in the twelfth significant digit without any scientific consequence. The harness therefore defines a tiered verdict system — `identical`, `same content`, `DIFFERENT`, `FAILED`, `skipped` — where `same content` certifies that files "differ only in packaging" rather than in substance. This converts an impossible requirement (bitwise determinism across machines) into a checkable one (semantic determinism with explicitly enumerated, content-preserving degrees of freedom).

Sources: [check_reproduction.py](check_reproduction.py#L12-L21), [README.md](README.md#L56-L62)

## Harness Architecture

The following diagram shows the complete lifecycle of a verification pass. Prerequisite for reading it: the harness treats each registry entry as an atomic unit of *snapshot → execute → diff → compare → reset*, so the loop body is the unit of analysis.

```mermaid
flowchart TD
    A["python3 check_reproduction.py"] --> B{"--list flag?"}
    B -- yes --> C["Print registry with requirements, exit 0"]
    B -- no --> D["make_copy: temp dir tntome_check_*"]
    D --> E["copytree 01_protein_table, 02_analyses, external_data<br/>symlink RAW_DIRS instead of copying"]
    E --> F["Set env: MPLBACKEND=Agg, PYTHONDONTWRITEBYTECODE=1"]
    F --> G["Iterate SCRIPTS in declared run order"]
    G --> H{"kind == run?"}
    H -- "network / browser" --> I["count as not run"]
    H -- run --> J{"All needs inputs exist at ROOT?"}
    J -- no --> K["Verdict: skipped, name missing input"]
    J -- yes --> L["snapshot before: size + mtime_ns per file"]
    L --> M["subprocess.run script inside working copy"]
    M --> N["snapshot after, diff = files written"]
    N --> O{"returncode == 0?"}
    O -- no --> P["Verdict: FAILED, attach stderr tail"]
    O -- yes --> Q["compare each written file vs stored"]
    Q --> R["identical / same content / DIFFERENT"]
    R --> S["Reset changed files from stored bytes"]
    P --> S
    I --> G
    K --> G
    S --> G
    G --> T["Summary counts, exit 1 if any DIFFERENT or FAILED"]
```

Three constants anchor this flow: `ROOT` (the repository, never written to), `P1`/`P2` (the two pipeline folders, proving the harness spans both parts of the pipeline), and `RAW` (a label identifying the raw-output archive — the second Zenodo archive, unpacked *over* this folder, whose directories are treated as read-only external inputs rather than harness-managed state).

Sources: [check_reproduction.py](check_reproduction.py#L26-L32), [check_reproduction.py](check_reproduction.py#L177-L193)

## The Script Registry: A Declarative Execution Contract

The entire verification surface is declared in one Python list, `SCRIPTS`, where each entry is a five-element tuple: `(folder to run in, command line, kind, inputs not in this archive, description)`. This is a deliberate architectural choice — the harness does not discover scripts, parse `SCRIPTS.md`, or infer dependencies. The registry *is* the contract, and it encodes three orthogonal facts per entry:

| Tuple field | Role | Example |
|---|---|---|
| Folder | Working directory for `subprocess.run` | `P1` (`01_protein_table`) or `P2` (`02_analyses`) |
| Command line | Exact invocation, including subcommand-style arguments | `'scripts/07_fuzdrop_control.py analyse'` |
| Kind | Execution class: `run`, `network`, `browser` | `'browser'` for the Chrome-driven FuzDrop submission |
| Needs | External inputs that trigger a `skipped` verdict when absent | `'01_protein_table/ridao_manual/MDP_MODE'` |
| Description | One-line statement of the script's scientific product | `'Master table: one row per protein with every result of this part'` |

The `kind` field is the network/offline separation made executable: `run` entries are executed, `network` and `browser` entries are counted as `not run` and never invoked — the harness will not silently touch public servers, including the FuzDrop submission that drives a web browser. Multi-invocation scripts appear as separate entries (`07_fuzdrop_control.py make` and `analyse`; `12_network.py` and `12_network.py current`; `24_render_alphafold_figures.py prepare` and `compose`), so each mode is verified independently. One whitelist, `EXPECTED_NEW`, exempts a single file — `render_panels.py`, which embeds machine-specific paths — from comparison entirely, showing the boundary of what the harness considers verifiable output.

Sources: [check_reproduction.py](check_reproduction.py#L34-L35), [check_reproduction.py](check_reproduction.py#L36-L102), [check_reproduction.py](check_reproduction.py#L103-L104), [README.md](README.md#L89-L94)

## Isolation Model: Copy-Then-Symlink Working Copy

`make_copy()` constructs the sandbox with a size-aware split strategy. It copies the three code-and-results trees (`01_protein_table`, `02_analyses`, `external_data`) into a `tempfile.mkdtemp` directory, but the copytree call carries an ignore predicate that excludes `__pycache__` directories *and* every directory in `RAW_DIRS` — the raw server outputs. Those six directories (e.g., `01_protein_table/ridao_manual` with 1,178 per-residue files, `02_analyses/RIDAO` with 6,957 files, `membrane_control/iupred_cache` with 3,977 files) are then **symlinked** into the working copy rather than copied, because they are large, read-only inputs that no checked script may write. The docstring states the invariant plainly: "Nothing in this folder is changed. The scripts run in a temporary copy; every file a script writes there is compared with the stored file of the same name, and the copy is reset before the next script."

> [!TIP]
> The symlink choice is load-bearing for the snapshot logic, not just an optimization: `snapshot()` prunes symlinked directories during its `os.walk` (the `dn[:]` filter), which means harness bookkeeping never descends into multi-thousand-file raw archives. This keeps the before/after diff scoped exactly to files the checked script could plausibly have written, and it is why the full pass completes in ~4 minutes despite gigabytes of raw server output being visible to the scripts.

Sources: [check_reproduction.py](check_reproduction.py#L30-L32), [check_reproduction.py](check_reproduction.py#L154-L162), [check_reproduction.py](check_reproduction.py#L165-L174), [check_reproduction.py](check_reproduction.py#L8-L10), [SCRIPTS.md](SCRIPTS.md#L8-L9)

## Change Detection: mtime Nanosecond Snapshots

The harness does not trust scripts to declare what they write. Instead, `snapshot()` walks the working copy and records a `(st_size, st_mtime_ns)` pair for every file, and the set of files a script "wrote" is defined as the symmetric delta between the before and after snapshots. This has two consequences worth noting for advanced readers. First, detection is *side-effect complete*: any file touched by a script — including outputs its documentation omits — enters the comparison pipeline. Second, a file rewritten with identical bytes still appears in `changed` (mtime advances), which is harmless because `compare()` will classify it as `identical`; the false-positive direction is safe, only the false-negative direction would undermine the guarantee, and `mtime_ns` resolution makes that practically impossible.

Sources: [check_reproduction.py](check_reproduction.py#L154-L162), [check_reproduction.py](check_reproduction.py#L207-L213)

## The Comparison Engine: Type-Aware Semantic Diff

`compare()` is a decision ladder keyed on file extension, falling back through progressively coarser text equivalence. Each tier answers one question: *is the difference in the content or only in the container?*

| Extension / case | Strategy | Tooling | `same content` criterion |
|---|---|---|---|
| Any, byte-equal | Short-circuit: return `identical` | Raw byte comparison | Exact |
| `.xlsx` | Load both workbooks from memory, flatten every sheet to a matrix of cell values | `openpyxl` | Cell matrices equal across all sheets |
| `.png` | Decode to RGBA pixel arrays, compare shape and element-wise equality | `PIL` + `numpy` | Identical pixels |
| `.pdf` | Extract objects via regex, strip `/CreationDate` and `/ModDate` strings, drop font objects (objects with `/Length1` in the header) | `re` on object boundaries | Remaining object stream identical |
| Text (default) | Numeric masking, then tolerance comparison; then order-insensitive line comparison | `same_numbers()` + sorted-lines test | Numbers agree to 9 significant digits, or identical multiset of lines |
| Unreadable as expected type | Report, do not guess | Exception handler | Never — returns `differs (ExceptionName)` |

Two design details deserve emphasis. The PDF filter removes exactly the two sources of environment-dependent bytes — date stamps and embedded font programs — while leaving all drawing objects in scope, so a figure re-rendered with a different font library still passes while genuinely altered figures fail. The final exception clause is an epistemic stance: when a file cannot be parsed as its extension implies, the harness reports the failure mode rather than silently degrading to byte comparison.

> [!TIP]
> The `same_numbers` implementation is a two-pass design that solves an alignment problem: it first substitutes every numeric token with `#` and requires the masked texts to be string-equal — this guarantees numbers appear in corresponding positions and only *values* may differ — and only then compares the extracted numbers pairwise with a relative tolerance of `1e-9` (9 significant digits). Masking first, comparing second, is what prevents a shifted numeric column from accidentally aligning with the wrong values and passing.

Sources: [check_reproduction.py](check_reproduction.py#L105), [check_reproduction.py](check_reproduction.py#L108-L117), [check_reproduction.py](check_reproduction.py#L120-L151)

## Per-Script State Reset and Failure Accounting

After each executed script, the harness restores the working copy to a pristine state: every changed file is overwritten with the stored bytes from `ROOT` if the stored file exists, or deleted if the script created a file with no stored counterpart. This makes the loop **order-independent within correctness** — scripts run in registry (pipeline) order, but each starts from the exact archived state, so a failure in script *k* cannot contaminate the verdict of script *k+1*. Verdicts accumulate in a six-key counter, problems are collected as labels, and stderr from a `FAILED` script is truncated to its last line (300 characters) so the failure reason is visible without drowning the summary.

The verdict taxonomy is the harness's public reporting interface:

| Verdict | Meaning | Counts toward failure? |
|---|---|---|
| `identical` | Every written file byte-for-byte equals the stored file | No |
| `same content` | Differences confined to packaging (dates, font bytes, container, ≤9-digit numeric drift) | No |
| `DIFFERENT` | At least one file has different content; offending files are listed | Yes |
| `FAILED` | Script exited non-zero; last stderr/stdout line reported | Yes |
| `skipped` | A `needs` input is absent — the message names it and says whether it belongs to the raw-output archive or a separate download (`DATA_SOURCES.md`) | No |
| `not run` | Registry entry is `network` or `browser` kind | No |

Sources: [check_reproduction.py](check_reproduction.py#L199-L206), [check_reproduction.py](check_reproduction.py#L212-L228), [check_reproduction.py](check_reproduction.py#L233-L237), [check_reproduction.py](check_reproduction.py#L12-L18)

## CLI Contract and Exit Semantics

The harness exposes a minimal, composable command-line surface — four behaviors encoded in argument inspection rather than an argument-parsing library:

| Invocation | Behavior | Exit code |
|---|---|---|
| `python3 check_reproduction.py` | Run all offline (`run`) scripts against the full registry | `0` if nothing `DIFFERENT`/`FAILED`, else `1` |
| `python3 check_reproduction.py --list` | List every script with its kind, external needs, and description; run nothing | `0` |
| `python3 check_reproduction.py network` | Positional word filters the registry to matching commands (here: shows what would never run offline) | Same as above |
| `python3 check_reproduction.py --keep` | Preserve the temporary working copy and print its path for post-mortem inspection | Same as above |

Filtering and flags compose: `--keep` can be combined with a positional filter. Two environment variables are injected into every subprocess — `MPLBACKEND=Agg` (headless matplotlib, no display server required) and `PYTHONDONTWRITEBYTECODE=1` (no `.pyc` pollution of the snapshot) — both chosen so that harness machinery never appears in the change diff. The exit-status contract is the integration point for CI: a non-zero exit means at least one stored result is not reproducible.

Sources: [check_reproduction.py](check_reproduction.py#L177-L188), [check_reproduction.py](check_reproduction.py#L191), [check_reproduction.py](check_reproduction.py#L238-L245)

## Scope Limits: What the Harness Deliberately Does Not Verify

The harness's authority ends at the offline boundary, and it is explicit about the three categories it excludes: scripts contacting a public server (UniProt, D2P2, STRING, ELM, AlphaFold Database, IUPred2A), the Chrome-driven FuzDrop browser automation, and scripts consuming raw server output from the second Zenodo archive — those execute, but only when the archive is unpacked, otherwise they report `skipped`. The README quantifies this boundary: unpacking the raw archive enables all 39 offline runs; without it, 7 raw-dependent runs are skipped and 32 execute. Server-dependent results are instead made reproducible through a different strategy — the raw outputs themselves are archived and every parsing script is verified — so the harness verifies the *deterministic transformation layer* of the pipeline while documenting, rather than attempting, the non-deterministic acquisition layer.

Sources: [check_reproduction.py](check_reproduction.py#L20-L21), [check_reproduction.py](check_reproduction.py#L199-L206), [README.md](README.md#L53-L55), [README.md](README.md#L89-L94)

## Position in the System and Reading Progression

The harness sits above the entire two-part pipeline: its registry enumerates all 19 numbered scripts of `01_protein_table`, the 5 membrane-control steps, and the 29 numbered scripts (plus subcommands) of `02_analyses`, in pipeline execution order. To understand what it executes, continue with [Two-Part Numbered Pipeline Architecture](5-two-part-numbered-pipeline-architecture); to understand the offline/network distinction the `kind` field operationalizes, see [Network and Offline Script Separation](19-network-and-offline-script-separation); for the provenance of the `needs` inputs and the raw-output archive, see [Data Provenance and Licensing](18-data-provenance-and-licensing). For hands-on first execution, start at [Quick Start](2-quick-start), and note that the fixed folder names the harness copies are the same ones `common.py` depends on, documented in [Shared Utilities and Path Conventions](17-shared-utilities-and-path-conventions).
