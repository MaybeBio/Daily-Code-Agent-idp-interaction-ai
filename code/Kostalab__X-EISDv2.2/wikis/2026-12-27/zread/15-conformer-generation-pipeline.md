

This page explains how `xeisd workflow` turns a study configuration into a validated conformer pool and how that pool is consumed by the downstream ensemble searches. It covers the two sourcing modes, the generator command assembly, the subprocess execution harness with its command journal, the guardrails that keep user options from breaking the orchestration contract, and the validation gates that decide whether a run ends with a `COMPLETE` sentinel or a `STALE.json` failure report. Configuration semantics are documented in depth on [JSON Study Configuration](14-json-study-configuration); this page focuses on the pipeline mechanics that sit between that configuration and the provenance guarantees described on [Provenance and Reproducibility Guarantees](16-provenance-and-reproducibility-guarantees).

Sources: [cli_workflow.py](src/xeisd/clis/cli_workflow.py#L1-L25), [study.py](src/xeisd/components/study.py#L193-L209)

## Pipeline Position in the Workflow Architecture

The pipeline entry point is deliberately thin: the `workflow` subcommand accepts only a config path and an optional `--output` override, then lazily imports and delegates to `run_study()`. This is the same lazy-loading pattern used across the CLI layer (see [Command-Line Interface and Lazy Loading](23-command-line-interface-and-lazy-loading)) — the heavy `xeisd.components.study` module is only imported when the workflow is actually invoked, keeping startup cost low for every other subcommand. Internally, `run_study()` resolves the config, parses the study spec as JSON, resolves the output directory (explicit `--output` wins, otherwise `spec['output']` relative to the config file), validates the ensemble-size list (it must be a sorted set of positive integers that includes 1, defaulting to `[1, 2, 3, 4, 5, 6, 12, 24]`), and then creates the output directory with `mkdir(parents=True, exist_ok=False)` — meaning **every workflow run is a fresh, self-contained directory tree**.

Sources: [cli_workflow.py](src/xeisd/clis/cli_workflow.py#L13-L25), [study.py](src/xeisd/components/study.py#L193-L209)

The module interaction map below shows the collaboration between the CLI layer, the orchestration component, and the external processes. Note that both the conformer generator and every per-size optimizer run through the same `_run()` harness — the workflow never spawns a child process any other way.

```mermaid
flowchart LR
    subgraph CLI["clis/ layer"]
        CW["cli_workflow.py — main()"]
    end
    subgraph ORCH["components/study.py — run_study()"]
        GEN["generator command assembly"]
        HARNESS["_run() subprocess harness"]
        GUARD["_args() reserved-flag guard"]
        CONS["_search_settings() consistency check"]
        RESULT["_result() result validator"]
    end
    subgraph EXTERNAL["child processes (fresh interpreters)"]
        IDP["idpconfgen build / ldrs"]
        OPT["python -m xeisd optimize"]
    end
    CW --> ORCH
    GEN --> HARNESS
    HARNESS --> IDP
    HARNESS --> OPT
    GUARD --> GEN
    CONS --> OPT
    RESULT --> RESULT
```

Sources: [cli_workflow.py](src/xeisd/clis/cli_workflow.py#L22-L25), [study.py](src/xeisd/components/study.py#L278-L282)

## End-to-End Execution Flow

The flow below traces a complete run. The decisive branch point is the presence of a `generator` object in the study JSON: if present, the workflow executes IDPConformerGenerator before anything else; if absent, the pool directory in the spec is used as-is. Everything after the branch point is identical for both modes — this symmetry is the architectural core of the pipeline.

```mermaid
flowchart TD
    A["xeisd workflow study.json"] --> B["parse spec · resolve output<br/>output.mkdir(exist_ok=False)<br/>copy study.json into output"]
    B --> C{"'generator' key present?"}
    C -->|"yes: de novo"| D["assemble idpconfgen command<br/>build or ldrs, optional -csss"]
    D --> E["_run → output/generate/<br/>stdout+stderr → command.log<br/>argv → commands.jsonl"]
    E --> F["expected pool = generator.count"]
    C -->|"no: pre-built"| G["resolve spec.pool<br/>optional expected_pool_count"]
    F --> H["os_sorted pool/*.pdb<br/>count and size validation"]
    G --> H
    H --> I["pool.csv manifest<br/>(pdb_name, sha256)"]
    I --> J["per branch: stage exp_*/bc_* inputs<br/>write input_provenance.json"]
    J --> K["per size es{N}:<br/>xeisd optimize -pdbs pool<br/>size 1: --monads-only -eps 1<br/>size N: -eps E -nex X"]
    K --> L{"re-hash experimental inputs"}
    L -->|"match"| M["touch COMPLETE"]
    L -->|"drift"| N["write STALE.json<br/>raise ValueError"]
```

Sources: [study.py](src/xeisd/components/study.py#L193-L247), [study.py](src/xeisd/components/study.py#L296-L342)

## Two Sourcing Modes: De Novo Generation versus an Existing Pool

The pipeline treats "where do the PDBs come from" as a strictly binary, mutually exclusive choice resolved at lines 210–239 of `study.py`. The two modes differ only in pool origin and count semantics; the downstream validation, manifest writing, and search fan-out are shared verbatim.

| Aspect | `generator` mode | `pool` mode |
|---|---|---|
| Pool origin | Fresh IDPConformerGenerator execution into `output/pool` | Pre-existing PDB directory resolved relative to the config |
| Config keys | `generator.command`, inputs, `count`, `args` | `pool` path, optional `expected_pool_count` |
| Count guarantee | Enforced twice: `-nc count` at generation and re-checked against globbed PDBs | Optional via `expected_pool_count`; omitted means any non-empty pool |
| Reproducibility record | `commands.jsonl` argv entry, `generator_inputs.json` input hashes, `pool.csv` manifest | `pool.csv` manifest only |
| Example | `examples/study.json` (LDRS, 10,000 conformers) | `examples/toy/study.json` (3-fixture pool) |

The count contract deserves attention because it is asymmetric. In generator mode, `expected_pool` is set to `generator['count']`, so the pipeline verifies that IDPConformerGenerator actually produced the requested number of final structures — a silent truncation upstream would abort the run. In pool mode, you supply `expected_pool_count` yourself if you want the same protection, as the toy fixture does with its three synthetic Cα traces. Either way, the workflow additionally requires that **every searched ensemble size is strictly smaller than the pool**, because the exchange search must draw members from candidates that are not all used simultaneously.

Sources: [study.py](src/xeisd/components/study.py#L210-L247), [examples/study.json](examples/study.json#L4-L11), [examples/toy/study.json](examples/toy/study.json#L4-L5), [docs/workflow.rst](docs/workflow.rst#L10-L15)

## Anatomy of the Generator Object

When `generator` is present, its `command` field must be exactly `build` (full intrinsically disordered protein) or `ldrs` (loop-disorder reconstruction from a folded template); anything else raises a `ValueError` before any process is spawned. The pipeline then assembles the command as `[executable, mode, '-nc', count, '-of', pool]` and appends the input flags from a schema-driven map. The `executable` defaults to the bare name `idpconfgen` (resolved via `PATH`), but if it contains a `/` it is treated as a path relative to the config file — this is the hook the CSSS-patched environment plugs into.

| JSON key | Mapped flag | Applies to | Notes |
|---|---|---|---|
| `command` | (positional) | both | `"build"` or `"ldrs"`; enforced enum |
| `executable` | argv[0] | both | default `idpconfgen`; relative paths resolve against the config directory |
| `sequence` | `-seq` | both | FASTA; hash recorded |
| `database` | `-db` | both | torsion database JSON; hash recorded |
| `folded_structure` | `-fld` | `ldrs` only | folded template PDB |
| `csss` | `-csss` | `ldrs` (patched) | secondary-structure probabilities; requires the patched executable |
| `count` | `-nc` | both | target number of final conformers |
| `args` | appended verbatim | both | list of strings; guarded against reserved-flag collisions |

The full example config wires the `ldrs` mode with a FASTA, a torsion database, a folded core PDB, a count of 10,000, and ordinary IDPConformerGenerator tuning options (`-n` workers, `-rs` seed) in `args`. The documented `args` surface includes options such as `-ff`, `-tol`, `-etbb`, `-etss`, `-rs`, and `-n`; note the doc guidance that extra *file* arguments in these lists should use absolute paths, since `args` strings are passed through without path resolution. The build/ldrs distinction maps cleanly onto system type:

| Aspect | `build` | `ldrs` |
|---|---|---|
| Target system | Full IDP, all residues disordered | Folded template with modeled disordered regions |
| Required inputs | `sequence`, `database` | `sequence`, `database`, `folded_structure` |
| Optional CSSS guidance | No | Yes, via patched executable (see [LDRS CSSS Integration](19-ldrs-csss-integration)) |

Sources: [study.py](src/xeisd/components/study.py#L210-L235), [examples/study.json](examples/study.json#L4-L11), [docs/workflow.rst](docs/workflow.rst#L17-L31), [integrations/README.rst](integrations/README.rst#L26-L29)

Every generator input is hashed at assembly time and persisted to `output/generator_inputs.json` before execution begins — so the record of what was fed to the sampler exists even if the sampler crashes moments later.

> [!TIP]
> The CSSS path is opt-in by construction: `input_flags` only grows the `-csss` entry when `generator.get('csss')` is truthy, and the standard install pins the public IDPConformerGenerator release. A config with `csss` set but a stock executable will fail at the child-process level, not silently ignore the probabilities — pair the key with `generator.executable` pointing at the patched environment's `idpconfgen`.

Sources: [study.py](src/xeisd/components/study.py#L219-L230), [integrations/README.rst](integrations/README.rst#L4-L8)

## The `_run()` Execution Harness and the Command Journal

All external work funnels through a single 11-line harness with four contract properties. First, it normalizes every argument to string and creates the task directory with `mkdir(parents=True, exist_ok=False)` — so each of `generate/`, `es1/`, `es2/`, … must not already exist, which makes partial reruns structurally impossible inside one output tree. Second, it appends one JSON line — `{"directory": ..., "argv": [...]}` — to the shared `output/commands.jsonl` journal *before* execution, giving you a machine-readable, replayable record of exactly what was invoked and where (the docs explicitly suggest using it to "trace or schedule individual commands"). Third, it redirects the child's stdout and stderr into a per-task `command.log` inside the task directory, so generator and optimizer diagnostics never interleave. Fourth, a non-zero exit status raises `RuntimeError` pointing at that log, stopping the study at the first failing stage rather than propagating garbage downstream.

Sources: [study.py](src/xeisd/components/study.py#L19-L29), [docs/workflow.rst](docs/workflow.rst#L84-L93)

> [!TIP]
> Each optimizer task is spawned as `[sys.executable, '-m', 'xeisd', 'optimize', ...]` — a fresh interpreter per ensemble size, not an in-process function call. This isolates optimizer state (seeding, module-level caches, MPI-style resource assumptions) per task and means any `xeisd optimize` invocation you can read in `commands.jsonl` is directly runnable by hand for debugging a single stage.

Sources: [study.py](src/xeisd/components/study.py#L278-L279), [study.py](src/xeisd/components/study.py#L296-L305)

## Guardrails: Reserved Flags and Settings Consistency

Because the pipeline composes `optimize` command lines from JSON fragments, it must prevent user-supplied options from silently overriding orchestration-owned values. `_args()` enforces this for both the generator and the branches: it requires `args`/`score_args`/`search_args` to be lists of strings, then compares the option names (text before `=`) against a reserved set and aborts on collision. For the generator, the reserved set covers the pool-, count-, and input-related flags (`-nc`, `-of`, `-seq`, `-db`, `-fld`, `-csss`, …); for branches it covers everything the workflow controls (`-pdbs`, `-df`, `-n`, `-rs`, `-eps`, `-nex`, `-fc`, `--saxs-backend`, `--monads-only`, `--save-saxs-profiles`, …). The failure message tells you exactly which keys belong in the study configuration instead.

Sources: [study.py](src/xeisd/components/study.py#L165-L172), [study.py](src/xeisd/components/study.py#L231-L234), [study.py](src/xeisd/components/study.py#L267-L274)

A second, subtler guard applies to branches: `_search_settings()` parses the composed baseline and the composed search command lines through the real `optimize_args` argument parser, then rejects any difference outside a whitelist of genuinely search-level fields (`mode`, `mc_beta`, residual-plot options, and `reweight*` keys). The purpose is stated in its docstring — **keep the monad reference and the search on the same scoring settings** — since ensemble complementarity (winning total minus best single-conformer total) is only meaningful when both runs score identically.

Sources: [study.py](src/xeisd/components/study.py#L175-L190), [docs/workflow.rst](docs/workflow.rst#L74-L93)

## Downstream Consumption: One Optimize Task per Ensemble Size

Once the pool is validated and manifested, the pipeline enters its fan-out phase. Per branch, it stages the `exp_*`/`bc_*` input files into the branch's `data/` directory (with byte-for-byte copying, hash recording, and PDB-name alignment for precomputed predictions) and builds a base command `python -m xeisd optimize -pdbs <pool> -df <data> -n <ncores> -rs <seed>`, adding `--saxs-backend` when the branch uses a live calculator (see [SAXS Backends: CRYSOL and Pepsi-SAXS](17-saxs-backends-crysol-and-pepsi-saxs)). Then, for each size *s* it spawns `es{s}`:

| Size | Invocation extras | Semantics |
|---|---|---|
| 1 | `-fc 1 -eps 1 --monads-only` | Exhaustive single-conformer scan; establishes the reference baseline |
| s > 1 | `-fc s -eps <epochs> -nex <exchanges>` + `search_args` | Exchange-based ensemble search (see [Exchange Optimizer and Epochs](10-exchange-optimizer-and-epochs)) |

Each task runs through `_run()`, and its output is immediately validated by `_result()`: dimension checks against `results.csv` and `indices.csv`, finiteness of component scores, and weight sanity (nonnegative, summing to one) when weighted ranking is active. The size-1 scan is not merely a baseline — for live SAXS branches it also requests `--save-saxs-profiles` writing `bc_workflow.saxs` into the branch data directory, and the pipeline then loads that file as a per-conformer profile cache reused for every larger size.

Sources: [study.py](src/xeisd/components/study.py#L253-L283), [study.py](src/xeisd/components/study.py#L296-L313)

> [!TIP]
> The monad scan doubles as the branch's SAXS profile cache. At size 1 the pipeline captures the saved back-calculator profiles (either the freshly written `bc_workflow.saxs` from a live backend or an existing precomputed `bc_*.saxs`), and at every larger size it computes the winning ensemble's merged curve as `weights @ profiles[members]`, emitting `winning_profile.csv` and — if the branch declares `guinier_window_Ainv` — a calculated Guinier R<sub>g</sub> in `guinier.json`. Remove the size-1 entry from `ensemble_sizes` and this entire downstream chain collapses, which is why the size list must include 1.

Sources: [study.py](src/xeisd/components/study.py#L299-L302), [study.py](src/xeisd/components/study.py#L311-L327)

Per branch and size, the accumulated summary lands in `ensemble_sizes.csv`, the winning membership with per-conformer weights and Cα geometry (R<sub>g</sub>, maximum Cα separation) in `winning_members.csv`, and a `total_score_vs_ensemble_size.png` plot closes the branch. The complementarity column is the winning total minus the matched size-1 baseline.

Sources: [study.py](src/xeisd/components/study.py#L314-L333), [docs/workflow.rst](docs/workflow.rst#L84-L90)

## Output Inventory of a Workflow Run

| Artifact | Written by | Purpose |
|---|---|---|
| `study.json` (copy) | `run_study()` start | Exact config snapshot inside the result tree |
| `commands.jsonl` | `_run()`, appended per task | Ordered argv journal of every spawned command |
| `generator_inputs.json` | generator assembly | SHA-256 of sequence, database, folded template, CSSS inputs |
| `generate/command.log` | `_run()` | Captured generator stdout and stderr |
| `pool.csv` | pool validation | `pdb_name` + SHA-256 manifest of every pool structure |
| `input_provenance.json` (per branch) | `_stage_inputs()` | Hashes and alignment records for `exp_*`/`bc_*` files |
| `es{N}/results.csv`, `es{N}/indices.csv` | optimizer tasks | Raw search output, preserved unmodified |
| `es{N}/winning_profile.csv`, `guinier.json` | profile recombination | Merged weighted SAXS curve and optional Guinier fit |
| `ensemble_sizes.csv`, `winning_members.csv`, plot | per branch | The comparison deliverables |
| `STALE.json` / `COMPLETE` | final gate | Failure report or success sentinel |

Sources: [study.py](src/xeisd/components/study.py#L207-L247), [study.py](src/xeisd/components/study.py#L262-L263), [study.py](src/xeisd/components/study.py#L319-L342)

## Validation Gates: Staleness and Completion

The pipeline's honesty check runs last. After all branches and sizes finish, every experimental input recorded during staging is re-hashed at its *source* location — not the staged copy. If any file changed while the study ran (or was deleted), the workflow writes `STALE.json` with the expected and current hashes and an explicit `"usable_for_production": false`, then raises. Only after this gate passes is the empty `COMPLETE` sentinel created, letting downstream automation distinguish a finished tree from an interrupted one. Combined with the upfront input hashing and the `pool.csv` manifest, this makes the entire tree auditable by hash alone — the conceptual foundation elaborated on [Provenance and Reproducibility Guarantees](16-provenance-and-reproducibility-guarantees).

Sources: [study.py](src/xeisd/components/study.py#L334-L342), [study.py](src/xeisd/components/study.py#L32-L77)

## Practical Guidance for Running the Pipeline

The example production config budgets 10,000 candidates, 10,000 epochs, and 10,000 exchanges per epoch — the docs advise shrinking all three (and the size list) for a first check, and warn that production runs can require substantial CPU time and storage. For a zero-risk dry run of the pre-built pool path, the toy fixture is designed for exactly this: `xeisd workflow examples/toy/study.json --output toy_results` runs a two-size study over three synthetic structures, and its README notes to re-run into a *new* output directory to keep the first result comparable — consistent with the `exist_ok=False` contract described above. When using the generator path, inspect the generated structures for chain coverage, junction geometry, and clashes before interpreting any scores; the pool manifest gives you the exact filenames to review.

Sources: [examples/study.json](examples/study.json#L9-L13), [docs/workflow.rst](docs/workflow.rst#L10-L15), [examples/toy/README.rst](examples/toy/README.rst#L10-L17), [docs/workflow.rst](docs/workflow.rst#L32-L33)

## Where to Go Next

The natural reading order continues with how the pool is consumed downstream: [Provenance and Reproducibility Guarantees](16-provenance-and-reproducibility-guarantees) for the hashing and audit design, [Exchange Optimizer and Epochs](10-exchange-optimizer-and-epochs) for what happens inside each `es{N}` task, and [SAXS Backends: CRYSOL and Pepsi-SAXS](17-saxs-backends-crysol-and-pepsi-saxs) for the live-profile capture wired in at size 1. If your system is a folded protein with disordered tails and you want secondary-structure-guided sampling, follow [LDRS CSSS Integration](19-ldrs-csss-integration) for the patched-executable setup behind `generator.csss`. To understand the config keys referenced throughout this page in full detail, return to [JSON Study Configuration](14-json-study-configuration).
