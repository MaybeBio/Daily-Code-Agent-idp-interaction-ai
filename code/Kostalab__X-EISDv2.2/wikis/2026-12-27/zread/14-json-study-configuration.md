

The JSON study configuration is the single declarative artifact that drives `xeisd workflow` — X-EISD's orchestrator for ensemble-size studies. Instead of chaining `score` and `optimize` invocations by hand, you describe once in `study.json` where conformers come from, how large ensembles should grow, and which experimental conditions (branches) to test. The workflow engine then executes, validates, and journals every derived command, producing per-branch summaries, plots, and cryptographic provenance records. This page documents the schema, its validation guardrails, and the execution pipeline the configuration triggers; scoring theory and optimizer internals are covered by their dedicated pages ([Gaussian Log-Likelihood Scoring](6-gaussian-log-likelihood-scoring), [Exchange Optimizer and Epochs](10-exchange-optimizer-and-epochs)).

Sources: [cli_workflow.py](src/xeisd/clis/cli_workflow.py#L1-L29), [study.py](src/xeisd/components/study.py#L193-L209), [docs/workflow.rst](docs/workflow.rst#L1-L17)

## Entry Points: How a Configuration Is Consumed

Two equivalent entry points accept the same file. On the command line, `xeisd workflow study.json` takes the JSON path as its only required positional argument, with an optional `--output` flag that overrides the `output` key inside the file. Programmatically, the same logic is reachable as `xeisd.components.study.run_study(config, output=None)`. Dispatch itself is lazy: the root CLI registers all five subcommands by name but imports `cli_workflow` (and its heavy dependencies) only when `workflow` is actually selected, so tab-completion and `--help` stay fast.

Sources: [cli_workflow.py](src/xeisd/clis/cli_workflow.py#L18-L27), [cli.py](src/xeisd/clis/cli.py#L27-L52), [study.py](src/xeisd/components/study.py#L193)

> [!TIP]
> Every relative path inside `study.json` — `output`, `pool`, `generator` inputs, and each branch's `data` — resolves against the **configuration file's own directory**, not your shell's working directory. This is why `xeisd workflow examples/toy/study.json` works from the repository root: the toy `pool` and `data` paths are resolved next to the JSON, not relative to where you typed the command.

Sources: [study.py](src/xeisd/components/study.py#L195-L198), [examples/toy/README.rst](examples/toy/README.rst#L11-L13)

## Top-Level Schema

`run_study` reads the file with `json.loads` and validates it in a fixed order: sizes first, then branch names, then pool sourcing, then the search budget. The schema tree below shows every recognized key; keys not listed here are ignored, and the four required ones (`protein` is required in practice because the summary plot titles depend on it, `output`, `search`, `branches`) fail fast with descriptive `ValueError`s if missing or malformed.

```mermaid
flowchart TD
    CFG["study.json"]
    CFG --> P["protein — label used in plots"]
    CFG --> O["output — results root"]
    CFG --> ES["ensemble_sizes — must include 1"]
    CFG --> S["search"]
    S --> S1["epochs, exchanges"]
    S --> S2["seed, ncores"]
    CFG --> SRC{"conformer source"}
    SRC -->|de novo generation| GEN["generator"]
    GEN --> G1["command: build or ldrs"]
    GEN --> G2["sequence, database"]
    GEN --> G3["count"]
    GEN --> G4["folded_structure ldrs-only"]
    GEN --> G5["csss — optional"]
    GEN --> G6["executable, args — optional"]
    SRC -->|pre-built| POOL["pool + expected_pool_count"]
    CFG --> BR["branches — one per condition"]
    BR --> B1["name — unique, restricted charset"]
    BR --> B2["data — exp_/bc_ directory"]
    BR --> B3["saxs_backend"]
    BR --> B4["score_args, search_args"]
    BR --> B5["rank_by"]
    BR --> B6["guinier_window_Ainv"]
```

Sources: [study.py](src/xeisd/components/study.py#L193-L206), [examples/study.json](examples/study.json#L1-L32)

| Key | Type | Required | Default / Constraints |
|---|---|---|---|
| `protein` | string | yes | Free text; appears in the summary plot title |
| `output` | path | yes* | Relative to the config's directory; `--output` CLI flag takes precedence |
| `ensemble_sizes` | list of int | no | `[1, 2, 3, 4, 5, 6, 12, 24]`; deduplicated and sorted; must start at 1; every size must be smaller than the pool |
| `generator` | object | xor `pool` | De novo conformer generation (see next section) |
| `pool` | path | xor `generator` | Directory of `*.pdb` candidates, relative to config dir |
| `expected_pool_count` | int | no | Hard assertion that the pool contains exactly this many PDBs |
| `search` | object | yes | Exactly four keys: `epochs`, `exchanges`, `seed`, `ncores`, all ≥ 1 |
| `branches` | list | yes | One or more; `name` values must be unique and match `[A-Za-z0-9][A-Za-z0-9_-]*` |

\* `output` is only consulted when `--output` is not supplied on the command line.

Sources: [study.py](src/xeisd/components/study.py#L198-L206), [study.py](src/xeisd/components/study.py#L244-L251)

## Sourcing Conformers: `generator` versus Pre-Built `pool`

The configuration offers two mutually exclusive ways to obtain the candidate pool. Supply a `generator` object and the workflow runs IDPConformerGenerator itself, staging all inputs and hashing them before execution; or supply a `pool` directory of existing PDBs and skip generation entirely. In both cases the pool is scanned with natural sorting (`os_sorted` of `*.pdb`), validated against `expected_pool_count` when given, and fingerprinted into `pool.csv` with a SHA-256 per structure — so any later reference to "conformer #k" in the results is anchored to an immutable file identity.

```mermaid
flowchart TD
    D{"generator or pool?"}
    D -->|generator| E["run executable in output/generate<br/>write generator_inputs.json sha256"]
    D -->|pool| F["resolve pool path"]
    E --> G["verify: pool non-empty<br/>expected count matches<br/>every size smaller than pool"]
    F --> G
    G --> H["pool.csv: pdb_name + sha256"]
```

Sources: [study.py](src/xeisd/components/study.py#L210-L247)

| `generator` key | CLI flag emitted | Required | Notes |
|---|---|---|---|
| `command` | mode selector | yes | `"build"` for a full IDP, `"ldrs"` for folded-template sampling |
| `count` | `-nc` | yes | Also becomes the expected pool size assertion |
| `sequence` | `-seq` | yes | FASTA input; hashed into `generator_inputs.json` |
| `database` | `-db` | yes | Torsion-database JSON; hashed |
| `folded_structure` | `-fld` | `ldrs` only | Folded core template; hashed |
| `csss` | `-csss` | no | CSSS-guided sampling path (see [LDRS CSSS Integration](19-ldrs-csss-integration)) |
| `executable` | binary name | no | Defaults to `idpconfgen`; a relative path is resolved against the config dir |
| `args` | passthrough | no | Free-form list of strings; generator-owned flags (`-seq`, `-db`, `-fld`, `-nc`, `-of`, `-csss` and long forms) are rejected |

Sources: [study.py](src/xeisd/components/study.py#L212-L236), [docs/workflow.rst](docs/workflow.rst#L19-L33)

## Branches: One Experimental Condition per Entry

Each element of `branches` defines an independent scoring condition — typically one experimental dataset, optionally compared under different forward models. A branch named `Pepsi_SAXS` and another named `CRYSOL` can share the same `data` directory while differing in `saxs_backend`, which is precisely the setup in the production example. The workflow creates a sibling directory per branch under the output root and never mixes results between them.

| Branch key | Required | Default | Role |
|---|---|---|---|
| `name` | yes | — | Unique; matches `[A-Za-z0-9][A-Za-z0-9_-]*`; becomes the branch output directory |
| `data` | yes | — | Directory containing `exp_*` and `bc_*` native files |
| `saxs_backend` | no | `precomputed` | `"crysol"`, `"pepsi"`, or `"precomputed"` |
| `label` | no | `name` with `_` → spaces | Display label in the branch plot |
| `score_args` | no | `[]` | Scoring controls applied identically to the monad reference and every searched size |
| `search_args` | no | `[]` | Optimizer mode and reweighting options only (see guardrail below) |
| `rank_by` | no | `"search"` | `"search"`, `"uniform"`, or `"weighted"` ranking of final ensembles |
| `guinier_window_Ainv` | no | none | `[q_min, q_max]` in Å⁻¹ for optional Guinier Rg fitting |

Sources: [study.py](src/xeisd/components/study.py#L253-L295), [examples/study.json](examples/study.json#L18-L31)

### Input staging rules per branch

Before any scoring, `_stage_inputs` copies the branch's `data` directory into `{output}/{branch}/data` under strict rules that are enforced at configuration time, not at scoring time. Only files whose suffix belongs to the recognized module set — `saxs`, `cs`, `fret`, `jc`, `noe`, `pre`, `rdc`, `rh` — are considered; anything else in the directory is ignored. Experimental (`exp_*`) files are copied byte-for-byte with a post-copy SHA-256 equality check and a provenance record that pins the line count and the exact first and last lines. Back-calculated (`bc_*`) JSON predictions must contain an entry for every PDB in the pool by exact basename; the workflow realigns them to pool order and records both the source and aligned hashes. Duplicate modules within a branch, missing experimental files, or a `precomputed` backend with experimental SAXS but no `bc_*.saxs` are all immediate configuration errors.

Sources: [study.py](src/xeisd/components/study.py#L32-L77), [components/__init__.py](src/xeisd/components/__init__.py#L49-L59)

The file-format details of `exp_*` and `bc_*` inputs themselves — column conventions, units, per-module schemas — are documented in [Input Data Formats and Units](4-input-data-formats-and-units) and are deliberately out of scope here; the configuration layer only cares about naming, completeness, and hash integrity.

### Choosing the SAXS backend per branch

The `saxs_backend` key has exactly three legal values, and the default (`precomputed`) is the safest for reproducibility because it consumes curves you supply yourself. Choosing `crysol` or `pepsi` switches the branch to a live calculator: the workflow omits `bc_*.saxs` from staging, appends `--saxs-backend` to every derived command, and — for the size-1 monad run — asks the backend to save per-conformer profiles so that larger ensembles can reconstruct a weighted merged scattering curve later. Two branches may thus differ in nothing but this key, giving a controlled A/B comparison of forward models. The calculators' own requirements are covered in [SAXS Backends: CRYSOL and Pepsi-SAXS](17-saxs-backends-crysol-and-pepsi-saxs).

Sources: [study.py](src/xeisd/components/study.py#L257-L261), [study.py](src/xeisd/components/study.py#L280-L281), [study.py](src/xeisd/components/study.py#L299-L302)

## Search Budget and Ranking Policy

The `search` object supplies the four budget scalars that the workflow threads into every per-size invocation: `epochs` (candidate ensembles evaluated per size via `-eps`), `exchanges` (swap attempts per epoch via `-nex`), `seed` (`-rs`), and `ncores` (`-n`). These are study-owned — the same values apply to every branch and every ensemble size — which is exactly what makes cross-branch and cross-size comparisons meaningful. Their statistical semantics (what an epoch is, how exchanges drive acceptance) belong to [Exchange Optimizer and Epochs](10-exchange-optimizer-and-epochs) and [Metropolis versus Max Acceptance](11-metropolis-versus-max-acceptance); here they are simply configuration inputs with the constraint that all four be positive integers.

Sources: [study.py](src/xeisd/components/study.py#L248-L251), [study.py](src/xeisd/components/study.py#L296-L305)

### Reserved-option guardrails

Because `score_args` and `search_args` inject raw CLI flags into derived `xeisd optimize` commands, the configuration layer polices ownership boundaries. All reserved study-owned flags — pool and data paths, core count, seed, final-conformer count, output folder, epochs, exchanges, backend selection, `--monads-only`, `--save-saxs-profiles` — are rejected if they appear in either list, with an error telling you to set them at the study level instead. The generator's `args` list enforces the analogous rule for generation-owned flags. This design means the JSON schema, not flag precedence, decides every critical parameter.

Sources: [study.py](src/xeisd/components/study.py#L165-L172), [study.py](src/xeisd/components/study.py#L231-L234), [study.py](src/xeisd/components/study.py#L267-L274)

| Reserved in `score_args`/`search_args` | Reserved in `generator.args` |
|---|---|
| `-pdbs` / `--pdb-files` | `-seq` / `--input_seq` |
| `-df` / `--data-files` | `-db` / `--database` |
| `-n` / `--ncores`, `-rs` / `--random-seed` | `-fld` / `--folded-structure` |
| `-nc` / `--nconfs`, `-fc` / `--final-confs` | `-nc` / `--nconfs` |
| `-of` / `--output-folder`, `-eps` / `--epochs` | `-of` / `--output-folder` |
| `-nex` / `--num-exchange` | `-csss` / `--custom-sampling` |
| `--saxs-backend`, `--monads-only`, `--save-saxs-profiles` | — |

A second, subtler guardrail preserves scientific comparability: before running anything, `_search_settings` parses the effective option set twice — once for the monad baseline (`-fc 1 -eps 1`) and once with `search_args` appended — and requires that the two differ **only** in optimizer-search fields (`mode`, `mc_beta`, `residual_plots`, `residual_label`) and reweighting options. Any scoring-control change smuggled into `search_args` aborts the study. The invariant this enforces: the best single conformer and every searched ensemble are scored under *identical* scoring settings, so `ensemble_complementarity` differences are attributable to ensemble size, not to configuration drift.

> [!TIP]
> When your `search_args` edits are rejected with "Put scoring controls in score_args", move amplitude modes, q cutoffs, error models, and chain settings into `score_args` — those must be shared across all sizes — and keep `search_args` limited to `-m/--mode`, `--mc-beta`, residual-plot toggles, and `--reweight*` options. The test fixture shows the canonical pattern: `search_args: ["--reweight", "--reweight-driven-swaps"]` with amplitude policy left implicit.

Sources: [study.py](src/xeisd/components/study.py#L175-L190), [tests/test_workflow.py](tests/test_workflow.py#L41-L44)

### `rank_by`: how the winning ensemble is selected

After each per-size search, `_result` reads the native `results.csv` and `indices.csv`, validates their dimensions against the configuration's expectations, and selects the highest-scoring final epoch. The ranking objective depends on `rank_by` and on reweighting: `"uniform"` always sums the plain per-observable `*_score` columns; `"weighted"` requires weighted (`*_rw_score`) columns for every active observable and also extracts the winning weight vector `w_1..w_N`; the default `"search"` follows the optimizer's own objective — weighted when reweight-driven swaps are active, uniform otherwise. Weights are validated to be finite, non-negative, and normalized to 1; uniform ranking reports equal weights of `1/size`. Reweighting mechanics are detailed in [Amplitude Modes and Ensemble Reweighting](9-amplitude-modes-and-ensemble-reweighting).

Sources: [study.py](src/xeisd/components/study.py#L80-L105), [study.py](src/xeisd/components/study.py#L275-L283), [docs/workflow.rst](docs/workflow.rst#L66-L79)

## From Configuration to Execution

The full pipeline below is what `run_study` executes when handed a valid file. Note the two-phase integrity model: inputs are hashed *before* scoring, and all experimental files — both the original sources and the staged copies — are re-hashed after the last branch finishes. A mid-study file modification produces `STALE.json` and a hard failure rather than silently mixed results; only a fully consistent run earns the `COMPLETE` sentinel.

```mermaid
flowchart TD
    A["load study.json<br/>resolve paths against config dir"] --> B["validate ensemble_sizes<br/>and branch names"]
    B --> C["create output root<br/>snapshot study.json + commands.jsonl"]
    C --> D{"generator or pool?"}
    D -->|generator| E["run generator<br/>write generator_inputs.json"]
    D -->|pool| F["resolve pool directory"]
    E --> G["verify pool, write pool.csv"]
    F --> G
    G --> H["per branch: stage exp_/bc_ inputs<br/>input_provenance.json"]
    H --> I["assemble xeisd optimize command<br/>enforce reserved-option and<br/>scoring-consistency rules"]
    I --> J{"guinier_window_Ainv?"}
    J -->|yes| K["fit experimental_guinier.json"]
    J -->|no| L["es1 monad baseline<br/>-eps 1 --monads-only"]
    K --> L
    L --> M["esN searches<br/>epochs x exchanges + search_args"]
    M --> N["summarize: ensemble_sizes.csv<br/>winning_members.csv<br/>winning_profile.csv + plot"]
    N --> O{"more branches?"}
    O -->|yes| H
    O -->|no| P["re-hash all experiments<br/>COMPLETE or STALE.json + failure"]
```

Sources: [study.py](src/xeisd/components/study.py#L193-L342)

Every child process invocation — generator and each `es{size}` search — is journaled with its exact `argv` into `output/commands.jsonl` before execution, and its stdout/stderr is captured into a per-directory `command.log`; a non-zero exit raises immediately with a pointer to that log. Because the workflow re-executes `xeisd optimize` as a subprocess rather than importing it, each `es{size}` directory contains a fully native, independently rerunnable result set.

Sources: [study.py](src/xeisd/components/study.py#L19-L29), [study.py](src/xeisd/components/study.py#L278-L282)

### Outputs produced per configuration

| Path under `output/` | Written when | Content |
|---|---|---|
| `study.json` | start | Byte-exact snapshot of the configuration actually run |
| `commands.jsonl` | per invocation | JSON lines of `{directory, argv}` for every child process |
| `generator_inputs.json` | generator branch | Source paths + SHA-256 of sequence, database, template |
| `pool.csv` | pool validated | `pdb_name` + SHA-256 for every candidate |
| `{branch}/input_provenance.json` | staging | Per-file hashes, line-count and first/last-line records for experiments, aligned hashes for predictions |
| `{branch}/experimental_guinier.json` | `guinier_window_Ainv` set | Fitted Rg, I(0), window, max qRg, method |
| `{branch}/es{N}/` | per size | Native `results.csv`, `indices.csv`, `command.log` |
| `{branch}/ensemble_sizes.csv` | per size step | Size, total score, complementarity, epoch, per-observable scores, ranking type |
| `{branch}/winning_members.csv` | per size step | PDB name, position, weight, Cα count, equal-weight Cα Rg, max Cα distance |
| `{branch}/winning_profile.csv` | live SAXS backend | q grid + weight-merged calculated intensity of the winning ensemble |
| `{branch}/guinier.json` | window set, live SAXS | Guinier fit of the calculated winning profile |
| `{branch}/total_score_vs_ensemble_size.png` | branch complete | Total score versus ensemble size plot |
| `STALE.json` | hash mismatch at end | Offending file, expected and current hashes, `usable_for_production: false` |
| `COMPLETE` | full success | Empty sentinel file |

Sources: [study.py](src/xeisd/components/study.py#L207-L209), [study.py](src/xeisd/components/study.py#L230), [study.py](src/xeisd/components/study.py#L246-L247), [study.py](src/xeisd/components/study.py#L262), [study.py](src/xeisd/components/study.py#L293-L331), [study.py](src/xeisd/components/study.py#L334-L342)

> [!TIP]
> The monad run at size 1 is not a search: the configuration forces `-eps 1 --monads-only` regardless of your `search` budget, making it the exact reference point for `ensemble_complementarity`. For live SAXS branches it additionally saves per-conformer profiles to `bc_workflow.saxs`, which is the only reason `winning_profile.csv` and calculated Guinier fits can exist for larger sizes — a precomputed branch gets its merged profiles from the staged `bc_*.saxs` instead.

Sources: [study.py](src/xeisd/components/study.py#L296-L313)

## Validation Guardrails at a Glance

The configuration loader converts every misuse into an immediate, named `ValueError` before any expensive computation begins. The table maps the most common configuration mistakes to their exact error conditions and fixes.

| Symptom (error text, abbreviated) | Triggering configuration | Fix |
|---|---|---|
| "Ensemble sizes must be positive integers and include 1." | `ensemble_sizes` missing 1, empty, or containing non-ints | Include 1; use plain ints (JSON `2.0` fails the `type(size) is int` check) |
| "Each searched ensemble size must be smaller than the candidate pool." | A size ≥ pool count | Grow the pool or shrink `ensemble_sizes` |
| "Found N final PDBs in {pool}. Expected M." | Pool count ≠ `expected_pool_count` | Correct the key or the pool contents |
| "Use distinct branch names with letters, digits..." | Duplicate or oddly named branches | Unique names matching `[A-Za-z0-9][A-Za-z0-9_-]*` |
| "Unknown SAXS backend" | `saxs_backend` outside the three legal values | Use `crysol`, `pepsi`, or `precomputed` |
| "Multiple experimental files for {module}" | Two `exp_*.cs` (etc.) in one branch `data` dir | One experiment per observable per branch |
| "{file} lacks N PDB-named predictions" | `bc_*` JSON missing pool basenames | Regenerate predictions covering every pool PDB |
| "{source} needs a precomputed SAXS file or a live SAXS backend." | `exp_*.saxs` present, `precomputed` backend, no `bc_*.saxs` | Add the prediction file or switch backend |
| "Set these options in the study configuration: ..." | Reserved flag in `score_args`/`search_args`/`generator.args` | Move the option to its owning config section |
| "Put scoring controls in score_args: ..." | `search_args` changes non-search options vs. the monad baseline | Relocate scoring flags to `score_args` |
| "Rank by search, uniform, or weighted." | Invalid `rank_by` | Use one of the three values |
| "Guinier fitting needs experimental SAXS and an increasing q interval." | `guinier_window_Ainv` set without `exp_*.saxs`, or non-increasing window | Add the experiment; supply `[q_min, q_max]` with `q_min < q_max` |
| "Experimental input changed during the study: ..." | Post-run hash mismatch; writes `STALE.json` | Restore the file, rerun into a fresh output directory |

Sources: [study.py](src/xeisd/components/study.py#L199-L206), [study.py](src/xeisd/components/study.py#L242-L245), [study.py](src/xeisd/components/study.py#L258-L260), [study.py](src/xeisd/components/study.py#L43-L44), [study.py](src/xeisd/components/study.py#L64-L76), [study.py](src/xeisd/components/study.py#L171), [study.py](src/xeisd/components/study.py#L189), [study.py](src/xeisd/components/study.py#L277), [study.py](src/xeisd/components/study.py#L287-L290), [study.py](src/xeisd/components/study.py#L334-L341)

## Reference Examples in the Repository

Two shipped configurations bracket the schema's intended usage. The production template (`examples/study.json`) demonstrates the generator path with two live-SAXS branches competing over the same experiment; the toy fixture (`examples/toy/study.json`) demonstrates the pre-built-pool path and is what the test suite exercises end-to-end, including reweighting-driven ranking and an optional Guinier window injected via the test's own configuration. Comparing the two files side by side is the fastest way to internalize which keys are study-level versus branch-level.

| Aspect | `examples/study.json` | `examples/toy/study.json` |
|---|---|---|
| Conformer source | `generator` (`ldrs`, `count: 10000`, FASTA + database + folded template) | `pool` directory + `expected_pool_count: 3` |
| `ensemble_sizes` | `1` through `24` (8 values) | `[1, 2]` |
| `search` | 10000 epochs, 10000 exchanges, seed 0, 4 cores | 4 epochs, 8 exchanges, seed 0, 1 core |
| Branches | 2 — `Pepsi_SAXS` (pepsi backend) and `CRYSOL` (crysol backend), same `data` | 1 — `joint`, `precomputed` backend |
| Branch extras | `score_args` with `ls-aligned` amplitude mode; `search_args: ["-m", "max"]` | None (test adds `--reweight` variants and `guinier_window_Ainv`) |
| Intended run time | Production-scale (substantial CPU/storage) | Seconds — designed as a correctness fixture |

Sources: [examples/study.json](examples/study.json#L1-L32), [examples/toy/study.json](examples/toy/study.json#L1-L24), [tests/test_workflow.py](tests/test_workflow.py#L37-L58), [docs/workflow.rst](docs/workflow.rst#L7-L16)

The minimal round-trip to see all of this in action is the toy fixture, which runs from the repository root after installation and finishes in seconds:

```
xeisd workflow examples/toy/study.json --output toy_results
```

Sources: [examples/toy/README.rst](examples/toy/README.rst#L11-L13)

## Where to Go Next

The configuration schema touches several deeper subsystems, each documented on its own page. Logical reading order from here: **[Conformer Generation Pipeline](15-conformer-generation-pipeline)** for what `generator` actually invokes and how the pool is built; **[Provenance and Reproducibility Guarantees](16-provenance-and-reproducibility-guarantees)** for the hash-and-journal machinery introduced above; **[SAXS Backends: CRYSOL and Pepsi-SAXS](17-saxs-backends-crysol-and-pepsi-saxs)** and **[Live Chemical Shifts with UCBShift](18-live-chemical-shifts-with-ucbshift)** for the calculators your `saxs_backend` and `bc_*.cs` files depend on; and **[Residual Diagnostics and Plots](20-residual-diagnostics-and-plots)** for the `residual_plots` option that `search_args` is allowed to modify. To understand what the numbers in `ensemble_sizes.csv` mean before trusting them, read **[Limits of Inference and Score Interpretation](24-limits-of-inference-and-score-interpretation)**.
