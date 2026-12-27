

Every result IDPAnneal produces — a trajectory, a cluster center, a trained SPIB model — carries a verifiable record of the exact configuration that produced it. This page explains the repository's snapshot architecture: how run-scoped config copies are created, how per-stage `.used.yaml` records are written beside outputs, how runtime-derived values are reconciled, and how the provenance of learned models is chained from SPIB screening through generation. It covers the mechanism end to end; per-key semantics live in [Configuration Reference](18-configuration-reference).

## The Reproducibility Model: Default, Working Copy, Record

IDPAnneal's configuration discipline rests on one invariant: **a result always sits next to the settings that produced it**. Each module config exists in three forms with distinct git status and lifecycle roles. The tracked `.default.yaml` is the immutable reference; the gitignored working copy absorbs per-system tuning without polluting `git status`; and the `.used.yaml` record is a byte-for-byte copy taken at execution time, frozen beside the output.

```mermaid
flowchart LR
    A["config/X.default.yaml<br/>(git-tracked reference)"] -->|"ensure_config<br/>on first use"| B["module config/X.yaml<br/>(working copy, gitignored)"]
    A -->|"init_run.sh<br/>at run creation"| C["runs/&lt;sys&gt;/&lt;rid&gt;/config/X.yaml<br/>(run-scoped snapshot)"]
    C -->|"wrapper reads it<br/>then record_config"| D["stage output dir<br/>+ X.used.yaml (frozen record)"]
    B -->|"standalone module runs<br/>then record_config"| D
    E["runs/&lt;sys&gt;/&lt;rid&gt;/run.used.yaml"] -.->|"every wrapper"| D
```

The two shell primitives in `shared/config.sh` implement this contract for every wrapper. `ensure_config` creates a working copy from the default on first use, so a fresh clone runs with no setup step; `record_config` copies the config as-read to a destination beside output, silently skipping if the source is absent. The header comment pins down an important boundary: the record captures the *file*, not values a module derives at runtime (for example, CALVADOS `N_save`/`steps`, which are computed from sequence length) — this boundary is examined below.

Sources: [CONFIG.md](CONFIG.md#L10-L31), [shared/config.sh](shared/config.sh#L1-L35)

## Run Identity and the Snapshot Tree

Snapshots are organized around a single identity contract: a run is the pair `(system, run_id)`, and all module outputs live under one tree, `runs/<system>/<run_id>/<module>/`, so each stage finds the previous stage's results predictably. The system name is derived from the first FASTA header token — not set by the user — which keeps wrappers, output paths, and snapshots in agreement. Run IDs resolve with a fixed precedence: CLI `--run-id` (including the `auto` timestamp form `YYYYMMDD_HHMMSS`) over the run file's `run_id` key, falling back to `default`.

| Artifact in the run tree | Written by | Reproducibility role |
|---|---|---|
| `config/*.yaml` | `init_run.sh` | Run-scoped working copies, snapshotted from every module default at creation |
| `README.md` | `init_run.sh` | Human-readable provenance: system file path, config origin, stage invocation |
| `run.used.yaml` | every stage wrapper | Copy of the run file that produced the run (rewritten by each wrapper) |
| `<stage>/X.used.yaml` | each stage wrapper | Copy of the exact config that produced that stage's outputs |
| `promoted.json` / `tm_manifest.json` | `promote_spib.sh` / SPIB prep | Model-choice provenance and the file→temperature contract |

Sources: [shared/schema.md](shared/schema.md#L1-L21), [conformation_pool_generation/helper.py](conformation_pool_generation/helper.py#L27-L38), [init_run.sh](init_run.sh#L66-L79)

## Snapshotting at Run Creation: `init_run.sh` and `new_run.sh`

Run creation is where the first snapshot layer is laid down. `new_run.sh` normalizes a FASTA under `$RUNS/<NAME>/` with a header matching `$NAME`, generates the system YAML from CLI flags (`--msa-depths`, `--cgmd`, `--gen`), then `exec`s into `init_run.sh`. The initializer validates the FASTA, resolves a run ID — explicit, `auto` timestamp, or the next sequential `run_NNN` — refuses collisions with existing runs, and then performs the snapshot: every top-level module's `config/*.default.yaml` is copied into `$RUN_ROOT/config/` with the `.default` marker dropped. The copy is deliberately one level per module, so engine configs nested deeper (like `hps_ss/config/`) are left untouched. If no defaults exist at all, the run directory is rolled back and the initializer aborts, guaranteeing no partially-snapshotted runs.

```mermaid
flowchart TD
    S["new_run.sh &lt;fasta&gt;"] --> N["Normalize header → $NAME<br/>write $RUNS/$NAME/$NAME.yaml"]
    N --> X["exec init_run.sh system.yaml"]
    X --> P["source shared/paths.sh<br/>(fail fast if missing)"]
    P --> F["Validate fasta: key + FASTA header"]
    F --> R["Resolve run id:<br/>CLI / auto timestamp / next run_NNN"]
    R --> C{"run dir exists?"}
    C -->|yes| E["Abort: use another --run-id"]
    C -->|no| M["mkdir config/<br/>copy every module *.default.yaml → config/*.yaml"]
    M --> W["Write README.md<br/>(system file, config origin, stage command)"]
    W --> D["Print run root on last line"]
```

The generated `README.md` is itself a small provenance record: it names the system YAML it was built from, states how many config files were copied from module defaults, and instructs the operator that each stage will copy the file it reads to `<stage>/<name>.used.yaml` beside its output. Downstream wrappers enforce this invariant by refusing to run against a run whose `config/*.yaml` snapshots are missing, directing you back to `init_run.sh`.

Sources: [new_run.sh](new_run.sh#L32-L67), [init_run.sh](init_run.sh#L8-L61)

## Snapshotting at Execution: `record_config` and Stage Records

The second layer fires at execution time. Every orchestrator wrapper calls `record_config` twice in a fixed pattern: once for the run file into `$RUN_ROOT/run.used.yaml`, and once for the stage's own config beside its outputs. Because each record is written immediately before the stage's heavy work begins (and after the collision check), a `.used.yaml` file is reliable evidence that the stage ran *with those values*. Note the subtle semantics for multi-stage wrappers: `run_pool.sh` records `run.used.yaml` once up front, but writes a separate `colabfold.used.yaml`, `calvados.used.yaml`, or `hpsss.used.yaml` immediately before each respective stage runs — so a partial run still has accurate per-stage records.

| Wrapper | Snapshot written | Timing relative to work |
|---|---|---|
| `run_pool.sh` | `run.used.yaml`, then `colabfold.used.yaml` / `calvados.used.yaml` / `hpsss.used.yaml` | Run record up front; stage record immediately before each generator |
| `run_clustering.sh` | `clustering.used.yaml` + `run.used.yaml` | Both after the collision check, before `cluster.py` |
| `run_spib.sh` | `spib.used.yaml` (run level) + one `spib.used.yaml` per `screening_dt/dt_N/` and `screening_beta/beta_B/` dir | Run record up front; per-lag and per-beta records inside each screening dir |
| `run_tm.sh` | `tm.used.yaml` + `run.used.yaml` | After promotion verification; then the snapshot is seed-reconciled |
| `run_generation.sh` | `generation.used.yaml` + `run.used.yaml` | Up front, before sampling |

The SPIB wrapper is the most granular example: a lag sweep lays out one `screening_dt/dt_<N>/` directory per lag (and optionally `screening_beta/beta_<B>/` per β), and each gets its own `spib.used.yaml` copy. Combined with the `summary.txt` that the GPU job writes, every screened model can be traced back to the exact hyperparameter file — and to the run file that drove the sweep.

Sources: [conformation_pool_generation/run_pool.sh](conformation_pool_generation/run_pool.sh#L80-L107), [conformation_pool_generation/run_pool.sh](conformation_pool_generation/run_pool.sh#L169-L204), [clustering/run_clustering.sh](clustering/run_clustering.sh#L47-L52), [learning_thermodynamics/spib/run_spib.sh](learning_thermodynamics/spib/run_spib.sh#L49-L85), [learning_thermodynamics/tm/run_tm.sh](learning_thermodynamics/tm/run_tm.sh#L56-L58), [generation_and_backmapping/run_generation.sh](generation_and_backmapping/run_generation.sh#L42-L44)

## Runtime-Derived Values: The Recorded Boundary

> [!TIP]
> `record_config` snapshots the file as-read, not the values derived at runtime. Two mechanisms close this gap: CALVADOS's AUTO simulation length is written into the generator's resolved config via `write-calvados-config` before the simulation runs, and TM's wrapper rewrites the seed line inside its own snapshot — so every recorded file matches what actually executed.

The clearest case is TM's seed handling. The resolved seed takes CLI `--seed` over the config's `seed` key (defaulting to 42), and the output directory bakes it in as `tm_seed<SEED>/` so differently-seeded models coexist under one SPIB input. But the snapshot was copied *from* the config file — before CLI parsing — so it would carry a stale seed. The wrapper explicitly patches it: `sed -i "s/^seed: .*/seed: $SEED/" "$OUT/tm.used.yaml"`. The comment in the script states the rationale directly: the snapshot "carried the config's seed rather than the one that ran." Similarly, CALVADOS's `steps`/`wfreq` are computed from sequence length by `auto_steps` and injected into the generator's working config line-by-line via `write_calvados_config`, which fails loudly if any override key is missing — the final resolved config lives in the staged work directory even though the `.used.yaml` retains the input values.

Sources: [shared/config.sh](shared/config.sh#L11-L17), [learning_thermodynamics/tm/run_tm.sh](learning_thermodynamics/tm/run_tm.sh#L44-L45), [learning_thermodynamics/tm/run_tm.sh](learning_thermodynamics/tm/run_tm.sh#L78-L81), [conformation_pool_generation/helper.py](conformation_pool_generation/helper.py#L135-L159)

## Determinism Knobs and the Model Provenance Chain

Stochastic stages expose explicit seeds, and the learned-model stages chain their provenance through three linked records: `promoted.json`, `tm_manifest.json`, and `run_metadata.pt`. After a lag (or β) sweep, `promote_spib.sh` requires a human decision, copies the chosen model to `spib/SPIB/`, writes `promoted.json` recording the source directory, lag, β, state count, and file prefix, and stamps `spib_prefix` into `tm_manifest.json`. `run_tm.sh` then hard-fails unless `promoted.json` exists and its `file_prefix` is non-empty — and rejects a `--spib-prefix` argument that disagrees with the promotion record. The trained TM writes `run_metadata.pt`, which module 5 consumes verbatim: `run_generation.sh` passes `--metadata .../run_metadata.pt` to `sample_tm.py`, and the temperature scaling stored in that metadata is the same scaling reused at generation time.

```mermaid
flowchart TD
    A["SPIB screening dirs<br/>screening_dt/dt_N/ + spib.used.yaml each"] -->|"promote_spib.sh<br/>(human choice)"| B["spib/promoted.json<br/>(from, dt, beta, states, file_prefix)"]
    B -->|"stamps spib_prefix"| C["spib/tm_manifest.json<br/>(file → temperature contract)"]
    C -->|"run_tm.sh: verified<br/>against promoted.json"| D["tm_seed&lt;N&gt;/<br/>models/ + run_metadata.pt + tm.used.yaml"]
    D -->|"run_generation.sh<br/>--metadata run_metadata.pt"| E["samples_seed&lt;N&gt;/ + generation.used.yaml"]
```

| Stage | Key | Reproducibility role |
|---|---|---|
| SPIB | `random_seed` | Reproducibility of the PCA + k-means bootstrap labels |
| SPIB | `seed` | SPIB training seed, recorded in each screening dir's `spib.used.yaml` |
| TM | `seed` | Training seed; resolved CLI-over-config, baked into `tm_seed<N>/`, reconciled into the snapshot |
| TM | `scaled_temperature_min` / `max` | Stored in run metadata and reused at generation |
| TM | `strict` | `true` hard-fails if any manifest-listed trajectory is missing, guaranteeing the complete dataset |
| Generation | `seeds` | Sample from specific trained seed models; one output per seed |

Sources: [CONFIG.md](CONFIG.md#L204-L256), [learning_thermodynamics/spib/promote_spib.sh](learning_thermodynamics/spib/promote_spib.sh#L72-L87), [learning_thermodynamics/tm/run_tm.sh](learning_thermodynamics/tm/run_tm.sh#L49-L55), [generation_and_backmapping/run_generation.sh](generation_and_backmapping/run_generation.sh#L66-L76)

## Guardrails: Collision and Staleness Policy

Snapshots are trustworthy partly because runs cannot silently mix configurations. `check_collision` stops any stage whose output directory already exists and is non-empty, unless `--force` is passed — in which case only *that stage's* outputs are cleared. When a stage does overwrite, `warn_downstream_stale` walks the fixed module ordering and names any downstream directories that now may be out of date; it warns, never deletes. These checks execute before `record_config` in every wrapper, so a snapshot is only ever written for a stage that is actually about to run. Module 3 extends this philosophy into sampling itself: production is restart-safe, resuming from its checkpoint and simulating only the remaining steps toward `prod_ns`, so preemption neither loses nor double-counts sampling — and `launch_campaign.sh` converges idempotently to all-finished by submitting only unfinished, unqueued trajectories.

Sources: [conformation_pool_generation/helper.py](conformation_pool_generation/helper.py#L41-L70), [shared/schema.md](shared/schema.md#L70-L77), [CONFIG.md](CONFIG.md#L134-L136), [multitemp_aamd/launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L1-L21)

## Practical Recipes

The snapshot architecture makes most provenance questions a two-file read. The table below maps common forensic tasks to the records the pipeline has already written.

| Goal | Action |
|---|---|
| Find the settings behind any output | Read the sibling `<name>.used.yaml` in that stage's output directory |
| Trace what inputs drove a run | Read `runs/<sys>/<rid>/run.used.yaml` and the run's `README.md` |
| Trace a learned model back to its sweep | `spib/promoted.json` → `tm_manifest.json` (`spib_prefix`) → `screening_dt/dt_N/spib.used.yaml` |
| Verify which SPIB model TM used | `run_tm.sh` cross-checks `promoted.json`; a mismatch aborts before training |
| Restore shipped defaults for a module | Delete the working copy; it is recreated from the `.default.yaml` on next use |
| Compare two runs | `diff` their `config/` trees; both contain the same default-derived snapshot layout |
| Recover without losing sampling | Re-run the wrapper; collision policy stops non-empty stages unless `--force` |

Restoring defaults is intentionally trivial — one deletion, no flags:

```bash
rm learning_thermodynamics/config/amino.yaml   # recreated from amino.default.yaml
```

Sources: [CONFIG.md](CONFIG.md#L21-L31), [shared/config.sh](shared/config.sh#L19-L27), [shared/schema.md](shared/schema.md#L70-L77)

## Next Steps

To put this snapshot system to work, start with the mechanics of creating runs in [Quick Start](2-quick-start), then study how the run tree structures data flow in [Run Directory Contract and Data Flow](6-run-directory-contract-and-data-flow). For the per-key meaning of every file that gets snapshotted, continue to [Configuration Reference](18-configuration-reference); for restart-safe execution of the MD stages these records protect, see [Restart-Safe Production and MD Engines](12-restart-safe-production-and-md-engines). To add a new module whose configs participate in the snapshot protocol, follow [Extending Generators and Force Fields](21-extending-generators-and-force-fields).