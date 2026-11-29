

This page documents the complete configuration system of the stability GFlowNet project: the 32 JSON experiment files in `configs/`, the schema conventions each family follows, the validation gates that reject malformed or contradictory settings, the SHA-256 provenance bindings that pin every input, and the execution-mode overrides (`--check-only`, `--smoke`, `--device`) that govern how a config may run. Configuration here is not a loose bag of knobs — each file is an immutable contract co-owned by a dated experiment protocol, as recorded in [Experiment Protocol Discipline](16-experiment-protocol-discipline).

## Configuration Flow Architecture

Every experiment follows one uniform lifecycle: a CLI subcommand names a config file, paths inside it are resolved against the repository root (`project_path()` explicitly avoids depending on the shell's current directory), the selected execution mode determines which validator runs, and only after validation does the system create an immutable output directory containing a snapshot of the exact config that was executed. The diagram below shows this pipeline; each node corresponds to a real function in `src/stability_gfn/`, so you can trace any failure directly to the node that raised it.

```mermaid
flowchart TD
    A["configs/&lt;experiment&gt;.json<br/>settings + SHA-256 input hashes"] -->|"python -m stability_gfn &lt;subcommand&gt;<br/>--config path"| B["__main__.py<br/>subcommand dispatch"]
    B --> C["project_path()<br/>resolve relative paths vs repo ROOT"]
    C --> D{"Execution mode"}
    D -->|"--check-only"| E["Preflight / check_inputs()<br/>read-only readiness JSON, no CUDA"]
    D -->|"--smoke"| F["smoke_config()<br/>bounded CPU fixture overrides"]
    D -->|"--device cuda"| G["validate_config() / check_inputs()<br/>full schema + provenance checks"]
    F --> H["new_run(): mkdir(exist_ok=False)"]
    G --> H
    H --> I["Run directory: config.json snapshot<br/>+ status.json (running)"]
    I --> J["Training/evaluation artifacts<br/>progress.jsonl, gate.json, metrics"]
```

The entry point is `python -m stability_gfn`, launched through `scripts/run.sh`, which exports the project venv, `PYTHONPATH=src`, and the deterministic-CUDA environment variables before handing over to the CLI. The `run` subcommand carries the canonical flags: `--config` (defaulting to `configs/exact.json`), a required `--output`, `--device` (default `cpu`), and `--smoke`.

Sources: [pipeline.py](/src/stability_gfn/pipeline.py#L28-L33), [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L30-L36), [run.sh](/scripts/run.sh#L1-L10)

The dispatch layer binds each of the ~40 subcommands to a default config path — for example, `idr-baseline` defaults to `configs/idr-baseline.json`, and `doctor` reuses `configs/exact.json` for environment and file readiness checks. In the dispatch body, config loading is a single uniform expression, `json.loads(project_path(args.config).read_text())`, after which the parsed dict is handed either to a read-only preflight printer (when `--check-only` is set) or to the experiment's run function.

Sources: [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L169-L175), [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L398-L422)

## Configuration Inventory and Schema Families

The `configs/` directory contains 32 files organized into five schema families. There is a deliberate 1:1 correspondence between experiment configs and dated protocol documents in `docs/experiments/` (e.g., `configs/idr-baseline.json` ↔ `idr_baseline_2026-11-12.md`): the hyperparameter record states explicitly that *the protocol and the configuration own the settings*, so a config file should always be read together with its protocol page.

| Family | Configs | CLI subcommands | Validator |
|---|---|---|---|
| Exact synthetic task (6) | `exact.json`, `exact-decay.json`, `exact-long.json`, `exact-decay-long.json` | `run` | `pipeline.validate_config()` |
| Biological/scorer pilots (2) | `biological.json`, `biological-pilot.json` | `run` | `validate_config()` + scorer gate |
| Study family (9) | `ridge-gfn.json`, `reward-noise.json`, `split-robustness.json`, `position-holdout.json`, `position-gfn.json`, `multiprotein.json`, `multiprotein-data.json`, `regularization.json`, `predictor-reward-study.json` | `ridge-gfn`, `reward-noise`, `split-study`, `position-study`, `position-gfn`, `multiprotein`, `regularization`, `reward-study` | per-command preflight |
| IDR generation baseline (1) | `idr-baseline.json` | `idr-baseline` | `idr/baseline.check_inputs()` |
| IDR chained experiments (14) | `idr-charge`, `idr-context`, `idr-branch-rate`, `idr-learning-diagnostic`, `idr-subtb`, `idr-acceptance`, `idr-replay`, `idr-warmstart`, `idr-continuous`, `idr-transfer`, `idr-lastblock*` (4), `idr-objective`, `idr-success-bonus` | matching `idr-*` / `evaluate-idr-*` pairs | `idr/<experiment>.py` preflight |

Sources: [docs structure](/configs), [hyperparameters.md](/docs/hyperparameters.md#L40-L56), [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L169-L175)

Two configs deserve special status: `exact.json` and `biological.json` are the *executable settings for the historical initial pilots*; per the governance rule, they are never edited in place — changes require a new configuration file, a new run, and an entry in `docs/decisions.md`. Every later config in the directory is the pinned result of such a follow-up decision.

Sources: [hyperparameters.md](/docs/hyperparameters.md#L40-L56)

## Main Pipeline Schema: `exact.json` and `biological.json`

The two original pilot configs share a nested schema with mandatory top-level fields and per-learner sections. `exact.json` defines the toy task — reference `AAAA`, alphabet `AGLS`, a mutation budget of four, and a TV acceptance gate of 0.05 — while `biological.json` adds the scorer block and a `required_exact_run` dependency.

| Field | Section | Type | Purpose / Constraint |
|---|---|---|---|
| `experiment` | top | string | Must be exactly `"exact"` or `"biological"` |
| `checkpoint` | top | path | Frozen ProGen2 weights directory |
| `precision` | top | string | `float32`; non-float32 is a separate tolerance choice (0.08 vs 1e-4) |
| `seeds` | top | list[int] | Non-empty, all distinct |
| `feature_batch_size`, `cpu_threads` | top | int | Strictly positive |
| `maximum_sequences` | top | int | Enumeration cap of 20,000 completions |
| `reference`, `alphabet`, `mutation_budget`, `tv_threshold` | top (exact) | mixed | Task definition and acceptance gate |
| `data_task`, `required_exact_run`, `scorer_seed` | top (biological) | mixed | Data source and exact-run dependency |
| `hidden_size`, `steps`, `batch_size`, `learning_rate`, `normalizer_learning_rate`, `beta`, `gradient_clip`, `log_every` | `training` | mixed | All must be positive except `beta` ≥ 0 |
| `rollouts` | `supervised` | int | 4,096 baseline rollout budget |
| `ridge_penalties`, `hidden_size`, `steps`, …, `minimum_spearman` | `scorer` (biological) | mixed | Ridge search grid + validation gate |
| `raw_count`, `selected_count`, `filter_pool_count`, `seed_offset` | `evaluation` | int | `0 < selected ≤ raw ≤ filter` enforced |

Sources: [exact.json](/configs/exact.json#L1-L35), [biological.json](/configs/biological.json#L1-L45), [pipeline.py](/src/stability_gfn/pipeline.py#L36-L75)

`validate_config()` enforces three cross-field invariants worth remembering: the two arms must be structurally comparable (`training.beta == supervised.beta` — identical reward strength is mandatory for the matched comparison), exact-distribution monitoring is restricted to the toy task, and the evaluation counts must nest correctly. Additionally, `run_experiment()` refuses to launch a real biological run unless the referenced `required_exact_run` directory contains a passed, non-smoke, complete exact gate (`gate.json` + `status.json`) — configuration encodes experiment-ordering dependencies, not just numbers.

Sources: [pipeline.py](/src/stability_gfn/pipeline.py#L36-L75), [pipeline.py](/src/stability_gfn/pipeline.py#L165-L200)

## IDR Experiment Schemas

IDR configs come in three structural patterns. The **generation baseline** (`idr-baseline.json`) is a flat schema describing sampling and scoring: an 80-residue output with 16-residue prefixes, 8 samples per prompt, temperature pinned to 1.0, and the disorder acceptance criteria (`disorder_cutoff` 0.5, `minimum_disordered_fraction` 0.8).

| Field (`idr-baseline.json`) | Value | Validation rule in `check_inputs()` |
|---|---|---|
| `data` + `manifest_sha256` | `data/processed/idr-reference-v1` + hash | Recomputed manifest hash must match; reference panel re-audited against manifest |
| `length`, `prefix_length` | 80, 16 | `0 < prefix_length < length` and `length ≤` ProGen `n_positions` |
| `precision`, `temperature` | `float32`, 1.0 | Protocol-fixed; any other value is rejected |
| `samples_per_prompt`, `batch_size`, `cpu_threads` | 8, 8, 1 | Must be positive integers |
| `seeds` | `[0, 1, 2]` | Non-empty, distinct |
| `charge_window` | 9 | Positive and **odd** (symmetric window) |
| `disorder_cutoff`, `minimum_disordered_fraction` | 0.5, 0.8 | Respectively in [0, 1] and (0, 1] |
| `checkpoint` | ProGen2 medium path | `config.json` + `pytorch_model.bin` must exist |

Sources: [idr-baseline.json](/configs/idr-baseline.json#L1-L21), [idr/baseline.py](/src/stability_gfn/idr/baseline.py#L30-L77)

The **source-bound continuation** pattern (`idr-subtb.json`, `idr-replay.json`) chains a new fit onto a completed run: it names a `source_run` and pins the exact artifacts it consumes by hash. `idr-replay.json` also illustrates the budget-plus-seeds pattern — distinct seeds for training, evaluation, prior sampling, bank sampling, and the holdout split (`split_seed` 81000 through `bank_sampling_seed` 85000), alongside bank limits such as `success_cap_per_prompt` 64 and `holdout_fraction` 0.2. The **matched-comparison** pattern (`idr-objective.json`) goes further: a `fit` block holds the shared settings (1,600 training steps, per-arm shared batch sizes of 8, microbatch 4, `sft_weighting: property_factor_per_prompt`), while a `replicates` list overrides only the three-seed group (training/evaluation/bank seeds) per replicate — so replication varies *only* RNG streams, never budgets or rates.

Sources: [idr-subtb.json](/configs/idr-subtb.json#L1-L14), [idr-replay.json](/configs/idr-replay.json#L1-L18), [idr-objective.json](/configs/idr-objective.json#L1-L37)

## Provenance Hash Binding

The defining property of this configuration system is that settings and input identity are bound in the same file. Study-family configs pin entire hash dictionaries: `ridge-gfn.json` lists ten `input_sha256` entries covering the pilot run's `task.pt`, `config.json`, evaluation labels, predictor features/results, fitted scorer, and per-seed guidance heads; `multiprotein.json` separately pins `manifest_sha256`, `checkpoint_sha256` (for both the model config and weights), and `tokenizer_sha256`. Preflight validators recompute these hashes with `file_hash()` before any model loads, so a silently modified dataset, checkpoint, or upstream run fails on CPU within seconds.

> [!TIP]
> These SHA-256 fields make each config a load-bearing provenance contract, not documentation: the check `file_hash(manifest_path) != config["manifest_sha256"]` in `check_inputs()` means *any* byte-level drift in a referenced artifact invalidates the run before CUDA time is spent. When an experiment fails preflight, treat the hash mismatch as the primary diagnostic — it usually means an upstream run was regenerated without creating a new config.

Sources: [idr/baseline.py](/src/stability_gfn/idr/baseline.py#L30-L77), [ridge-gfn.json](/configs/ridge-gfn.json#L1-L20), [multiprotein.json](/configs/multiprotein.json#L1-L35), [artifacts.py](/src/stability_gfn/artifacts.py#L8-L16)

## Run Immutability and Config Snapshots

Once validation passes, `new_run()` creates the output directory with `mkdir(parents=True, exist_ok=False)` — refusing reuse of an existing path — and immediately writes two files: `config.json`, a strict-JSON snapshot of the config dict *as executed* (including the injected `smoke` and `device` keys), and `status.json` with a `running` status, UTC creation timestamp, and Python version. This is what makes the `evaluate-*` subcommand family possible: evaluation recovery reads a saved run's own `config.json` and never needs the original file or a ProGen reload.

> [!TIP]
> Never "resume" by rerunning the same command with the same `--output` — the `exist_ok=False` refusal is intentional, preserving failed experiments as artifacts. The sanctioned recovery path is the matching `evaluate-idr-*` / `evaluate-*` subcommand, which replays scoring from the run directory's saved inputs on CPU.

Sources: [artifacts.py](/src/stability_gfn/artifacts.py#L19-L40), [pipeline.py](/src/stability_gfn/pipeline.py#L165-L200), [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L398-L422)

## Execution Modes and Smoke Overrides

Three mutually exclusive modes gate every experiment. The table below summarizes what each flag does to the config and to the environment requirements.

| Mode | Flag(s) | Config effect | Device contract |
|---|---|---|---|
| Preflight check | `--check-only` | None — config read as-is | CPU only; prints a readiness JSON (prompts, budgets, bank sizes) without creating a run |
| Smoke test | `--smoke` | `smoke_config()` deep-copies and shrinks the config | CPU enforced (`Smoke tests must use CPU`); real runs reject non-CUDA devices |
| Real run | `--device cuda` | Config used unchanged | Non-smoke runs *require* explicit CUDA; default `cpu` is refused for real experiments |

Sources: [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L30-L36), [pipeline.py](/src/stability_gfn/pipeline.py#L165-L200)

`smoke_config()` applies deterministic bounded fixtures so the same file exercises the full code path cheaply: `seeds` collapses to `[0]`, `precision` forces `float32`, `feature_batch_size` drops to 8, training/supervised sections shrink to `hidden_size` 32 / `steps` 20 / `batch_size` 16 / `log_every` 10, supervised rollouts drop to 32, evaluation counts become 16/4/32, and the scorer (when present) shrinks to width 8 with 10 steps. These values are deliberately recorded in the hyperparameter document as *CLI smoke overrides* — a smoke run can never be mistaken for a scientific result because its config snapshot in `config.json` carries `smoke: true`.

Sources: [pipeline.py](/src/stability_gfn/pipeline.py#L78-L91), [hyperparameters.md](/docs/hyperparameters.md#L57-L86)

## Determinism and Environment Contract

Reproducibility settings live partly inside configs and partly in the fixed launcher environment. Inside the config, `cpu_threads` sets `torch.set_num_threads()`, and the historical pilot values (temperature 1, top-k/top-p disabled, `float32`, zero-initialized guidance heads) are pinned per the shared-guidance table in the hyperparameter document. Environment-wide, the entry module sets `CUBLAS_WORKSPACE_CONFIG=:4096:8` and `TOKENIZERS_PARALLELISM=false` *before* importing Torch; `run_experiment()` then enables deterministic algorithms and disables TF32 on CUDA. The launcher script additionally pins `PYTHONPATH` to `src` and redirects matplotlib caching into the project tree, so the same config produces the same behavior regardless of the invoking shell.

| Setting | Where enforced | Purpose |
|---|---|---|
| `CUBLAS_WORKSPACE_CONFIG=:4096:8` | `__main__.py` (pre-Torch) + `run.sh` | Deterministic cuBLAS reduction order |
| `TOKENIZERS_PARALLELISM=false` | `__main__.py` + `run.sh` | Suppress fork warnings; stable tokenization |
| `torch.use_deterministic_algorithms(True)` | `run_experiment()` | Fail loudly on nondeterministic ops |
| TF32 disabled (`matmul`/`cudnn`) | `run_experiment()`, CUDA branch | Bit-level float32 reproducibility |
| `precision: "float32"` + 1e-4 cache tolerance | config + `validate_backbone()` | Cached-vs-full forward alignment check |

Sources: [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L7-L9), [pipeline.py](/src/stability_gfn/pipeline.py#L165-L200), [run.sh](/scripts/run.sh#L1-L10), [hyperparameters.md](/docs/hyperparameters.md#L57-L86)

## Changing a Configuration

Configuration changes follow a strict, auditable workflow. The governance rule is explicit: *"Changes require a new configuration/run and an entry in decisions.md"* — an executed config is historical evidence and is never mutated in place. In practice a change means: create a new `configs/<name>.json` (typically inheriting unchanged fields from its predecessor and pinning new hashes for any new source run), document the fixed settings and rationale in a dated `docs/experiments/<name>_<date>.md` protocol, verify with a CPU `--check-only` preflight, then launch the real run with explicit `--device cuda`.

```mermaid
flowchart LR
    A["Need different settings"] --> B["Create new configs/&lt;name&gt;.json<br/>with fresh SHA-256 bindings"]
    B --> C["Write dated protocol in<br/>docs/experiments/&lt;name&gt;_&lt;date&gt;.md"]
    C --> D["--check-only preflight<br/>(CPU, read-only)"]
    D --> E["Real run: --device cuda"]
    E --> F["Log outcome in<br/>docs/decisions.md"]
```

Sources: [hyperparameters.md](/docs/hyperparameters.md#L40-L56)

Note the deliberate inheritance discipline visible across the IDR family: later configs (e.g., `idr-subtb.json` pinning only `branch_rate_multiplier` 10 on top of a source run) carry *only* the settings that changed relative to their `source_run`, with everything else inherited and attributed in the protocol document. Rates and budgets are consistently labeled as bounded engineering choices rather than tuned optima — the configuration layer records what was run, not what is best. For the reward-side settings these configs reference, see [Prior-Times-Property Reward Formulation](11-prior-times-property-reward-formulation) and [IDR Reward Contract Evolution](13-idr-reward-contract-evolution); for how the pinned inputs are produced, see [Data Preparation and Splitting](14-data-preparation-and-splitting).

Sources: [idr-subtb.json](/configs/idr-subtb.json#L1-L14), [hyperparameters.md](/docs/hyperparameters.md#L1-L40)

## Related Documentation

- [Quick Start](2-quick-start) — first commands using `configs/exact.json` in smoke mode
- [Command-Line Interface Reference](4-command-line-interface-reference) — the full subcommand surface that consumes these configs
- [Experiment Protocol Discipline](16-experiment-protocol-discipline) — why config + dated protocol co-own every setting
- [Artifacts and Provenance Management](19-artifacts-and-provenance-management) — the `config.json`/`status.json` run snapshot contract in depth
- [CPU Replay and Evaluation Recovery](20-cpu-replay-and-evaluation-recovery) — the `evaluate-*` recovery path for completed runs
- [Testing Strategy](22-testing-strategy) — how smoke configs and test fixtures relate