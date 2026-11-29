

This page documents every command exposed by the `stability-gfn` command-line interface: the launcher script, the 56 argparse subcommands defined in `src/stability_gfn/__main__.py`, the path-resolution contract, argument conventions shared across command families, and the supporting shell scripts. Commands here cover data preparation, matched GFN/supervised experiments, capacity diagnostics, reward studies, and CPU-only evaluation recovery. Configuration file contents themselves are out of scope — see [Configuration Reference](23-configuration-reference); scientific interpretation of experiments belongs to [Experiment Protocol Discipline](16-experiment-protocol-discipline).

Sources: [__main__.py](/src/stability_gfn/__main__.py#L1-L16), [run.sh](/scripts/run.sh#L1-L10)

## Entry Point and Launcher Architecture

The package installs no console-script entry point (`pyproject.toml` defines none); the canonical invocation is `python -m stability_gfn <command>`, almost always wrapped by `scripts/run.sh`. The launcher resolves the project root from its own location, prepends `src` to `PYTHONPATH`, exports `CUBLAS_WORKSPACE_CONFIG=:4096:8` and `TOKENIZERS_PARALLELISM=false` (determinism and tokenizer threading controls also defaulted inside `__main__.py` before Torch import), redirects Matplotlib's config cache into the repository, and then `exec`s the project venv's Python with all user arguments passed through untouched. Critically, the launcher deliberately **preserves the user's `CUDA_VISIBLE_DEVICES` selection** — GPU choice is never made automatically.

```mermaid
flowchart LR
    A["scripts/run.sh &lt;command&gt; ..."] --> B["Export PYTHONPATH=src<br/>CUBLAS_WORKSPACE_CONFIG<br/>TOKENIZERS_PARALLELISM"]
    B --> C["exec .venv/bin/python<br/>-m stability_gfn"]
    C --> D["__main__.py :: main()"]
    D --> E["argparse subparsers<br/>56 commands"]
    E --> F{"Dispatch on<br/>args.command"}
    F -->|"experiment cmd"| G["Lazy-import handler<br/>check-only → JSON preflight"]
    F -->|"run"| H["run_experiment()<br/>exit 2 on failure"]
    F -->|"evaluate-*"| I["CPU re-scoring<br/>no ProGen load"]
    F -->|"doctor"| J["Version/file audit<br/>exit 1 on failure"]
```

Sources: [run.sh](/scripts/run.sh#L1-L10), [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L7-L9), [pyproject.toml](/pyproject.toml#L1-L17)

## Path Resolution Contract

All relative paths passed via `--config`, `--output`, `--run`, `--fit`, and related flags are interpreted against the repository root, not the shell's current working directory. `pipeline.py` computes `ROOT = Path(__file__).resolve().parents[2]` once at import, and every CLI branch funnels paths through `project_path()`, which resolves `ROOT / path`. This means you can invoke commands from any directory — but config files referenced inside configs (e.g., a checkpoint path in JSON) follow the same root-relative rule, so commands are effectively location-independent. Absolute paths also work since `ROOT / absolute` yields the absolute path.

Sources: [pipeline.py](/src/stability_gfn/pipeline.py#L27-L33), [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L14)

## Command Catalog

The 56 subcommands fall into six families. The pattern is consistent: each GPU experiment gained a paired `evaluate-` recovery command as the research progressed, and each has a default config in `configs/` matching its name.

| Family | Commands | Purpose |
|---|---|---|
| **Data preparation** | `prepare`, `prepare-idr`, `prepare-multiprotein`, `prepare-coverage` | CPU-only audits and local task/split creation; no model execution |
| **Core lifecycle** | `run`, `evaluate`, `doctor` | Original matched training + evaluation pipeline; saved-run re-evaluation; environment audit |
| **Diagnostics** | `diagnose-capacity`, `inspect-fit` | Privileged exact-conditional fits on a saved finite cache; read-only fit audits |
| **Reward & split studies** | `reward-study`, `audit-reward`, `ridge-gfn`, `reward-noise`, `evaluate-noise`, `split-study`, `position-study`, `position-gfn`, `evaluate-position-gfn`, `regularization`, `multiprotein`, `evaluate-multiprotein`, `coverage` | Predictor comparisons, noise sensitivity, split robustness, ridge guidance |
| **IDR experiments** | `idr-baseline`, `idr-charge`, `idr-diagnose`, `idr-context`, `idr-branch-rate`, `idr-subtb`, `idr-acceptance`, `idr-replay`, `idr-warmstart`, `idr-continuous`, `idr-transfer`, `idr-lastblock`, `idr-lastblock-confirm`, `idr-lastblock-budget`, `idr-lastblock-1600`, `idr-objective`, `idr-success-bonus` | The frozen-ProGen IDR guidance experiment lineage |
| **Evaluation recovery** | `evaluate-idr`, `evaluate-idr-charge`, `analyze-idr-diagnostic`, `evaluate-idr-context`, `evaluate-idr-branch-rate`, `evaluate-idr-subtb`, `evaluate-idr-acceptance`, `evaluate-idr-replay`, `evaluate-idr-warmstart`, `evaluate-idr-continuous`, `evaluate-idr-transfer`, `evaluate-idr-lastblock`, `evaluate-idr-lastblock-confirm`, `evaluate-idr-lastblock-budget`, `evaluate-idr-lastblock-1600`, `evaluate-idr-objective`, `evaluate-idr-success-bonus` | CPU re-scoring of sealed generations without reloading ProGen |

Sources: [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L21-L46), [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L62-L168), [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L169-L398)

## Standard Experiment Command Shape

Every IDR and study command (`idr-*`, `ridge-gfn`, `reward-noise`, `split-study`, `position-study`, `position-gfn`, `multiprotein`, `regularization`, `coverage`, `idr-baseline`, `idr-charge`) follows the identical four-flag contract:

| Flag | Default | Semantics |
|---|---|---|
| `--config` | `configs/<command-name>.json` | Experiment specification, read via `project_path()` |
| `--output` | none | Run directory; **required unless `--check-only`** — otherwise `parser.error()` aborts |
| `--device` | `cuda` | Torch device string; pass `cpu` for CPU execution |
| `--check-only` | off | Read-only preflight: validates config and inputs, prints a JSON readiness summary (e.g., prompt counts, planned trajectories, `model_execution: false`), and executes **no model or scorer** |

Dispatch is implemented as a chain of `elif args.command == ...` branches with **lazy imports** — each branch imports only its own experiment module at dispatch time, so preflights avoid loading unrelated heavy dependencies. Output directories that already exist are refused by the underlying run functions; completed or partial artifacts must be preserved and reruns target a fresh path.

```mermaid
flowchart TD
    A["CLI invocation"] --> B{"--check-only set?"}
    B -->|yes| C["Validate config + inputs<br/>print JSON readiness summary<br/>zero model execution"]
    B -->|no| D{"--output provided?"}
    D -->|no| E["parser.error:<br/>'requires --output unless --check-only'"]
    D -->|yes| F["project_path() resolves<br/>paths from repo ROOT"]
    F --> G["Run handler on --device<br/>write report.md, metrics.json,<br/>decision.json, checkpoints"]
```

Sources: [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L169-L200), [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L385-L410), [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L519-L521), [runbook.md](/docs/runbook.md#L20-L30)

> [!TIP]
> The `--check-only` JSON output is deliberately *quantitative* — for commands like `idr-lastblock` it computes planned trajectory counts, evaluation outputs, and training budget from the config before anything runs. Use it as a cost estimate before committing GPU time.

## The `run` Command and Smoke Mode

The original core command trains and evaluates matched GFN versus supervised arms from a single config. Its flags are `--config` (default `configs/exact.json`), `--output` (required), `--device` (default `cpu`), and `--smoke`. When `--smoke` is passed, `pipeline.smoke_config()` deep-copies the config and overrides it into a bounded fixture — single seed 0, float32 precision, hidden size 32, 20 training steps, tiny evaluation counts — so a full pipeline executes cheaply for correctness checking. The docstring is explicit that smoke mode "overrides costs, never pretends to satisfy scientific gates." On experiment failure the dispatch raises `SystemExit(2)`, distinguishing infrastructure failures from the doctor's exit 1.

Sources: [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L30-L36), [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L1103-L1108), [pipeline.py](/src/stability_gfn/pipeline.py#L77-L90)

## Environment Diagnostics: `doctor`

The `doctor` command (flag: `--config`, default `configs/exact.json`) is a CPU-only readiness audit executed as the fallback `else` branch of the dispatcher. It validates the experiment config, resolves the configured checkpoint directory and checks for `config.json` and `pytorch_model.bin`, confirms the tokenizer file exists, reports Python/Torch/Transformers/Tokenizers versions, and verifies the exact pinned triple **torch 2.6.0 / transformers 4.27.4 / tokenizers 0.13.3**. It prints a JSON report including `root`, missing files, and `cuda_initialized`, and exits with code 1 if files are missing or versions mismatch. Notably it refuses to claim GPU readiness: the report states GPU readiness "must be tested by the user's first GPU run" — CUDA is never initialized by a diagnostic.

Sources: [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L43-L46), [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L1130-L1175)

## Evaluation Recovery Commands

Every `evaluate-*` command shares one contract: `--run` (the completed experiment directory) and `--output` (a **new** directory, required). They re-execute only the scoring/metrics stage on saved sequence outputs — on CPU, without loading ProGen — and print the path of the generated `report.md`. This exists because training + generation is the expensive, user-launched stage; if generation is sealed but scoring failed, recovery reconstructs results without repeating it. Recovery verifies source identity and sealed generation; it does **not** resume incomplete training or rerun generation. The runbook's canonical pattern combines CPU forcing with recovery:

```bash
CUDA_VISIBLE_DEVICES='' scripts/run.sh evaluate-idr-success-bonus \
  --run runs/idr-success-bonus-v1 --output runs/idr-success-bonus-v1-eval
```

Sources: [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L411-L416), [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L1109-L1111), [runbook.md](/docs/runbook.md#L32-L39)

## Diagnostic Commands and the Optimization Script

`diagnose-capacity` (`--run`, `--output`, `--steps` default 2000, `--learning-rate` default 0.001, `--seed` default 0) performs a privileged exact conditional fit on a saved finite feature cache — an upper-bound diagnostic that never touches ProGen. `inspect-fit` (`--run`, `--fit`, `--output`) is the read-only audit of such a saved fit, producing `report.md`. The composite script `scripts/diagnose_exact.sh` orchestrates both: it takes a source run and output directory as positional arguments, creates the output directory fresh (protecting against partial-run reuse), fits two arms at learning rates 0.001 and 0.0001 with 10,000 steps and seed 0, audits each, then embeds a Python snippet that renders `comparison.md` with a total-variation table at step 2,000, final TV, and lowest logged TV — plus decision guidance on whether the budget or learning rate was the limiting factor. It forces `CUDA_VISIBLE_DEVICES=""` and `OMP_NUM_THREADS=1`.

Sources: [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L47-L61), [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L1112-L1129), [diagnose_exact.sh](/scripts/diagnose_exact.sh#L1-L22), [diagnose_exact.sh](/scripts/diagnose_exact.sh#L24-L55)

## Supporting Scripts Summary

| Script | Invocation | Environment guarantees | Behavior |
|---|---|---|---|
| `scripts/run.sh` | `scripts/run.sh <command> [flags]` | Preserves your `CUDA_VISIBLE_DEVICES`; sets `PYTHONPATH`, determinism vars, `MPLCONFIGDIR` | Thin pass-through launcher into the venv |
| `scripts/test_cpu.sh` | `scripts/test_cpu.sh` | **Forces** `CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=1` | `unittest discover` over `tests/` — "Never expose server GPUs to development tests" |
| `scripts/diagnose_exact.sh` | `scripts/diagnose_exact.sh [run] [output]` | Forces CPU, single-thread | Two-arm capacity fit + audit + markdown comparison report |

Sources: [run.sh](/scripts/run.sh#L1-L10), [test_cpu.sh](/scripts/test_cpu.sh#L1-L9), [diagnose_exact.sh](/scripts/diagnose_exact.sh#L1-L8)

## Operational Conventions

Three rules recur across the runbook and CLI design. **First, GPU selection is the user's responsibility**: export `CUDA_VISIBLE_DEVICES` yourself before any `--device cuda` command; use `CUDA_VISIBLE_DEVICES=''` to force CPU. **Second, outputs are write-once**: existing output directories are refused, checkpoints are rolling-then-final without training resume (intermediate state replaces one `latest.pt` atomically; only final `checkpoint.pt` remains), so reruns always need a fresh directory. **Third, expensive stages are user-launched**: only small CPU correctness checks run during development; all ProGen-loading commands are initiated deliberately by a researcher.

Sources: [runbook.md](/docs/runbook.md#L56-L67), [runbook.md](/docs/runbook.md#L20-L24), [\_\_main\_\_.py](/src/stability_gfn/__main__.py#L17-L18), [README.md](/docs/README.md#L21-L24)

> [!TIP]
> Exit codes are meaningful: `0` success, `1` doctor environment failure, `2` failed `run` experiment — useful when chaining scripts that must not proceed past a broken environment.

## Where to Go Next

For a guided first invocation of these commands, follow [Quick Start](2-quick-start). For the JSON schema behind every `--config` flag, see [Configuration Reference](23-configuration-reference). For why the `evaluate-*` recovery family exists and how artifacts flow between runs, read [CPU Replay and Evaluation Recovery](20-cpu-replay-and-evaluation-recovery) and [Artifacts and Provenance Management](19-artifacts-and-provenance-management). The discipline behind `--check-only` preflights and paired-repeat gates is covered in [Experiment Protocol Discipline](16-experiment-protocol-discipline).
