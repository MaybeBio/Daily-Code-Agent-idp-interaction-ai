

This page gets a beginner from a fresh clone to a working, verified environment, and then through the project's two canonical execution modes: a **tiny CPU smoke run** for development checks and a **user-initiated GPU experiment** for real science. The repository trains a GFlowNet to guide ProGen2 toward specified properties of intrinsically disordered regions (IDRs), jointly adapting ProGen's final transformer block and a guidance head while the original ProGen stays frozen as the reward reference. Everything here is command-driven: one launcher script, one Python module, one convention (`--check-only` before any GPU work).

Sources: [README.md](README.md#L1-L9), [pyproject.toml](pyproject.toml#L6-L11)

## Prerequisites and Installation

The project requires **Python 3.10+** and pins its scientific stack to exact versions, so a virtual environment is mandatory — the launcher explicitly executes `$project_root/.venv/bin/python`. Create that `.venv` at the repository root, then install the package in editable mode. If you plan to score IDR disorder (the current research focus), also install the `idr` extra, which pulls `metapredict`, `protfasta` and `getSequence`.

```bash
git clone <repository-url> progen-gflownets-v1
cd progen-gflownets-v1
python3.10 -m venv .venv
source .venv/bin/activate
pip install -e ".[idr]"
```

| Extra group | Contents | Needed for |
|---|---|---|
| core (always installed) | `numpy==1.26.4`, `torch==2.6.0`, `transformers==4.27.4`, `tokenizers==0.13.3`, `biopython==1.86` | pipeline, training, tests |
| `idr` | `metapredict==3.0.2`, `protfasta==0.1.26`, `getSequence==3.0.1` | disorder prediction and IDR reward scoring |
| `dev` | `ruff==0.14.0` | linting only |

Sources: [pyproject.toml](pyproject.toml#L10-L16), [scripts/run.sh](scripts/run.sh#L9-L10)

## Verify Your Installation (CPU-Only, Always Safe)

Development verification never touches GPUs — `scripts/test_cpu.sh` hides all CUDA devices (`CUDA_VISIBLE_DEVICES=""`), forces single-threaded math (`OMP_NUM_THREADS=1`), and runs the full `tests/` suite. This is the project's declared development check and the fastest signal that your environment is correct.

```bash
scripts/test_cpu.sh
```

A second, lighter check is the `doctor` subcommand, which performs CPU-only environment and file readiness checks against a chosen configuration — useful after cloning or before pointing a config at new data.

```bash
scripts/run.sh doctor --config configs/exact.json
```

Sources: [scripts/test_cpu.sh](scripts/test_cpu.sh#L1-L9), [src/stability_gfn/__main__.py](src/stability_gfn/__main__.py#L42-L44)

## Understand the Launcher

Every command goes through `scripts/run.sh`, which wraps `.venv/bin/python -m stability_gfn` and sets the environment the code expects: `PYTHONPATH` pointed at `src`, deterministic cuBLAS (`CUBLAS_WORKSPACE_CONFIG=:4096:8`), tokenizer parallelism disabled, and a repo-local matplotlib cache. Note that it **preserves any `CUDA_VISIBLE_DEVICES` you set yourself** — GPU selection is always yours.

An important convention: the CLI resolves all relative paths (configs, data, outputs) from the **project root**, not your shell's current directory (`project_path` in `pipeline.py`), so commands behave identically no matter where you invoke them. In practice, run everything from the repository root.

| Environment variable | Set to | Purpose |
|---|---|---|
| `PYTHONPATH` | `<repo>/src` | makes `stability_gfn` importable |
| `CUBLAS_WORKSPACE_CONFIG` | `:4096:8` | deterministic CUDA GEMMs |
| `TOKENIZERS_PARALLELISM` | `false` | quiet, deterministic tokenization |
| `CUDA_VISIBLE_DEVICES` | *yours, preserved* | explicit GPU selection |

Sources: [scripts/run.sh](scripts/run.sh#L1-L10), [src/stability_gfn/pipeline.py](src/stability_gfn/pipeline.py#L31-L37), [README.md](README.md#L50-L53)

## The Command Landscape at a Glance

The CLI exposes dozens of subcommands, but they all follow four reusable patterns, so learning four shapes covers everything. **Preparation** commands build immutable data; `run` trains and evaluates a core experiment; **experiment** commands (the `idr-*` family) each pair with an `evaluate-idr-*` recovery command; and `--check-only` turns almost any GPU command into a read-only CPU input audit.

| Pattern | Example | What happens |
|---|---|---|
| Environment/test | `scripts/test_cpu.sh` | full unit suite, GPU hidden |
| Readiness check | `scripts/run.sh doctor --config configs/exact.json` | CPU-only file/config readiness |
| Smoke run | `scripts/run.sh run --config configs/exact.json --output runs/smoke-exact --device cpu --smoke` | tiny fixture train + evaluation |
| Data preparation | `scripts/run.sh prepare` · `scripts/run.sh prepare-idr --output data/processed/idr-reference-v1` | build local task / IDR panel |
| Read-only preflight | `CUDA_VISIBLE_DEVICES='' scripts/run.sh idr-success-bonus --check-only` | verifies inputs, runs no model |
| Real experiment | `scripts/run.sh idr-success-bonus --output runs/idr-success-bonus-v1 --device cuda` | train, generate, score, report |
| Evaluation recovery | `scripts/run.sh evaluate-idr-success-bonus --run runs/... --output runs/...-eval` | CPU re-scoring, no ProGen load |

Sources: [src/stability_gfn/__main__.py](src/stability_gfn/__main__.py#L14-L100), [src/stability_gfn/__main__.py](src/stability_gfn/__main__.py#L200-L397), [docs/runbook.md](docs/runbook.md#L37-L47)

```mermaid
graph LR
    A["configs/*.json"] --> B["scripts/run.sh<br/>(venv + env vars)"]
    B --> C["stability_gfn CLI<br/>__main__.py"]
    C -->|prepare| D["data/processed/*<br/>immutable panels"]
    C -->|run| E["pipeline.run_experiment"]
    C -->|idr-*| F["idr experiment modules"]
    E --> G["FrozenProGen backbone<br/>(backbone.py)"]
    E --> H["TB / supervised training<br/>(training.py)"]
    F --> I["metapredict reward scoring<br/>(CPU)"]
    G --> H
    H --> J["runs/&lt;name&gt;/<br/>report.md · metrics.json · checkpoints"]
    I --> J
```

The diagram shows the one-directional flow: JSON configs in, verified artifacts out. The backbone is loaded **frozen** from a local checkpoint, training only ever saves learned head/block weights (never a duplicate pretrained checkpoint), and all report generation lands in the run directory you name with `--output`.

Sources: [src/stability_gfn/backbone.py](src/stability_gfn/backbone.py#L13-L56), [src/stability_gfn/pipeline.py](src/stability_gfn/pipeline.py#L137-L139), [docs/runbook.md](docs/runbook.md#L26-L31)

## Your First Run: CPU Smoke Mode

Before any real experiment, run the built-in smoke fixture. Passing `--smoke` swaps your configuration for a **bounded fixture that overrides costs — it never pretends to satisfy scientific gates**. It keeps the real ProGen code path (a tiny random 2-layer model, not real weights) and completes in seconds on CPU, making it the ideal first-run sanity check for a beginner.

```bash
scripts/run.sh run --config configs/exact.json --output runs/smoke-exact --device cpu --smoke
```

| Setting | Full config (`exact.json`) | Smoke fixture |
|---|---|---|
| seeds | `[0, 1, 2]` | `[0]` |
| hidden_size | 128 | 32 |
| training steps | 2000 | 20 |
| batch_size | 64 | 16 |
| supervised rollouts | 4096 | 32 |
| evaluation raw/selected/pool | 256 / 32 / 1024 | 16 / 4 / 32 |

The smoke run exercises the same pipeline stages as a real one — config validation, backbone freeze checks (cached vs. full-forward alignment must match within tolerance, and the model must remain frozen and in eval mode), training, and evaluation — so a green smoke run means the machinery is sound. Configuration validation also runs on every launch and rejects contradictory settings before any model weights load (e.g., non-distinct seeds, non-positive batch sizes, mismatched reward strength β between arms).

Sources: [src/stability_gfn/pipeline.py](src/stability_gfn/pipeline.py#L77-L90), [src/stability_gfn/pipeline.py](src/stability_gfn/pipeline.py#L92-L113), [src/stability_gfn/pipeline.py](src/stability_gfn/pipeline.py#L39-L75), [configs/exact.json](configs/exact.json#L4-L31), [src/stability_gfn/backbone.py](src/stability_gfn/backbone.py#L57-L60)

## Preparing Data (Optional for a First Look)

The smoke run needs no data. For real work, two preparation commands build the immutable inputs. For the stability lineage, `prepare` audits the Mega-scale CSV (Zenodo release 7992926; a range-downloader in `scripts/fetch_megascale.py` fetches only the ~210 MB member instead of the 1 GB archive and verifies pinned hashes) and creates the `local-v1` task: 653,829 retained rows, 413 eligible parents, a 950/204/204 train/validation/test split with seed 42. For the current IDR focus, `prepare-idr` builds an experimental IDR reference panel from a local DisProt snapshot.

```bash
scripts/run.sh prepare --output data/processed/local-v1
scripts/run.sh prepare-idr --source data/raw/disprot-2026-11-12.json --output data/processed/idr-reference-v1
```

Experiment configs pin the resulting data by SHA-256 manifest hash (`manifest_sha256`), and input identity is re-checked before any model work — so preparation is a one-time, verifiable step.

Sources: [docs/data.md](docs/data.md#L6-L22), [docs/data.md](docs/data.md#L33-L70), [src/stability_gfn/__main__.py](src/stability_gfn/__main__.py#L21-L29), [src/stability_gfn/__main__.py](src/stability_gfn/__main__.py#L864-L875), [configs/idr-baseline.json](configs/idr-baseline.json#L1-L4)

## The ProGen2 Checkpoint Requirement

The model checkpoint is **external to this repository** and loaded strictly from local files — no network downloads. Configs reference it relative to the project root; by default that is a sibling checkout: `../progen-gflownets-test/progen/checkpoints/progen2-medium`. Ensure that directory exists before real runs (the `doctor` command and `--check-only` preflights will tell you). Two hard rules from the loader: GPU may use `float32`, `float16`, or `bfloat16`, but **CPU checks always force `float32`**; and the tokenizer ships vendored inside the package, so no tokenizer setup is needed.

Sources: [configs/exact.json](configs/exact.json#L2-L3), [src/stability_gfn/backbone.py](src/stability_gfn/backbone.py#L13-L56)

## Your First Real Run (GPU, User-Initiated)

Real experiments are **user initiated** by project policy; nothing launches GPUs automatically. The safest first real command is a read-only preflight, which prints a JSON readiness summary (prompts, seeds, trajectory counts) and executes no model:

```bash
CUDA_VISIBLE_DEVICES='' scripts/run.sh idr-success-bonus --check-only
```

When you deliberately choose a GPU, the launcher preserves your selection. The current flagship experiment — matched GFlowNet versus supervised training with a ninefold success bonus — is a one-command reproduction that includes training, fresh generation, scoring, metrics and `report.md`:

```bash
scripts/run.sh idr-success-bonus --output runs/idr-success-bonus-reproduction --device cuda
```

Three operational rules to internalize now: outputs directories are **refused if they already exist** (preserve completed or failed artifacts; pick a fresh path to rerun); checkpoints **do not support training resume** (only one rolling checkpoint during training and one final checkpoint afterward); and if generation completed but scoring failed, recover with the paired CPU command rather than rerunning — e.g. `evaluate-idr-success-bonus --run runs/idr-success-bonus-v1 --output runs/idr-success-bonus-v1-eval` re-scores saved sequences without loading ProGen.

Sources: [README.md](README.md#L50-L56), [docs/runbook.md](docs/runbook.md#L20-L47), [src/stability_gfn/__main__.py](src/stability_gfn/__main__.py#L400-L413)

## Troubleshooting

| Symptom | Likely cause | Fix |
|---|---|---|
| `ModuleNotFoundError: stability_gfn` | invoked `python` directly without launcher | use `scripts/run.sh`, or activate `.venv` |
| ProGen weights `FileNotFoundError` / preload failure | external checkpoint missing at `../progen-gflownets-test/...` | place checkpoint; re-run `doctor --config` |
| `ValueError: CPU checks use float32` | CPU device with non-float32 precision | use `--device cuda` for float16/bfloat16, or float32 |
| Command refuses to start; output path issue | `--output` directory already exists | choose a fresh output path; existing runs are protected |
| Paths resolve unexpectedly | running from another directory | paths resolve from project root; still, run from repo root |
| Suspicious "success" from smoke run | smoke is a bounded fixture | never interpret smoke numbers as scientific gates |
| GPU accidentally used by tests | running tests without the wrapper | always test via `scripts/test_cpu.sh` (hides GPUs) |

Sources: [src/stability_gfn/backbone.py](src/stability_gfn/backbone.py#L48-L49), [docs/runbook.md](docs/runbook.md#L26-L31), [src/stability_gfn/pipeline.py](src/stability_gfn/pipeline.py#L77-L78)

## Project Layout for Newcomers

```
progen-gflownets-v1/
├── scripts/run.sh        # the ONLY launcher you need
├── scripts/test_cpu.sh   # CPU-only development tests
├── configs/              # one JSON per experiment; pinned data hashes
├── src/stability_gfn/    # the package (entry: python -m stability_gfn)
│   ├── pipeline.py       # run_experiment, config validation, smoke fixture
│   ├── backbone.py       # frozen ProGen2 loader + vendored tokenizer
│   ├── idr/              # current IDR experiment implementations
│   └── vendor/progen/    # vendored ProGen model code
├── tests/                # 60+ CPU test modules
└── docs/                 # runbook, protocols, experiment records
```

Sources: [scripts/run.sh](scripts/run.sh#L1-L10), [src/stability_gfn/__main__.py](src/stability_gfn/__main__.py#L1-L13), [docs/README.md](docs/README.md#L1-L24)

## Where to Go Next

You have now verified the environment, run a smoke pipeline, and understand the launch discipline. A suggested reading progression from the catalog: continue to [Research Status and Key Findings](3-research-status-and-key-findings) to learn what the completed experiments actually showed (the matched supervised baseline currently outperforms the GFN at 44.43% vs 38.87% joint success on the charge task), then consult [Command-Line Interface Reference](4-command-line-interface-reference) for the full subcommand surface before your first selected GPU experiment. For deeper understanding, [Architecture Overview](5-architecture-overview) explains the frozen-backbone-plus-guidance-head design, [Configuration Reference](23-configuration-reference) decodes every config key you saw above, [CPU Replay and Evaluation Recovery](20-cpu-replay-and-evaluation-recovery) details the `evaluate-*` recovery pattern, and [Testing Strategy](22-testing-strategy) explains what `scripts/test_cpu.sh` actually guarantees.
