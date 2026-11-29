
Single training runs of FlexBind — like any deep learning model — are subject to stochasticity from weight initialization, dropout sampling, and mini-batch ordering. This page documents the protocol that converts that stochasticity into a measured, reported quantity: the full training pipeline is executed over **10 independent random seeds** (by default), and test metrics are aggregated as **mean ± SD** per task. The protocol spans four cooperating mechanisms: deterministic runtime seeding, per-seed orchestration with artifact isolation, variance-aware aggregation, and a matched seed protocol for baselines. All of it is driven from a single entry point, `scripts/train.py`, configured by `configs/default_config.yaml`.

Sources: [default_config.yaml](configs/default_config.yaml#L1-L2), [train.py](scripts/train.py#L1-L14), [README.md](README.md#L50-L55)

## Why Multi-Seed Reporting, and Why *Not* Multiple Splits
The protocol's most consequential design decision is the separation of **two independent seed domains**. The `random_seeds` list controls everything stochastic *inside* a training run (initialization, dropout, batch order), while `split_seed` controls the train/validation partition — and is held **fixed across all model seeds**. When no explicit benchmark validation set is supplied, `split_ids` is invoked once with `cfg["split_seed"]` before the seed loop begins, so every seed trains on exactly the same proteins and validates on exactly the same proteins. The variance reported in the final mean ± SD table therefore reflects **model stochasticity only**, never data-partition stochasticity — the two sources of variance are deliberately never conflated.

Sources: [default_config.yaml](configs/default_config.yaml#L1-L2), [train.py](scripts/train.py#L226-L228), [dataset.py](scripts/dataset.py#L29-L36), [README.md](README.md#L107-L109)

```mermaid
flowchart TB
    subgraph SEEDS["Seed Domain A — model seeds (varies per run)"]
        RS["random_seeds<br/>[42, 1234, 2023, 2024, 777,<br/>888, 999, 1111, 2222, 3333]"]
    end
    subgraph SPLIT["Seed Domain B — split seed (fixed)"]
        SS["split_seed = 42"]
    end
    RS -->|"per seed: weight init,<br/>dropout, batch order"| LOOP
    SS -->|"once, before the loop:<br/>split_ids → (train_ids, val_ids)"| LOOP["Seed loop<br/>run_seed(42) … run_seed(3333)"]
    SPLIT2["test set"] --> EVAL["Per-seed test evaluation"]
    LOOP --> EVAL
    EVAL --> AGG["summarize()<br/>mean ± SD over seeds"]
    AGG --> OUT["summary.json<br/>+ per-seed results.json"]
```

The data flow above makes the causal chain explicit: the split seed produces *one* `(train_ids, val_ids)` pair shared by all ten runs; each model seed produces its own weights and test predictions; aggregation happens strictly downstream, over the per-seed test metrics. Confusing the two domains is the most common misuse of multi-seed protocols, so the repository enforces the separation structurally rather than by convention.

Sources: [default_config.yaml](configs/default_config.yaml#L1-L2), [train.py](scripts/train.py#L226-L237)

## Layer 1: Deterministic Runtime Seeding
Every run begins with `set_seed(seed)`, which pins **all four RNG backends** that influence the pipeline and additionally disables cuDNN's non-deterministic kernel autotuning. This function is called once at the top of `run_seed` — *before* model construction — so the default PyTorch weight initialization of `FlexBind` and `UncertaintyWeightedLoss` draws from a freshly-seeded global RNG, making each seed's initialization reproducible.

Sources: [train.py](scripts/train.py#L43-L49), [train.py](scripts/train.py#L88-L95)

| RNG surface | API pinned | Purpose in this pipeline |
|---|---|---|
| Python built-ins | `random.seed` | Any incidental `random` use |
| NumPy | `np.random.seed` | Global NumPy draws |
| PyTorch (CPU) | `torch.manual_seed` | Weight init, dropout masks |
| PyTorch (all GPUs) | `torch.cuda.manual_seed_all` | CUDA-side init and kernels |
| cuDNN | `deterministic=True`, `benchmark=False` | Forces deterministic convolution kernels; trades autotuned speed for run-to-run bit-stability |

Sources: [train.py](scripts/train.py#L43-L49)

> [!TIP]
> Because `set_seed` runs immediately before `FlexBind(**cfg["model"])` in `run_seed`, the seed determines the exact initial weights. Re-running with the same seed reproduces the same checkpoint trajectory — this is what makes the per-seed artifacts (`best.pt`) auditable rather than merely re-runnable.

**Batch ordering is seeded through a separate channel**: the training `DataLoader` receives a dedicated `torch.Generator` seeded with the model seed (`gen.manual_seed(seed)` in `build_loader`), so the shuffle order is reproducible per seed *and* independent of the global RNG stream. Validation and test loaders are built with `shuffle=False` and no seed at all — their iteration order is deterministic by construction. This design prevents the seeded shuffle from consuming entropy that weight init or dropout would otherwise draw from, keeping the two concerns from interfering.

Sources: [train.py](scripts/train.py#L230-L237), [dataset.py](scripts/dataset.py#L131-L140)

## Layer 2: Per-Seed Orchestration and Artifact Isolation
`main()` reads the seed list — CLI override if given, otherwise the config value — snapshots the *effective* configuration (including the resolved seed list and all CLI args) into `checkpoints/<name>/config_used.yaml`, then executes `run_seed` **sequentially** for each seed. Each run is fully isolated: it creates its own output directory, instantiates fresh `FlexBind` and `UncertaintyWeightedLoss` objects, trains with early stopping on validation mean AUPR, reloads the best checkpoint, fixes thresholds on validation, and evaluates once on the test set. No state is carried between seeds except the accumulating `results` list.

Sources: [train.py](scripts/train.py#L205-L211), [train.py](scripts/train.py#L230-L237), [train.py](scripts/train.py#L88-L92)

```mermaid
flowchart TD
    A["main(): seeds = args.seeds ∥ cfg.random_seeds"] --> B["Write config_used.yaml snapshot<br/>(effective seeds + args)"]
    B --> C["seed loop (sequential)"]
    C --> D["set_seed(seed)"]
    D --> E["Fresh FlexBind + UncertaintyWeightedLoss<br/>optimizer excludes σ from weight decay"]
    E --> F["Train with early stopping<br/>(validation mean AUPR, patience 10)"]
    F --> G["Reload best.pt → thresholds<br/>from validation → test evaluation"]
    G --> H["Artifacts:<br/>best.pt • results.json • test_predictions.pkl"]
    H -->|"append result"| C
    C -->|"all seeds done"| I["summarize(results) → summary.json<br/>mean ± SD table"]
```

Every seed emits three artifacts under its own directory, and each checkpoint self-describes its provenance — the saved dict includes an explicit `"seed"` field alongside model state, loss state, model config, epoch, and validation score. This means any `best.pt` can be traced back to its seed without consulting the directory name.

Sources: [train.py](scripts/train.py#L140-L147), [train.py](scripts/train.py#L121-L123)

| Artifact | Path | Contents relevant to the protocol |
|---|---|---|
| Checkpoint | `checkpoints/<name>/seed<k>/best.pt` | `model_state`, `loss_state`, `model_config`, `epoch`, **`seed`**, `val_mean_aupr`, later `thresholds` |
| Per-seed report | `checkpoints/<name>/seed<k>/results.json` | `seed`, `best_epoch`, `val_mean_aupr`, `thresholds`, `test` metrics, full per-epoch `history` |
| Per-seed predictions | `checkpoints/<name>/seed<k>/test_predictions.pkl` | Per-protein probabilities + labels + thresholds (consumable by the bootstrap test) |
| Cross-seed summary | `checkpoints/<name>/summary.json` | Seed list + per-task per-metric `mean` / `sd` / raw `values` |

Sources: [train.py](scripts/train.py#L121-L147), [train.py](scripts/train.py#L158-L162)

## Layer 3: Statistical Aggregation — Mean ± SD
The `summarize` function is the protocol's statistical endpoint. For each of the four tasks and each of the six metrics (`AUPR`, `F1max`, `AUROC`, `Precision`, `Recall`, `MCC`), it stacks the per-seed values and reports `np.nanmean` and `np.nanstd` with **`ddof=1`** — the sample standard deviation (Bessel-corrected), which is the unbiased estimator appropriate for a finite sample of runs; with a single seed it degrades gracefully to `0.0`. Three properties are worth noting for downstream consumers: aggregation is **NaN-tolerant** (a metric undefined for a degenerate task in one seed does not corrupt the others); the **raw per-seed values are preserved** in `summary.json` under each metric's `values` array, so any alternative statistic (confidence intervals, min/max, outlier rejection) can be recomputed post hoc without re-training; and the printed table renders each cell as `mean±SD` at four decimal places.

Sources: [train.py](scripts/train.py#L152-L167), [train.py](scripts/train.py#L239-L240), [evaluate.py](scripts/evaluate.py#L43-L44)

> [!TIP]
> The `values` arrays inside `summary.json` are the durable record of the protocol: even if you later decide to report medians or 95% CIs instead of mean ± SD, the original per-seed numbers are already on disk — no seed sweep needs to be repeated.

## Extending the Protocol to Baselines
The seed protocol is defined symmetrically for comparison methods, which is what makes the resulting mean ± SD columns directly comparable. Methods **with public training code** are re-trained from scratch on the same training sets and splits, evaluated over the **same 10 seeds from `random_seeds`**, and reported as mean ± SD — identical treatment to FlexBind. Methods **without public training code** (web-server predictors) cannot be seed-averaged and are reported as **single-run** results instead. This two-tier policy is explicit rather than incidental: it prevents an unfair variance comparison between an averaged column and a single-shot column.

Sources: [baseline_instructions.md](baseline/baseline_instructions.md#L13-L17)

| Baseline category | Seed treatment | Rationale |
|---|---|---|
| Public training code available | Same 10 seeds (`configs/default_config.yaml → random_seeds`), mean ± SD | Identical stochasticity budget as FlexBind |
| Web server / released predictor only | Single run, no variance reported | Seed sweep impossible without training code |

Sources: [baseline_instructions.md](baseline/baseline_instructions.md#L15-L17)

## Interaction with the Significance Test
The multi-seed protocol and the paired bootstrap significance test ([Paired Bootstrap Significance Test](20-paired-bootstrap-significance-test)) are **deliberately orthogonal** mechanisms addressing different statistical questions. The bootstrap compares FlexBind against a second method using one representative seed's prediction file — `run_baselines.sh` defaults to `checkpoints/DP81/seed42/test_predictions.pkl` — and resamples *proteins* (not seeds) with replacement, computing paired one-sided p-values per metric. Critically, the bootstrap has **its own** resampling seed (`seed=0` default, fed to a dedicated `np.random.RandomState`), so the significance result itself is reproducible independent of any model seed. The two layers answer, respectively: "how much does training stochasticity move the metric?" and "is the difference to method B larger than protein-sampling noise?" — neither substitutes for the other.

Sources: [run_baselines.sh](baseline/run_baselines.sh#L6-L12), [bootstrap_test.py](scripts/bootstrap_test.py#L55-L71), [bootstrap_test.py](scripts/bootstrap_test.py#L74-L85)

## Customizing the Seed Sweep
The protocol is parameterized for practical compute budgets. The default 10-seed sweep runs whenever `--seeds` is omitted; passing an explicit list overrides the config — the canonical example is `--seeds 42` for a single fast run, matching the paths used in the README's evaluation and bootstrap examples. Whatever list you pass is written into the `config_used.yaml` snapshot, so the *effective* protocol of any historical run is always recoverable from its output directory. Note that seeds run **sequentially within one process**; there is no built-in parallelism, so large sweeps are parallelized externally by launching separate `train.py` processes with disjoint `--seeds` lists and distinct `--out_dir` values.

Sources: [train.py](scripts/train.py#L192), [train.py](scripts/train.py#L205-L211), [train.py](scripts/train.py#L230-L237)

## Module Interaction Map
The protocol distributes responsibility across exactly four modules, with no hidden coupling:

| Module | Protocol responsibility |
|---|---|
| `configs/default_config.yaml` | Declares the seed list (`random_seeds`) and the held-fixed `split_seed` |
| `scripts/dataset.py` | `split_ids` (deterministic split via `np.random.RandomState(split_seed)`); `build_loader` (per-seed `torch.Generator` for shuffle) |
| `scripts/train.py` | `set_seed` (runtime determinism); `run_seed` (isolation); `summarize` (mean ± SD); `main` (orchestration + config snapshot) |
| `scripts/evaluate.py` | Metric names and computation (`METRIC_NAMES`) consumed by the aggregator |
| `scripts/bootstrap_test.py` | Downstream significance with its own independent resampling seed |

Sources: [default_config.yaml](configs/default_config.yaml#L1-L2), [dataset.py](scripts/dataset.py#L29-L36), [dataset.py](scripts/dataset.py#L131-L140), [train.py](scripts/train.py#L43-L49), [train.py](scripts/train.py#L152-L167), [bootstrap_test.py](scripts/bootstrap_test.py#L55-L71)

## Where to Go Next
The seed protocol sits between training mechanics and statistical evaluation in the catalog. To understand *what is being averaged* — the early-stopping criterion and checkpoint selection that each seed runs through — read [Training Pipeline & Early Stopping](16-training-pipeline-and-early-stopping). For how the aggregated metrics themselves are computed (micro-averaging over pooled residues), see [Micro-Averaged Metrics](19-micro-averaged-metrics). To understand how a single seed's predictions feed the significance machinery mentioned above, continue to [Paired Bootstrap Significance Test](20-paired-bootstrap-significance-test), and for the full two-tier comparison policy against published methods, see [Baseline Comparison Protocol](21-baseline-comparison-protocol).
