

This page documents how FlexBind orchestrates a full training experiment: from configuration loading, through validation-set construction, into the per-seed training loop, and finally the early-stopping and checkpoint-selection logic that decides *which* model gets tested. The pipeline lives primarily in `scripts/train.py`, with the early-stopping signal supplied by `scripts/evaluate.py` and the data plumbing by `scripts/dataset.py`. We focus on control flow, stopping semantics, and the checkpoint lifecycle — the loss functions and uncertainty-weighting theory behind the training objective are covered in [Asymmetric Focal Loss](14-asymmetric-focal-loss) and [Uncertainty-Based Task Weighting](15-uncertainty-based-task-weighting).

## Pipeline Architecture at a Glance

The pipeline is a three-layer orchestration. `main()` handles configuration, validation-set construction, and the outer seed loop; `run_seed()` owns the complete lifecycle of one training run (init → epoch loop → early stopping → checkpoint enrichment → test scoring); and `train_one_epoch()` executes a single optimization pass. This layering means each seed produces a fully independent, self-contained result — there is no shared state between seeds beyond the frozen validation split.

```mermaid
flowchart TB
    A["main(): load YAML config<br/>+ apply CLI overrides"] --> B["Snapshot: config_used.yaml"]
    B --> C{"--val_npz_path given?"}
    C -->|yes| D["Benchmark-defined validation files"]
    C -->|no| E["split_ids(): fixed random split<br/>val_ratio 0.1, split_seed 42"]
    D --> F["Outer loop: one run per seed<br/>(10 default seeds)"]
    E --> F
    F --> G["run_seed(seed): set_seed →<br/>FlexBind + criterion + AdamW"]
    G --> H["Epoch loop (max_epochs 100)"]
    H --> I["train_one_epoch(): per-task loss →<br/>uncertainty weights → clip → step"]
    I --> J["collect_predictions() on validation"]
    J --> K["mean_aupr() = stopping signal"]
    K --> L{"val AUPR &gt; best?"}
    L -->|yes| M["Save best.pt,<br/>patience reset to 10"]
    L -->|no| N["patience −= 1"]
    M --> O{"max_epochs reached?"}
    N --> P{"patience exhausted?"}
    P -->|yes| Q["Early stop; log best epoch"]
    O -->|yes| Q
    P -->|no| H
    O -->|no| H
    Q --> R["Reload best.pt →<br/>freeze F1-max thresholds on validation"]
    R --> S["Score test set once →<br/>results.json, test_predictions.pkl"]
    S --> T["summarize(): cross-seed mean ± SD → summary.json"]
```

The module interaction is deliberately one-directional: `train.py` imports helpers from `dataset.py` (data access) and `evaluate.py` (prediction collection and metric computation), but never the reverse. This keeps the training loop free of metric implementation details and makes the evaluation utilities independently reusable via the `evaluate.py` CLI.

```mermaid
flowchart LR
    subgraph Train["scripts/train.py"]
        main["main()"] --> rs["run_seed()"]
        rs --> toe["train_one_epoch()"]
        rs --> sm["summarize()"]
    end
    subgraph Data["scripts/dataset.py"]
        si["split_ids()"]
        bl["build_loader()"]
    end
    subgraph Eval["scripts/evaluate.py"]
        cp["collect_predictions()"]
        ma["mean_aupr()"]
        st["select_thresholds()"]
        ep["evaluate_predictions()"]
    end
    main --> si
    main --> bl
    rs --> cp
    rs --> ma
    rs --> st
    rs --> ep
```

Sources: [train.py](/scripts/train.py#L170-L241), [train.py](/scripts/train.py#L88-L149), [evaluate.py](/scripts/evaluate.py#L82-L145), [dataset.py](/scripts/dataset.py#L29-L36)

## Configuration Surface and CLI Overrides

All loop-control hyperparameters live in the `optim:` block of `configs/default_config.yaml` and can be overridden per-invocation without editing the YAML — `main()` deep-copies the config and overwrites any key whose CLI flag was supplied. The effective configuration is snapshotted to `checkpoints/<name>/config_used.yaml` together with the raw argparse namespace, so every experiment directory is a self-describing record of exactly what was run.

| Parameter | Default | Role in the training loop |
|---|---|---|
| `lr` | `0.0001` | AdamW learning rate |
| `weight_decay` | `0.01` | Decay applied to **model parameters only** — the uncertainty σ parameters sit in a separate optimizer group with `weight_decay: 0.0`, since decay would pull σₜ toward 1 and defeat the uncertainty weighting |
| `batch_size` | `32` | Shared by train, validation, and test loaders |
| `max_epochs` | `100` | Hard upper bound on the epoch loop |
| `patience` | `10` | Consecutive non-improving epochs tolerated before stopping |
| `grad_clip` | `1.0` | Global-norm clipping over **both** model and criterion parameters |

| CLI flag | Overrides | Notes |
|---|---|---|
| `--seeds` | `random_seeds` | Space-separated int list; defaults to the 10 seeds in config |
| `--lr` | `optim.lr` | |
| `--weight_decay` | `optim.weight_decay` | |
| `--batch_size` | `optim.batch_size` | |
| `--max_epochs` | `optim.max_epochs` | |
| `--patience` | `optim.patience` | |
| `--plot` | — | Enables per-task PR-curve PNGs after test scoring |

The seeds themselves — `[42, 1234, 2023, 2024, 777, 888, 999, 1111, 2222, 3333]` — drive the outer loop, with the statistical aggregation over them handled by [Multi-Seed Reproducibility Protocol](17-multi-seed-reproducibility-protocol).

Sources: [default_config.yaml](/configs/default_config.yaml#L1-L4), [default_config.yaml](/configs/default_config.yaml#L26-L32), [train.py](/scripts/train.py#L170-L211), [train.py](/scripts/train.py#L97-L100), [train.py](/scripts/train.py#L77-L79)

## Validation Set Strategy: Two Modes, One Fixed Split

Before any seed runs, the pipeline must decide where the early-stopping signal comes from. Two mutually exclusive modes exist. **Explicit mode** activates when `--val_npz_path` plus all four `--val_*_txt` label files are passed: the validation set is whatever the benchmark defines, and the argument parser errors out if any of the four label files is missing. **Implicit mode** (the default) draws a random 10% of training proteins (`val_ratio: 0.1`) as validation.

The critical property of implicit mode is that the split is computed once in `main()` and shared by every subsequent seed. `split_ids()` seeds a NumPy `RandomState` with the fixed `split_seed: 42` — deliberately *not* the per-model seed — then shuffles the ID indices deterministically. A guard ensures at least one validation protein exists even for tiny datasets. Because the validation partition is identical across all ten model seeds, the early-stopping trajectories are directly comparable: differences in `best_epoch` or `val_mean_aupr` between seeds reflect model stochasticity alone, not differing validation compositions.

| Mode | Trigger | Validation source | Comparability guarantee |
|---|---|---|---|
| Explicit | `--val_npz_path` + 4 label files | Separate benchmark-defined `.npz` | Identical across seeds by construction |
| Implicit (default) | Omitted | Random 10% of training `.npz` | Fixed via `split_seed 42` (independent of model seed) |

Additionally, each seed's training loader receives its own `torch.Generator` seeded with the model seed, so batch ordering shuffles reproducibly per run, while validation and test loaders never shuffle.

> [!TIP]
> The `split_seed`/model-seed decoupling is the linchpin of the whole experiment design: one line — `split_ids(..., cfg["split_seed"])` computed *outside* the seed loop — guarantees all ten runs are evaluated against the same validation proteins, making cross-seed variance a pure measure of training stochasticity.

Sources: [train.py](/scripts/train.py#L219-L236), [dataset.py](/scripts/dataset.py#L29-L36), [dataset.py](/scripts/dataset.py#L131-L141), [default_config.yaml](/configs/default_config.yaml#L3-L4)

## The Epoch Cycle: Training Pass and Validation Pass

Each epoch alternates two phases. The **training pass** (`train_one_epoch`) runs the model in train mode over the shuffled training loader: for every batch it computes four per-task logits from the padded embeddings and mask, masks out padded and unlabelled residues (`M & (Y > -50)`), computes the asymmetric focal loss per task, aggregates them through `UncertaintyWeightedLoss`, backpropagates, optionally clips gradients at norm 1.0, and steps AdamW. Loss terms themselves are detailed in [Asymmetric Focal Loss](14-asymmetric-focal-loss) and [Uncertainty-Based Task Weighting](15-uncertainty-based-task-weighting).

The **validation pass** then runs `collect_predictions()` with the loss gammas supplied, which puts the model in eval mode under `torch.no_grad()`, stores per-protein probability/label arrays trimmed to true sequence length via the mask, and accumulates mean per-task validation loss. From these predictions the early-stopping signal is derived by `mean_aupr()`: micro-averaged AUPR is computed per task over pooled residues (labelled positions only), and the values are averaged over tasks that contain both classes.

Every epoch appends a history record — `train_loss`, `val_mean_aupr`, `val_task_loss`, and the current σ values — to a list that is ultimately serialized inside `results.json`, giving you a complete training curve for post-hoc analysis without needing to re-run anything.

Sources: [train.py](/scripts/train.py#L57-L85), [train.py](/scripts/train.py#L109-L117), [evaluate.py](/scripts/evaluate.py#L82-L111), [evaluate.py](/scripts/evaluate.py#L139-L145)

## Early Stopping Mechanics

The stopping logic is a compact improvement-tracking state machine initialized at `best_aupr = -inf`, `best_epoch = 0`, `patience_left = patience`. After each validation pass, exactly one of two things happens:

1. **Improvement**: if `val_aupr` is finite and strictly greater than the best seen so far, the triple `(best_aupr, best_epoch, patience_left)` is updated, patience resets to its full value, and the checkpoint is immediately written to `checkpoints/<name>/seed<seed>/best.pt`. Note the *full reset* semantics — patience is not decremented gradually on improvements; any improvement buys a fresh window of 10 epochs.
2. **No improvement**: patience decrements by 1; when it reaches 0, the loop breaks and the pipeline logs which epoch was best.

Two subtle guards make this robust. First, the improvement condition requires `np.isfinite(val_aupr)`: a pathological validation fold where some task has only one class produces NaN AUPR, and without this guard a NaN would fail every `>` comparison (silently behaving like "never improve") *or* — under different ordering — corrupt `best_aupr`. Second, because improvement requires strict inequality against a value initialized at `-inf`, the very first epoch always triggers a save, guaranteeing `best.pt` exists before the post-training reload step.

```mermaid
flowchart TB
    S["Validate: collect_predictions<br/>→ mean_aupr"] --> F{"np.isfinite(val_aupr)<br/>and val_aupr &gt; best_aupr?"}
    F -->|yes| I["best_aupr ← val_aupr<br/>best_epoch ← epoch<br/>patience_left ← patience (full reset)<br/>torch.save best.pt"]
    F -->|no| D["patience_left −= 1"]
    D --> E{"patience_left ≤ 0?"}
    E -->|yes| X["Break: early stop,<br/>log best epoch"]
    E -->|no| C["Continue to next epoch"]
    I --> C
```

**Why mean validation AUPR as the stopping metric?** AUPR is threshold-free and far more informative than accuracy under the extreme class imbalance typical of binding-site prediction, where negatives dominate by orders of magnitude. Pooling residues micro-style means the signal reflects per-residue discrimination, and averaging over the four tasks prevents a single easy task from masking stagnation in the others. Metric definitions live in [Micro-Averaged Metrics](19-micro-averaged-metrics); a supplementary significance view of these checkpoints is covered in [Paired Bootstrap Significance Test](20-paired-bootstrap-significance-test).

Sources: [train.py](/scripts/train.py#L106-L128), [evaluate.py](/scripts/evaluate.py#L38-L49), [evaluate.py](/scripts/evaluate.py#L139-L145)

## The Checkpoint Contract: A Mutable Artifact

The checkpoint `best.pt` is best understood as an artifact with two lifecycle stages — the same file path is written twice with *enriching* semantics rather than replaced.

**Stage 1 — during training**: every improvement writes a dict containing `model_state` (weights), `loss_state` (the uncertainty σ parameters), `model_config` (the constructor kwargs needed to rebuild the architecture), plus provenance fields `epoch`, `seed`, and the winning `val_mean_aupr`.

**Stage 2 — after stopping**: once the loop terminates, `run_seed()` reloads the checkpoint, recomputes validation predictions with the restored weights, derives per-task F1-maximizing thresholds via `select_thresholds()`, injects them as a new `thresholds` key, and re-saves the file. The downstream loader `load_flexbind()` detects the `"model_state"` key, restores the architecture from the embedded `model_config`, and returns the model together with its thresholds — so any consumer of the checkpoint gets the exact operating point chosen during training with zero re-derivation.

| Key | After epoch improvement (Stage 1) | After threshold freeze (Stage 2) |
|---|---|---|
| `model_state` | ✓ | ✓ |
| `loss_state` (σ parameters) | ✓ | ✓ |
| `model_config` | ✓ | ✓ |
| `epoch` / `seed` / `val_mean_aupr` | ✓ | ✓ |
| `thresholds` | — | ✓ (per-task F1-max, computed on validation) |

> [!TIP]
> Because Stage 2 *re-saves* the same path, re-running the training script past early stopping is idempotent for the checkpoint's final state — but the thresholds inside `best.pt` are always the ones derived from validation predictions of the *best* weights, never the final-epoch weights. This is why `load_flexbind()` can confidently trust an embedded `thresholds` key.

Sources: [train.py](/scripts/train.py#L106-L107), [train.py](/scripts/train.py#L119-L123), [train.py](/scripts/train.py#L130-L136), [evaluate.py](/scripts/evaluate.py#L130-L132), [evaluate.py](/scripts/evaluate.py#L190-L201)

## Threshold Freezing and Test Scoring: The No-Leakage Boundary

The entire post-stopping sequence enforces one discipline: **the test set is touched exactly once, and never influences any tunable quantity**. After reloading the best weights, thresholds are selected exclusively on validation predictions — for each task, the checkpoint sweeps the full precision-recall curve and keeps the threshold that maximizes F1. Only then is `collect_predictions()` run on the test loader, and `evaluate_predictions()` scores it at those frozen validation thresholds, producing AUPR, F1max, AUROC (threshold-free) alongside Precision, Recall, and MCC at the fixed operating point.

The standalone `evaluate.py` CLI completes this contract: given only a checkpoint path and a new test set, it reconstructs the model via `load_flexbind()`, uses the embedded thresholds, and falls back to a default of 0.5 with a warning if none are present. This makes cross-dataset evaluation (e.g., scoring a DP93-trained checkpoint on DP94) a single command with no access to the original validation data.

The per-seed run then serializes everything needed for later analysis: `results.json` carries the seed, `best_epoch`, validation AUPR, thresholds, full test metrics, and the per-epoch training history; `test_predictions.pkl` stores raw per-protein probabilities and labels for downstream bootstrapping.

Sources: [train.py](/scripts/train.py#L130-L142), [train.py](/scripts/train.py#L144-L149), [evaluate.py](/scripts/evaluate.py#L42-L49), [evaluate.py](/scripts/evaluate.py#L204-L235), [evaluate.py](/scripts/evaluate.py#L219-L222)

## Cross-Seed Aggregation and Output Artifacts

After the seed loop completes, `summarize()` collects the per-seed test results and reduces them to mean ± SD (with `ddof=1` sample standard deviation, falling back to 0.0 for single-seed runs) for every task–metric cell, while retaining the raw per-seed values in `summary.json` — the input format consumed by the bootstrap significance machinery of [Paired Bootstrap Significance Test](20-paired-bootstrap-significance-test). A formatted ASCII table is logged for immediate inspection.

| Artifact | Location | Contents |
|---|---|---|
| `config_used.yaml` | `checkpoints/<name>/` | Effective config + full argparse namespace |
| `best.pt` | `checkpoints/<name>/seed<seed>/` | Weights, σ state, model config, best epoch, validation AUPR, frozen thresholds |
| `results.json` | `checkpoints/<name>/seed<seed>/` | Best epoch, validation AUPR, thresholds, test metrics, epoch history |
| `test_predictions.pkl` | `checkpoints/<name>/seed<seed>/` | Per-protein probabilities/labels + thresholds |
| `summary.json` | `checkpoints/<name>/` | Cross-seed mean ± SD per task and metric |
| `pr_<task>_test.png` | optional | PR curves when `--plot` is passed |

Sources: [train.py](/scripts/train.py#L152-L167), [train.py](/scripts/train.py#L230-L240)

## Where to Go Next

To understand *what* is being optimized inside the epoch cycle, read the loss machinery: [Asymmetric Focal Loss](14-asymmetric-focal-loss) for the per-task objective and [Uncertainty-Based Task Weighting](15-uncertainty-based-task-weighting) for the σ parameters stored in every checkpoint. For how the ten-seed protocol that wraps this pipeline delivers reproducible statistics, continue to [Multi-Seed Reproducibility Protocol](17-multi-seed-reproducibility-protocol); for the metric definitions behind the early-stopping signal and test scores, see [Micro-Averaged Metrics](19-micro-averaged-metrics). The full YAML surface, including model architecture keys, is indexed in [Configuration Reference](7-configuration-reference).