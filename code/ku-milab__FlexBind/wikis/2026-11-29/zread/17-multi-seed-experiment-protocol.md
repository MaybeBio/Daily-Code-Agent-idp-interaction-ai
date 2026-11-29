

Deep learning on imbalanced residue-level tasks is sensitive to initialization luck and batch-order stochasticity — a single run can overstate or understate real performance. FlexBind's protocol addresses this by repeating every experiment across **10 independent random seeds** and reporting only aggregated statistics (mean ± sample SD), so published numbers describe the *expected* behavior of a configuration rather than one fortunate trajectory. This page covers the full lifecycle: how seeds are declared, isolated, executed, and aggregated, and what artifacts each stage produces. Threshold-selection mathematics and significance testing are treated in [Metrics and Threshold Selection](16-metrics-and-threshold-selection) and [Paired Bootstrap Significance Testing](18-paired-bootstrap-significance-testing) respectively.

Sources: [README.md](/README.md#L50-L56), [train.py](/scripts/train.py#L1-L15)

## The Two-Axis Randomness Design

The protocol's central design decision is the **decoupling of data-partition randomness from optimization randomness**. The seed list `random_seeds: [42, 1234, 2023, 2024, 777, 888, 999, 1111, 2222, 3333]` governs everything that *should* vary between runs (weight initialization, dropout draws, training batch order), while a separate, fixed `split_seed: 42` governs the train/validation protein partition. Because `split_ids` uses its own dedicated `np.random.RandomState(split_seed)` instance and is invoked **once in `main()` before the seed loop begins**, all ten seed runs train and validate on byte-identical protein sets.

Sources: [default_config.yaml](/configs/default_config.yaml#L1-L3), [dataset.py](/scripts/dataset.py#L29-L36), [train.py](/scripts/train.py#L226-L228)

This isolation is not incidental — it defines what the reported variance *means*. Since the partition is held constant, the standard deviation in `summary.json` quantifies pure optimization stochasticity; a reader comparing FlexBind's ±SD against a baseline's ±SD knows both numbers exclude split-induced variance, provided the baseline protocol follows the same convention (see [Baseline Comparison Protocol](20-baseline-comparison-protocol)). The validation loader itself is deterministic (`shuffle=False`), and the test set is external and untouched by either axis.

> [!TIP]
> When interpreting `summary.json`, remember that its ±SD is *within-split* variance only. If you re-run the protocol with a different `split_seed`, you change the partition — and the resulting means are no longer comparable to the original summary. Split variance would require a nested loop over `split_seed` values, which this protocol deliberately does not perform.

Sources: [train.py](/scripts/train.py#L152-L167), [dataset.py](/scripts/dataset.py#L131-L140), [evaluate.py](/scripts/evaluate.py#L3-L6)

The concept is easiest to see as a partition of stochastic sources:

```mermaid
graph TD
    subgraph FIXED["Axis 1 — Fixed across all 10 seeds"]
        SPLIT["split_seed = 42<br/>np.random.RandomState(42)<br/>one-time train/val partition"]
        VAL["Validation loader<br/>shuffle = False, no generator"]
        TEST["External test set<br/>never resampled"]
    end
    subgraph VAR["Axis 2 — Varies per seed k ∈ random_seeds"]
        INIT["Weight init + dropout draws<br/>set_seed(k) before model construction"]
        SHUF["Training batch order<br/>torch.Generator().manual_seed(k)"]
    end
    SPLIT --> PART["Identical train/val IDs for every run"]
    INIT --> MODEL["Model instance for seed k"]
    SHUF --> ORDER["Batch sequence for seed k"]
    PART --> RUN["run_seed(k)"]
    MODEL --> RUN
    ORDER --> RUN
    RUN --> BEST["seed&lt;k&gt;/best.pt"]
    TEST --> EVAL["Frozen validation thresholds → test metrics"]
    BEST --> EVAL
```

Sources: [train.py](/scripts/train.py#L88-L104), [train.py](/scripts/train.py#L231-L236)

| Stochastic source | Governing seed | Isolation mechanism |
|---|---|---|
| Train/val protein partition | `split_seed` (fixed at 42) | Dedicated `np.random.RandomState`, executed once before the seed loop |
| Weight initialization, dropout draws | `random_seeds[k]` | `set_seed(seed)` called at the top of `run_seed`, *before* `FlexBind` and criterion construction |
| Training batch order | `random_seeds[k]` | Per-loader `torch.Generator().manual_seed(seed)` — independent of the global RNG |
| cuDNN nondeterminism | None (disabled) | `cudnn.deterministic=True`, `cudnn.benchmark=False` inside `set_seed` |
| Validation/test evaluation order | None | `shuffle=False` loaders; metrics are order-invariant (residues pooled) |

Sources: [dataset.py](/scripts/dataset.py#L131-L140), [train.py](/scripts/train.py#L43-L49)

## Executing the Protocol

The full protocol requires one command — no shell loop needed, because the seed iteration lives inside `train.py`. With no `--seeds` flag, `seeds = args.seeds or cfg["random_seeds"]` selects all ten seeds from the config; passing `--seeds 42` collapses the protocol to a single run for debugging. The loader trio (train/val/test) is rebuilt **inside the seed loop** so the training loader's shuffle generator is freshly bound to each seed:

```bash
python scripts/train.py --config configs/default_config.yaml --name DP81 \
    --npz_path data/processed/DP81/train_val.npz \
    --disorder_txt data/processed/DP81/train_disorder.txt \
    --protein_txt data/processed/DP81/train_protein.txt \
    --rna_txt      data/processed/DP81/train_rna.txt \
    --dna_txt      data/processed/DP81/train_dna.txt \
    --test_npz_path data/processed/DP81/test.npz \
    --test_disorder_txt data/processed/DP81/test_disorder.txt \
    --test_protein_txt  data/processed/DP81/test_protein.txt \
    --test_rna_txt      data/processed/DP81/test_rna.txt \
    --test_dna_txt      data/processed/DP81/test_dna.txt
```

Sources: [train.py](/scripts/train.py#L205-L207), [train.py](/scripts/train.py#L230-L237), [README.md](/README.md#L114-L116)

Before any GPU work starts, the effective run record is frozen to disk: `config_used.yaml` captures the merged config, the *actual* seed list used, and every CLI argument via `vars(args)`. This is the audit trail that distinguishes a 10-seed official run from an exploratory `--seeds 42` sweep — anything you later load from `checkpoints/<name>/` can be traced to its exact provenance.

Sources: [train.py](/scripts/train.py#L209-L211)

The end-to-end execution flow:

```mermaid
flowchart TD
    A["Load YAML config<br/>random_seeds: 10 entries"] --> B{"--seeds provided?"}
    B -- "yes" --> C["Override with CLI seed list"]
    B -- "no" --> D["Use all 10 config seeds"]
    C --> E["Write config_used.yaml<br/>config + seeds + args"]
    D --> E
    E --> F{"--val_npz_path supplied?"}
    F -- "yes" --> G["Use benchmark-defined validation set"]
    F -- "no" --> H["split_ids(val_ratio=0.1, split_seed=42)<br/>computed ONCE, before the loop"]
    G --> I["for seed in seeds"]
    H --> I
    I --> J["set_seed(seed):<br/>random · numpy · torch · cuda · cudnn"]
    J --> K["Build train loader with<br/>Generator(seed) for shuffle"]
    K --> L["Train + early stop on<br/>val mean AUPR, patience 10"]
    L --> M["Save seed&lt;k&gt;/best.pt<br/>model + loss + seed + epoch"]
    M --> N["Reload best → select F1-max<br/>thresholds on validation"]
    N --> O["Evaluate test at frozen thresholds<br/>→ results.json + test_predictions.pkl"]
    O --> P{"Seeds remaining?"}
    P -- "yes" --> I
    P -- "no" --> Q["summarize() → summary.json<br/>per-task × per-metric mean ± SD"]
```

Sources: [train.py](/scripts/train.py#L201-L211), [train.py](/scripts/train.py#L226-L228), [train.py](/scripts/train.py#L230-L240)

| CLI flag | Default | Effect on the protocol |
|---|---|---|
| `--seeds` | All 10 from `random_seeds` | Subset or replacement of the seed list (e.g., `--seeds 42` for smoke tests) |
| `--val_npz_path` + 4 `--val_*_txt` | Absent → internal split | Swaps in a benchmark-defined split; the four label files are mandatory together, enforced by an argument error |
| `--lr` / `--weight_decay` / `--batch_size` / `--max_epochs` / `--patience` | Config values | Merged into `cfg["optim"]` *before* the loop, so all seeds share identical hyperparameters |
| `--plot` | Off | Adds per-seed test-set PR curves to `seed<k>/` |

Sources: [train.py](/scripts/train.py#L192-L198), [train.py](/scripts/train.py#L202-L204), [train.py](/scripts/train.py#L222-L223)

One subtle contract: when the benchmark provides a validation set, `--val_npz_path` and all four label files must be supplied *jointly* — the parser errors out on a partial set rather than silently mislabeling a task. When the flag is absent, the fallback split enforces a minimum of one validation protein even for tiny datasets (`n_val = max(int(n·0.1), 1)`).

Sources: [train.py](/scripts/train.py#L219-L223), [dataset.py](/scripts/dataset.py#L33-L35)

## Deterministic Seeding Mechanics

`set_seed` is a five-line total-environment reset: it seeds Python's `random`, NumPy, torch's CPU generator, and all CUDA generators, then pins cuDNN into deterministic mode with benchmark disabled. Because it executes at the *top* of `run_seed` — before `FlexBind(**cfg["model"])` and `UncertaintyWeightedLoss(...)` are constructed — every parameter tensor's initialization draw and every subsequent dropout mask derives from that seed's stream. Note that the uncertainty weightings `σ_t` (also learnable parameters) are initialized under the same stream, so their starting values vary per seed just like the network weights.

Sources: [train.py](/scripts/train.py#L43-L49), [train.py](/scripts/train.py#L88-L100)

The training loader's shuffling is deliberately *not* driven by the global RNG. `build_loader` accepts an explicit `seed` parameter and creates a private `torch.Generator`, which PyTorch's DataLoader uses exclusively for batch permutation. This matters for intermediate-level developers because it means the shuffle order survives even if other code mutates the global RNG state mid-loop — the ten batch sequences are reproducible from `summary.json`'s recorded seed list alone.

Sources: [dataset.py](/scripts/train.py#L131-L140), [dataset.py](/scripts/dataset.py#L135-L138)

## Per-Seed Artifact Contract

Each seed writes a fully self-contained output directory, enabling independent re-analysis — you can re-evaluate seed 777's checkpoint on a new test set without touching the other nine (that workflow is detailed in [Checkpoint Anatomy and Cross-Set Evaluation](21-checkpoint-anatomy-and-cross-set-evaluation)). The `best.pt` checkpoint is written twice by design: once during training with the model/loss state, then *overwritten* after training with the F1-maximizing thresholds merged in, so a checkpoint is never usable without its operating point.

Sources: [train.py](/scripts/train.py#L106), [train.py](/scripts/train.py#L121-L123), [train.py](/scripts/train.py#L131-L136)

| Artifact | Location | Contents |
|---|---|---|
| Best checkpoint | `checkpoints/<name>/seed<k>/best.pt` | `model_state`, `loss_state`, `model_config`, `epoch`, `seed`, `val_mean_aupr`, `thresholds` |
| Per-seed metrics | `checkpoints/<name>/seed<k>/results.json` | `seed`, `best_epoch`, `val_mean_aupr`, `thresholds`, `test` metrics, full per-epoch `history` (losses, val AUPR, σ values) |
| Per-seed predictions | `checkpoints/<name>/seed<k>/test_predictions.pkl` | Per-protein probability/label tensors — the input format for paired bootstrap testing |
| Run record | `checkpoints/<name>/config_used.yaml` | Merged config, effective seed list, all CLI args |
| Aggregate report | `checkpoints/<name>/summary.json` | Seed list used + per-task, per-metric `mean`/`sd`/raw `values` |

Sources: [train.py](/scripts/train.py#L144-L147), [train.py](/scripts/train.py#L140), [README.md](/README.md#L114-L116)

## Cross-Seed Statistical Aggregation

After the final seed finishes, `summarize` collapses all per-seed results into task × metric aggregates. For each of the 4 tasks × 6 metrics (`METRIC_NAMES = [AUPR, F1max, AUROC, Precision, Recall, MCC]`), it stacks the ten per-seed test values and computes `mean = np.nanmean(vals)` and `sd = np.nanstd(vals, ddof=1)` — the **sample** standard deviation (Bessel-corrected, `n−1` denominator), falling back to `0.0` for single-seed runs. The raw per-seed `values` are preserved in `summary.json`, so downstream tools can recompute medians, confidence intervals, or run significance tests without re-training.

Sources: [train.py](/scripts/train.py#L152-L162), [evaluate.py](/scripts/evaluate.py#L32)

> [!TIP]
> The `ddof=1` choice is scientifically deliberate: with only 10 seeds, the population-SD estimator (`ddof=0`) would systematically *understate* uncertainty by a factor of √(10/9) ≈ 1.054. Combined with `nanmean`/`nanstd`, a seed that fails to produce a finite metric on an ill-posed task (e.g., a task with no positives in some pooled set returns NaN) drops out of the aggregate instead of poisoning it — check each metric's `values` array length in `summary.json` if counts don't match your seed list.

Sources: [train.py](/scripts/train.py#L157-L160), [evaluate.py](/scripts/evaluate.py#L73-L74)

An important aggregation subtlety concerns *which* quantity is averaged. Threshold-free metrics (AUPR, F1max, AUROC) are computed on pooled residues and aggregate directly. But Precision, Recall, and MCC depend on the operating threshold — and **each seed uses its own** threshold, selected to maximize F1 on that seed's validation predictions before touching the test set. The multi-seed table therefore averages *each seed's performance at its own optimally-tuned operating point*, a convention that fairly reflects deployment behavior (each model ships with its own calibration). The printed table formats every cell as `mean±SD`:

Sources: [train.py](/scripts/train.py#L130-L140), [evaluate.py](/scripts/evaluate.py#L3-L6), [train.py](/scripts/train.py#L163-L167)

```
task           AUPR             F1max            AUROC        ...
disorder    0.xxxx±0.xxxx    0.xxxx±0.xxxx    0.xxxx±0.xxxx
protein     0.xxxx±0.xxxx    ...
rna         ...
dna         ...
```

Sources: [train.py](/scripts/train.py#L163-L167)

## Where This Protocol Feeds Into Downstream Analysis

The protocol's artifacts are engineered as inputs to the rest of the evaluation stack. The per-seed `test_predictions.pkl` files are exactly what [Paired Bootstrap Significance Testing](18-paired-bootstrap-significance-testing) consumes — protein-level paired resampling between FlexBind's predictions and a competitor's — and the seed list embedded in `summary.json` documents which trajectories produced the aggregate. The per-epoch `history` array inside each `results.json` (training loss, validation mean AUPR, and the evolving uncertainty weights σ) enables post-hoc convergence analysis across seeds without re-running anything.

Sources: [train.py](/scripts/train.py#L114-L115), [train.py](/scripts/train.py#L144-L145), [README.md](/README.md#L129-L136)

**Suggested reading progression**: solidify how each seed's thresholds were chosen in [Metrics and Threshold Selection](16-metrics-and-threshold-selection), then learn to compare aggregate seed distributions against baselines in [Paired Bootstrap Significance Testing](18-paired-bootstrap-significance-testing), and finally inspect the checkpoint internals these seeds produced in [Checkpoint Anatomy and Cross-Set Evaluation](21-checkpoint-anatomy-and-cross-set-evaluation). For the full YAML surface this protocol reads from, see [Configuration Reference](15-configuration-reference).