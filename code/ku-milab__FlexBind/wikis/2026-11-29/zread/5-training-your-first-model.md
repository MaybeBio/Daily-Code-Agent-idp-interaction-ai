

This page walks you through training FlexBind end-to-end for the first time: preparing the required inputs, launching `scripts/train.py`, understanding what happens inside a run, reading the outputs, and applying the most common customizations. FlexBind is a multi-task model that jointly predicts, at the residue level, intrinsically disordered regions (IDR) and protein/RNA/DNA-binding residues — the trainer therefore handles four tasks at once. Conceptual details of the architecture and the loss functions are intentionally out of scope here; they are covered in [Architecture Overview](6-architecture-overview), [Asymmetric Focal Loss](12-asymmetric-focal-loss), and [Uncertainty-Based Task Weighting](13-uncertainty-based-task-weighting).

Sources: [README.md](README.md#L1-L11), [scripts/train.py](scripts/train.py#L1-L15)

## How a Training Run Flows

Before typing any command, it helps to see the full journey of a run. `scripts/train.py` is a single self-contained entry point: it loads a YAML config, merges any command-line overrides on top of it, builds three data loaders (train / validation / test), then loops over a list of random seeds. Every seed trains an independent model from scratch, and finally all seeds are aggregated into a mean ± SD summary.

```mermaid
flowchart TD
    A["configs/default_config.yaml"] --> M["main(): deep-copy YAML, apply CLI overrides"]
    M --> B{"--val_npz_path provided?"}
    B -- "yes" --> C["Use benchmark validation set"]
    B -- "no" --> D["Fixed random split: val_ratio 0.1, split_seed 42"]
    C --> E["Build train / val / test DataLoaders<br/>(full-length sequences, dynamic padding, mask)"]
    D --> E
    E --> F{"Seeds remaining?"}
    F -- "yes" --> G["run_seed(seed): FlexBind + UncertaintyWeightedLoss + AdamW"]
    G --> H["Train → early-stop → reload best →<br/>thresholds → test evaluation"]
    H --> F
    F -- "no" --> I["summarize(): summary.json with mean ± SD"]
```

Two design decisions in this flow matter for beginners. First, if you do not supply an explicit validation set, the trainer creates one itself with a **fixed random split** (`split_seed=42`, `val_ratio=0.1`) that is identical for every model seed — so seed-to-seed variation reflects only weight initialization and shuffle order, never a different validation set. Second, the data loaders are rebuilt for every seed: the training loader gets a seed-specific generator so shuffling differs per seed, while validation and test loaders never shuffle.

Sources: [scripts/train.py](scripts/train.py#L201-L211), [scripts/train.py](scripts/train.py#L219-L237), [scripts/dataset.py](scripts/dataset.py#L29-L36), [scripts/dataset.py](scripts/dataset.py#L131-L140)

## Before You Start: Input Checklist

The trainer requires **precomputed frozen ProtT5 embeddings** (not raw sequences) plus one label file per task. If you are starting from a FASTA file, first extract embeddings as described in [Data Formats and Embedding Extraction](4-data-formats-and-embedding-extraction). The table below is the complete checklist of what `scripts/train.py` will ask you for.

| Input | CLI flag | Format | Required? |
|---|---|---|---|
| Train (+val) embeddings | `--npz_path` | `.npz` with keys `ids` and `per_residue` (object array of `(L, 1024)` float arrays) | Yes |
| Test embeddings | `--test_npz_path` | Same `.npz` format | Yes |
| Train labels (×4 tasks) | `--disorder_txt`, `--protein_txt`, `--rna_txt`, `--dna_txt` | One TSV per task, each line `<id>\t<0/1 string of length L>` | Yes |
| Test labels (×4 tasks) | `--test_disorder_txt`, `--test_protein_txt`, `--test_rna_txt`, `--test_dna_txt` | Same TSV format | Yes |
| Benchmark validation set | `--val_npz_path` + `--val_{disorder,protein,rna,dna}_txt` | Same formats as above | Optional — if omitted, a random split is used |

At dataset construction time, every sequence is checked against all four label maps: sequences whose ID is missing from a task's labels, or whose label string length does not match the embedding length `L`, are dropped with a log message listing up to 30 offending IDs. This is the most common source of "my dataset is smaller than expected" surprises, so watch the `Dropped N sequences...` line when your run starts.

Sources: [scripts/train.py](scripts/train.py#L170-L199), [scripts/dataset.py](scripts/dataset.py#L1-L9), [scripts/dataset.py](scripts/dataset.py#L55-L77), [README.md](README.md#L80-L88)

## Launching Your First Run

With your environment ready (see [Environment Setup and Pretrained Weights](3-environment-setup-and-pretrained-weights)) and inputs prepared, training is a single command. The example below reproduces the DP81 benchmark configuration from the README — substitute your own paths:

```bash
python scripts/train.py --config configs/default_config.yaml --name DP81 \
    --npz_path data/processed/DP81/train_val.npz \
    --disorder_txt data/processed/DP81/train_disorder.txt \
    --protein_txt  data/processed/DP81/train_protein.txt \
    --rna_txt      data/processed/DP81/train_rna.txt \
    --dna_txt      data/processed/DP81/train_dna.txt \
    --test_npz_path data/processed/DP81/test.npz \
    --test_disorder_txt data/processed/DP81/test_disorder.txt \
    --test_protein_txt  data/processed/DP81/test_protein.txt \
    --test_rna_txt      data/processed/DP81/test_rna.txt \
    --test_dna_txt      data/processed/DP81/test_dna.txt
```

`--name` controls the output directory name, so you can run several experiments side by side. Immediately after startup, the trainer writes an exact snapshot of everything used — merged config plus raw CLI arguments — to `checkpoints/<name>/config_used.yaml`, which guarantees you can always reconstruct a run later.

Sources: [scripts/train.py](scripts/train.py#L170-L199), [scripts/train.py](scripts/train.py#L209-L211), [README.md](README.md#L90-L105)

## Inside a Single Seed: The Training Lifecycle

Each seed runs through the same deterministic lifecycle: model and loss are constructed fresh, then epochs alternate between a training pass and validation scoring, with early stopping guarding against overfitting. Once training stops, the best checkpoint is reloaded, decision thresholds are fixed on the validation set, and only then is the test set touched — test predictions are therefore never involved in model selection.

```mermaid
flowchart TD
    S["Init: FlexBind(**cfg model), UncertaintyWeightedLoss(init_sigma 1.0),<br/>AdamW lr 1e-4, two param groups"] --> E1["Training epoch: forward → 4 asymmetric focal losses<br/>(masked) → uncertainty weighting → backward → grad clip 1.0"]
    E1 --> V["Validation: mean AUPR over the four tasks"]
    V --> Q{"val_mean_aupr > best so far?"}
    Q -- "yes" --> SAVE["Save best.pt (model + loss + config + epoch)<br/>and reset patience to 10"]
    SAVE --> STOP{"Patience exhausted or<br/>max_epochs 100 reached?"}
    Q -- "no" --> DEC["patience_left -= 1"]
    DEC --> STOP
    STOP -- "no" --> E1
    STOP -- "yes" --> R["Reload best.pt"]
    R --> T["Select F1-maximising thresholds on validation,<br/>store them inside best.pt"]
    T --> TE["Evaluate on test with fixed thresholds →<br/>results.json + test_predictions.pkl"]
```

During the training pass, each of the four tasks gets its own asymmetric focal loss computed only over valid residues (padding is masked out via `valid = M & (Y > -50)`), and the four task losses are combined by the uncertainty weighting module whose `sigma_t` parameters are learned jointly with the network. Reproducibility is enforced at seed level: `set_seed` seeds Python, NumPy, PyTorch and all CUDA generators, and additionally forces `cudnn.deterministic = True` with `benchmark = False`.

> [!TIP]
> The optimizer uses **two parameter groups**: model parameters receive the configured weight decay (0.01), but the uncertainty-weighting parameters (`log_sigma`) are explicitly given `weight_decay=0.0`. This is deliberate — weight decay on `log_sigma` would bias `sigma_t` toward 1 and distort the learned task balance. If you write your own training loop, replicate this split.

Sources: [scripts/train.py](scripts/train.py#L43-L49), [scripts/train.py](scripts/train.py#L57-L85), [scripts/train.py](scripts/train.py#L94-L128), [scripts/train.py](scripts/train.py#L130-L148), [models/losses.py](models/losses.py#L10-L47)

## Configuration: Defaults, Overrides, and Precedence

All hyperparameters live in `configs/default_config.yaml`; the paper settings are the defaults, so a plain run needs no tuning. The five most frequently adjusted optimizer values can also be passed as CLI flags, and **CLI flags always win over the YAML file** — overrides are applied to a deep copy of the config after loading.

| Purpose | YAML key | Default | CLI override |
|---|---|---|---|
| Random seeds | `random_seeds` | `[42, 1234, 2023, 2024, 777, 888, 999, 1111, 2222, 3333]` | `--seeds 42` |
| Learning rate | `optim.lr` | `0.0001` | `--lr 0.0001` |
| Weight decay | `optim.weight_decay` | `0.01` | `--weight_decay 0.01` |
| Batch size | `optim.batch_size` | `32` | `--batch_size 32` |
| Max epochs | `optim.max_epochs` | `100` | `--max_epochs 100` |
| Early-stopping patience | `optim.patience` | `10` | `--patience 10` |
| Validation split ratio | `val_ratio` | `0.1` | YAML only |
| Split seed | `split_seed` | `42` | YAML only |

Sources: [configs/default_config.yaml](configs/default_config.yaml#L1-L32), [scripts/train.py](scripts/train.py#L201-L207)

The `model` block of the YAML maps **key-for-key** onto the `FlexBind` constructor, which is why `FlexBind(**cfg["model"])` works with no glue code. For your first run you should not touch these, but knowing the mapping makes [Configuration Reference](15-configuration-reference) and [Architecture Overview](6-architecture-overview) easier to follow later.

| `model` key | Default | Role |
|---|---|---|
| `d_plm` | `1024` | Input embedding dimension — **must match your `.npz` embeddings** |
| `d2` | `128` | Shared multi-scale complex representation width |
| `scales` | `[1, 3, 4, 5, 8, 16, 32]` | The seven wavelet scales |
| `kernel_size` / `omega0` | `5` / `6.0` | Morlet wavelet kernel width / center frequency |
| `n_mamba` | `3` | Mamba blocks per task branch |
| `head_hidden` / `dropout` | `256` / `0.1` | Classification head size / dropout |
| `use_fused_kernel` | `true` | Use fused CUDA selective scan when `mamba-ssm` + GPU are available |

Sources: [configs/default_config.yaml](configs/default_config.yaml#L7-L19), [models/flexbind.py](models/flexbind.py#L21-L43)

### Before/After: Sanity Run vs. Full Reproduction

A good beginner habit is to run a fast sanity check first, and only then commit to the full 10-seed protocol. The table contrasts the exact commands for both scenarios.

| | Sanity check (minutes) | Full reproduction (paper protocol) |
|---|---|---|
| Seeds | `--seeds 42` | 10 config seeds (no flag) |
| Epochs | `--max_epochs 5` | 100 (config default) |
| Data | Small subsampled `.npz` + matching label TSVs | Full benchmark files |
| Command suffix | `--seeds 42 --max_epochs 5` | *(none — defaults apply)* |
| Expected output | 1 folder `seed42/`, quick `results.json` | 10 `seed<k>/` folders + `summary.json` |

Sources: [scripts/train.py](scripts/train.py#L192-L198), [scripts/train.py](scripts/train.py#L205-L206), [README.md](README.md#L114-L116)

## Reading the Outputs

After a seed finishes, `checkpoints/<name>/seed<k>/` contains everything needed for evaluation and reuse; the cross-seed aggregate lands one level up. Progress during training is visible on stdout: one line per epoch showing `train_loss`, `val mean AUPR`, the four learned `sigma` values, and epoch wall time.

| Artifact | Location | Contents |
|---|---|---|
| `best.pt` | `checkpoints/<name>/seed<k>/` | `model_state`, `loss_state`, `model_config`, `epoch`, `seed`, `val_mean_aupr`, and (post-training) `thresholds` |
| `results.json` | `checkpoints/<name>/seed<k>/` | Per-seed test metrics for all tasks, best epoch, threshold dict, full epoch history |
| `test_predictions.pkl` | `checkpoints/<name>/seed<k>/` | Raw test logits + chosen thresholds (input for significance testing) |
| `summary.json` | `checkpoints/<name>/` | Cross-seed mean ± SD for every task × metric |
| `config_used.yaml` | `checkpoints/<name>/` | Merged config + raw CLI args snapshot |

The checkpoint is intentionally **self-describing**: `model_config` inside `best.pt` is the exact constructor configuration, so `scripts/evaluate.py` and `scripts/predict.py` can rebuild the model from a checkpoint alone — no config file needs to accompany it. This design is dissected further in [Checkpoint Anatomy and Cross-Set Evaluation](21-checkpoint-anatomy-and-cross-set-evaluation), and the threshold-selection logic in [Metrics and Threshold Selection](16-metrics-and-threshold-selection).

Sources: [scripts/train.py](scripts/train.py#L119-L123), [scripts/train.py](scripts/train.py#L130-L148), [scripts/train.py](scripts/train.py#L152-L167)

## Troubleshooting Common First-Run Issues

Most first-run failures fall into a handful of recognizable categories. Match your symptom below and apply the fix before re-running.

| Symptom | Likely cause | Fix |
|---|---|---|
| `Missing label file for task '...'` | One of the four `--*_txt` flags omitted or path typo | Provide all four train label files; check `--val_npz_path` is accompanied by all four `--val_*_txt` files |
| `Dropped N sequences with missing/length-mismatched labels` in log | Label string length ≠ embedding length `L`, or ID absent from a task's TSV | Re-check preprocessing; ensure embeddings and labels come from the same FASTA IDs (see [Benchmark Datasets and Preprocessing](19-benchmark-datasets-and-preprocessing)) |
| `Could not parse labels in TSV line` | Label payload contains characters other than `0`/`1` | Labels must be a binary string of exactly length `L`, tab-separated from the ID |
| Shape mismatch mentioning dimension 1024 | `model.d_plm` ≠ actual embedding width | Extract embeddings with the standard ProtT5 pipeline so `d_plm` (1024) matches |
| `fused Mamba kernel: False` in log | `mamba-ssm` not installed or running on CPU | Optional: `pip install mamba-ssm` on a CUDA machine; results are identical either way |
| Validation AUPR is `nan` early on | Degenerate validation batch (e.g. tiny dataset with `val_ratio` too small) | Check the logged split sizes `train=N, val=M`; the split guarantees at least one validation sequence |
| Training extremely slow | CPU-only run | Use a CUDA GPU; embeddings are large `(L, 1024)` tensors and padding is dynamic |

Sources: [scripts/dataset.py](scripts/dataset.py#L50-L77), [scripts/dataset.py](scripts/dataset.py#L86-L100), [models/flexbind.py](models/flexbind.py#L21-L36), [scripts/train.py](scripts/train.py#L102-L104), [README.md](README.md#L59-L69)

## Where to Go Next

Once your first run completes cleanly, a natural progression through the documentation is:

1. **Understand what you trained**: [Architecture Overview](6-architecture-overview) explains the shared multi-scale complex representation and the per-task branches you just optimized.
2. **Understand the objective**: [Asymmetric Focal Loss](12-asymmetric-focal-loss) and [Uncertainty-Based Task Weighting](13-uncertainty-based-task-weighting) decode the `gamma` and `sigma` values you saw in the logs.
3. **Trust your numbers**: [Multi-Seed Experiment Protocol](17-multi-seed-experiment-protocol) explains the mean ± SD summary, and [Paired Bootstrap Significance Testing](18-paired-bootstrap-significance-testing) shows how to compare against baselines using `test_predictions.pkl`.
4. **Go beyond your own test set**: [Checkpoint Anatomy and Cross-Set Evaluation](21-checkpoint-anatomy-and-cross-set-evaluation) covers evaluating your new `best.pt` on other benchmarks.
