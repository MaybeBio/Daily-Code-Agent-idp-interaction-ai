

This page dissects how `mv_dbrpred/train.py` turns the MultiViewMoEModel into a trained checkpoint: the end-to-end pipeline, the optimization stack (AdamW + cosine annealing + AMP), the exact mechanics of one gradient step, and the validation-driven selection and early-stopping policy that governs when training halts. Loss-term design, metric internals, and dataset loading are covered by their dedicated pages and only referenced here at the interface level.

## Training Pipeline At A Glance

The entire training lifecycle lives in a single `main()` function, organized as five sequential stages: reproducibility setup, data wiring, model construction, optimizer assembly, and the epoch loop that interleaves training passes with validation-driven checkpointing. The loop is a plain Python `for` over epochs — no external frameworks like Lightning or HuggingFace Trainer — which makes every optimization decision explicit and inspectable in roughly 260 lines of code.

```mermaid
flowchart TD
    A["set_seed(seed)"] --> B["Resolve feature roots<br/>resolve_esm2_root / pssm_root"]
    B --> C["Build HybridDBRpred2024<br/>train split + val split"]
    C --> D["DataLoaders<br/>train: shuffle=True / val: sequential"]
    D --> E["MultiViewMoEModel<br/>esm_dim auto-inferred from .npy"]
    E --> F["AdamW + CosineAnnealingLR<br/>+ GradScaler (CUDA only)"]
    F --> G{"Epoch 1..N"}
    G --> H["Training pass over loader<br/>AMP forward → scaled backward → clip → step"]
    H --> I["scheduler.step() per epoch"]
    I --> J["_evaluate on validation set"]
    J --> K["Composite score =<br/>mean(protein AUROC, residue AUROC)"]
    K --> L{"score > best?"}
    L -- "yes" --> M["Save best.pt<br/>patience_counter = 0"]
    L -- "no" --> N["patience_counter += 1"]
    M --> O["Save last.pt"]
    N --> P{"patience exceeded?"}
    P -- "yes" --> Q["break → train_summary.json"]
    P -- "no" --> O
    O --> G
    M --> G
```

Sources: [train.py](mv_dbrpred/train.py#L59-L60), [train.py](mv_dbrpred/train.py#L113-L170), [train.py](mv_dbrpred/train.py#L172-L248)

## Reproducibility And Device Setup

Before any data or model is touched, `set_seed(args.seed)` seeds Python's `random`, NumPy, and PyTorch — including `torch.cuda.manual_seed_all` when a GPU is present — so runs launched with the same `--seed` (default `42`) start from identical initial conditions. Device selection is then a one-liner: CUDA is used whenever available, otherwise the script silently falls back to CPU. Note that the shipped launcher sets `EXPERT_CUDA_VISIBLE_DEVICES=0` as a plain shell variable without `export`, so pinning a specific GPU in practice requires exporting `CUDA_VISIBLE_DEVICES` yourself; `train.py` performs no intra-process GPU selection of its own.

Sources: [train.py](mv_dbrpred/train.py#L106-L112), [utils.py](mv_dbrpred/utils.py#L56-L61), [run_train.sh](scripts/run_train.sh#L1-L4)

## Data Wiring For Optimization

The loader configuration mirrors classic supervised training: the train loader shuffles and feeds batches through the shared `collate_batch` collation function, while the validation loader preserves dataset order for stable metric comparison across epochs. Both loaders share `batch_size`, use `pin_memory=True` for asynchronous host-to-device transfer, and run with `num_workers` (default 4) parallel workers. `drop_last=False` on the train loader means no samples are discarded, and every sequence is truncated/padded to `max_len` (default 5500 residues) by the dataset itself — the largest single lever on per-batch GPU memory.

| Property | Train loader | Validation loader |
|---|---|---|
| `shuffle` | `True` | `False` |
| `batch_size` | `--batch_size` (default 8) | same value |
| `collate_fn` | `collate_batch` | `collate_batch` |
| `num_workers` | `--num_workers` (default 4) | same value |
| `pin_memory` | `True` | `True` |
| `drop_last` | `False` | default (`False`) |

Sources: [train.py](mv_dbrpred/train.py#L113-L141)

## The Optimization Stack

The optimizer assembly is deliberately minimal — three objects created back-to-back. `AdamW` applies decoupled weight decay (`--weight_decay`, default `1e-4`) across all model parameters; `CosineAnnealingLR` decays the learning rate along a cosine trajectory whose period `T_max` equals `--epochs`, flooring at `eta_min=1e-6`; and `torch.amp.GradScaler` is enabled only when running on CUDA. Two conveniences happen just before: the ESM-2 embedding dimension is auto-inferred by loading one sample `.npy` file (defaulting to 1280 if none is found), and the total parameter count is printed for sanity checking.

| Component | Implementation | Key parameters | Activation condition |
|---|---|---|---|
| Optimizer | `torch.optim.AdamW` | `lr=1e-4`, `weight_decay=1e-4` | always |
| LR schedule | `CosineAnnealingLR` | `T_max=epochs`, `eta_min=1e-6` | stepped once per epoch |
| Mixed precision | `torch.amp.GradScaler` | — | enabled only on CUDA |
| Gradient clipping | `clip_grad_norm_` | `max_norm=--grad_clip` (default 1.0) | when `grad_clip > 0` |

Sources: [train.py](mv_dbrpred/train.py#L143-L166), [utils.py](mv_dbrpred/utils.py#L80-L89)

## Anatomy Of A Single Training Step

Each batch executes a strictly ordered AMP-safe sequence. After `opt.zero_grad()`, the forward pass runs inside `torch.amp.autocast` (again, CUDA-only activation), where the model returns both prediction outputs and a dictionary of named loss terms. The loop consumes exactly one entry — `losses['loss']`, the already-weighted composite total — and delegates its scaled backward to the GradScaler. The critical ordering detail is that gradients are **unscaled before clipping**: `scaler.unscale_(opt)` runs first so that `clip_grad_norm_` measures true gradient norms against the `--grad_clip` threshold, and only then does `scaler.step(opt)` apply the update.

```mermaid
sequenceDiagram
    participant Loop as Training loop
    participant Dev as Batch (on device)
    participant M as MultiViewMoEModel
    participant S as GradScaler
    participant O as AdamW

    Loop->>O: opt.zero_grad()
    Loop->>M: forward(batch) under autocast
    M-->>Loop: outputs dict + losses dict
    Loop->>S: scale(total_loss).backward()
    S->>O: scaler.unscale_(opt)
    Loop->>Loop: clip_grad_norm_(params, 1.0)
    S->>O: scaler.step(opt)
    Loop->>S: scaler.update()
```

> [!TIP]
> The `scaler.unscale_(opt)` → `clip_grad_norm_` ordering at [train.py](mv_dbrpred/train.py#L190-L192) is not optional style: clipping computed on *scaled* gradients would apply a threshold inflated by the AMP scale factor, silently tightening or loosening the effective clip depending on the dynamic scale value. If you modify this loop, preserve that ordering.

The loss dictionary the loop consumes is the model's documented contract: `loss_res` (masked residue loss), `loss_prot`, `loss_route`, and `loss_hier` are computed unconditionally, while the privileged-information distillation terms (`loss_distill_rep`, `loss_distill_logit`) are gated behind `self.training` and therefore exist only in the train pass. The composite total applies fixed weights (`1.0·res + 0.5·prot + 0.3·distill + route_loss_weight·route + 0.2·hier`) inside the model, so the training loop itself never re-weights terms — it backpropagates the single scalar returned as `loss`. The design rationale behind each term is covered in [Privileged Information Distillation](14-privileged-information-distillation), [Imbalanced Loss Design](15-imbalanced-loss-design), and [Hierarchical Consistency Loss](16-hierarchical-consistency-loss).

| Loss key | Weight in total | Present in eval mode |
|---|---|---|
| `loss` | composite total | yes |
| `loss_res` | 1.0× | yes |
| `loss_prot` | 0.5× | yes |
| distillation terms (`loss_distill_*`) | 0.3× (combined) | no — training only |
| `loss_route` | `route_loss_weight`× (default 0.1) | yes |
| `loss_hier` | 0.2× | yes |

Sources: [train.py](mv_dbrpred/train.py#L172-L201), [model.py](mv_dbrpred/model.py#L604-L612), [model.py](mv_dbrpred/model.py#L636-L641), [model.py](mv_dbrpred/model.py#L697-L723)

## Epoch Boundary: Scheduler And Averaging

`CosineAnnealingLR` is stepped **once per epoch** (not per batch), immediately after the training pass completes. Per-epoch averages are computed for every named loss key by dividing accumulated sums by the step count, giving you a comparable train/val loss table each epoch regardless of dataset size. A tqdm progress bar additionally surfaces the live composite loss per batch via `set_postfix`, which is the primary signal for spotting divergence mid-epoch.

Sources: [train.py](mv_dbrpred/train.py#L201-L205), [train.py](mv_dbrpred/train.py#L178-L180)

## Validation-Driven Model Selection

Model selection is driven by `_evaluate`, a compact `torch.no_grad()` pass that runs the identical model forward on the validation loader. Beyond averaging loss keys, it feeds sigmoid probabilities and ground-truth labels into the shared `Accumulator` at two granularities — `add_protein` for protein-level predictions and `add_residue` for masked residue-level predictions — and additionally computes stratified per-track metrics (see [Residue And Protein Metrics](18-residue-and-protein-metrics) and [Stratified Cross-Track Evaluation](19-stratified-cross-track-evaluation)).

The **selection score** itself is a simple composite: the arithmetic mean of protein AUROC and residue AUROC, skipping any component that is `None` (falling back to `0.0` if both are missing). This dual-metric mean is what gets compared against `best_score` — not validation loss — meaning checkpoint promotion follows ranking quality rather than calibration.

Sources: [train.py](mv_dbrpred/train.py#L22-L57), [train.py](mv_dbrpred/train.py#L208-L215)

## Checkpointing And Early Stopping

Two checkpoint artifacts implement a complementary strategy. **`best.pt`** is written only when the composite AUROC score improves, and is the richest artifact: it bundles the epoch number, model weights, optimizer state, the achieved `val_score`, the full `val_result` dictionary, and the complete parsed `args` namespace — enough to resume training or reproduce the exact configuration from the checkpoint alone. **`last.pt`** is a slimmer crash-recovery snapshot (epoch + model + optimizer states) rewritten after every epoch that survives the early-stopping check.

| Artifact | Write trigger | Contents |
|---|---|---|
| `best.pt` | `val_score > best_score` | `epoch`, `model_state_dict`, `optimizer_state_dict`, `val_score`, `val_result`, `args` |
| `last.pt` | every non-terminal epoch | `epoch`, `model_state_dict`, `optimizer_state_dict` |
| `train_summary.json` | end of run | `best_val_score`, `args` |

Early stopping implements a standard patience counter: on each non-improving epoch `patience_counter` increments, and training breaks once it reaches `--patience` (default 15). On improvement the counter resets to zero and a fresh `best.pt` is saved. Note the terminal-epoch asymmetry: when the break fires, the `last.pt` write for that epoch is skipped, so the final on-disk `last.pt` corresponds to the epoch *before* termination.

> [!TIP]
> Because `CosineAnnealingLR` is constructed with `T_max=args.epochs`, the cosine decay schedule is calibrated to the full `--epochs` horizon — early stopping truncates the run before the learning rate completes its glide toward `eta_min=1e-6`. If you rely on aggressive early stopping, treat the terminal learning rate as schedule-dependent, and consider lowering `--epochs` to match your realistic run length so the decay curve actually finishes.

Sources: [train.py](mv_dbrpred/train.py#L164-L165), [train.py](mv_dbrpred/train.py#L224-L248)

## Run Summary Artifacts

When the epoch loop exits — either by exhausting `--epochs` or by early stopping — a `train_summary.json` is written to `out_dir` containing the best composite validation score and the full argument dump, serialized through the shared `save_json` helper. Alongside the console report of the best score and its save path, this gives you a machine-readable record for comparing hyperparameter sweeps without re-parsing checkpoints.

Sources: [train.py](mv_dbrpred/train.py#L250-L257), [utils.py](mv_dbrpred/utils.py#L68-L70)

## Configuration Reference

The launcher `run_train.sh` ships a curated configuration that diverges from the CLI defaults in exactly three places: it halves the epochs to 50, quarters the batch size to 4 (consistent with the memory pressure of up-to-5500-residue sequences), and doubles the learning rate to `2e-4`. All remaining hyperparameters — including `hidden_dim=256`, `topk=0` (all experts active), `patience=15`, and `seed=42` — inherit their `train.py` defaults.

| Argument | `train.py` default | `run_train.sh` value |
|---|---|---|
| `--epochs` | 100 | 50 |
| `--batch_size` | 8 | 4 |
| `--lr` | 1e-4 | 2e-4 |
| `--patience` | 15 | 15 |
| `--hidden_dim` | 256 | 256 |
| `--topk` | 0 (all experts) | 0 |
| `--seed` | 42 | 42 |
| `--grad_clip` | 1.0 | default |
| `--num_workers` | 4 | default |
| `--max_len` | 5500 | default |
| `--num_experts` | 3 | default |
| `--distill_temperature` | 4.0 | default |
| `--route_loss_weight` | 0.1 | default |

Training-related knobs beyond this table — expert counts, routing-entropy targets, distillation temperature, and per-class positive weights — are passed straight into `MultiViewMoEModel` and interact with the loss pages rather than the loop mechanics; the full CLI surface is cross-indexed in [Configuration And Scripts Reference](21-configuration-and-scripts-reference).

Sources: [train.py](mv_dbrpred/train.py#L60-L106), [run_train.sh](scripts/run_train.sh#L1-L17)

## Where To Go Next

To understand *what* the loop optimizes, read the three loss-design pages in order: [Privileged Information Distillation](14-privileged-information-distillation) explains the training-only distillation terms gated behind `self.training`, [Imbalanced Loss Design](15-imbalanced-loss-design) covers the focal/Dice/OHEM residue weighting, and [Hierarchical Consistency Loss](16-hierarchical-consistency-loss) details the protein–residue agreement term weighted at 0.2×. For how the selection score is computed in depth, continue to [Residue And Protein Metrics](18-residue-and-protein-metrics); for how the batches feeding the loop are assembled, see [Dataset Loader Internals](20-dataset-loader-internals); and for the evaluation-side counterpart of `best.pt` consumption, see [Configuration And Scripts Reference](21-configuration-and-scripts-reference).