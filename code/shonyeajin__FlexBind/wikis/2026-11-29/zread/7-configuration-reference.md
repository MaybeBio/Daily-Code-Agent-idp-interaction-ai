

Every experiment in FlexBind — training, evaluation, and significance testing — is governed by a single declarative YAML file, `configs/default_config.yaml`. This page is the authoritative map between each configuration key and the code that consumes it: how values flow from YAML into the `FlexBind` constructor, the loss functions, the optimizer, and the evaluation protocol, plus the CLI override rules that let you experiment without editing the file. Configuration is deliberately flat — five top-level groups (`random_seeds`/split, `model`, `loss`, `optim`, `bootstrap`) — so that every value in a published result can be traced back to one 37-line file.

Sources: [default_config.yaml](configs/default_config.yaml#L1-L37), [train.py](scripts/train.py#L39-L54)

## Configuration Loading & Precedence

The training entry point resolves configuration in three stages. First, `load_config()` reads the YAML with `yaml.safe_load` from either the path passed via `--config` or the built-in `DEFAULT_CONFIG` constant that points to `configs/default_config.yaml`. Second, a fixed set of CLI flags (`--lr`, `--weight_decay`, `--batch_size`, `--max_epochs`, `--patience`) overrides values inside `cfg["optim"]` only when explicitly provided — the precedence rule is *CLI flag > YAML value > nothing*, because every override flag defaults to `None` and is skipped when unset. Third, the resulting effective configuration, together with the seed list and all raw `argparse` arguments, is serialized to `checkpoints/<name>/config_used.yaml`, guaranteeing that every run directory contains a self-describing record of exactly what was trained.

```mermaid
flowchart LR
    A[configs/default_config.yaml] -->|yaml.safe_load| B[cfg dict]
    C[CLI flags<br/>--lr --batch_size --patience ...] -->|override if not None| B
    B --> D["cfg[&quot;model&quot;] → FlexBind(**kwargs)"]
    B --> E["cfg[&quot;loss&quot;] → ASL gammas + init_sigma"]
    B --> F["cfg[&quot;optim&quot;] → AdamW / early stopping"]
    B --> G["config_used.yaml<br/>(provenance snapshot)"]
```

Sources: [train.py](scripts/train.py#L52-L54), [train.py](scripts/train.py#L39-L40), [train.py](scripts/train.py#L200-L211)

Note that inference scripts do **not** read the YAML at all: `predict.py` and `evaluate.py` reconstruct the model from the `model_config` dict embedded in each checkpoint (`best.pt`), which is saved directly from `model.config` at training time. This means model-architecture changes always take effect through checkpoints, never through editing the config after the fact — a checkpoint trained under old settings reproduces faithfully regardless of what `default_config.yaml` currently contains.

Sources: [train.py](scripts/train.py#L121-L123), [predict.py](scripts/predict.py#L52-L53)

## Top-Level Parameters

Four keys sit outside any group because they govern the *experimental protocol* rather than a specific subsystem. `random_seeds` is the default list of ten seeds (42, 1234, 2023, 2024, 777, 888, 999, 1111, 2222, 3333); `train.py` runs one fully independent training job per seed via `--seeds` override or this list, and `set_seed()` seeds Python, NumPy, and all CUDA generators with deterministic cuDNN kernels before each run. `split_seed` and `val_ratio` control the train/validation partition: when no explicit `--val_npz_path` is supplied, `split_ids()` carves off a `val_ratio` fraction (0.1) of training proteins using `split_seed` (42) — critically, this split is computed once in `main()` and is therefore *identical across every model seed*, isolating seed variance from split variance. `num_workers` (2) sets DataLoader worker processes via `cfg.get("num_workers", 2)`, applied uniformly to train, validation, and test loaders.

| Key | Default | Consumer | Effect |
|---|---|---|---|
| `random_seeds` | 10 seeds, 42 first | `train.py` seed loop | One independent training run per seed; overridden by `--seeds` |
| `split_seed` | `42` | `split_ids()` | Fixes the random train/val protein split; shared by all model seeds |
| `val_ratio` | `0.1` | `split_ids()` | Fraction of training proteins held out for validation/early stopping |
| `num_workers` | `2` | `build_loader()` | DataLoader workers for all three loaders |

Sources: [default_config.yaml](configs/default_config.yaml#L1-L5), [train.py](scripts/train.py#L43-L49), [train.py](scripts/train.py#L205-L206), [train.py](scripts/train.py#L226-L228), [train.py](scripts/train.py#L217-L236)

## The `model` Section

The entire `model` group is unpacked verbatim into the constructor as `FlexBind(**cfg["model"])` — every key in the YAML must match a parameter name in the `FlexBind.__init__` signature exactly, which makes the config file and the constructor a strict one-to-one contract. The keys decompose into three functional clusters: *input/representation* parameters (`d_plm` for the frozen ProtT5 embedding width of 1024, `d2` = 128 for the learnable complex representation width), *wavelet* parameters (`scales` = [1, 3, 4, 5, 8, 16, 32] defining the multi-scale pyramid, `kernel_size` = 5 so that scale *s* spans ≈ 5·*s* residues — i.e., ~5 to ~160 residues across the default scales — and `omega0` = 6.0, the Morlet center frequency), and *task-branch* parameters (`n_mamba` = 3 Mamba blocks per branch, the SSM internals `d_state`/`d_conv`/`expand`, `head_hidden` = 256 for the MLP head, and `dropout` = 0.1).

| Key | Default | Parameter cluster | Role |
|---|---|---|---|
| `d_plm` | `1024` | Input | ProtT5 embedding dimension; also retained as residual stream in branches |
| `d2` | `128` | Representation | Width of the complex (Re/Im) representation after the 1×1 conv |
| `scales` | `[1,3,4,5,8,16,32]` | Wavelet | CWT scale pyramid; scale *s* covers ≈ `kernel_size`·*s* residues |
| `kernel_size` | `5` | Wavelet | CWT kernel length K per daughter wavelet |
| `omega0` | `6.0` | Wavelet | Morlet mother-wavelet center frequency ω₀ |
| `n_mamba` | `3` | Task branch | Stacked Mamba blocks per task branch |
| `d_state` / `d_conv` / `expand` | `16` / `4` / `2` | Task branch | Selective SSM state size, conv width, expansion factor |
| `head_hidden` | `256` | Task branch | Hidden width of the per-residue MLP head |
| `dropout` | `0.1` | Task branch | Dropout in branch MLPs |
| `use_fused_kernel` | `true` | Task branch | Request the fused CUDA selective-scan kernel |

Sources: [default_config.yaml](configs/default_config.yaml#L7-L19), [flexbind.py](models/flexbind.py#L21-L51), [layers.py](models/layers.py#L48-L50)

One key requires a precision note: `use_fused_kernel: true` is a *request*, not a guarantee. The fused kernel is active only when both conditions hold — the optional `mamba_ssm` package is importable (`HAS_MAMBA_SSM`) and the device is CUDA — and the training log prints this resolved status at startup (`fused Mamba kernel: {HAS_MAMBA_SSM and device == 'cuda'}`). If either condition fails, the model silently falls back to the pure-PyTorch selective scan with mathematically equivalent results, so `use_fused_kernel` is a performance toggle rather than a semantics toggle.

> [!TIP]
> Because `FlexBind(**cfg["model"])` passes keys straight into `**kwargs`, adding an unknown key to the `model` group raises a `TypeError` at startup rather than being ignored — treat the YAML schema and the constructor signature as a single contract that must be updated together.

Sources: [train.py](scripts/train.py#L94), [train.py](scripts/train.py#L103-L104), [layers.py](models/layers.py#L24-L29)

## The `loss` Section

This group parameterizes the two-part training objective. `gamma_pos` and `gamma_neg` are per-task dictionaries consumed by `asymmetric_focal_loss(logits, Y, valid, gp[t], gn[t])` inside the epoch loop, where the focal weighting `(1-p)^{γ⁺}` / `p^{γ⁻}` down-weights easy negatives progressively harder for the binding tasks: `gamma_neg` is 2 for disorder and protein binding but 3 for RNA and DNA binding (reflecting their more extreme positive imbalance), while `gamma_pos` is uniformly 0 (no down-weighting of positives). The same `cfg["loss"]` dict is also forwarded as `gammas` to `collect_predictions` during validation so that logged validation losses use identical per-task focus parameters as training. `init_sigma: 1.0` initializes the learnable per-task uncertainty weights σ_t of `UncertaintyWeightedLoss`, which are then optimized jointly with the network.

| Key | Default | Consumed by | Semantics |
|---|---|---|---|
| `gamma_pos` | `0` for all 4 tasks | `asymmetric_focal_loss` | Focal exponent on positive terms; 0 = no positive down-weighting |
| `gamma_neg` | `2` (disorder, protein), `3` (rna, dna) | `asymmetric_focal_loss` | Focal exponent on negative terms; higher = stronger suppression of easy negatives |
| `init_sigma` | `1.0` | `UncertaintyWeightedLoss` | Initial value of each learnable task weight σ_t |

Sources: [default_config.yaml](configs/default_config.yaml#L21-L24), [train.py](scripts/train.py#L60-L73), [train.py](scripts/train.py#L112), [losses.py](models/losses.py#L10-L24), [losses.py](models/losses.py#L27-L37)

The interaction between `loss` and `optim` contains a subtle but essential coupling: the σ_t parameters live in `criterion.parameters()`, and the optimizer is constructed with *two* parameter groups — model parameters receive `cfg["optim"]["weight_decay"]`, while criterion parameters are pinned to `weight_decay: 0.0`. The code comment states the reason explicitly: decaying σ_t would bias it toward 1, defeating the uncertainty-weighting mechanism. If you retune `weight_decay`, you are retuning *only* the network, never the task balancer — the two levers are structurally independent by design.

> [!TIP]
> The γ values in the YAML are dictionaries keyed by task name (`disorder`, `protein`, `rna`, `dna`) in the canonical task order defined by `TASKS`. Editing a γ requires the exact task key; a typo silently creates an unmatched entry and a `KeyError` at the first training step.

Sources: [train.py](scripts/train.py#L96-L100), [train.py](scripts/train.py#L70-L73)

## The `optim` Section

Five of the six keys configure the AdamW optimizer and the training loop's stopping behavior. `lr` (1e-4) and `weight_decay` (0.01) go directly into the two-group AdamW described above; `batch_size` (32) sizes all three DataLoaders; `max_epochs` (100) bounds each per-seed run; and `patience` (10) implements early stopping on validation *mean AUPR* (averaged over the four tasks) — the patience counter resets on every improvement, the best checkpoint by validation AUPR is reloaded after training, and F1-maximizing operating thresholds are then selected on validation before any test data is touched. The sixth key, `grad_clip` (1.0), applies gradient-norm clipping over the combined parameters of both model and criterion, and is read defensively via `cfg["optim"].get("grad_clip")`: omitting the key or setting it to `null` disables clipping entirely rather than crashing.

| Key | Default | Overridable via CLI | Consumer |
|---|---|---|---|
| `lr` | `0.0001` | `--lr` | AdamW (model group) |
| `weight_decay` | `0.01` | `--weight-decay` | AdamW (model group only; σ_t excluded) |
| `batch_size` | `32` | `--batch-size` | Train / val / test loaders |
| `max_epochs` | `100` | `--max-epochs` | Per-seed epoch budget |
| `patience` | `10` | `--patience` | Early stopping on val mean AUPR |
| `grad_clip` | `1.0` | — (YAML only) | `clip_grad_norm_` over model + criterion; `null` disables |

Sources: [default_config.yaml](configs/default_config.yaml#L26-L32), [train.py](scripts/train.py#L97-L100), [train.py](scripts/train.py#L77-L80), [train.py](scripts/train.py#L107-L136), [train.py](scripts/train.py#L202-L204)

The checkpoint-selection flow deserves an explicit statement because it encodes a methodological guarantee: `max_epochs` and `patience` operate exclusively on validation mean AUPR, thresholds are fixed from validation after the best checkpoint is reloaded, and the test set is evaluated exactly once with those frozen thresholds. Consequently, none of the `optim` keys can leak test information into model selection — tuning them affects only how much validation signal the training loop may exploit.

Sources: [train.py](scripts/train.py#L119-L136), [train.py](scripts/train.py#L130-L140)

## The `bootstrap` Section

The final group, `n_iter: 1000` and `alpha: 0.05`, documents the paired significance-testing protocol — but with an important implementation caveat: `bootstrap_test.py` does **not** load the YAML file. Its CLI declares `--n_iter` (default 1000) and `--alpha` (default 0.05) as pure `argparse` defaults that mirror the config values, so the YAML block functions as the canonical record of protocol defaults, while the script itself must be re-parameterized via its command line. Within the test, `n_iter` is the number of protein-level resamples (test proteins drawn with replacement, identically for both methods — hence *paired*), and `alpha` is the significance cutoff applied when flagging each metric's one-sided p-value with a star in the console report and the JSON output.

| Key | Default | Where actually read | Role |
|---|---|---|---|
| `n_iter` | `1000` | `bootstrap_test.py --n_iter` (CLI default) | Number of paired protein-level bootstrap resamples |
| `alpha` | `0.05` | `bootstrap_test.py --alpha` (CLI default) | p-value cutoff for significance marking |

Sources: [default_config.yaml](configs/default_config.yaml#L34-L36), [bootstrap_test.py](scripts/bootstrap_test.py#L88-L96), [bootstrap_test.py](scripts/bootstrap_test.py#L74-L85), [bootstrap_test.py](scripts/bootstrap_test.py#L113-L115)

If you change the bootstrap protocol in one place, change it in both: the YAML preserves the published protocol for reproducibility records, while the CLI flags govern actual execution. This split is the one deliberate asymmetry in an otherwise single-source configuration system, and it exists because significance testing operates on saved prediction pickles rather than on the training pipeline.

Sources: [bootstrap_test.py](scripts/bootstrap_test.py#L88-L101), [bootstrap_test.py](scripts/bootstrap_test.py#L1-L16)

## Configuration Provenance & Reproducibility

Because the ten-seed loop reuses one parsed `cfg` dict (deep-copied before overrides), and the split is derived from `split_seed` rather than from each model seed, the full experiment is reproducible from the files dropped into `checkpoints/<name>/`: `config_used.yaml` records the effective YAML plus all CLI arguments and the realized seed list, each `seed<N>/` directory holds `best.pt` (containing `model_config` for inference reconstruction), `results.json` (per-seed history, thresholds, and test metrics), and `summary.json` aggregates mean ± SD across seeds. To reproduce a published run, the chain `config_used.yaml → --config` restores every optimization and loss setting, while the checkpoint's embedded `model_config` restores the architecture for evaluation — no other state is required.

Sources: [train.py](scripts/train.py#L201-L211), [train.py](scripts/train.py#L144-L148), [train.py](scripts/train.py#L121-L123), [train.py](scripts/train.py#L152-L162)

## Where to Go Next

The configuration groups map directly onto deeper documentation: the `model` group's wavelet parameters are grounded in [Complex Morlet Wavelet Transform](8-complex-morlet-wavelet-transform) and the multi-scale representation in [Architecture Overview](5-architecture-overview); the `loss` group's semantics are derived in [Asymmetric Focal Loss](14-asymmetric-focal-loss) and [Uncertainty-Based Task Weighting](15-uncertainty-based-task-weighting); the `optim` group's early-stopping behavior is analyzed in [Training Pipeline & Early Stopping](16-training-pipeline-and-early-stopping) and its multi-seed semantics in [Multi-Seed Reproducibility Protocol](17-multi-seed-reproducibility-protocol); and the `bootstrap` group's statistical meaning is developed in [Paired Bootstrap Significance Test](20-paired-bootstrap-significance-test). For hands-on usage of these settings, continue with [Quick Start](2-quick-start) or [Inference from FASTA](4-inference-from-fasta).