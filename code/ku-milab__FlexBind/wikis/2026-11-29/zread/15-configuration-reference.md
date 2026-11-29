

FlexBind is configured by a single declarative file, `configs/default_config.yaml`, which is the sole source of truth for model architecture, training objective, optimization, and reproducibility settings. This page documents every key in that file, how `scripts/train.py` loads and overrides it, how each section maps onto the consuming code, and how the configuration survives into checkpoints for later inference. No other script reads this file at runtime — the training script is the only live consumer — which makes understanding its consumption path essential for anyone modifying hyperparameters.

Sources: [default_config.yaml](/configs/default_config.yaml#L1-L37), [train.py](/scripts/train.py#L39-L54)

## Configuration Flow: From YAML File to Training Loop

The configuration follows a strict load → deep-copy → override → snapshot lifecycle inside `scripts/train.py`. The `--config` CLI argument defaults to the repository's `configs/default_config.yaml`, resolved via a path computed relative to the script itself ([train.py](/scripts/train.py#L39-L40)). The file is parsed with `yaml.safe_load` ([train.py](/scripts/train.py#L52-L54)), then deep-copied before mutation so the loader function stays side-effect free ([train.py](/scripts/train.py#L201)). Five optimization keys (`lr`, `weight_decay`, `batch_size`, `max_epochs`, `patience`) can be overridden by equally-named CLI flags, which are applied only when explicitly passed (`None` default) ([train.py](/scripts/train.py#L202-L204)); the seed list can similarly be replaced via `--seeds` ([train.py](/scripts/train.py#L192)). Finally, the exact configuration used — merged YAML plus resolved seeds plus the full argument namespace — is written to `checkpoints/<name>/config_used.yaml` before training begins, guaranteeing an auditable record of every run ([train.py](/scripts/train.py#L209-L211)).

```mermaid
flowchart TD
    YAML["configs/default_config.yaml<br/>(single source of truth)"] -->|"--config flag<br/>yaml.safe_load"| LOAD["load_config() → dict"]
    LOAD -->|deep copy| CFG["cfg dict"]
    CLI["CLI flags: --lr --weight_decay<br/>--batch_size --max_epochs --patience --seeds"] -->|override if not None| CFG
    CFG --> M["cfg['model'] → FlexBind(**kwargs)"]
    CFG --> L["cfg['loss'] → ASL gammas + init_sigma"]
    CFG --> O["cfg['optim'] → AdamW, grad clip,<br/>early stopping, batch loaders"]
    CFG --> S["split_seed / val_ratio /<br/>num_workers → data split"]
    CFG --> SNAP["config_used.yaml snapshot<br/>+ model_config embedded in best.pt"]
```

Note the precedence rule: CLI flags always win over YAML values, but only the five `optim` keys and the seed list are exposed as flags. Architectural changes (e.g., a different `scales` list) require editing the YAML or passing a different `--config` file — there is no CLI shortcut, which keeps architecture configurations version-controlled rather than ad-hoc.

Sources: [train.py](/scripts/train.py#L170-L211)

## Top-Level Reproducibility Keys

Four keys live at the top level of the YAML rather than inside a section, because they control experiment scaffolding shared across seeds rather than any single component. `random_seeds` lists ten seeds; `scripts/train.py` loops over this list, calling `run_seed()` once per seed and aggregating results into a mean ± SD summary ([train.py](/scripts/train.py#L205), [train.py](/scripts/train.py#L230-L240)). `split_seed` and `val_ratio` feed the deterministic train/validation split performed by `split_ids()` — a shuffled `RandomState(seed)` partition taking the first `int(N * val_ratio)` proteins as validation ([dataset.py](/scripts/dataset.py#L29-L36), [train.py](/scripts/train.py#L226-L228)). Because this split is computed once from `split_seed` rather than per model seed, every model in a multi-seed sweep trains and validates on identical protein sets — a precondition for the paired statistical comparisons described in [Multi-Seed Experiment Protocol](17-multi-seed-experiment-protocol). The `num_workers` key is consumed defensively via `cfg.get("num_workers", 2)` and passed into every DataLoader ([train.py](/scripts/train.py#L217)).

| Key | Default | Type | Consumed by | Effect |
|---|---|---|---|---|
| `random_seeds` | 10 seeds `[42, 1234, ...]` | list of int | seed loop | One independent training run per seed |
| `split_seed` | `42` | int | `split_ids()` | Fixes the train/val protein partition |
| `val_ratio` | `0.1` | float | `split_ids()` | Fraction of proteins held out for validation |
| `num_workers` | `2` (via `.get()`) | int | `build_loader()` | DataLoader worker processes |

Sources: [default_config.yaml](/configs/default_config.yaml#L1-L5), [dataset.py](/scripts/dataset.py#L29-L36), [train.py](/scripts/train.py#L205-L237)

If `--val_npz_path` and its four label files are supplied on the command line, both `split_seed` and `val_ratio` become inert — the benchmark-defined validation set replaces the random split entirely ([train.py](/scripts/train.py#L219-L228)). This matters when reproducing official benchmark numbers, where the split is fixed by the dataset rather than chosen by the model.

## The `model:` Section: Direct Constructor Mapping

The `model:` section has a deliberately rigid contract: it is splatted verbatim into the `FlexBind` constructor as `FlexBind(**cfg["model"])` ([train.py](/scripts/train.py#L94)). Every key must therefore match a keyword parameter of `FlexBind.__init__` exactly, and every constructor parameter except `tasks` has a corresponding YAML key ([flexbind.py](/models/flexbind.py#L21-L36)). This 1:1 mapping is what makes checkpoint portability possible — the constructor immediately stores its own resolved arguments in `self.config` ([flexbind.py](/models/flexbind.py#L38-L43)), which travels inside every checkpoint (see the final section). Renaming a YAML key here does not produce a warning; it produces a `TypeError` at model construction, so treat this section as a typed interface rather than a loose settings bag.

| YAML key | Default | Parameter role |
|---|---|---|
| `d_plm` | `1024` | Input dimension of frozen ProtT5 embeddings |
| `d2` | `128` | Hidden width of the multi-scale complex representation |
| `scales` | `[1, 3, 4, 5, 8, 16, 32]` | Wavelet scales; with `kernel_size=5` these span receptive fields of ~5–160 residues |
| `kernel_size` | `5` | Support multiplier of the Morlet daughter wavelet per scale |
| `omega0` | `6.0` | Center frequency of the complex Morlet mother wavelet |
| `n_mamba` | `3` | Number of Mamba blocks per task branch |
| `d_state` | `16` | SSM state dimension |
| `d_conv` | `4` | Causal depth-wise conv kernel in the Mamba mixer |
| `expand` | `2` | Inner expansion factor (`d_inner = expand × d_model`) |
| `head_hidden` | `256` | Hidden width of the per-task MLP head |
| `dropout` | `0.1` | Dropout inside task branches |
| `use_fused_kernel` | `true` | Request the fused CUDA selective-scan kernel |

Sources: [default_config.yaml](/configs/default_config.yaml#L7-L19), [flexbind.py](/models/flexbind.py#L21-L51), [layers.py](/models/layers.py#L48-L51)

The `scales`, `kernel_size`, and `omega0` keys configure the fixed (non-learnable) wavelet transform described in [Complex Morlet Wavelet Transform](7-complex-morlet-wavelet-transform) and [Shared Multi-Scale Representation](8-shared-multi-scale-representation); the Mamba-family keys configure the blocks detailed in [Mamba Selective State-Space Blocks](11-mamba-selective-state-space-blocks).

### The `use_fused_kernel` Subtlety

> [!TIP]
> `use_fused_kernel: true` is a *request*, not a guarantee. The runtime branch requires all three conditions — the flag, successful `mamba_ssm` import (`HAS_MAMBA_SSM`), and a CUDA tensor ([layers.py](/models/layers.py#L306-L313)). If any fails, training silently falls back to the pure-PyTorch reference scan, which is numerically equivalent but slower. Check your training log for the `fused Mamba kernel:` line ([train.py](/scripts/train.py#L103-L104)) before comparing wall-clock times across machines.

Because both scan implementations share identical parameterization ([layers.py](/models/layers.py#L251-L260)), a checkpoint trained with the reference scan loads into a fused-kernel model and vice versa — the flag affects speed, not the learned weights or the saved `model_config`.

## The `loss:` Section: Per-Task Gamma Maps and σ Initialization

The loss section carries two dict-valued keys and one scalar. `gamma_pos` and `gamma_neg` are keyed by the four task names (`disorder`, `protein`, `rna`, `dna`) and are looked up per task inside the training loop: each task's focal exponents are passed to `asymmetric_focal_loss(logits, Y, valid, gp[t], gn[t])` ([train.py](/scripts/train.py#L60-L73), [losses.py](/models/losses.py#L10-L24)). The defaults encode the asymmetry of the problem — positives are never down-weighted (`gamma_pos = 0` everywhere), while easy negatives are suppressed with `gamma_neg = 2` for disorder/protein and a stronger `gamma_neg = 3` for rna/dna binding, where the negative-residue surplus is more extreme. During validation, the entire `cfg["loss"]` dict is forwarded as `gammas` so the per-task validation loss is recomputed under exactly the same exponents ([train.py](/scripts/train.py#L112), [evaluate.py](/scripts/evaluate.py#L97-L101)). The mathematical behavior of these exponents is covered in [Asymmetric Focal Loss](12-asymmetric-focal-loss).

| Key | Default | Format | Consumer |
|---|---|---|---|
| `gamma_pos` | `0` for all four tasks | dict: task → float | `asymmetric_focal_loss` focal exponent on positives |
| `gamma_neg` | `2` (disorder, protein); `3` (rna, dna) | dict: task → float | `asymmetric_focal_loss` focal exponent on negatives |
| `init_sigma` | `1.0` | float | Initial value of each task's learned `σ_t` in `UncertaintyWeightedLoss` |

Sources: [default_config.yaml](/configs/default_config.yaml#L21-L24), [losses.py](/models/losses.py#L10-L47), [train.py](/scripts/train.py#L60-L73)

`init_sigma` initializes the learnable log-variance parameters of the uncertainty-weighting scheme ([losses.py](/models/losses.py#L34-L37)); because these parameters are optimized jointly with the network, this key defines only the *starting point* of task balancing — see [Uncertainty-Based Task Weighting](13-uncertainty-based-task-weighting) for the optimization dynamics. The running σ values are logged every epoch ([train.py](/scripts/train.py#L116-L117)), so you can verify whether the initialization mattered for your dataset.

## The `optim:` Section: Optimizer, Schedule, and Early Stopping

This section drives the optimization loop end-to-end. `lr` and `weight_decay` configure AdamW — with one deliberate exception: the optimizer is constructed as two parameter groups, where the model receives `cfg["optim"]["weight_decay"]` but the loss module's σ parameters are pinned to `weight_decay = 0.0`, because decay would bias σ toward its initialization and distort task weighting ([train.py](/scripts/train.py#L96-L100)). `batch_size` sizes all three DataLoaders (train/val/test) ([train.py](/scripts/train.py#L217), [train.py](/scripts/train.py#L232-L236)), while `max_epochs` bounds training and `patience` governs early stopping: the counter resets whenever validation mean-AUPR improves and triggers a stop when it exhausts ([train.py](/scripts/train.py#L107-L128)). `grad_clip` is consumed optionally via `.get()`, and when present clips gradients over the *union* of model and criterion parameters ([train.py](/scripts/train.py#L77-L79)) — omitting the key entirely disables clipping rather than erroring out.

| Key | Default | Effect |
|---|---|---|
| `lr` | `1e-4` | AdamW learning rate (CLI: `--lr`) |
| `weight_decay` | `0.01` | AdamW weight decay; applied to model parameters only (CLI: `--weight_decay`) |
| `batch_size` | `32` | Batch size for all loaders (CLI: `--batch_size`) |
| `max_epochs` | `100` | Hard epoch ceiling (CLI: `--max_epochs`) |
| `patience` | `10` | Early-stopping tolerance on validation mean AUPR (CLI: `--patience`) |
| `grad_clip` | `1.0` | Global gradient-norm clip over model + criterion; optional key |

Sources: [default_config.yaml](/configs/default_config.yaml#L26-L32), [train.py](/scripts/train.py#L77-L128)

Checkpoint selection itself is not configurable: the best model is always the epoch with the highest validation mean-AUPR over the four tasks, and the operating thresholds are then selected as F1-maximizing points on the same validation set ([train.py](/scripts/train.py#L119-L136)). That policy is fixed in code by design — see [Metrics and Threshold Selection](16-metrics-and-threshold-selection).

## The `bootstrap:` Section: Recorded Defaults, Not a Live Input

> [!TIP]
> The `bootstrap:` section (`n_iter: 1000`, `alpha: 0.05`) documents the paper's significance-testing defaults but is **not read by any script**. `scripts/bootstrap_test.py` never imports `yaml` — its values come from argparse defaults that happen to match the YAML ([bootstrap_test.py](/scripts/bootstrap_test.py#L92-L93)). Editing the YAML section will not change a bootstrap run; pass `--n_iter` / `--alpha` on the command line instead.

Keeping the section in the YAML is still useful as an in-repo declaration of the experimental protocol, and the values agree with the procedure described in [Paired Bootstrap Significance Testing](18-paired-bootstrap-significance-testing). Treat any divergence you introduce between the YAML record and actual CLI usage as a reproducibility hazard and record overrides in `config_used.yaml`-style run notes.

Sources: [default_config.yaml](/configs/default_config.yaml#L34-L36), [bootstrap_test.py](/scripts/bootstrap_test.py#L88-L96)

## Configuration Provenance at Inference Time

The configuration outlives the training process through two independent artifacts. First, the merged `config_used.yaml` snapshot preserves the full resolved state, including effective seeds and all CLI arguments as a nested `args` key ([train.py](/scripts/train.py#L209-L211)). Second — and more importantly for inference — every checkpoint stores a `model_config` dict alongside the weights and loss state ([train.py](/scripts/train.py#L121-L123)). The loader `load_flexbind()` reads this embedded dict and reconstructs the model with `FlexBind(**cfg)` before loading the state dict ([evaluate.py](/scripts/evaluate.py#L190-L201)); it also accepts a bare `state_dict` or an explicit `model_cfg` argument as fallbacks for older artifacts. The practical consequence: prediction and cross-dataset evaluation never need the original YAML. `scripts/predict.py` requires only a checkpoint path ([predict.py](/scripts/predict.py#L26-L52)), and `scripts/evaluate.py` likewise needs just the checkpoint plus evaluation data ([evaluate.py](/scripts/evaluate.py#L204-L227)).

This provenance chain also explains the architecture table's strictness: because `model_config` is replayed through the constructor at load time, a checkpoint trained under old defaults will silently adopt its *training-time* architecture, not whatever currently sits in `default_config.yaml`. If a checkpoint lacks stored thresholds, both evaluation and prediction fall back to a uniform 0.5 operating point with a logged warning ([evaluate.py](/scripts/evaluate.py#L220-L222), [predict.py](/scripts/predict.py#L53)). For what else lives inside `best.pt`, see [Checkpoint Anatomy and Cross-Set Evaluation](21-checkpoint-anatomy-and-cross-set-evaluation).

Sources: [train.py](/scripts/train.py#L121-L136), [evaluate.py](/scripts/evaluate.py#L190-L201), [predict.py](/scripts/predict.py#L24-L53)

## Where to Go Next

To understand *why* these defaults were chosen rather than merely *what* they do, follow the conceptual trail: the wavelet parameters (`scales`, `kernel_size`, `omega0`) are grounded in [Complex Morlet Wavelet Transform](7-complex-morlet-wavelet-transform) and [Shared Multi-Scale Representation](8-shared-multi-scale-representation); the loss exponents and `init_sigma` in [Asymmetric Focal Loss](12-asymmetric-focal-loss) and [Uncertainty-Based Task Weighting](13-uncertainty-based-task-weighting); and the Mamba keys in [Mamba Selective State-Space Blocks](11-mamba-selective-state-space-blocks). For the experimental interpretation of the seed and split keys, continue to [Multi-Seed Experiment Protocol](17-multi-seed-experiment-protocol), and for end-to-end inference with a trained checkpoint, see [Checkpoint Anatomy and Cross-Set Evaluation](21-checkpoint-anatomy-and-cross-set-evaluation).
