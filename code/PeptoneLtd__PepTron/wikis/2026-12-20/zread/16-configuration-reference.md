

PepTron's configuration system is built on `ml_collections.ConfigDict` — a hierarchical, immutable-by-default dictionary that enforces type consistency and supports field references for global parameter binding. The master configuration is defined as a single monolithic dictionary in [`peptron/model/config.py`](peptron/model/config.py#L284-L849), partitioned into seven top-level domains: **`data`**, **`globals`**, **`model`**, **`relax`**, **`loss`**, **`ema`**, and **`training`**/**`inference`**. Named presets — selected via `get_config(name)` — layer targeted mutations onto this base config, encoding the training regimes and inference profiles documented in the AlphaFold 2 supplementary materials as well as PepTron's own flow-matching-specific regimes. This reference catalogues every parameter, its default value, its semantic role, and the constraints that bind it.

Sources: [config.py](peptron/model/config.py#L1-L261), [config.py](peptron/model/config.py#L264-L849)

## Configuration Architecture

The configuration lifecycle follows a three-stage pipeline: **base definition → preset overlay → runtime enforcement**. The base `config` dict establishes defaults. A named preset (e.g. `peptron_o_mixed`) selectively overrides fields. Finally, `enforce_config_constraints` validates mutual exclusivity and dependency rules before the config is consumed.

```mermaid
flowchart TD
    A["Base ConfigDict<br/>(config.py L284-849)"] --> B["get_config(name)<br/>Preset Overlay"]
    B --> C{"Mode Branch"}
    C -->|"train"| D["Force train defaults<br/>blocks_per_ckpt=1, use_lma=False"]
    C -->|"predict"| E["Long-seq inference<br/>overrides (if enabled)"]
    C -->|"low_prec"| F["Set eps=1e-4, inf=1e4"]
    D --> G["enforce_config_constraints()"]
    E --> G
    F --> G
    G --> H["Validated Config"]
```

> [!TIP]
> The `ml_collections.FieldReference` mechanism means that changing `c_z` at its definition site (L264) propagates to **all** consumers — `input_embedder.c_z`, `evoformer_stack.c_z`, `structure_module.c_z`, `heads.distogram.c_z`, etc. Override a field reference by reassigning the shared reference *before* constructing the dict, or override individual consumer fields after construction.

Sources: [config.py](peptron/model/config.py#L19-L25), [config.py](peptron/model/config.py#L67-L261), [config.py](peptron/model/config.py#L264-L278)

## Global Field References

Several architectural channel dimensions are defined as `FieldReference` objects, enabling a single point of control that propagates to every sub-module that consumes the value. The table below documents each reference, its default, and its primary consumers.

| Field Reference | Default | Primary Consumers |
|---|---|---|
| `c_z` | 128 | `input_embedder`, `evoformer_stack`, `structure_module`, `heads.distogram`, `heads.tm`, `input_pair_stack`, `extra_msa.extra_msa_stack` |
| `c_m` | 256 | `input_embedder`, `evoformer_stack`, `recycling_embedder`, `heads.masked_msa` |
| `c_t` | 64 | `template.template_pair_embedder`, `template.template_pair_stack`, `template.template_pointwise_attention` |
| `c_e` | 64 | `extra_msa.extra_msa_embedder`, `extra_msa.extra_msa_stack` |
| `c_s` | 384 | `evoformer_stack`, `structure_module`, `heads.lddt`, `heads.experimentally_resolved` |
| `blocks_per_ckpt` | None | `evoformer_stack`, `template.template_pair_stack` |
| `chunk_size` | 4 | Global attention chunking |
| `aux_distogram_bins` | 64 | `heads.distogram.no_bins`, `heads.tm.no_bins` |
| `tm_enabled` | False | `heads.tm.enabled`, `loss.tm.enabled` |
| `templates_enabled` | True | `data.common.use_templates`, `model.template.enabled` |
| `eps` | 1e-8 | Numerical stability across all loss and model modules |
| `tune_chunk_size` | True | `evoformer_stack`, `extra_msa.extra_msa_stack`, `template.template_pair_stack` |

Sources: [config.py](peptron/model/config.py#L264-L277)

## Data Configuration

The `data` section governs feature schemas, MSA processing, template handling, and dataset loading for the three operational modes: `common` (shared), `predict`, `eval`, and `train`.

### Common Data Settings

| Parameter | Default | Description |
|---|---|---|
| `max_recycling_iters` | 3 | Number of recycling iterations; PepTron presets set to **0** |
| `msa_cluster_features` | True | Use MSA cluster features |
| `reduce_msa_clusters_by_max_templates` | False | Reduce MSA clusters by max templates count |
| `resample_msa_in_recycling` | True | Resample MSA during recycling |
| `use_templates` | True (ref) | Enable template features; PepTron presets disable |
| `use_template_torsion_angles` | True (ref) | Embed template torsion angles |
| `masked_msa.profile_prob` | 0.1 | Probability of profile-based MSA masking |
| `masked_msa.same_prob` | 0.1 | Probability of same-token MSA masking |
| `masked_msa.uniform_prob` | 0.1 | Probability of uniform MSA masking |

### Mode-Specific Data Settings

| Parameter | `predict` | `eval` | `train` |
|---|---|---|---|
| `fixed_size` | True | True | True |
| `subsample_templates` | False | False | True |
| `masked_msa_replace_fraction` | 0.15 | 0.15 | 0.15 |
| `max_msa_clusters` | 512 | 128 | 128 |
| `max_extra_msa` | 1024 | 1024 | 1024 |
| `max_template_hits` | 4 | 4 | 4 |
| `max_templates` | 4 | 4 | 4 |
| `crop` | False | True | True |
| `crop_size` | None | 512 | 256 |
| `supervised` | False | True | True |
| `uniform_recycling` | False | False | True |
| `shuffle_top_k_prefiltered` | — | — | 20 |
| `clamp_prob` | — | — | 0.9 |
| `max_distillation_msa_clusters` | — | — | 1000 |
| `distillation_prob` | — | — | 0.75 |

### Data Module

| Parameter | Default | Description |
|---|---|---|
| `use_small_bfd` | False | Use reduced BFD database |
| `data_loaders.batch_size` | 1 | Per-loader batch size |
| `data_loaders.num_workers` | 16 | DataLoader worker count |
| `data_loaders.pin_memory` | True | Pin memory for faster GPU transfer |

Sources: [config.py](peptron/model/config.py#L286-L444)

## Model Configuration

The `model` section is the largest configuration domain, governing the ESM2 encoder, template processing, extra MSA stack, evoformer, trunk, structure module, prediction heads, and flow matching.

### ESM2 Encoder

| Parameter | Default | Description |
|---|---|---|
| `esm2.feats` | 2560 | ESM2 embedding dimensionality (3B model) |
| `esm2.num_layers` | 36 | Number of transformer layers |
| `esm2.attention_heads` | 40 | Number of attention heads |
| `esm_type` | `"esm2_3B"` | ESM model variant identifier |
| `fp16_esm` | True | Use FP16 for ESM inference |
| `use_esm_attn_map` | False | Extract attention maps from ESM |
| `esm_ablate_pairwise` | False | Ablate pairwise components |
| `esm_ablate_sequence` | False | Ablate sequence components |
| `esm_input_dropout` | 0 | Dropout on ESM input |
| `embed_aa` | True | Embed amino acid types |
| `bypass_lm` | False | Bypass language model entirely |
| `lddt_head_hid_dim` | 128 | Hidden dimension for pLDDT head |

### Input Embedders

| Parameter | Default | Description |
|---|---|---|
| `input_embedder.tf_dim` | 22 | Target feature dimension |
| `input_embedder.msa_dim` | 49 | MSA feature dimension |
| `input_embedder.relpos_k` | 32 | Relative positional encoding window |
| `input_pair_embedder.min_bin` | 3.25 | Minimum distance bin (Å) |
| `input_pair_embedder.max_bin` | 50.75 | Maximum distance bin (Å) |
| `input_pair_embedder.no_bins` | 39 | Number of distance bins |
| `input_pair_embedder.time_emb_dim` | 256 | Time embedding dimension for flow matching |
| `recycling_embedder.min_bin` | 3.25 | Recycling distance bin minimum |
| `recycling_embedder.max_bin` | 20.75 | Recycling distance bin maximum |
| `recycling_embedder.no_bins` | 15 | Recycling distance bin count |

### Evoformer Stack

| Parameter | Default | Description |
|---|---|---|
| `c_m` | 256 (ref) | MSA pair dimension |
| `c_z` | 128 (ref) | Pair representation dimension |
| `c_hidden_msa_att` | 32 | Hidden dim for MSA attention |
| `c_hidden_opm` | 32 | Hidden dim for outer product mean |
| `c_hidden_mul` | 128 | Hidden dim for multiplicative updates |
| `c_hidden_pair_att` | 32 | Hidden dim for pair attention |
| `no_heads_msa` | 8 | MSA attention heads |
| `no_heads_pair` | 4 | Pair attention heads |
| `no_blocks` | 48 | Number of evoformer blocks |
| `transition_n` | 4 | Transition layer count |
| `msa_dropout` | 0.15 | MSA dropout rate |
| `pair_dropout` | 0.25 | Pair dropout rate |

### FoldingTrunk (ESMFold-compatible)

| Parameter | Default | Description |
|---|---|---|
| `trunk.num_blocks` | 48 | Number of trunk blocks |
| `trunk.sequence_state_dim` | 1024 | Single representation dimension |
| `trunk.pairwise_state_dim` | 128 | Pair representation dimension |
| `trunk.sequence_head_width` | 32 | Sequence attention head width |
| `trunk.pairwise_head_width` | 32 | Pairwise attention head width |
| `trunk.position_bins` | 32 | Positional encoding bins |
| `trunk.dropout` | 0 | Trunk dropout rate |
| `trunk.layer_drop` | 0 | Layer drop rate |
| `trunk.cpu_grad_checkpoint` | False | CPU gradient checkpointing |
| `trunk.chunk_size` | None | Trunk attention chunk size |

### Structure Module

| Parameter | Default | Description |
|---|---|---|
| `c_s` | 384 (ref) | Single representation dim |
| `c_z` | 128 (ref) | Pair representation dim |
| `c_ipa` | 16 | IPA hidden dimension |
| `c_resnet` | 128 | ResNet hidden dimension |
| `no_heads_ipa` | 12 | IPA attention heads |
| `no_qk_points` | 4 | Query/key point count |
| `no_v_points` | 8 | Value point count |
| `no_blocks` | 8 | Structure module blocks |
| `no_transition_layers` | 1 | Transition layers per block |
| `no_resnet_blocks` | 2 | ResNet blocks per iteration |
| `no_angles` | 7 | Torsion angle count |
| `trans_scale_factor` | 10 | Translation scaling factor |
| `dropout_rate` | 0.1 | Structure module dropout |

### Template Configuration

| Parameter | Default | Description |
|---|---|---|
| `template.enabled` | True (ref) | Enable template features |
| `template.embed_angles` | True (ref) | Embed template torsion angles |
| `template.use_unit_vector` | False | Use unit vector representation |
| `template.average_templates` | False | Approximate template computation (saves memory) |
| `template.offload_templates` | False | Offload templates to CPU (for long sequences) |
| `template.template_pair_stack.no_blocks` | 2 | Template pair stack blocks |
| `template.template_pair_stack.no_heads` | 4 | Template pair stack heads |
| `template.template_pair_stack.dropout_rate` | 0.25 | Template pair stack dropout |
| `template.template_pointwise_attention.no_heads` | 4 | Template pointwise attn heads |

### Prediction Heads

| Head | Key Parameters | Default |
|---|---|---|
| **lddt** | `no_bins=50`, `c_hidden=128` | pLDDT confidence prediction |
| **distogram** | `c_z=128(ref)`, `no_bins=64(ref)` | Distance distribution |
| **tm** | `c_z=128(ref)`, `no_bins=64(ref)`, `enabled=False(ref)` | TM-score prediction |
| **masked_msa** | `c_m=256(ref)`, `c_out=23` | Masked MSA prediction |
| **experimentally_resolved** | `c_s=384(ref)`, `c_out=37` | Experimental resolution prediction |

### Flow Matching

The `model.flow_matching` sub-dict controls PepTron's continuous flow matching engine for structure generation.

| Parameter | Default | Description |
|---|---|---|
| `noise_prob` | 0.5 | Probability of replacing input with noise during training |
| `extra_input` | False | Enable extra input channel to the structure head |
| `extra_input_prob` | 0.5 | Probability of providing extra input when enabled |
| `self_cond_prob` | 0.5 | Probability of applying self-conditioning during training |

These three probabilities govern the training-time stochastic augmentation strategy: `noise_prob` controls how often the model sees a fully noisy input (versus a partially noised interpolant), `self_cond_prob` controls self-conditioning injection, and `extra_input_prob` controls the auxiliary input pathway. Different presets tune these jointly — see [Preset Catalogue](#preset-catalogue) below.

Sources: [config.py](peptron/model/config.py#L466-L697)

## Globals Configuration

The `globals` section controls memory-performance trade-offs and shared numerical parameters.

| Parameter | Default | Description |
|---|---|---|
| `blocks_per_ckpt` | None (ref) | Gradient checkpointing granularity; set to 1 in train mode |
| `chunk_size` | 4 (ref) | Attention chunk size for memory reduction |
| `use_lma` | False | Low-memory attention (Staats & Rabe); **mutually exclusive with `use_flash`** |
| `use_flash` | False | FlashAttention; **mutually exclusive with `use_lma`** |
| `use_cuequivariance_attention` | False | Use cuEquivariance for attention; requires `cuequivariance-torch` |
| `use_cuequivariance_multiplicative_update` | False | Use cuEquivariance for multiplicative updates; requires `cuequivariance-torch` |
| `offload_inference` | False | Offload intermediate tensors to CPU during inference |
| `c_z` | 128 (ref) | Global pair channel dimension |
| `c_m` | 256 (ref) | Global MSA channel dimension |
| `c_t` | 64 (ref) | Global template channel dimension |
| `c_e` | 64 (ref) | Global extra MSA channel dimension |
| `c_s` | 384 (ref) | Global single representation dimension |
| `eps` | 1e-8 (ref) | Global numerical stability epsilon |

> [!TIP]
> When `long_sequence_inference` is enabled, the system automatically forces `use_lma=True`, `use_flash=False`, `offload_inference=True`, and disables chunk-size tuning across all stacks — a memory-optimized profile for sequences exceeding ~1000 residues.

Sources: [config.py](peptron/model/config.py#L447-L465), [config.py](peptron/model/config.py#L235-L257)

## Loss Configuration

Each loss term has an independent `weight` parameter and task-specific configuration. The total training loss is a weighted sum of all enabled terms.

| Loss Term | Weight | Key Parameters |
|---|---|---|
| **distogram** | 0.3 | `min_bin=2.3125`, `max_bin=21.6875`, `no_bins=64` |
| **fape** (total) | 1.0 | See backbone/sidechain sub-weights |
| &nbsp;&nbsp;fape.backbone | 0.5 | `clamp_distance=10.0`, `loss_unit_distance=10.0` |
| &nbsp;&nbsp;fape.sidechain | 0.5 | `clamp_distance=10.0`, `length_scale=10.0` |
| **plddt_loss** | 0.01 | `cutoff=15.0`, `no_bins=50`, `min_resolution=0.1`, `max_resolution=3.0` |
| **masked_msa** | 2.0 | Cross-entropy on masked MSA tokens |
| **supervised_chi** | 1.0 | `chi_weight=0.5`, `angle_norm_weight=0.01` |
| **violation** | 0.0 | `violation_tolerance_factor=12.0`, `clash_overlap_tolerance=1.5` |
| **experimentally_resolved** | 0.0 | `min_resolution=0.1`, `max_resolution=3.0` |
| **tm** | 0.0 | `max_bin=31`, `no_bins=64`; enabled only when `tm_enabled=True` |

The `idp_finetuning_no_templ` preset re-weights these losses for intrinsically disordered protein training: `distogram=0.2`, `fape.backbone=0.6`, `fape.sidechain=0.4`, `plddt=0.02`, `masked_msa=1.0`, `supervised_chi=0.50`.

Sources: [config.py](peptron/model/config.py#L705-L768)

## Relax Configuration

AMBER relaxation settings applied post-inference (disabled by default with `max_iterations=0`).

| Parameter | Default | Description |
|---|---|---|
| `max_iterations` | 0 | Maximum relaxation iterations (0 = disabled) |
| `tolerance` | 2.39 | Convergence tolerance |
| `stiffness` | 10.0 | Constraint stiffness |
| `max_outer_iterations` | 20 | Outer loop iterations |
| `exclude_residues` | [] | Residue indices to exclude from relaxation |

Sources: [config.py](peptron/model/config.py#L698-L704)

## Training Configuration

The `training` section controls the training loop, distributed parallelism, data paths, and dataset mixing ratios.

### Optimizer and Schedule

| Parameter | Default | Description |
|---|---|---|
| `n_steps_train` | 2500 | Total training steps |
| `warmup_steps_percentage` | 0.10 | Fraction of steps for LR warmup |
| `steps_to_save_ckpt` | 100 | Checkpoint saving interval (steps) |
| `val_check_interval` | 100 | Validation interval (steps) |
| `limit_val_batches` | 3 | Number of validation batches |
| `precision` | `"bf16-mixed"` | Training precision |

The optimizer is configured programmatically in [`train.py`](peptron/train.py#L158-L176) as Adam with `lr=1e-4`, `weight_decay=0.01`, `β₁=0.9`, `β₂=0.95`, and a `WarmupAnnealDecayHoldScheduler` with `max_lr=1e-4`, `min_lr=1e-6`, `anneal_percentage=0.15`.

### Distributed Parallelism

| Parameter | Default | Description |
|---|---|---|
| `micro_batch_size` | 8 | Per-device micro-batch size |
| `num_nodes` | 1 | Number of compute nodes |
| `devices` | 8 | GPUs per node |
| `tensor_model_parallel_size` | 1 | Tensor model parallelism degree |
| `pipeline_model_parallel_size` | 1 | Pipeline model parallelism degree |
| `accumulate_grad_batches` | 1 | Gradient accumulation steps |

### Data Paths and Mixing

| Parameter | Default | Description |
|---|---|---|
| `train_data_dir_pdb` | (path) | PDB training data directory |
| `val_data_dir_pdb` | (path) | PDB validation data directory |
| `train_data_dir_idp` | (path) | IDRome training data directory |
| `val_data_dir_idp` | (path) | IDRome validation data directory |
| `train_msa_dir_pdb` | (path) | PDB training MSA directory |
| `val_msa_dir_pdb` | (path) | PDB validation MSA directory |
| `train_msa_dir_idp` | (path) | IDRome training MSA directory |
| `dataset_prob_pdb` | 0.3 | PDB sampling probability in mixed dataset |
| `dataset_prob_idp` | 0.7 | IDRome sampling probability in mixed dataset |
| `train_chains_pdb` | (path) | PDB training chain CSV |
| `valid_chains_pdb` | (path) | PDB validation chain CSV (CAMEO2022) |
| `train_chains_idp` | (path) | IDRome training chain CSV |
| `filter_chains` | True | Apply temporal filter on PDB chains |
| `train_cutoff` | `"2020-05-01"` | Temporal cutoff for PDB training data |
| `train_clusters` | (path) | PDB cluster file for filtering |

### Sampling and Freezing

| Parameter | Default | Description |
|---|---|---|
| `sample_train_confs_pdb` | False | Sample multiple PDB conformations during training |
| `sample_train_confs_idp` | True | Sample multiple IDRome conformations during training |
| `sample_val_confs_pdb` | False | Sample multiple PDB conformations during validation |
| `first_as_template` | False | Use first conformation as template |
| `encoder_frozen` | True | Freeze ESM2 encoder weights |
| `structure_frozen` | False | Freeze structure head weights |
| `pretrained_structure_head_path` | (path) | Path to pre-trained structure head checkpoint |

Sources: [config.py](peptron/model/config.py#L770-L818), [train.py](peptron/train.py#L158-L176)

## Inference Configuration

The `inference` section governs flow-matching sampling at prediction time.

| Parameter | Default | Description |
|---|---|---|
| `chains_path` | `"/data/input"` | Path to input CSV with chain identifiers |
| `checkpoint_path` | `""` | Path to model checkpoint |
| `results_path` | `""` | Output directory for predictions |
| `msa_dir` | `""` | MSA directory (optional) |
| `as_protein` | False | Treat input as raw protein sequence |
| `no_diffusion` | False | Disable flow-matching sampling (deterministic forward pass) |
| `self_cond` | False | Enable self-conditioning during inference |
| `noisy_first` | False | Apply noise to first step |
| `samples` | 100 | Number of ensemble samples to generate |
| `tmax` | 1.0 | Maximum integration time; values in (0, 1) enable partial denoising from t=1→tmax→0 |
| `steps` | 10 | Number of Euler integration steps |
| `precision` | `"bf16-mixed"` | Inference precision |
| `num_gpus` | 1 | Number of GPUs |
| `num_nodes` | 1 | Number of compute nodes |
| `micro_batch_size` | 2 | Per-device micro-batch size |
| `max_batch_size` | 10 | Maximum batch size for chunked sampling |
| `num_workers` | 16 | DataLoader worker count |
| `tensor_model_parallel_size` | 1 | Tensor parallelism degree |
| `pipeline_model_parallel_size` | 1 | Pipeline parallelism degree |
| `prediction_interval` | `"epoch"` | Write interval: `"epoch"` or `"batch"` |
| `config_class` | `"ESMFoldSeqConfig"` | Model config class: `"ESMFoldSeqConfig"` or `"ESM2Config"` |
| `use_cuequivariance` | True | Enable cuEquivariance for attention and multiplicative updates |
| `pdb_id` | [] | Specific PDB IDs to predict |
| `runtime_json` | `""` | Path to runtime JSON configuration |

### Inference Schedule Construction

The time schedule for flow-matching integration is constructed in [`infer.py`](peptron/infer.py#L190-L196): when `tmax=1.0`, the schedule is `linspace(1, 0, steps+1)`; when `0 < tmax < 1`, the schedule is `[1.0] + linspace(tmax, 0, steps+1)`, enabling a two-phase denoising that first deterministically maps from t=1 to t=tmax, then integrates from tmax to 0.

Sources: [config.py](peptron/model/config.py#L822-L847), [infer.py](peptron/infer.py#L190-L207)

## Preset Catalogue

The `get_config(name)` function applies named presets that encode specific training and inference regimes. The table below documents every available preset and the key overrides it applies relative to the base configuration.

### Training Presets

| Preset | crop_size | noise_prob | self_cond_prob | extra_input_prob | templates | recycling | Notes |
|---|---|---|---|---|---|---|---|
| `initial_training` | 256 | 0.5 | 0.5 | 0.5 | enabled | 3 | AF2 baseline, no overrides |
| `finetuning` | 384 | 0.5 | 0.5 | 0.5 | enabled | 3 | Increased MSA clusters, violation weight=1 |
| `finetuning_ptm` | 384 | 0.5 | 0.5 | 0.5 | enabled | 3 | +TM head, tm.weight=0.1 |
| `finetuning_no_templ` | 384 | 0.5 | 0.5 | 0.5 | **disabled** | 3 | No templates |
| `finetuning_no_templ_ptm` | 384 | 0.5 | 0.5 | 0.5 | **disabled** | 3 | No templates + TM head |
| `idp_finetuning_no_templ` | 384 | 0.5 | 0.5 | 0.5 | **disabled** | **0** | IDP-tuned loss weights |
| `peptron_o_mixed` | **512** | 0.5 | 0.5 | 0.5 | **disabled** | **0** | Mixed PDB+IDRome training |
| `peptron_o_pdb_idrome` | **512** | **0.9** | **0.0** | 0.5 | **disabled** | **0** | High noise, no self-cond |
| `peptron_o_pdb_idrome_violation` | **512** | **0.9** | **0.0** | 0.5 | **disabled** | **0** | +violation weight=1 |

### Inference Presets

| Preset | Templates | TM Head | Extra MSA | Notes |
|---|---|---|---|---|
| `model_1` / `model_1_ptm` | enabled | ptm only | 5120 | Template-using models |
| `model_2` / `model_2_ptm` | enabled | ptm only | default | Template-using, no extra MSA override |
| `model_3` / `model_3_ptm` | **disabled** | ptm only | 5120 | No-template models |
| `model_4` / `model_4_ptm` | **disabled** | ptm only | 5120 | No-template models |
| `model_5` / `model_5_ptm` | **disabled** | ptm only | default | Minimal no-template |
| `peptron_o_pdb` | **disabled** | — | — | No templates, no recycling |
| `peptron_o_idp` | **disabled** | — | — | noise_prob=0.9, self_cond_prob=0.0 |
| `peptron_o_pdb_last_steps` | **disabled** | enabled | — | +violation, +TM, +exp_resolved |
| `peptron_o_inference` | **disabled** | — | — | Default inference preset |

Sources: [config.py](peptron/model/config.py#L67-L233)

## Config Constraints and Validation

The `enforce_config_constraints` function validates the following rules at configuration time:

| Constraint | Rule | Error |
|---|---|---|
| Template averaging vs. offloading | `average_templates` and `offload_templates` are **mutually exclusive** | `ValueError` |
| LMA vs. FlashAttention | `use_lma` and `use_flash` are **mutually exclusive** | `ValueError` |
| FlashAttention availability | `use_flash=True` requires `flash_attn` package installed | `ValueError` |
| cuEquivariance availability | `use_cuequivariance_*` requires `cuequivariance_torch` installed | `ValueError` |
| Inference offload auto-enable | `offload_inference=True` without `average_templates=True` forces `offload_templates=True` | Automatic |

Additionally, mode-specific constraints are enforced in `get_config`:

- **Train mode** forces: `blocks_per_ckpt=1`, `chunk_size=None`, `use_lma=False`, `offload_inference=False`, `average_templates=False`, `offload_templates=False`
- **Long sequence inference** forces: `offload_inference=True`, `use_lma=True`, `use_flash=False`, and disables chunk-size tuning on all stacks
- **Low precision** mode sets: `eps=1e-4`, `inf=1e4`

Sources: [config.py](peptron/model/config.py#L27-L58), [config.py](peptron/model/config.py#L235-L258)

## ESM2 Pretraining Configuration

The ESM2 encoder has its own Pydantic-based configuration system defined in [`esm2/run/config_models.py`](esm2/run/config_models.py#L40-L229), separate from the main `ConfigDict` hierarchy.

### ESM2DataConfig

| Parameter | Default | Description |
|---|---|---|
| `train_cluster_path` | (required) | Path to training cluster file |
| `train_database_path` | (required) | Path to training database |
| `valid_cluster_path` | (required) | Path to validation cluster file |
| `valid_database_path` | (required) | Path to validation database |
| `micro_batch_size` | 8 | Micro-batch size |
| `result_dir` | `"./results"` | Results directory |
| `min_seq_length` | 128 | Minimum sequence length |
| `max_seq_length` | 128 | Maximum sequence length |
| `random_mask_strategy` | `ALL_TOKENS` | Masking strategy enum |
| `num_dataset_workers` | 0 | Dataset worker count |

### ExposedESM2PretrainConfig

| Parameter | Default | Description |
|---|---|---|
| `use_esm_attention` | False | Use ESM2 custom attention (skip TE acceleration) |
| `token_dropout` | True | Enable token dropout |
| `normalize_attention_scores` | False | Normalize attention scores |
| `variable_seq_lengths` | False | Enable variable sequence lengths |
| `core_attention_override` | None | Override attention module class |

### ESM2 Model Recipes

Pre-defined recipes in [`esm2/run/recipes.py`](esm2/run/recipes.py#L39-L476) configure the full `MainConfig` for specific model sizes:

| Recipe | Layers | Hidden | Heads | FFN Hidden | Seq Length | Precision |
|---|---|---|---|---|---|---|
| `esm2_8m` | 6 | 320 | 20 | 1280 | 1024 | bf16-mixed |
| `esm2_650m` | 33 | 1280 | 20 | 5120 | 1024 | bf16-mixed |

Base recipe defaults: `optimizer="adam"`, `lr=4e-4`, `warmup_steps=2000`, `lr_scheduler="warmup_anneal"`, `tensor_model_parallel_size=1`, `pipeline_model_parallel_size=1`, `ddp="megatron"`.

Sources: [config_models.py](esm2/run/config_models.py#L40-L229), [recipes.py](esm2/run/recipes.py#L39-L197)

## Shell Script Configuration

### Training Launch

[`run_peptron_train.sh`](run_peptron_train.sh#L1-L5) sets `TORCHDYNAMO_SUPPRESS_ERRORS=1` and `CUDA_LAUNCH_BLOCKING=1`, then invokes `python -m peptron.train`. The default config preset is `peptron_o_mixed` (defined at [`train.py`](peptron/train.py#L51) L51).

[`run_peptron_distributed_train.sh`](run_peptron_distributed_train.sh#L1-L8) adds `CUDA_DEVICE_MAX_CONNECTIONS=1` and launches via `torchrun --nproc_per_node=8`.

### Inference Launch

[`run_peptron_infer.sh`](run_peptron_infer.sh#L1-L82) accepts CLI flags and forwards them to `python -m peptron.infer` with the following defaults:

| CLI Flag | Default | Maps To |
|---|---|---|
| `--input` / `-i` | (required) | `config.inference.chains_path` |
| `--checkpoint` / `-c` | (path) | `config.inference.checkpoint_path` |
| `--results` / `-r` | `"results"` | `config.inference.results_path` |
| `--filter-unphysical` / `-f` | `true` | Post-hoc unphysical trajectory filter |

The script then applies these inference overrides: `num_nodes=1`, `num_gpus=1`, `tensor_model_parallel_size=1`, `pipeline_model_parallel_size=1`, `micro_batch_size=1`, `max_batch_size=1`, `num_workers=8`, `samples=10`, `steps=10`, `tmax=1`. After inference, it runs [`peptron.compress_ensemble`](peptron/compress_ensemble.py) on each result subdirectory with `--filter-unphysical`.

Sources: [run_peptron_train.sh](run_peptron_train.sh#L1-L5), [run_peptron_distributed_train.sh](run_peptron_distributed_train.sh#L1-L8), [run_peptron_infer.sh](run_peptron_infer.sh#L1-L82)

## EMA Configuration

| Parameter | Default | Description |
|---|---|---|
| `ema.decay` | 0.999 | Exponential moving average decay for model weights |

Sources: [config.py](peptron/model/config.py#L769)

## Runtime Mode Flags

Three top-level boolean flags control global behavior outside the nested config domains:

| Flag | Default | Effect |
|---|---|---|
| `mode` | `"train"` | Sets operational mode; triggers train-mode constraint enforcement |
| `low_prec` | False | When True, sets `eps=1e-4` and `inf=1e4` for FP16-compatible numerics |
| `long_sequence_inference` | False | When True, forces memory-optimized inference profile (LMA, offloading, no Flash) |

Sources: [config.py](peptron/model/config.py#L819-L821)

## Config File Specification

The training and inference entrypoints use `absl.app` with `config_flags.DEFINE_config_file` to allow runtime overrides via command-line flags. The config file path follows the syntax `module_path:attribute_name`:

- **Training**: `--config=peptron/model/config.py:peptron_o_mixed` (default at [`train.py`](peptron/train.py#L51) L51)
- **Inference**: `--config=peptron/model/config.py:peptron_o_inference` (default at [`infer.py`](peptron/infer.py#L60) L60)

Any nested field can be overridden at launch time using the `--config.<path>.<field>=<value>` syntax, e.g. `--config.training.micro_batch_size=4 --config.model.flow_matching.noise_prob=0.8`.

For further details on the architectural components these parameters control, consult [Architecture Overview](4-architecture-overview), [Continuous Flow Matching](5-continuous-flow-matching), [Self-Conditioning and Inference Schedule](7-self-conditioning-and-inference-schedule), and [Loss Functions and Validation Metrics](13-loss-functions-and-validation-metrics).