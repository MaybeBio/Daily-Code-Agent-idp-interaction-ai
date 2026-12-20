

PepTron ships with two categories of pre-trained checkpoints: the **ESM2 sequence encoder** (inherited from BioNeMo) and the **PepTron structure model** itself (ESMFoldSeqModel with flow-matching head). Understanding how these checkpoints compose into a full inference pipeline is essential before running predictions or fine-tuning.

## Model Architecture Composition

Every PepTron checkpoint is a **two-stage architecture** — a frozen ESM2 backbone that produces per-residue embeddings, followed by a trainable `StructureHead` that converts those embeddings into 3D coordinates via continuous flow matching. The composition is expressed in the `ESMFoldSeqModel` class, which inherits from `ESM2Model` and attaches the structure head at the post-processing pipeline stage.

```mermaid
graph LR
    A["Amino Acid Sequence"] --> B["ESM2 Encoder<br/>(frozen)"]
    B --> C["Per-residue Embeddings<br/>[B, L, Layers, C]"]
    C --> D["esm_s_combine + esm_s_mlp"]
    D --> E["StructureHead"]
    E --> F["FoldingTrunk<br/>(48 blocks)"]
    F --> G["Flow Matching<br/>Velocity Prediction"]
    G --> H["3D Coordinates<br/>(pseudo-beta)"]
    style B fill:#4a6fa5,color:#fff
    style E fill:#c0392b,color:#fff
    style G fill:#27ae60,color:#fff
```

The encoder is **frozen by default** (`encoder_frozen: True`), meaning only the `StructureHead` parameters are updated during training. This design separates sequence understanding (ESM2's pre-trained knowledge) from structure generation (PepTron's learned flow-matching dynamics).

Sources: [model.py](peptron/model/model.py#L56-L149), [config.py](peptron/model/config.py#L815-L817)

## ESM2 Backbone Variants

PepTron is built on the **ESM2-3B** variant, but the BioNeMo framework provides three ESM2 pre-trained sizes. Each variant is defined as a recipe in the training infrastructure and determines the dimensionality of the sequence embeddings fed into the `StructureHead`.

| Variant | Layers | Hidden Size | Attention Heads | FFN Hidden | Approx. Params | Tensor Parallel |
|---------|--------|-------------|-----------------|------------|----------------|-----------------|
| **ESM2-8M** | 6 | 320 | 20 | 1,280 | ~8M | 1 |
| **ESM2-650M** | 33 | 1,280 | 20 | 5,120 | ~650M | 1 |
| **ESM2-3B** | 36 | 2,560 | 40 | 10,240 | ~3B | 2 |

The **ESM2-3B** is the default backbone used in PepTron, as configured in the model config under `model.esm2`: `feats: 2560`, `num_layers: 36`, `attention_heads: 40`. This variant requires tensor model parallelism of at least 2 for distributed training. The `esm_type` field in the config is set to `"esm2_3B"`.

> [!TIP]
> When loading a PepTron checkpoint, the ESM2 encoder weights are loaded from the same checkpoint file — there is no separate ESM2 checkpoint to provide. The `initial_ckpt_path` in the training config points to a single `.nemo` or Megatron checkpoint containing both the encoder and structure head weights.

Sources: [recipes.py](esm2/run/recipes.py#L115-L227), [config.py](peptron/model/config.py#L571-L578)

## PepTron Configuration Presets

The `get_config()` function in `peptron/model/config.py` defines named presets that configure the model for different training regimes and inference. Each preset modifies the base `config` dictionary to set template usage, flow-matching probabilities, crop sizes, and loss weights.

### Training Presets

| Preset | Templates | Crop Size | Noise Prob | Self-Cond Prob | Extra Input Prob | Purpose |
|--------|-----------|-----------|------------|----------------|------------------|---------|
| `initial_training` | ✅ | 256 | 0.5 | 0.5 | 0.5 | Base AF2-style initialization |
| `finetuning` | ✅ | 384 | 0.5 | 0.5 | 0.5 | Standard fine-tuning with violation loss |
| `finetuning_ptm` | ✅ | 384 | 0.5 | 0.5 | 0.5 | Fine-tuning with TM head enabled |
| `idp_finetuning_no_templ` | ❌ | 384 | 0.5 | 0.5 | 0.5 | IDP-focused fine-tuning, no templates |
| `peptron_o_mixed` | ❌ | 512 | 0.5 | 0.5 | 0.5 | **Mixed PDB+IDRome training** |
| `peptron_o_pdb_idrome` | ❌ | 512 | 0.9 | 0.0 | 0.5 | PDB+IDRome with high noise |
| `peptron_o_pdb_idrome_violation` | ❌ | 512 | 0.9 | 0.0 | 0.5 | Above + violation loss |

### Inference Presets

| Preset | Templates | Recycling Iters | Purpose |
|--------|-----------|-----------------|---------|
| `peptron_o_inference` | ❌ | 0 | **Standard PepTron inference** |
| `peptron_o_pdb` | ❌ | 0 | PDB-only inference |
| `peptron_o_idp` | ❌ | 0 | IDP-only inference (noise_prob=0.9, self_cond=0.0) |
| `peptron_o_pdb_last_steps` | ❌ | 0 | PDB inference with violation + TM loss |

The **default training preset** is `peptron_o_mixed` (referenced in `peptron/train.py`), and the **default inference preset** is `peptron_o_inference` (referenced in `peptron/infer.py`). All PepTron presets disable templates (`template.enabled: False`) and set `max_recycling_iters: 0`, reflecting PepTron's flow-matching design which replaces iterative recycling with ODE-based sampling.

Sources: [config.py](peptron/model/config.py#L67-L261), [train.py](peptron/train.py#L51), [infer.py](peptron/infer/infer.py#L60)

## Flow Matching Inference Parameters

When running inference with a pre-trained PepTron checkpoint, the flow-matching ODE solver is controlled by three key parameters that determine the quality and diversity of generated structures:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `samples` | 10 | Number of independent structure samples per sequence |
| `steps` | 10 | Number of ODE discretization steps per sample |
| `tmax` | 1.0 | Maximum integration time; controls noise-to-structure schedule |

The inference schedule is constructed as `np.linspace(tmax, 0, steps + 1)`, integrating backward from `tmax` to 0. When `0 < tmax < 1.0`, a warm-start step at `t=1.0` is prepended, allowing the model to first predict from pure noise before refining from the intermediate `tmax` state.

```mermaid
graph LR
    subgraph "Sampling Pipeline (per sequence)"
        N["Harmonic Prior<br/>x₀ ~ N(0, Σ)"] --> S1["Sample 1"]
        N --> S2["Sample 2"]
        N --> SN["Sample N"]
        S1 --> ODE1["ODE Solver<br/>(steps=10)"]
        S2 --> ODE2["ODE Solver<br/>(steps=10)"]
        SN --> ODEN["ODE Solver<br/>(steps=10)"]
        ODE1 --> P1["Structure 1"]
        ODE2 --> P2["Structure 2"]
        ODEN --> PN["Structure N"]
    end
    P1 --> E["Ensemble<br/>Compression"]
    P2 --> E
    PN --> E
    E --> F["Filtered PDB<br/>Ensemble"]
    style N fill:#8e44ad,color:#fff
    style E fill:#e67e22,color:#fff
```

After generating all samples, PepTron runs `peptron.compress_ensemble` with `--filter-unphysical` to remove structures with unphysical geometries, producing a final filtered ensemble.

Sources: [infer.py](peptron/infer.py#L189-L196), [run_peptron_infer.sh](run_peptron_infer.sh#L64-L81)

## Running Inference with Pre-trained Checkpoints

The inference shell script `run_peptron_infer.sh` provides the canonical interface for running predictions. It accepts three required parameters:

| Flag | Description |
|------|-------------|
| `--input` / `-i` | Path to CSV file with input sequences |
| `--checkpoint` / `-c` | Path to the PepTron `.nemo` checkpoint |
| `--results` / `-r` | Output directory for predicted structures |
| `--filter-unphysical` / `-f` | Enable unphysical trajectory filtering |

**Example invocation:**

```bash
./run_peptron_infer.sh \
    --input sequences.csv \
    --checkpoint /path/to/peptron-checkpoint \
    --results predictions/
```

Under the hood, this calls `python -m peptron.infer` with the following default parallelism and sampling settings: single-node single-GPU inference, micro-batch size of 1, 10 samples per sequence, 10 ODE steps, and `tmax=1.0`. All parameters can be overridden via the `--config.*` flag namespace.

Sources: [run_peptron_infer.sh](run_peptron_infer.sh#L1-L82), [infer.py](peptron/infer.py#L72-L97)

## Model Dimensions Summary

The full PepTron model has the following key dimensional parameters, defined as field references in the config so they propagate consistently across all sub-modules:

| Symbol | Value | Role |
|--------|-------|------|
| `c_z` | 128 | Pairwise (z-pair) state dimension |
| `c_m` | 256 | MSA (m-pair) state dimension |
| `c_s` | 384 | Single sequence state dimension |
| `c_e` | 64 | Extra MSA embedding dimension |
| `c_t` | 64 | Template embedding dimension |

The `FoldingTrunk` operates with `sequence_state_dim: 1024` and `pairwise_state_dim: 128` across 48 transformer blocks. The `StructureHead` combines ESM2 embeddings (2560-dim from 37 layers) through a learned `esm_s_combine` softmax weighting and an `esm_s_mlp` projection (2560 → 1024), fusing sequence representations with pairwise distance embeddings and Gaussian Fourier time projections before entering the trunk.

Sources: [config.py](peptron/model/config.py#L264-L277), [config.py](peptron/model/config.py#L599-L629), [model.py](peptron/model/model.py#L181-L209)

## Checkpoint Loading and Config Classes

PepTron supports two config classes for checkpoint loading, specified via the `config.inference.config_class` field:

| Config Class | Module | Use Case |
|-------------|--------|----------|
| `ESMFoldSeqConfig` | `peptron.model.model` | **Full PepTron model** — loads ESM2 encoder + StructureHead + flow matching |
| `ESM2Config` | `esm2.model.model` | ESM2-only — loads just the sequence encoder for embedding extraction |

The default is `ESMFoldSeqConfig`. When loading a checkpoint, the `get_esmfoldconfig()` function constructs the full model configuration, passing the checkpoint path via `initial_ckpt_path` and setting `pretrained_structure_head_path` to load structure-specific weights separately if needed. The encoder weights are frozen after loading (`encoder_frozen: True`), while the structure head remains trainable by default (`structure_frozen: False`).

> [!TIP]
> The `initial_ckpt_skip_keys_with_these_prefixes` parameter is set to an empty list by default during inference, meaning all keys from the checkpoint are loaded. If you encounter key mismatches when fine-tuning from a checkpoint trained with a different config preset, you can use this parameter to skip incompatible keys rather than silently failing.

Sources: [infer.py](peptron/infer.py#L66-L69), [infer.py](peptron/infer.py#L174-L182), [config.py](peptron/model/config.py#L844-L846)

## What's Next

Now that you understand the pre-trained model landscape, explore how these components work in detail:

- **[Architecture Overview](4-architecture-overview)** — end-to-end data flow from sequence to 3D structure
- **[ESM2 Sequence Encoder](8-esm2-sequence-encoder)** — internals of the frozen backbone and embedding extraction
- **[Continuous Flow Matching](5-continuous-flow-matching)** — how the ODE solver generates structures from noise
- **[Inference and Ensemble Generation](15-inference-and-ensemble-generation)** — distributed inference, sampling strategies, and ensemble filtering
- **[Configuration Reference](16-configuration-reference)** — complete parameter reference for all config presets