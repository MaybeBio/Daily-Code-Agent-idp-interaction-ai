

PepTron is a **flow-matching protein structure prediction system** that synthesizes a frozen ESM2 sequence encoder with a trainable structure head, governed by continuous flow matching against a harmonic prior. This page provides the top-level architectural map — the data flow, the module hierarchy, and the design decisions that bind them — leaving deeper component analysis to subsequent pages in the catalog.

## System Architecture at a Glance

The full forward path transforms an amino-acid sequence into 3D atomic coordinates through four tightly-coupled stages: **(1)** sequence encoding via ESM2, **(2)** geometric input construction from noised coordinates and flow time, **(3)** pair-stack refinement followed by FoldingTrunk attention, and **(4)** structure module decoding into all-atom positions. During training, a `FlowSteps` controller orchestrates noise injection, self-conditioning, and metric logging around this core forward pass.

```mermaid
graph TB
    subgraph Input
        AA["Amino Acid Sequence<br/>(aatype, mask, residx)"]
        T["Flow Time t ∈ 0,1"]
    end

    subgraph ESM2["ESM2 Encoder (frozen)"]
        ESM_FWD["ESM2Model.forward()<br/>36 layers, 40 heads"]
        ESM_COMB["Learnable layer combination<br/>softmax-weighted sum"]
        ESM_MLP["esm_s_mlp:<br/>LayerNorm → Linear → ReLU → Linear"]
    end

    subgraph InputConstruction["Geometric Input Construction"]
        PB["Pseudo-Beta Distances<br/>(noised pair distances)"]
        DGRAM["Distance Gram Binning<br/>(39 bins, 3.25–50.75 Å)"]
        IP_EMB["InputPairEmbedding<br/>Linear: 39 → c_z=128"]
        IPS["InputPairStack<br/>4 blocks, triangular attn + mul update"]
        TPROJ["GaussianFourierProjection<br/>(time → 256-dim)"]
        T_EMB["TimeEmbedding<br/>Linear: 256 → c_z=128"]
    end

    subgraph Trunk["FoldingTrunk"]
        RP["RelativePosition Embedding<br/>(32 bins)"]
        TSA["×48 TriangularSelfAttentionBlocks<br/>seq: 1024-d, pair: 128-d"]
        SM["StructureModule<br/>(IPA, 8 blocks)"]
    end

    subgraph Heads["Output Heads"]
        DISTO["Distogram Head"]
        PTM["pTM Head"]
        LDDT["plDDT Head"]
        ATOM37["atom14 → atom37<br/>Final Atom Positions"]
    end

    AA --> ESM_FWD --> ESM_COMB --> ESM_MLP
    PB --> DGRAM --> IP_EMB --> IPS
    T --> TPROJ --> T_EMB
    IPS --> PAIR_SUM["Pair State s_z_0"]
    T_EMB --> PAIR_SUM
    ESM_MLP --> SEQ_STATE["Sequence State s_s_0"]
    AA --> SEQ_STATE

    SEQ_STATE --> RP
    PAIR_SUM --> RP
    RP --> TSA --> SM
    SM --> DISTO
    SM --> PTM
    SM --> LDDT
    SM --> ATOM37
```

Sources: [model.py](peptron/model/model.py#L56-L149), [model.py](peptron/model/model.py#L152-L250), [model.py](peptron/model/model.py#L313-L500)

## Two-Level Model Hierarchy

PepTron's model is organized as a **composition of two `nn.Module` classes** that cleanly separate the language-model backbone from the structure-prediction head, enabling independent freezing and Megatron pipeline-parallel staging.

| Class | Role | Trainable? | Key Sub-modules |
|---|---|---|---|
| `ESMFoldSeqModel` | Wraps ESM2 encoder; manages pipeline-parallel split | Encoder frozen via `encoder_frozen` flag | `ESM2Model` (parent), `StructureHead` |
| `StructureHead` | Full structure prediction pipeline from ESM embeddings to 3D coordinates | Selectively frozen via `structure_frozen` flag | `esm_s_mlp`, `embedding`, `input_pair_embedding`, `input_pair_stack`, `input_time_projection`, `trunk` (FoldingTrunk), `distogram_head`, `ptm_head`, `lddt_head` |

The `ESMFoldSeqModel.forward()` delegates entirely to `StructureHead`, after the encoder has produced hidden states. The encoder's multi-layer hidden states are extracted as `[B, L, Layers, C]`, combined via a learnable softmax-weighted sum across layers, then projected through the MLP. The **BOS/EOS token handling** is asymmetric: a BOS token is prepended and an EOS replaces the first padding position, then both are stripped from the final representation.

Sources: [model.py](peptron/model/model.py#L56-L149), [model.py](peptron/model/model.py#L100-L143)

## StructureHead Forward Pass — Data Flow Detail

The `StructureHead.forward()` method implements the central computation graph. Here is the precise sequence of operations, annotated with tensor shapes (where `B` = batch, `L` = sequence length):

**Stage 1 — Sequence Representation.** ESM2 hidden states are softmax-combined across layers and projected: `esm_s` → `esm_s_mlp` → `s_s_0` of shape `[B, L, c_s]`. An amino-acid embedding is added: `s_s_0 += embedding(aa)`.

**Stage 2 — Pair Representation from Noised Geometry.** If `noised_pseudo_beta_dists` is present in the batch (flow-matching mode), the pairwise distances are binned into a distance gram (39 bins spanning 3.25–50.75 Å), embedded via `input_pair_embedding`, and refined through `InputPairStack` (4 blocks of triangular attention + multiplicative update). The flow time `t` is projected through a `GaussianFourierProjection` → `Linear` pathway and **broadcast-added** to every pair position: `inp_z += time_emb[:, None, None]`.

**Stage 3 — Extra Input Pathway (optional).** When `flow_matching.extra_input` is enabled, a **second parallel pathway** processes ground-truth or auxiliary atom positions through `extra_input_pair_embedding` + `extra_input_pair_stack`, and the result is added to the pair state: `inp_z += extra_inp_z`. This provides the model with structural side-information during training.

**Stage 4 — Self-Conditioning / Recycling.** If `prev_outputs` is provided (from a prior forward pass), the previous sequence state, pair state, and distogram are LayerNorm'd and added as residual connections. This implements the self-conditioning mechanism that enables iterative refinement.

**Stage 5 — FoldingTrunk.** The sequence and pair states enter the trunk, which applies relative positional encoding, 48 `TriangularSelfAttentionBlock` iterations, and finally the `StructureModule` (IPA-based, 8 blocks) to produce atom positions.

**Stage 6 — Output Heads.** The trunk outputs feed the distogram, pTM, plDDT, and language-model heads. Final atom positions are converted from atom14 to atom37 representation.

Sources: [model.py](peptron/model/model.py#L313-L500), [input_stack.py](peptron/model/input_stack.py#L184-L303)

## Flow Matching Controller — FlowSteps

The `FlowSteps` class (present in two variants: `flow.py` and `flowmoco.py`) is the **orchestration layer** that wraps the model's forward pass with flow-matching-specific logic during both training and inference.

### Training Forward Step (`peptron_forward_step`)

The `peptron_forward_step` function implements a probabilistic training regime with three stochastic gates controlled by configuration probabilities:

| Gate | Probability | Action |
|---|---|---|
| **Noise injection** | `noise_prob` (default 0.5) | Calls `_add_noise(batch)` to sample harmonic prior, interpolate, and inject noised distances + time `t` into batch |
| **Extra input removal** | `1 - extra_input_prob` | Removes `extra_all_atom_positions` from batch, forcing the model to predict without structural side-info |
| **Self-conditioning** | `self_cond_prob` (default 0.5) | Runs a `torch.no_grad()` forward pass to obtain `prev_outputs`, fed to the main forward pass |

If noise injection is skipped (`noise_prob` gate fails), the model receives `t=1` (pure data signal), effectively training on deterministic structure prediction as well.

### Noise Injection (`_add_noise`)

The core training noise process: (1) sample from `HarmonicPrior`, (2) RMSD-align the noise to the data, (3) sample uniform time `t`, (4) linearly interpolate `noisy_beta = (1-t) * x1 + t * noisy`, (5) compute pairwise distances and inject into the batch.

Sources: [flow.py](peptron/model/flow.py#L42-L133), [flow.py](peptron/model/flow.py#L268-L336), [flowmoco.py](peptron/model/flowmoco.py#L43-L118)

## Harmonic Prior

The `HarmonicPrior` class implements a **Gaussian distribution on backbone coordinates** whose covariance is the pseudo-inverse of a discrete Laplacian (harmonic) matrix `J`. The matrix encodes nearest-neighbor spring connections with stiffness `a = 3/(3.8²)`, where 3.8 Å is the characteristic Cα–Cα bond length. The eigendecomposition `J = P D Pᵀ` is precomputed, and sampling proceeds as `P · (D⁻ᐟ² · z)` where `z ~ N(0, I)`. This prior produces **physically realistic backbone-like conformations** as the starting point for flow matching.

Sources: [flow.py](peptron/model/flow.py#L42-L69)

## Inference — Linear Interpolation Schedule

During inference, `FlowSteps.linear_interpolation()` implements an **Euler-style ODE integration** of the learned flow:

1. Sample from `HarmonicPrior` to obtain initial noisy coordinates
2. Step through a discrete schedule (default: `[1.0, 0.75, 0.5, 0.25, 0.1, 0]`)
3. At each step: forward the model, extract predicted pseudo-beta, RMSD-align the noise to the prediction, update the noise state via linear interpolation or MoCo's `cfm.step()`, recompute distances and time for the next step
4. Optionally feed `prev_outputs` for self-conditioning across steps

The `flowmoco.py` variant delegates to BioNeMo's `ContinuousFlowMatcher.step()` for the update, while `flow.py` uses a direct linear formula: `noisy = (s/t) * noisy + (1 - s/t) * pseudo_beta`.

Sources: [flow.py](peptron/model/flow.py#L206-L265), [flowmoco.py](peptron/model/flowmoco.py#L265-L336)

## Dual Flow Implementation — flow.py vs flowmoco.py

PepTron ships **two interchangeable flow-matching backends** that share the same `FlowSteps` interface but differ in their underlying framework dependency:

| Aspect | `flow.py` | `flowmoco.py` |
|---|---|---|
| **Prior** | Custom `HarmonicPrior` (manual eigendecomposition) | BioNeMo `LinearHarmonicPrior` |
| **Interpolation** | Direct: `(1-t)*x1 + t*noisy` | BioNeMo `ContinuousFlowMatcher.interpolate()` |
| **Inference step** | Manual: `(s/t)*noisy + (1-s/t)*pred` | BioNeMo `ContinuousFlowMatcher.step()` |
| **Time convention** | `t=0` is data, `t=1` is noise | MoCo convention flipped: `t_moco = 1 - t` |
| **Dependencies** | Self-contained (numpy, torch only) | Requires `bionemo.moco` |
| **Inference extras** | — | `predictor_fn()`, `x_0_sampler_fn()`, `x_1_sampler_fn()` for entropic scheduling |

The `flowmoco.py` variant additionally exposes `predictor_fn()` which wraps the model forward pass as a callable for integration with BioNeMo's ODE samplers and entropic time schedulers.

Sources: [flow.py](peptron/model/flow.py#L1-L336), [flowmoco.py](peptron/model/flowmoco.py#L1-L410)

## Distributed Training Infrastructure

PepTron leverages **NVIDIA NeMo2 + Megatron** for distributed training, orchestrated through `peptron/train.py`. The key integration points:

- **Strategy**: `MegatronStrategy` with configurable tensor and pipeline model parallelism
- **Precision**: `MegatronMixedPrecision` with bf16-mixed default
- **Optimizer**: Distributed Adam with `WarmupAnnealDecayHoldScheduler` (warmup → anneal → hold at min_lr)
- **Forward step binding**: `flow.init_flow_steps()` creates the singleton `FlowSteps`, then `flow.peptron_forward_step` is registered as the custom forward step via `biobert_lightning_module(forward_step=...)`
- **Data step**: `structure_data_step` handles the custom batch collation for structure prediction

The `ESMFoldSeqModel` inherits from `ESM2Model` (BioNeMo), enabling seamless pipeline-parallel splits where the encoder occupies early stages and the structure head occupies the final stage.

Sources: [train.py](peptron/train.py#L65-L189)

## Configuration Architecture

The configuration system in `config.py` uses `ml_collections.ConfigDict` with `FieldReference` objects for shared dimensional parameters. The architecture exposes **named presets** via `get_config(name)` that layer preset-specific overrides on top of a comprehensive base configuration:

| Preset | Purpose | Key Overrides |
|---|---|---|
| `peptron_o_mixed` | Mixed PDB + IDRome training | `crop_size=512`, `noise_prob=0.5`, `self_cond_prob=0.5`, `extra_input_prob=0.5` |
| `peptron_o_pdb_idrome` | PDB+IDRome with heavy noising | `noise_prob=0.9`, `self_cond_prob=0.0` |
| `peptron_o_inference` | Inference mode | Templates disabled, no recycling |
| `idp_finetuning_no_templ` | IDP fine-tuning | Adjusted loss weights (distogram 0.2, FAPE backbone 0.6, pLDDT 0.02), 0 recycling iters |

The base configuration defines the full model geometry: ESM2 with 36 layers / 40 heads / 2560 features, FoldingTrunk with 48 blocks / 1024 sequence state dim / 128 pairwise state dim, and InputPairStack with 4 blocks.

Sources: [config.py](peptron/model/config.py#L67-L261), [config.py](peptron/model/config.py#L264-L697)

## Project Directory Structure

```
PeptoneLtd/PepTron/
├── peptron/                          # Core package
│   ├── model/
│   │   ├── config.py                 # ConfigDict with named presets
│   │   ├── model.py                  # ESMFoldSeqModel + StructureHead
│   │   ├── flow.py                   # Flow matching (standalone backend)
│   │   ├── flowmoco.py               # Flow matching (BioNeMo MoCo backend)
│   │   ├── trunk.py                  # FoldingTrunk (TriSelfAttn → StructureModule)
│   │   ├── tri_self_attn_block.py    # TriangularSelfAttentionBlock
│   │   ├── input_stack.py            # InputPairStack (pair refinement)
│   │   ├── layers.py                 # GaussianFourierProjection
│   │   └── loss.py                   # FAPE, distogram, pLDDT, violation losses
│   ├── data/
│   │   ├── data.py                   # Dataset classes (OpenFold, CSV)
│   │   ├── data_pipeline.py          # Feature construction from mmCIF/PDB
│   │   ├── datamodule.py             # Lightning DataModule
│   │   ├── feature_pipeline.py       # Feature transforms
│   │   └── protein.py                # Protein ↔ output conversion
│   ├── train.py                      # Training entry (NeMo2 + Megatron)
│   ├── infer.py                      # Inference entry
│   └── utils/                        # Callbacks, tensor utils, logging
├── esm2/                             # ESM2 model (BioNeMo wrapper)
│   ├── api.py                        # Public config + model classes
│   ├── model/                        # ESM2Model, attention, embedding
│   ├── data/                         # Tokenizer, dataset, datamodule
│   └── scripts/                      # Train/infer scripts
├── dataprep/                         # Data preparation utilities
│   ├── make_msas.sh                  # MSA generation pipeline
│   ├── preprocess.py                 # Feature preprocessing
│   ├── prep_idrome.py                # IDRome dataset preparation
│   └── ...
└── splits/                           # Train/val split CSVs
    ├── IDRome_DB-train.csv
    ├── IDRome_DB-val.csv
    └── cameo2022.csv
```

> [!TIP]
> PepTron's architecture is best understood as a **replacement of AlphaFold2's MSA+template input pathway** with a flow-matching generative process: instead of conditioning on evolutionary couplings and structural homologs, the model conditions on noised pairwise distances and a flow time, learning to denoise from a harmonic prior to the native structure. This is why `max_recycling_iters=0` and `template.enabled=False` in all PepTron presets — the iterative refinement happens through flow steps, not recycling.

> [!TIP]
> The **self-conditioning mechanism** (`self_cond_prob`) is the flow-matching analogue of AlphaFold's recycling: with probability `self_cond_prob`, a `torch.no_grad()` forward pass produces `prev_outputs` whose sequence state, pair state, and distogram are fed as residual inputs to the main forward pass. This creates an iterative refinement loop *within a single training step*, distinct from the multi-step inference schedule.

## Suggested Reading Progression

Now that you have the architectural map, follow the logical dependency chain through the catalog:

1. **[Continuous Flow Matching](5-continuous-flow-matching)** — The mathematical foundation and training objective
2. **[Harmonic Prior Sampling](6-harmonic-prior-sampling)** — How the prior is constructed and why it matters
3. **[Self-Conditioning and Inference Schedule](7-self-conditioning-and-inference-schedule)** — The iterative refinement mechanisms
4. **[ESM2 Sequence Encoder](8-esm2-sequence-encoder)** — The frozen encoder and hidden-state extraction
5. **[Structure Head and FoldingTrunk](9-structure-head-and-foldingtrunk)** — The core prediction pipeline
6. **[Data Pipeline and Feature Processing](11-data-pipeline-and-feature-processing)** — How raw PDB/IDRome data becomes model input