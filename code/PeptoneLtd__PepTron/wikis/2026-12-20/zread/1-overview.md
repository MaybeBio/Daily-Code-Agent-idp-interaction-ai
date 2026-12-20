

PepTron is a **sequence-to-ensemble generative model** that predicts structural ensembles of proteins across the full order–disorder continuum. Unlike single-structure predictors (AlphaFold2, ESMFold), PepTron generates multiple conformations per sequence, capturing the intrinsic flexibility of multi-domain proteins and intrinsically disordered proteins (IDPs) — the most common target class in modern therapeutics.

![Demo](https://github.com/PeptoneLtd/PepTron/blob/main/assets/peptron.gif?raw=true)

Sources: [README.md](/README.md#L1-L10)

## What PepTron Solves

Conventional structure predictors produce a **single static conformation**, which is insufficient for proteins with significant disorder. PepTron addresses this by combining a frozen **ESM2 protein language model encoder** with a trainable **folding trunk** and a **continuous flow matching** engine that denoises harmonic prior samples into physically realistic conformations. The result: from an amino acid sequence alone, PepTron produces an ensemble of diverse, plausible 3D structures — with no MSAs or templates required at inference.

| Capability | Single-Structure Predictors | PepTron |
|---|---|---|
| Output | One static conformation | Ensemble of conformations |
| Ordered domains | ✓ | ✓ |
| Disordered regions | ✗ (collapsed or missing) | ✓ (physically diverse samples) |
| Multi-domain proteins | Partial | ✓ (full disorder coverage) |
| Input requirements | MSA + templates (often) | Sequence only |

Sources: [README.md](/README.md#L8-L11), [peptron/model/flow.py](/peptron/model/flow.py#L42-L69)

## Architecture at a Glance

PepTron's architecture is a three-stage pipeline: **sequence encoding** → **pair representation + trunk** → **flow-matching inference**. The model inherits from NVIDIA's BioNeMo ESM2 implementation and extends it with flow-matched structure generation.

```mermaid
graph TD
    A["Amino Acid Sequence"] --> B["ESM2 Encoder<br/>(Frozen)"]
    B --> C["Sequence Embeddings<br/>B × L × C"]
    C --> D["Input Pair Stack<br/>(Distogram + Time Embed)"]
    D --> E["FoldingTrunk<br/>(Triangular Self-Attn Blocks)"]
    E --> F["Structure Module<br/>(OpenFold)"]
    F --> G["Predicted Coordinates"]

    H["Harmonic Prior<br/>(Gaussian Chain)"] --> I["Continuous Flow Matching"]
    G --> I
    I --> J["Self-Conditioning<br/>(Iterative Refinement)"]
    J --> I
    I --> K["Ensemble of<br/>Conformations"]

    style B fill:#4a90d9,color:#fff
    style E fill:#e07b39,color:#fff
    style I fill:#50b87e,color:#fff
    style K fill:#d94a4a,color:#fff
```

**Stage 1 — Sequence Encoding**: The ESM2 protein language model (48-layer, 15B parameter class) produces per-residue embeddings. During PepTron training, the encoder is **frozen** — only the structure head is trained — enabling efficient fine-tuning from the pre-trained PDB checkpoint.

**Stage 2 — Folding Trunk**: ESM2 embeddings are projected into sequence (`c_s = 384`) and pairwise (`c_z = 128`) state dimensions. The `FoldingTrunk` applies **Triangular Self-Attention Blocks** (triangular attention + multiplicative updates) that update both representations, followed by OpenFold's `StructureModule` for atom-level coordinate prediction.

**Stage 3 — Flow Matching Engine**: At inference, PepTron initializes samples from a **harmonic prior** (a Gaussian chain model with spring constant tuned to the backbone bond length ~3.8Å), then iteratively denoises them through a learned velocity field over `steps` integration steps with optional **self-conditioning** (feeding previous predictions back as input).

Sources: [peptron/model/model.py](/peptron/model/model.py#L56-L99), [peptron/model/trunk.py](/peptron/model/trunk.py#L70-L110), [peptron/model/flow.py](/peptron/model/flow.py#L42-L69), [peptron/model/flowmoco.py](/peptron/model/flowmoco.py#L72-L82)

## Project Structure

```
PepTron/
├── peptron/                    # Core model and training logic
│   ├── model/
│   │   ├── config.py           # All model/training/inference configurations
│   │   ├── model.py            # ESMFoldSeqModel + StructureHead
│   │   ├── trunk.py            # FoldingTrunk (triangular attention + structure module)
│   │   ├── flow.py             # Flow matching with manual HarmonicPrior
│   │   ├── flowmoco.py         # Flow matching via BioNeMo MoCo framework
│   │   ├── tri_self_attn_block.py  # TriangularSelfAttentionBlock
│   │   ├── input_stack.py      # InputPairStack for pairwise features
│   │   ├── loss.py             # Multi-head loss functions
│   │   └── layers.py           # GaussianFourierProjection, Attention, etc.
│   ├── data/                   # Data loading, pipelines, and feature processing
│   ├── train.py                # Training entry point
│   ├── infer.py                # Inference entry point
│   └── utils/                  # Callbacks, logging, tensor utilities
├── esm2/                       # ESM2 model, tokenizer, and training scripts
├── dataprep/                   # Data preparation (MSA generation, PDB/IDRome processing)
├── splits/                     # Train/val split CSV files (IDRome + CAMEO2022)
├── run_peptron_train.sh        # Single-node training script
├── run_peptron_distributed_train.sh  # Multi-node training script
└── run_peptron_infer.sh        # Inference script
```

Sources: [peptron/model/config.py](/peptron/model/config.py#L1-L30), [peptron/train.py](/peptron/train.py#L1-L53), [peptron/infer.py](/peptron/infer.py#L1-L63)

## Key Technology Stack

| Component | Technology | Role |
|---|---|---|
| Language Model | ESM2 (via BioNeMo) | Frozen sequence encoder |
| Folding Engine | OpenFold | Structure module + triangular primitives |
| Flow Matching | BioNeMo MoCo | Continuous flow matching + harmonic prior |
| Distributed Training | NVIDIA Megatron + NeMo2 | Tensor/pipeline parallelism |
| Precision | bf16-mixed | Hardware-efficient mixed precision |
| Equivariance | cuEquivariance 0.8.0 | SE(3)-equivariant attention/multiplicative updates |
| Container | NVIDIA Clara BioNeMo 2.7.1 | Base Docker image |

> [!TIP]
> PepTron's flow matching uses two interchangeable backends: `flow.py` implements the `HarmonicPrior` and interpolation manually, while `flowmoco.py` delegates to BioNeMo's `ContinuousFlowMatcher` and `LinearHarmonicPrior`. The MoCo-based backend (`flowmoco.py`) is the default for production training and inference.

> [!TIP]
> The `peptron_o_mixed` training preset trains on a mixture of PDB (30%) and IDRome (70%) data with `noise_prob=0.5` and `self_cond_prob=0.5`, which is critical for learning both ordered and disordered conformations simultaneously.

Sources: [Dockerfile](/Dockerfile#L1-L40), [peptron/model/flowmoco.py](/peptron/model/flowmoco.py#L72-L82), [peptron/model/config.py](/peptron/model/config.py#L125-L132)

## Two Pre-trained Checkpoints

PepTron provides two checkpoints on [Zenodo](https://zenodo.org/records/17306061):

- **PepTron-base**: Pre-trained on PDB only. Use this as a starting point for custom fine-tuning.
- **PepTron**: Fine-tuned on the mixed PDB + IDRome-o dataset. **Best performance across the whole proteome** — this is the recommended checkpoint for most users.

Sources: [README.md](/README.md#L33-L37)

## Where to Go Next

Begin with the practical setup, then dive into the architectural concepts that interest you:

1. **[Quick Start](2-quick-start)** — Install, configure, and run your first inference
2. **[Pre-trained Models](3-pre-trained-models)** — Download and use official checkpoints
3. **[Architecture Overview](4-architecture-overview)** — End-to-end data flow and module interactions
4. **[Continuous Flow Matching](5-continuous-flow-matching)** — How PepTron generates diverse ensembles
5. **[Harmonic Prior Sampling](6-harmonic-prior-sampling)** — The physics-inspired noise distribution
6. **[Self-Conditioning and Inference Schedule](7-self-conditioning-and-inference-schedule)** — Iterative refinement at inference time
7. **[ESM2 Sequence Encoder](8-esm2-sequence-encoder)** — Frozen language model representations
8. **[Mixed PDB-IDRome Training Strategy](12-mixed-pdb-idrome-training-strategy)** — Training on ordered + disordered data
9. **[Configuration Reference](16-configuration-reference)** — Complete config parameter reference
