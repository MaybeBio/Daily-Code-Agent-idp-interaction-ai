
This page introduces **FlexBind** — what problem it solves, how its architecture is organized, and how the repository is laid out. It is the starting point of the documentation: after reading it, you will understand the big picture and know exactly which page to open next for hands-on work. No prior knowledge of wavelets or state-space models is assumed.

## What Is FlexBind?

FlexBind is a **sequence-only deep learning framework** that jointly predicts, at the individual residue (amino acid) level, four properties of a protein: whether it lies in an **Intrinsically Disordered Region (IDR)** — a segment that lacks a fixed 3D structure — and whether it is a **protein-, RNA-, or DNA-binding residue**. Because it requires neither experimental structures nor pre-annotated disorder labels, it can be applied directly to raw protein sequences as a high-throughput computational filter. This makes it useful in the common early-stage scenario where you have thousands of sequences and only a rough idea of which parts of each protein actually do the binding.

Sources: [README.md](README.md#L1-L10)

## Key Capabilities at a Glance

The design choices in FlexBind map directly onto practical concerns for a new user. Each row below states a capability, why it matters, and where it lives in the code.

| Capability | Why It Matters | Where in the Repository |
|---|---|---|
| Sequence-only input | Works on raw FASTA files; no structures or pre-annotated IDRs needed | [scripts/predict.py](scripts/predict.py) |
| Joint 4-task prediction | One model yields IDR + protein/RNA/DNA binding per residue | [models/flexbind.py](models/flexbind.py#L8) |
| Multi-scale sequence analysis | A continuous wavelet transform inspects motifs at 7 scales (≈5–160 residues) | [models/layers.py](models/layers.py#L42-L57) |
| Imbalance-robust training | Asymmetric focal loss handles the severe class imbalance typical of binding labels | [models/losses.py](models/losses.py#L10-L24) |
| Full-length sequences | No truncation or chunking; batches are padded dynamically and masked everywhere | [README.md](README.md#L80-L88) |
| Reproducible evaluation | 10 fixed seeds, per-seed checkpoints, paired bootstrap significance testing | [configs/default_config.yaml](configs/default_config.yaml#L1-L1), [scripts/bootstrap_test.py](scripts/bootstrap_test.py) |

Sources: [README.md](README.md#L1-L46), [configs/default_config.yaml](configs/default_config.yaml#L1-L37)

## Architecture at a Glance

FlexBind has a **shared-then-branching** structure. A frozen ProtT5 language model first turns the amino acid sequence into per-residue embeddings (1024 dimensions each). A single shared module then converts those embeddings into a **multi-scale complex representation** using a continuous wavelet transform with a complex Morlet mother wavelet at scales {1, 3, 4, 5, 8, 16, 32}, producing real and imaginary streams that a learnable 1×1 convolution projects from 1024 to 128 channels. Four independently parameterized task branches then process this shared representation — each with residue-wise scale attention, complex axis alignment, dual-stream fusion, three Mamba selective state-space blocks, and a small MLP head — to output one probability per residue.

```mermaid
flowchart TB
    A["Protein sequence (raw FASTA)"] --> B["ProtT5 encoder — frozen<br/>H ∈ ℝ^(B×L×1024)"]
    B --> C["Shared Multi-Scale Complex Representation<br/>complex Morlet CWT · scales {1,3,4,5,8,16,32} · kernel 5<br/>Re/Im streams → learnable 1×1 conv (1024→128)"]
    C --> D1["TaskBranch · IDR"]
    C --> D2["TaskBranch · Protein"]
    C --> D3["TaskBranch · RNA"]
    C --> D4["TaskBranch · DNA"]
    subgraph B1 ["each TaskBranch (identical layout, independent weights)"]
        E1["Residue-Wise Scale Attention (RWSA)"] --> E2["Complex Axis Alignment (CAA)<br/>learnable complex scalar a_k + i·b_k"]
        E2 --> E3["Dual-Stream Integration<br/>C̄ = W_F[axis1 ‖ axis2], H_fused = H + W_O·C̄"]
        E3 --> E4["3 × Mamba block (d = 1024)<br/>padding-aware selective SSM"]
        E4 --> E5["MLP + Sigmoid<br/>residue-level probability"]
    end
    D1 -.-> B1
    D2 -.-> B1
    D3 -.-> B1
    D4 -.-> B1
```

Two implementation facts are worth internalizing early. First, the wavelet kernels are **fixed buffers, not learned parameters** — the multi-scale analysis is deterministic signal processing, and only the surrounding convolutions and branches are trained ([models/layers.py](models/layers.py#L42-L67)). Second, the model's `forward` returns a plain dictionary mapping each task name (`disorder`, `protein`, `rna`, `dna`) to logits of shape `(B, L)`; probabilities come from `predict_proba`, which simply applies a Sigmoid ([models/flexbind.py](models/flexbind.py#L53-L66)).

> [!TIP]
> The Mamba blocks work with or without the optional `mamba-ssm` CUDA package — the pure-PyTorch fallback and the fused kernel share identical parameterization, so a checkpoint trained in one setting loads in the other. This matters if you develop on a machine without CUDA and evaluate on a GPU cluster ([README.md](README.md#L59-L69)).

Sources: [models/flexbind.py](models/flexbind.py#L11-L51), [models/layers.py](models/layers.py#L1-L15), [README.md](README.md#L14-L31)

## The Training Objective in One Paragraph

FlexBind is trained with a **task-specific asymmetric focal loss** combined with **uncertainty-based task weighting**. The asymmetric part down-weights easy negative residues far more aggressively than positives (γ⁺ = 0 for all tasks; γ⁻ = 2 for IDR and protein binding, 3 for RNA and DNA binding), which counteracts the dominance of negative labels in binding datasets. The uncertainty weighting term `Σₜ (Lₜ / 2σₜ² + log σₜ)` learns, per task, how noisy that task's supervision is, so the four heads can share one backbone without one task hijacking the gradient ([models/losses.py](models/losses.py#L10-L47)). Optimization uses AdamW (lr 1e-4, weight decay 0.01, batch size 32) with early stopping on the mean validation AUPR across the four tasks, and each task's decision threshold is the F1-maximizing threshold found on the validation set and frozen into the checkpoint ([README.md](README.md#L110-L113)).

| Task | γ⁺ (positive focus) | γ⁻ (negative focus) | Interpretation |
|---|---|---|---|
| disorder (IDR) | 0 | 2 | Moderate negative down-weighting |
| protein binding | 0 | 2 | Moderate negative down-weighting |
| RNA binding | 0 | 3 | Stronger negative down-weighting |
| DNA binding | 0 | 3 | Stronger negative down-weighting |

Sources: [models/losses.py](models/losses.py#L10-L47), [configs/default_config.yaml](configs/default_config.yaml#L21-L24), [README.md](README.md#L33-L34)

## Repository Layout

The repository is deliberately small and follows a **models / scripts / configs** separation, so almost every user-facing action corresponds to exactly one script. The tree below is the complete top-level layout:

```
FlexBind/
├── README.md                     # This project's primary documentation
├── baseline/                     # Comparison baselines (instructions + runner)
│   ├── baseline_instructions.md
│   └── run_baselines.sh
├── configs/
│   └── default_config.yaml       # All hyperparameters + 10 random seeds
├── data/
│   └── preprocess.sh             # Benchmark download & CD-HIT clustering
├── environment.yaml              # Conda environment definition
├── models/                       # The neural network
│   ├── flexbind.py               # Full model: shared trunk + 4 task branches
│   ├── layers.py                 # CWT, RWSA, CAA, dual-stream, Mamba blocks
│   └── losses.py                 # Asymmetric focal loss + uncertainty weighting
├── scripts/                      # Entry points (all runnable CLI tools)
│   ├── dataset.py                # Data loading, full-length + dynamic padding
│   ├── extract_embeddings.py     # FASTA → ProtT5 .npz embeddings
│   ├── train.py                  # Training loop (early stopping, seeds)
│   ├── evaluate.py               # Checkpoint evaluation, metrics
│   ├── predict.py                # Inference from a FASTA file
│   └── bootstrap_test.py         # Protein-level paired bootstrap test
└── weights/
    ├── download_weights.sh       # ProtT5 + FlexBind pretrained weights
    └── README.md
```

| Directory | Role | You Will Touch It When… |
|---|---|---|
| `models/` | Architecture and loss definitions | Reading the method or modifying the network |
| `scripts/` | All command-line entry points | Running training, evaluation, inference |
| `configs/` | Single YAML with every hyperparameter and the 10-seed protocol | Tuning or reproducing experiments |
| `data/` | Benchmark download and clustering utilities | Preparing the DP81/DP93 benchmark data |
| `weights/` | ProtT5 encoder and pretrained FlexBind checkpoints | Setting up before first use |
| `baseline/` | Baseline comparison protocol | Reproducing the paper's comparisons |

Sources: [README.md](README.md#L36-L46), [models/flexbind.py](models/flexbind.py#L44-L51)

## The Typical End-to-End Workflow

A complete FlexBind run follows five steps, each backed by one script. First, you create the conda environment from `environment.yaml` (optionally adding the fused `mamba-ssm` kernel). Second, you download the ProtT5 encoder and pretrained FlexBind checkpoints via `weights/download_weights.sh`. Third, you convert your FASTA sequences into `.npz` embedding files with `scripts/extract_embeddings.py` — embeddings are arrays of shape `(L, 1024)`, and labels are one TSV per task with lines of the form `<id>\t<0/1 string of length L>`. Fourth, you launch `scripts/train.py`, which runs all 10 configured seeds and writes `checkpoints/<name>/seed<k>/{best.pt, results.json, test_predictions.pkl}` plus a `summary.json` with mean ± SD across seeds. Fifth, you either evaluate a checkpoint on another test set with `scripts/evaluate.py`, run significance testing with `scripts/bootstrap_test.py`, or score new sequences with `scripts/predict.py`.

| Step | Command / Script | Input → Output |
|---|---|---|
| 1. Environment | `conda env create -f environment.yaml` | — → ready `flexbind` env |
| 2. Weights | `bash weights/download_weights.sh` | Hugging Face + Google Drive → local `.bin` / `.pt` files |
| 3. Embeddings | `scripts/extract_embeddings.py` | FASTA → `.npz` (`ids` + `per_residue`) |
| 4. Training | `scripts/train.py --config configs/default_config.yaml` | `.npz` + label TSVs → per-seed checkpoints & `summary.json` |
| 5. Use | `scripts/evaluate.py` / `predict.py` / `bootstrap_test.py` | checkpoint + data → metrics / predictions / p-values |

Sources: [README.md](README.md#L50-L143), [weights/README.md](weights/README.md#L1-L15)

## Where to Go Next

The documentation follows a hands-on progression, and each page below builds directly on this overview. For your first working setup, follow the Getting Started track in order; once a model trains end-to-end, the Deep Dive section explains why each component is designed the way it is.

| Order | Page | What You Gain |
|---|---|---|
| 1 | [Quick Start](2-quick-start) | Minimal commands to get a prediction running fast |
| 2 | [Environment Setup and Pretrained Weights](3-environment-setup-and-pretrained-weights) | Reliable installation and weight download details |
| 3 | [Data Formats and Embedding Extraction](4-data-formats-and-embedding-extraction) | Exact `.npz`/TSV schemas for your own data |
| 4 | [Training Your First Model](5-training-your-first-model) | Guided walkthrough of `scripts/train.py` |
| 5 | [Architecture Overview](6-architecture-overview) | Module-level tour of the network for modification work |

If your interest is specifically the signal-processing front end or the task-branch internals, jump directly to [Complex Morlet Wavelet Transform](7-complex-morlet-wavelet-transform), [Residue-Wise Scale Attention](9-residue-wise-scale-attention), or [Mamba Selective State-Space Blocks](11-mamba-selective-state-space-blocks); for the statistical side of experiments, see [Multi-Seed Experiment Protocol](17-multi-seed-experiment-protocol) and [Paired Bootstrap Significance Testing](18-paired-bootstrap-significance-testing).
