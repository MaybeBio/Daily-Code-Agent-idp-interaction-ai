
This page is the entry point to the FlexBind documentation. It explains, at a beginner-friendly level, what problem FlexBind solves, how the repository is organised, and how the pieces fit together end to end — then points you to the precise pages where each topic is explored in depth. Nothing here requires prior knowledge of wavelets or state-space models; those details live in the Deep Dive pages.

Sources: [README.md](/README.md#L1-L11), [flexbind.py](/models/flexbind.py#L11-L19)

## What Problem Does FlexBind Solve?
FlexBind is a **sequence-only deep learning framework** that reads a raw protein sequence (nothing else — no 3D structure, no pre-annotated disorder regions) and produces a prediction **for every residue** (amino acid) in that sequence. Each residue receives four probabilities simultaneously: whether it lies in an **Intrinsically Disordered Region (IDR)**, and whether it is a **protein-binding**, **RNA-binding**, or **DNA-binding** residue. Because it needs only the amino-acid string, it can act as a high-throughput computational filter over large protein databases.

Sources: [README.md](/README.md#L1-L11), [predict.py](/scripts/predict.py#L1-L10)

The four prediction targets are defined as a fixed task tuple inside the model and reused consistently by the dataset loader and the inference script:

| Task key | What is predicted | Granularity |
|---|---|---|
| `disorder` | Intrinsically Disordered Region membership | one probability per residue |
| `protein` | Protein-binding residue | one probability per residue |
| `rna` | RNA-binding residue | one probability per residue |
| `dna` | DNA-binding residue | one probability per residue |

Sources: [flexbind.py](/models/flexbind.py#L8), [dataset.py](/scripts/dataset.py#L17)

## How It Works: The Big Picture
FlexBind processes a sequence in two stages. First, a **shared representation stage** converts frozen ProtT5 residue embeddings into a multi-scale complex-valued view of the sequence using a continuous wavelet transform (CWT) with a complex Morlet mother wavelet at 7 scales {1, 3, 4, 5, 8, 16, 32}. Second, **four independently parameterised task branches** (IDR / protein / RNA / DNA) each refine that shared representation through attention, complex-alignment, and three Mamba state-space blocks, ending in a per-residue probability from an MLP with a Sigmoid.

Sources: [README.md](/README.md#L14-L31), [flexbind.py](/models/flexbind.py#L44-L51), [layers.py](/models/layers.py#L1-L15)

```mermaid
flowchart TB
    S["Raw protein sequence (FASTA)"] --> E["ProtT5 encoder — frozen<br/>per-residue embeddings H (L × 1024)"]
    E --> CWT["Shared multi-scale complex representation<br/>complex-Morlet CWT · 7 scales {1,3,4,5,8,16,32}<br/>Re / Im streams → learnable 1×1 conv → 128 channels"]
    CWT --> B["Task branches ×4<br/>IDR · protein · RNA · DNA<br/>(independently parameterised)"]
    B --> P1["Residue-wise Scale Attention (RWSA)"]
    P1 --> P2["Complex Axis Alignment (CAA)<br/>learnable complex scalar a_k + i·b_k"]
    P2 --> P3["Dual-stream integration<br/>C̄ = W_F[axis1 ‖ axis2], H_fused = H + W_O·C̄"]
    P3 --> P4["Mamba ×3 — padding-aware selective SSM"]
    P4 --> P5["MLP + Sigmoid"]
    P5 --> O["Per-residue probabilities<br/>p_disorder · p_protein · p_rna · p_dna"]
```

The forward pass of the model mirrors this diagram exactly: the shared module is applied once per batch, then each task branch consumes the same real/imaginary streams and returns its own `(B, L)` logits, which `predict_proba` converts to probabilities via Sigmoid.

Sources: [flexbind.py](/models/flexbind.py#L53-L66)

> [!TIP]
> The shared-vs-branch split is the central design decision: the expensive wavelet transform is computed **once** and reused by all four tasks, while each task keeps its own attention, fusion, and Mamba parameters. This lets the tasks share general sequence features without forcing IDR detection to share its head with, say, DNA binding.

Training is driven by two mechanisms designed for **imbalanced data** (binding residues are rare): a task-specific **asymmetric focal loss** that down-weights easy negatives (γ⁺ = 0; γ⁻ = 2 for IDR/protein, 3 for RNA/DNA), and **uncertainty-based task weighting** (learnable σ_t per task, initialised to 1) that balances the four losses automatically.

Sources: [README.md](/README.md#L33-L34), [losses.py](/models/losses.py#L10-L44), [default_config.yaml](/configs/default_config.yaml#L21-L24)

## Repository Layout at a Glance
The repository is deliberately small: two modules hold all the science, and scripts drive the workflow. Here is the annotated structure:

```
FlexBind/
├── README.md                 ← project summary + full command reference
├── models/                   ← the science
│   ├── flexbind.py           ← FlexBind model: shared encoder + 4 task branches
│   ├── layers.py             ← CWT, RWSA, CAA, dual-stream fusion, Mamba, task branch
│   └── losses.py             ← asymmetric focal loss + uncertainty weighting
├── scripts/                  ← the workflow
│   ├── dataset.py            ← .npz embeddings + per-task label TSVs, dynamic padding
│   ├── extract_embeddings.py ← FASTA → ProtT5 embeddings (.npz)
│   ├── train.py              ← training loop, early stopping, seeds, thresholds
│   ├── evaluate.py           ← metrics + checkpoint evaluation
│   ├── bootstrap_test.py     ← protein-level paired bootstrap significance test
│   └── predict.py            ← FASTA (or .npz) → per-residue predictions (TSV)
├── configs/
│   └── default_config.yaml   ← every hyperparameter + 10 random seeds
├── data/
│   └── preprocess.sh         ← preprocessing / split commands
├── weights/
│   └── download_weights.sh   ← fetches base ProtT5 encoder weights
├── baseline/                 ← baseline comparison protocol
└── environment.yaml          ← conda environment definition
```

Sources: [README.md](/README.md#L36-L46), [README.md](/README.md#L50-L56)

The mapping between conceptual components and code is fixed, so you always know where to look:

| Concept | Where it lives | Verified entry point |
|---|---|---|
| Multi-scale complex representation (CWT) | `models/layers.py` | `MorletCWT` — complex Morlet wavelet, depth-wise correlation, mask-aware |
| Four-task model assembly | `models/flexbind.py` | `FlexBind` — `shared` module + `branches` ModuleDict |
| Loss functions | `models/losses.py` | `asymmetric_focal_loss`, `UncertaintyWeightedLoss` |
| Data loading | `scripts/dataset.py` | `IDREmbDataset` — full-length sequences, batch-level padding |
| Inference | `scripts/predict.py` | checkpoint + FASTA → TSV with probabilities and thresholds |

Sources: [layers.py](/models/layers.py#L42-L57), [flexbind.py](/models/flexbind.py#L45-L51), [losses.py](/models/losses.py#L10-L44), [dataset.py](/scripts/dataset.py#L1-L17), [predict.py](/scripts/predict.py#L1-L10)

## The End-to-End Workflow
A typical session flows through five steps. **(1)** Prepare data: embeddings are stored as `.npz` files with `ids` and `per_residue` (one `(L, 1024)` ProtT5 array per protein), and labels as one TSV per task where each line is `<id>\t<0/1 string of length L>`. **(2)** Train with `scripts/train.py`, which uses full-length sequences (no truncation), dynamically pads each mini-batch to its longest member, and masks padded positions throughout. **(3)** Model selection and early stopping use the mean AUPR over the four tasks on a validation split, and each task's F1-maximising threshold is frozen into the checkpoint. **(4)** Evaluate with micro-averaged metrics and optionally run the paired bootstrap significance test. **(5)** Apply the model to new sequences with `scripts/predict.py`, which accepts a raw FASTA file and writes per-residue probabilities and thresholded binary calls to a TSV.

Sources: [dataset.py](/scripts/dataset.py#L1-L17), [README.md](/README.md#L80-L88), [README.md](/README.md#L110-L127), [README.md](/README.md#L129-L136), [predict.py](/scripts/predict.py#L24-L75)

Reproducibility is treated as a first-class concern: the default configuration pins ten random seeds (42, 1234, 2023, 2024, 777, 888, 999, 1111, 2222, 3333) that are all run by default, along with every architectural and optimisation hyperparameter in a single YAML file. Results per seed land in `checkpoints/<name>/seed<k>/`, and a `summary.json` aggregates mean ± SD across seeds.

Sources: [default_config.yaml](/configs/default_config.yaml#L1-L4), [default_config.yaml](/configs/default_config.yaml#L7-L37), [README.md](/README.md#L114-L116)

> [!TIP]
> The Mamba dependency is optional: `layers.py` falls back to a pure-PyTorch selective scan if `mamba-ssm` is not installed, and the parameterisation is identical in both settings — so a checkpoint trained in one environment runs unchanged in the other.

Sources: [layers.py](/models/layers.py#L24-L29), [README.md](/README.md#L59-L69)

## Where to Go Next
The documentation follows the natural order of a FlexBind project. After this Overview, the recommended reading progression is:

1. **[Quick Start](2-quick-start)** — install the environment, download ProtT5 weights, and run your first training command.
2. **[Data Format & Preparation](3-data-format-and-preparation)** — understand the `.npz` embedding format and the per-task label TSVs in detail.
3. **[Inference from FASTA](4-inference-from-fasta)** — go straight to applying a trained checkpoint to new sequences.
4. **[Architecture Overview](5-architecture-overview)** — begin the Deep Dive track, starting with the full model architecture before the per-component pages (CWT, RWSA, CAA, Mamba, masking, task branches).
