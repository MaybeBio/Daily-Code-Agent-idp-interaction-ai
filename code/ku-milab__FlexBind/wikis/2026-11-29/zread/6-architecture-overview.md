

This page maps FlexBind's system architecture: what the model computes, how the code is organized, and how data flows from frozen protein-language-model embeddings to four residue-level probability maps. It is the entry point of the *Deep Dive* section — every component described here has a dedicated page that explains its mathematics and design rationale in depth. For environment and usage instructions, start with [Overview](1-overview) and [Quick Start](2-quick-start) instead.

FlexBind is a sequence-only framework that jointly predicts, per residue: intrinsically disordered regions (IDRs), protein-binding, RNA-binding, and DNA-binding residues — without structural data or pre-annotated IDRs. The entire architecture lives in three small files: `models/flexbind.py` (top-level model), `models/layers.py` (all neural building blocks), and `models/losses.py` (training objective).

Sources: [README.md](README.md#L1-L11), [flexbind.py](models/flexbind.py#L11-L19)

## Design Philosophy: One Shared Representation, Four Task-Specific Readers

FlexBind factorizes the problem into a **shared representation stage** and **independently parameterized task branches**. A single complex-valued multi-scale transform is computed once per sequence and consumed by four branches, each of which learns its own interpretation of the same wavelet coefficients. The rationale: disorder and binding signals live at different sequence resolutions (a single motif vs. a long low-complexity region), so the shared stage must expose *multiple* scales — and each task should decide *which* scales matter to it, rather than negotiating a single compromise representation.

The four tasks and their classification head count:

| Task key | Residue-level prediction | Negative focal exponent (γ⁻) |
|---|---|---|
| `disorder` | IDR membership | 2 |
| `protein` | protein-binding residue | 2 |
| `rna` | RNA-binding residue | 3 |
| `dna` | DNA-binding residue | 3 |

The γ⁻ values reflect class imbalance severity — RNA/DNA binding residues are rarer, so their negative examples are down-weighted more aggressively. Task ordering is fixed as the tuple `TASKS = ("disorder", "protein", "rna", "dna")` and is shared verbatim between the model and the dataset layer.

Sources: [flexbind.py](models/flexbind.py#L8), [default_config.yaml](configs/default_config.yaml#L21-L24), [dataset.py](scripts/dataset.py#L17)

The code layout mirrors this factorization exactly:

| Architectural role | Module | File |
|---|---|---|
| Top-level model, task registry, `predict_proba` | `FlexBind` | [models/flexbind.py](models/flexbind.py#L11-L70) |
| Complex Morlet CWT + multi-scale projection | `MorletCWT`, `MultiScaleComplexRepresentation` | [models/layers.py](models/layers.py#L42-L138) |
| Scale attention, complex alignment, fusion | `ResidueWiseScaleAttention`, `ComplexAxisAlignment`, `DualStreamIntegration` | [models/layers.py](models/layers.py#L144-L217) |
| Selective state-space sequence encoder | `MambaMixer`, `MambaBlock` | [models/layers.py](models/layers.py#L251-L329) |
| Per-task pipeline assembly | `TaskBranch` | [models/layers.py](models/layers.py#L335-L367) |
| Asymmetric focal loss + uncertainty weighting | `asymmetric_focal_loss`, `UncertaintyWeightedLoss` | [models/losses.py](models/losses.py#L10-L47) |
| Data loading, dynamic padding | `IDREmbDataset`, `collate_pad` | [scripts/dataset.py](scripts/dataset.py#L39-L120) |

Sources: [README.md](README.md#L36-L46), [\_\_init\_\_.py](models/__init__.py#L1-L4)

## End-to-End Data Flow

The forward pass is a straight pipeline: freeze-ready embeddings enter a shared complex transform, whose real and imaginary streams are projected down and then re-read by four parallel branches. Prerequisite for reading the diagram: ProtT5 embeddings are **precomputed and frozen** (see [Data Formats and Embedding Extraction](4-data-formats-and-embedding-extraction)); FlexBind itself contains no language model — its only inputs are the embedding tensor and a validity mask.

```mermaid
flowchart TB
    subgraph INPUT["Input contract"]
        H0["H : (B, L, 1024) frozen ProtT5 embeddings<br/>mask : (B, L) valid-residue flags"]
    end
    H0 --> SHARED
    subgraph SHARED["Shared stage — MultiScaleComplexRepresentation (computed once)"]
        CWT["Complex Morlet CWT along sequence axis<br/>7 scales {1, 3, 4, 5, 8, 16, 32}, kernel 5"]
        CWT --> CONV["Learnable 1×1 convs, 1024 → 128<br/>(real and imaginary projected separately)"]
    end
    CONV --> HR["H_real : (B, 128, S, L)"]
    CONV --> HI["H_imag : (B, 128, S, L)"]
    HR --> B
    HI --> B
    H0 --> B
    subgraph BRANCH["TaskBranch — instantiated ×4 (disorder / protein / rna / dna), no weight sharing between branches"]
        RWSA["1. RWSA — residue queries attend over S scales<br/>(softmax on scale axis, per stream)"] --> CAA["2. CAA — channel-wise learnable<br/>complex scalar (a_k + i·b_k)"]
        CAA --> FUSE["3. Dual-stream fusion<br/>H_fused = H + W_O · W_F[axis1 ‖ axis2]"]
        FUSE --> MB["4. MambaBlock ×3 — pre-norm residual<br/>selective SSM, d = 1024, padding-aware"]
        MB --> HEAD["5. MLP head — 1024 → 256 → 1<br/>+ LayerNorm"]
    end
    HEAD --> OUT["logits z_t : (B, L) per task"]
    OUT --> SIG["p_t = sigmoid(z_t)"]
    OUT --> LOSS["Training: asymmetric focal loss per task<br/>→ uncertainty-based weighting → scalar loss"]
```

A single `FlexBind.forward` call returns a dict mapping each task name to its `(B, L)` logit tensor; probabilities are obtained via `predict_proba`, which applies a sigmoid outside the graph under `torch.no_grad`. The attention weights used by each branch can also be returned (`return_attention=True`) for interpretability, at the cost of a second return value per task.

Sources: [flexbind.py](models/flexbind.py#L53-L66), [layers.py](models/layers.py#L358-L367)

Concrete tensor shapes through one branch (S = number of scales = 7, d₁ = `d_plm`, d₂ = `d2`):

| Stage output | Tensor | Shape |
|---|---|---|
| Shared real / imaginary streams | `H_real`, `H_imag` | (B, 128, 7, L) |
| RWSA context per stream | `c_real`, `c_imag` | (B, L, 128) |
| CAA rotated streams | `axis1`, `axis2` | (B, L, 128) |
| Fused sequence state | `E₀ = H_fused` | (B, L, 1024) |
| After M × Mamba blocks | `E_M` | (B, L, 1024) |
| Per-task logits | `z_t` | (B, L) |

Note the deliberate width change: the wavelet machinery operates at the compressed width d₂ = 128, while the Mamba stack and output head return to the full d₁ = 1024 channel space — the fusion step (`W_O`) is the bridge that re-injects the complex features into the original embedding geometry via a residual connection.

Sources: [layers.py](models/layers.py#L124-L138), [layers.py](models/layers.py#L206-L217), [layers.py](models/layers.py#L358-L364)

## The Shared Stage: Complex Multi-Scale Front-End

`MultiScaleComplexRepresentation` performs two operations. First, a **fixed, non-learnable** continuous wavelet transform using a complex Morlet mother wavelet is applied along the sequence axis, producing complex coefficients at seven exponentially-spaced scales — with `kernel_size = 5`, scale 32 spans roughly 160 residues, so the model sees both local motif and long-range context structure. Second, learnable **1×1 convolutions** project each scale's real and imaginary parts from 1024 to 128 channels independently, yielding the pair `(H_real, H_imag)`.

Two implementation decisions are architecturally load-bearing. The wavelet kernels are registered as **non-persistent buffers** — they are recomputed deterministically at construction from `(scales, kernel_size, ω₀)` and never enter checkpoints, keeping weight files small and self-consistent. And the 1×1 convolution is applied **scale by scale** rather than as a single 2D convolution, precisely so the full `(1024, 7, L)` complex tensor is never materialized in memory — a meaningful saving at d₁ = 1024.

> [!TIP]
> Because the CWT is deterministic and its buffers are non-persistent, a checkpoint trained in one environment loads and reproduces identical wavelet coefficients in another — the transform is part of the *architecture*, not the *weights*.

Sources: [layers.py](models/layers.py#L42-L104), [layers.py](models/layers.py#L107-L138), [flexbind.py](models/flexbind.py#L45)

This section intentionally stops at the system level. The wavelet mathematics (admissibility correction, daughter-wavelet sampling) and the shared-scale geometry are covered in [Complex Morlet Wavelet Transform](7-complex-morlet-wavelet-transform) and [Shared Multi-Scale Representation](8-shared-multi-scale-representation).

## Task Branch Anatomy: From Wavelets to Logits

Each of the four `TaskBranch` instances is an independent, full-parameter pipeline — no weights are shared between tasks. The internal contract is a fixed five-stage sequence:

1. **RWSA** — each residue uses a query projected from the *original* embedding H to attend over the S wavelet scales (softmax restricted to the scale axis), separately for real and imaginary streams.
2. **CAA** — a channel-wise learnable complex scalar `(a_k + i·b_k)` rotates and rescales the complex context; initialized to identity (`a = 1`, `b = 0`).
3. **Dual-stream fusion** — the two rotated streams are concatenated, folded back to the original width through `W_F`/`W_O`, and added residually to H.
4. **Mamba ×3** — pre-norm residual selective state-space blocks process the fused sequence causally.
5. **MLP head** — `LayerNorm → Linear(1024→256) → GELU → Dropout(0.1) → Linear(256→1)`, squeezed to `(B, L)` logits. Sigmoid is deferred to inference time.

The key contrast between the two halves of this pipeline: RWSA+CAA+fusion operate on the **compressed** d₂ space and *select/align* multi-scale complex evidence, while the Mamba stack operates on the **full** d₁ space and *integrates* it over sequence context. Losses are computed per task on the logits and combined downstream (see [The Training Objective at a Glance](#the-training-objective-at-a-glance)).

Sources: [layers.py](models/layers.py#L335-L367), [layers.py](models/layers.py#L144-L179), [layers.py](models/layers.py#L185-L200)

Full treatment of each mechanism — the attention formulation, the complex-algebra interpretation of CAA, and the selective scan — lives in [Residue-Wise Scale Attention](9-residue-wise-scale-attention), [Complex Axis Alignment and Dual-Stream Fusion](10-complex-axis-alignment-and-dual-stream-fusion), and [Mamba Selective State-Space Blocks](11-mamba-selective-state-space-blocks).

## Masking as a First-Class Concern

Because sequences are used at **full length** with only dynamic batch padding (no truncation, no chunking), the boolean mask `(B, L)` is threaded through *every* module, and each module implements masking in a way matched to its mathematics:

| Module | Masking mechanism | Why this form |
|---|---|---|
| CWT / shared stage | Pad positions zeroed before and after the convolution | Padding must contribute nothing to wavelet support |
| RWSA attention | Softmax over scales, then **multiplicative** mask on weights | An additive −inf mask would NaN the whole softmax row at padded residues |
| Dual-stream fusion | Output multiplied by mask | Keeps fused state zero at pads |
| Mamba | Inputs zeroed; **step size Δ forced to 0** at pads; outputs zeroed | With Δ=0, `exp(ΔA)=1` and `ΔB·u=0` — padded tokens leave the hidden state *untouched* rather than merely ignored |
| Loss | `valid = mask & (label > −50)` | Excludes both padded and unlabelled residues (unlabelled cells are filled with −100 by the collate function) |

> [!TIP]
> The Δ=0 trick is what makes Mamba's *recurrent* state genuinely padding-transparent: unlike attention (where a mask only hides keys), a state-space model accumulates history, so padding must be neutralized inside the recurrence itself — FlexBind does this by making padded timesteps exact identity updates.

Sources: [layers.py](models/layers.py#L32-L36), [layers.py](models/layers.py#L165-L171), [layers.py](models/layers.py#L291-L316), [layers.py](models/layers.py#L254-L258), [train.py](scripts/train.py#L70-L72), [dataset.py](scripts/dataset.py#L114-L120), [dataset.py](scripts/dataset.py#L1-L9)

The complete masking specification, including edge cases in the collate function and label conventions, is consolidated in [Padding and Masking Strategy](14-padding-and-masking-strategy).

## Mamba Backend Duality

`MambaMixer` has two execution paths with **identical parameterization**: a fused CUDA kernel from the official `mamba-ssm` package when available (checked at import time via `HAS_MAMBA_SSM`), and a pure-PyTorch selective scan fallback otherwise. The fallback bounds memory by gradient-checkpointing the scan every 64 timesteps. Because both paths implement the same equations with the same parameter layout (`in_proj`, `conv1d`, `x_proj`, `dt_proj`, `A_log`, `D`, `out_proj`), **checkpoints are interchangeable** across environments — a model trained with the fused kernel runs bit-compatibly (up to float non-determinism) on CPU-only machines and vice versa. `train.py` logs which backend is active per seed.

Sources: [layers.py](models/layers.py#L24-L29), [layers.py](models/layers.py#L251-L316), [layers.py](models/layers.py#L234-L248), [train.py](scripts/train.py#L102-L104)

The selective scan mathematics and the state-update masking detail are covered in [Mamba Selective State-Space Blocks](11-mamba-selective-state-space-blocks).

## The Training Objective at a Glance

The objective couples two mechanisms. **Per task**, an asymmetric focal loss applies modulation only to negatives (`γ⁺ = 0`, `γ⁻ = 2 or 3`), computed with log-sigmoid for numerical stability. **Across tasks**, Kendall-style uncertainty weighting combines the four scalars as `Σ_t ( L_t / 2σ_t² + log σ_t )`, with `σ_t` initialized to 1.0 and learned jointly. One subtle optimizer detail encodes a real design insight: the `log_sigma` parameters are placed in a **separate parameter group with weight decay 0** — decaying them would systematically pull every σ toward 1 and defeat the purpose of learned task balancing.

| Mechanism | Where it lives | Learns |
|---|---|---|
| Asymmetric focal loss | `asymmetric_focal_loss` (stateless function) | nothing — pure functional |
| Uncertainty weighting | `UncertaintyWeightedLoss` module | one `log_sigma` per task (4 scalars) |
| Gradient clipping | applied to model **and** criterion parameters | — (norm 1.0) |

Sources: [losses.py](models/losses.py#L10-L24), [losses.py](models/losses.py#L27-L47), [train.py](scripts/train.py#L96-L100), [train.py](scripts/train.py#L57-L85)

Deep analysis of both mechanisms belongs to [Asymmetric Focal Loss](12-asymmetric-focal-loss) and [Uncertainty-Based Task Weighting](13-uncertainty-based-task-weighting).

## Configuration Surface

Every architectural hyperparameter is exposed through the `model:` block of the YAML config and flows into `FlexBind(**cfg["model"])` as constructor arguments — the model also stores this dict verbatim as `model.config`, which is serialized into every checkpoint (`model_config` key), making checkpoints self-describing.

| Parameter | Default | Architectural role |
|---|---|---|
| `d_plm` | 1024 | Input/branch width (must match the PLM embedding dim) |
| `d2` | 128 | Compressed complex-stream width for CWT projection, RWSA, CAA |
| `scales` | `[1,3,4,5,8,16,32]` | CWT scale set (defines multi-scale resolution) |
| `kernel_size` | 5 | Wavelet support multiplier (scale s spans ≈ 5·s residues) |
| `omega0` | 6.0 | Morlet center frequency ω₀ |
| `n_mamba` | 3 | Depth of the per-branch Mamba stack |
| `d_state` / `d_conv` / `expand` | 16 / 4 / 2 | Selective-SSM state size, causal conv width, FFN expansion |
| `head_hidden` | 256 | MLP head hidden width |
| `dropout` | 0.1 | Head dropout |
| `use_fused_kernel` | `true` | Prefer fused CUDA selective scan when available |

Optimizer-side settings that shape training dynamics (lr 1e-4, weight decay 0.01, batch 32, early-stop patience 10 on validation mean-AUPR) are documented in [Configuration Reference](15-configuration-reference), and the checkpoint's self-describing format in [Checkpoint Anatomy and Cross-Set Evaluation](21-checkpoint-anatomy-and-cross-set-evaluation).

Sources: [default_config.yaml](configs/default_config.yaml#L7-L19), [flexbind.py](models/flexbind.py#L21-L51), [train.py](scripts/train.py#L119-L123)

## Suggested Reading Path

This page gave you the map; the deep-dive pages give you the territory. A coherent reading order following the pipeline itself:

| Order | Page | What you'll learn |
|---|---|---|
| 1 | [Complex Morlet Wavelet Transform](7-complex-morlet-wavelet-transform) | The fixed transform and its admissibility-corrected kernel |
| 2 | [Shared Multi-Scale Representation](8-shared-multi-scale-representation) | How Re/Im streams are projected and stacked |
| 3 | [Residue-Wise Scale Attention](9-residue-wise-scale-attention) | Scale-axis attention and its multiplicative masking |
| 4 | [Complex Axis Alignment and Dual-Stream Fusion](10-complex-axis-alignment-and-dual-stream-fusion) | Complex-scalar rotation and residual re-injection |
| 5 | [Mamba Selective State-Space Blocks](11-mamba-selective-state-space-blocks) | The sequence encoder and its padding-transparent recurrence |
| 6 | [Asymmetric Focal Loss](12-asymmetric-focal-loss), [Uncertainty-Based Task Weighting](13-uncertainty-based-task-weighting) | The complete objective |
| 7 | [Padding and Masking Strategy](14-padding-and-masking-strategy) | The cross-cutting masking contract in one place |

If you instead want to *run* the system before dissecting it, continue to [Training Your First Model](5-training-your-first-model), then return here and follow the pipeline order above.
