

FlexBind is a multi-task residue-level predictor that jointly performs intrinsically disordered region (IDR) identification and protein-, RNA-, and DNA-binding residue prediction. It consumes frozen ProtT5 residue embeddings and produces per-residue logits for each of the four tasks (`TASKS = ("disorder", "protein", "rna", "dna")`). This page gives a structural tour of the whole model — how the pieces fit, what is shared versus task-specific, and which design decisions recur across the codebase. Deeper treatment of individual mechanisms is deferred to the dedicated pages in the Model Building Blocks and Training Objective sections.

Sources: [flexbind.py](/models/flexbind.py#L8-L19), [layers.py](/models/layers.py#L1-L15)

## The Big Picture: Shared Complex Features, Independent Task Refinement

FlexBind follows a **two-stage decomposition** that separates *what is common to all tasks* from *what is specific to each task*. Stage one is a single shared `MultiScaleComplexRepresentation` that converts each residue's 1024-d ProtT5 embedding into multi-scale complex wavelet coefficients. Stage two consists of four **independently parameterized** `TaskBranch` modules — one per task — each of which re-attends over those shared coefficients, fuses them back into the residue representation, refines it with a stack of Mamba blocks, and emits residue-level logits.

This split mirrors a classic multi-task learning trade-off: the wavelet transform and channel projection are expensive and presumably capture task-agnostic frequency structure of the sequence, so they run once; everything downstream is specialized per task so that IDR prediction and the three binding tasks never contend over their refinement parameters. The top-level module makes this explicit in `__init__`: one `shared` module plus a `nn.ModuleDict` of four `TaskBranch` instances.

```mermaid
flowchart TB
    subgraph IN["Input"]
        E["ProtT5 embeddings H<br/>(B, L, d1=1024)"]
        M["Binary mask<br/>(B, L)"]
    end

    subgraph SHARED["Shared Stage — runs once"]
        CWT["MorletCWT<br/>fixed complex Morlet<br/>scales {1, 3, 4, 5, 8, 16, 32}"]
        CONV["Learnable 1×1 convs<br/>d1 1024 → d2 128<br/>(separate for Re / Im)"]
        CWT --> CONV
    end

    E --> CWT
    M -.-> CWT

    subgraph BRANCH["TaskBranch ×4 — disorder / protein / rna / dna<br/>(independently parameterized)"]
        direction TB
        RWSA["RWSA<br/>residue-wise attention over the S scale axis"]
        CAA["CAA<br/>learnable complex scalar<br/>(a_k + i·b_k), identity-init"]
        DSI["DualStreamIntegration<br/>H_fused = H + W_O·W_F[axis1 ∥ axis2]"]
        MB["MambaBlock × 3<br/>pre-norm residual selective SSM"]
        HEAD["MLP head<br/>1024 → 256 → 1"]
        RWSA --> CAA --> DSI --> MB --> HEAD
    end

    E --> RWSA
    M -.-> RWSA
    M -.-> DSI
    M -.-> MB
    CONV -- "H_real, H_imag<br/>(B, 128, S, L) each" --> RWSA
    HEAD --> OUT["Dict: task → logits (B, L)<br/>sigmoid applied only in predict_proba"]
```

Note the two arrows entering each branch: the *raw* embedding `H` supplies the attention query and the residual base, while the *shared wavelet tensors* `H_real`/`H_imag` supply the keys and values. The forward pass is a thin orchestrator — it calls the shared stage once, then loops over tasks collecting logits into a dictionary; probabilities are never computed inside `forward`, only in the `@torch.no_grad()` convenience method `predict_proba`.

Sources: [flexbind.py](/models/flexbind.py#L37-L66), [layers.py](/models/layers.py#L335-L367)

## Component Inventory

The complete model is assembled from six building blocks. The table below summarizes each component's scope, role, and tensor contract as verified in the code.

| Component | Defined in | Instantiation scope | Role | Input → Output shape |
|---|---|---|---|---|
| `MorletCWT` | layers.py | Inside shared module | Fixed complex Morlet wavelet transform along the sequence axis | (B, C, L) → complex (B, C, S, L) |
| `MultiScaleComplexRepresentation` | layers.py | **Shared, 1 instance** | CWT + per-scale learnable 1×1 convs (d1 → d2) | (B, L, 1024) → (B, 128, S, L) × 2 (Re, Im) |
| `ResidueWiseScaleAttention` | layers.py | Per branch | Softmax attention over the scale axis; query from H | H + two (B, 128, S, L) → context (B, L, 128) × 2 |
| `ComplexAxisAlignment` | layers.py | Per branch | Channel-wise complex rotation/scaling, identity-initialized | (B, L, 128) × 2 → (B, L, 128) × 2 |
| `DualStreamIntegration` | layers.py | Per branch | Concatenate the two axes, project, residual-add into H | H + 2 streams → H_fused (B, L, 1024) |
| `MambaBlock` / `MambaMixer` | layers.py | Per branch (×3) | Padding-aware selective state-space refinement | (B, L, 1024) → (B, L, 1024) |
| MLP head | layers.py | Per branch | Residue-level logit | (B, L, 1024) → (B, L) |

The public API surface is deliberately minimal — `FlexBind`, the backward-compatible alias `IDRModel`, the `TASKS` tuple, and the two loss utilities — so everything above the model (training, prediction, evaluation) interacts through the same forward contract: `forward(emb, mask) -> Dict[str, Tensor]`.

Sources: [layers.py](/models/layers.py#L39-L59), [layers.py](/models/layers.py#L335-L367), [\_\_init\_\_.py](/models/__init__.py#L1-L4)

## Stage 1: The Shared Multi-Scale Complex Representation

The shared stage answers a single question: *what local frequency structure does each residue sit in?* `MorletCWT` applies a **fixed** (non-learnable) continuous wavelet transform along the sequence axis using a complex Morlet mother wavelet with ω₀ = 6.0. Daughter wavelets at scales {1, 3, 4, 5, 8, 16, 32} are sampled with support covering ~K·s residues (K = kernel_size = 5), so the scale bank spans roughly 5 to 160 residues — short local motifs up to long-range context. The transform is implemented as a depth-wise `F.conv1d` cross-correlation with the conjugated kernel, producing real and imaginary coefficient planes.

Two implementation choices are worth noticing. First, the wavelet kernels are registered as **non-persistent buffers** — they are deterministic functions of the scale, kernel size, and ω₀, recomputed at construction, and therefore excluded from checkpoints. Second, `MultiScaleComplexRepresentation` applies the learnable 1×1 channel projection (1024 → 128) **scale by scale** rather than as a single 2D convolution over the (S, L) plane; the code documents this as a memory measure so the full d1-channel complex tensor never has to be materialized at once.

Sources: [layers.py](/models/layers.py#L42-L104), [layers.py](/models/layers.py#L107-L138)

## Stage 2: Inside a Task Branch

Each `TaskBranch` executes a fixed five-stage pipeline, and no parameters cross between branches. The stages chain as follows:

1. **RWSA (Residue-Wise Scale Attention)** — each residue produces a query from the raw embedding `H` (projection shared between the real and imaginary streams), and attends over the S = 7 wavelet scales with stream-specific key/value projections. The output is one 128-d context vector per residue per stream.
2. **CAA (Complex Axis Alignment)** — the real and imaginary contexts are multiplied by a learnable per-channel complex scalar (a_k + i·b_k), initialized to the identity. Geometrically this is a channel-wise phase rotation plus amplitude scaling; because it starts at identity, training begins from an unperturbed fusion.
3. **DualStreamIntegration** — the two aligned streams are concatenated and projected through `W_F` (2·d2 → d2), then projected back to the model width with `W_O` (d2 → d1) and added residually: `H_fused = H + W_O(C̄)`. This is the point where wavelet information is *injected* into the backbone representation.
4. **MambaBlock × 3** — a pre-norm residual stack (`E_m = E_{m-1} + Mixer(LayerNorm(E_{m-1}))`) of selective state-space mixers operating at d1 = 1024, which is where sequence-order-dependent refinement happens.
5. **MLP head** — `LayerNorm`, then `Linear(1024 → 256) → GELU → Dropout(0.1) → Linear(256 → 1)`, producing one logit per residue; the sigmoid is applied outside the model.

Sources: [layers.py](/models/layers.py#L144-L179), [layers.py](/models/layers.py#L185-L200), [layers.py](/models/layers.py#L206-L217), [layers.py](/models/layers.py#L319-L367)

## A Cross-Cutting Concern: Padding-Aware Masking

Because protein sequences in a batch are ragged, masking is not a per-module detail but an architectural invariant that every component must honor. The pattern is consistent: **inputs are zeroed before each operation, and outputs are re-masked after**. Concretely: padded positions are zeroed before the wavelet transform and again on the resulting coefficients; RWSA multiplies the attention weights by the residue mask so padded residues receive zero context; DualStreamIntegration and each MambaBlock re-zero their outputs; and inside the Mamba mixer the step size Δ is forced to 0 at padded positions, making `exp(ΔA) = 1` and `ΔB·u = 0` — the recurrent hidden state passes through padded tokens *unchanged* rather than merely ignored.

> [!TIP]
> The RWSA masking is deliberately **multiplicative** (`alpha * m`) rather than the usual additive `-inf` logits. Since the softmax runs over the *scale* axis, an additive `-inf` entry would poison the entire softmax row for a padded residue and produce NaNs; multiplying the post-softmax weights by the mask achieves zero context vectors with no numerical hazards.

Sources: [layers.py](/models/layers.py#L92-L104), [layers.py](/models/layers.py#L160-L179), [layers.py](/models/layers.py#L251-L329), [layers.py](/models/layers.py#L214-L217)

## Execution Backends: Fused Kernel vs. Reference Scan

The selective scan has two interchangeable implementations behind a single interface. If the optional `mamba_ssm` package is installed and the tensors are on CUDA with `use_fused_kernel=True` (the config default), the fused official kernel is used; otherwise a pure-PyTorch reference scan runs, chunked at 64 time steps with `torch.utils.checkpoint` to bound activation memory. Crucially, the **parameterization is identical in both paths** — the code guarantees checkpoints are interchangeable, so a model trained on a GPU box runs bit-compatibly in structure (if not speed) on CPU-only environments. This also makes the whole stack dependency-optional: `HAS_MAMBA_SSM` is resolved in a `try/except` at import time.

| Backend | Selected when | Key properties |
|---|---|---|
| Fused CUDA kernel (`mamba_ssm`) | `mamba_ssm` importable **and** input on CUDA **and** `use_fused_kernel=true` | Fastest path; official Mamba kernel |
| Reference scan (pure PyTorch) | Any condition above fails | Chunked at 64 steps; gradient checkpointing; identical parameterization |

Sources: [layers.py](/models/layers.py#L24-L29), [layers.py](/models/layers.py#L234-L248), [layers.py](/models/layers.py#L306-L316), [default_config.yaml](/configs/default_config.yaml#L7-L19)

## Where Training Objective Meets Architecture

The model ends at per-task logits; how those logits become a single scalar loss lives outside the model class. Per task, an **asymmetric focal loss** is computed on valid (non-padded, labelled) residues only, with task-specific γ for the negative class taken from the config (`gamma_neg: {disorder: 2, protein: 2, rna: 3, dna: 3}` — the rarer tasks get stronger down-weighting of easy negatives). The four scalar losses are then combined by **uncertainty-based task weighting**: each task has a learnable `log_sigma` parameter (initialized so σ = 1.0) optimized jointly with the network, following the Kendall et al. formulation `L = Σ_t ( L_t / (2σ_t²) + log σ_t )`. Both are exported from the `models` package so the training script composes them directly.

Sources: [losses.py](/models/losses.py#L10-L24), [losses.py](/models/losses.py#L27-L48), [\_\_init\_\_.py](/models/__init__.py#L1-L4), [default_config.yaml](/configs/default_config.yaml#L21-L24)

## Configuration Defaults at a Glance

The `model` block of `configs/default_config.yaml` maps one-to-one onto `FlexBind.__init__` parameters, which is also the entire serialization format (the constructor stores its arguments verbatim in `self.config`).

| Parameter | Default | Meaning |
|---|---|---|
| `d_plm` | 1024 | ProtT5 embedding width (residual stream width throughout) |
| `d2` | 128 | Complex / wavelet feature width |
| `scales` | [1, 3, 4, 5, 8, 16, 32] | 7 wavelet scales, ~5–160 residue receptive fields |
| `kernel_size` | 5 | Wavelet sampling width factor (support ≈ 5·scale) |
| `omega0` | 6.0 | Morlet center frequency |
| `n_mamba` | 3 | Mamba blocks per task branch |
| `d_state` / `d_conv` / `expand` | 16 / 4 / 2 | Selective SSM state size, causal conv width, FFN expansion |
| `head_hidden` | 256 | MLP head hidden width |
| `use_fused_kernel` | true | Prefer `mamba_ssm` CUDA kernel when available |

Sources: [default_config.yaml](/configs/default_config.yaml#L7-L19), [flexbind.py](/models/flexbind.py#L21-L43)

## Continue the Deep Dive

This page is the map; the following pages are the territory. For a bottom-up walkthrough of each verified mechanism, read the Model Building Blocks sequence in pipeline order: [Complex Morlet Wavelet Transform](8-complex-morlet-wavelet-transform) → [Residue-Wise Scale Attention](9-residue-wise-scale-attention) → [Complex Axis Alignment & Fusion](10-complex-axis-alignment-and-fusion) → [Mamba Selective Scan Implementation](11-mamba-selective-scan-implementation) → [Padding-Aware Masking Strategy](12-padding-aware-masking-strategy) → [Task Branch Design](13-task-branch-design). Then continue to [Asymmetric Focal Loss](14-asymmetric-focal-loss) and [Uncertainty-Based Task Weighting](15-uncertainty-based-task-weighting) for the objective side, and [Configuration Reference](7-configuration-reference) for the full parameter surface.