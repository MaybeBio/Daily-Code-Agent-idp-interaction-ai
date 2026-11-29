

This page documents the selective state-space (Mamba) stage of FlexBind's task branches: where the `MambaBlock` stack sits in the per-task pipeline, the exact anatomy of the `MambaMixer`, the selective-scan recurrence and its initialization, the padding-aware state propagation scheme, and the dual execution backends (fused CUDA kernel vs. chunked pure-PyTorch scan). The Mamba stage is the *sequence model* of each task branch — it propagates residue-level context along the whole protein chain in linear time after the wavelet-scale features have been fused back into the residue stream.

## Position in the Task Branch Pipeline

Each of FlexBind's four task branches (IDR/disorder, protein, RNA, DNA binding) follows the same skeleton: RWSA → CAA → dual-stream integration → **M Mamba blocks** → MLP head. The Mamba stage consumes `E₀ = H_fused`, the residue stream produced by `DualStreamIntegration`, and iteratively refines it:

E_m = E_{m-1} + Mixer(LayerNorm(E_{m-1})), for m = 1 … M (default M = 3)

Because the four branches are instantiated independently inside an `nn.ModuleDict`, every task owns its own privately parameterized Mamba stack — nothing is shared across tasks at this stage. After the last block, a final `LayerNorm` feeds the MLP head that emits one logit per residue.

```mermaid
flowchart LR
    E0["E₀ = H_fused<br/>(from DualStreamIntegration,<br/>see page 10)"] --> B1["MambaBlock 1<br/>(pre-norm + mixer + residual)"]
    B1 --> B2["…"]
    B2 --> B3["MambaBlock M<br/>(M = 3 by default)"]
    B3 --> N["LayerNorm"]
    N --> HEAD["MLP head<br/>→ per-residue logit (B, L)"]
```

Sources: [layers.py](models/layers.py#L335-L367), [flexbind.py](models/flexbind.py#L44-L51), [layers.py](models/layers.py#L13)

## Block Anatomy: Pre-Norm Residual Wrapper

`MambaBlock` is a thin wrapper that pairs a `LayerNorm` with a `MambaMixer` and applies a residual connection. Two details matter for correctness. First, the normalization is *pre-norm*: the mixer operates on the normalized input, and the unnormalized residual path is preserved. Second, the block output is multiplied by the residue mask again after the residual add (`out * _mask_like(mask, x).unsqueeze(-1)`), guaranteeing that padded positions stay exactly zero regardless of what the mixer produced — a defensive re-mask on top of the masking done inside the mixer itself.

```mermaid
classDiagram
    class TaskBranch {
        +ResidueWiseScaleAttention rwsa
        +ComplexAxisAlignment caa
        +DualStreamIntegration integration
        +ModuleList mamba
        +LayerNorm norm
        +Sequential head
    }
    class MambaBlock {
        +LayerNorm norm
        +MambaMixer mixer
        +forward(x, mask)
    }
    class MambaMixer {
        +Linear in_proj
        +Conv1d conv1d
        +Linear x_proj
        +Linear dt_proj
        +Linear out_proj
        +Parameter A_log
        +Parameter D
        +forward(x, mask)
    }
    FlexBind "1" o-- "4" TaskBranch : disorder, protein, rna, dna
    TaskBranch "1" o-- "n_mamba = 3" MambaBlock : independently parameterized
    MambaBlock "1" *-- "1" MambaMixer
```

Sources: [layers.py](models/layers.py#L319-L329), [flexbind.py](models/flexbind.py#L44-L51)

## Inside the Mixer: From Embedding to Selective Scan

`MambaMixer` implements the selective SSM mixer of Gu & Dao (2024) with input-dependent (selective) parameters — the property that distinguishes Mamba from classical LTI state-space models, where A, B, C are fixed in time. The data flow through one mixer call is:

```mermaid
flowchart TB
    X["x (B, L, d_model = 1024)"] --> IN["in_proj: Linear(d_model, 2·d_inner)<br/>split → u, z each (B, L, d_inner = 2048)"]
    IN --> M0["u ← u · mask"]
    M0 --> CONV["causal depthwise Conv1d (k = d_conv = 4)<br/>SiLU → u · mask"]
    CONV --> XP["x_proj: Linear(d_inner, dt_rank + 2·d_state)<br/>split → dt (64), B (16), C (16)"]
    XP --> DP["dt_proj: Linear(dt_rank, d_inner) + bias<br/>Δ = softplus(·) · mask"]
    XP --> BC["B, C: (B, L, N = 16)"]
    DP --> SCAN["Selective scan<br/>fused CUDA kernel or chunked PyTorch"]
    BC --> SCAN
    CONV --> SCAN
    SCAN --> GATE["y ← y · SiLU(z)"]
    GATE --> OUT["out_proj: Linear(d_inner, d_model)<br/>output · mask"]
```

The five projections and two learned parameters divide the work as follows:

| Component | Definition | Shape transformation | Role |
|---|---|---|---|
| `in_proj` | Linear, no bias | (B, L, 1024) → (B, L, 4096) | Splits into scan input `u` and gate `z` |
| `conv1d` | Depthwise causal conv, k=4, groups=d_inner | (B, L, 2048) → (B, L, 2048) | Short backward-looking local context before the scan |
| `x_proj` | Linear, no bias | (B, L, 2048) → (B, L, 96) | Produces input-dependent Δ (low-rank), B, C — **the selection mechanism** |
| `dt_proj` | Linear + bias | (B, L, 64) → (B, L, 2048) | Expands low-rank Δ to per-channel step sizes |
| `out_proj` | Linear, no bias | (B, L, 2048) → (B, L, 1024) | Output channel mixing |
| `A_log` | Parameter (d_inner, N) | — | Stores log(−A); A = −exp(A_log) is the state transition |
| `D` | Parameter (d_inner) | — | Feedthrough skip added inside the scan |

Two implementation details deserve attention. The convolution is made strictly causal by padding with `padding = d_conv - 1` and then trimming the output back to length L (`[..., :L]`), so position t sees only positions ≤ t. And the fused-kernel call passes `delta_softplus=False` and `z=None`, because softplus has already been applied to Δ in Python and the SiLU gating is performed outside the kernel — the kernel is used purely as the scan engine.

Sources: [layers.py](models/layers.py#L251-L316), [layers.py](models/layers.py#L269-L278)

## The Selective Scan Recurrence and Its Initialization

The scan recursion implemented in `_selective_scan_chunk` is the discretized state-space recurrence. For each position t, with per-channel state h ∈ ℝ^{d_inner × N}:

h_t = exp(Δ_t ⊙ A) ⊙ h_{t-1} + Δ_t · B_t · u_t  →  y_t = ⟨h_t, C_t⟩ + D ⊙ u_t

The exponential discretization of A (zero-order hold) keeps the transition matrix positive-definite-diagonal and stable since A = −exp(A_log) is strictly negative; the output adds a direct feedthrough term D·u. The reference scan initializes h to zeros and walks the sequence sequentially, batching the per-step state update and the `einsum("bdn,bn->bd", h, C_t)` output projection.

The initialization follows the standard Mamba recipe exactly: `A_log` is initialized to log(1, 2, …, N) replicated across all d_inner channels; `D` starts at ones; the Δ pathway is initialized log-uniformly in [dt_min, dt_max] = [10⁻³, 10⁻¹] (clamped at dt_init_floor = 10⁻⁴), with the `dt_proj` bias set to the inverse softplus of the target dt (`dt + log(−expm1(−dt))`) so that softplus(Wx + b) ≈ dt at step zero of training. Since Δ controls how far the recurrence can "see" per step, initializing it log-uniformly across two orders of magnitude gives the model a spectrum of timescales from near-memoryless to long-range — well matched to protein sequences, where motifs range from a few residues to hundreds.

The pure-PyTorch path, `selective_scan_reference`, processes the sequence in chunks of `chunk_size = 64` steps and wraps each chunk's computation in `torch.utils.checkpoint` (non-reentrant). The hidden state `h` is passed in and out of every chunk, so the chunking is purely a memory device — mathematically identical to the unbroken sequential scan, with activation memory bounded per chunk instead of per full sequence.

Sources: [layers.py](models/layers.py#L223-L231), [layers.py](models/layers.py#L234-L248), [layers.py](models/layers.py#L280-L289)

## Padding-Aware State Propagation

> [!TIP]
> The defining implementation insight of this module: softplus output is strictly positive, so `delta * m` with a binary mask yields **exactly Δ = 0** at padded positions. With Δ = 0 the discretized transition exp(ΔA) = I and the input term Δ·B·u = 0 — the recurrent state is carried through padded regions *unchanged*, as if the padding did not exist. The mask is thus not an approximation bolted onto the scan; it is exact within the recurrence's own algebra.

Masking is applied at four explicit points inside the mixer, so that padded positions neither contaminate the recurrent state nor leak nonzero values downstream. Note that multiplicative masking is used rather than additive −inf masking throughout (compare the RWSA softmax discussion in the previous pages of this section):

| Stage | Code operation | Effect at padded positions |
|---|---|---|
| Before convolution | `u = u * m` | Zeroed input entering the causal conv |
| After conv + SiLU | `u = F.silu(u) * m` | Zero SSM input `u`, so no B·u contribution |
| Discretization | `delta = F.softplus(self.dt_proj(dt)) * m` | exp(ΔA) = 1 and Δ·B·u = 0 → **hidden state frozen** |
| Output | `out_proj(y) * m`, plus the block-level re-mask | Zero contribution to downstream layers and logits |

This design means a right-padded batch and its unpadded single-sequence equivalent produce identical states and logits at real residue positions — an invariant that matters for the batched training pipeline and for reproducible evaluation. The broader masking conventions shared by all FlexBind modules (mask dtype, all-ones default when `mask=None`, etc.) are covered in [Padding and Masking Strategy](14-padding-and-masking-strategy); what is Mamba-specific here is the Δ-zeroing trick, which no other module in the codebase needs.

Sources: [layers.py](models/layers.py#L251-L261), [layers.py](models/layers.py#L291-L316), [layers.py](models/layers.py#L327-L329)

## Dual Execution Backends: Fused Kernel vs. Reference Scan

The module ships with two interchangeable scan engines. At import time it attempts to load the fused `selective_scan_fn` CUDA kernel from the official `mamba_ssm` package and records availability in `HAS_MAMBA_SSM`; at forward time it dispatches on three conditions — `use_fused_kernel` (config), `HAS_MAMBA_SSM` (environment), and `x.is_cuda` (tensor placement).

| Property | Fused CUDA kernel | Reference PyTorch scan |
|---|---|---|
| Entry point | `mamba_ssm.ops.selective_scan_interface.selective_scan_fn` | `selective_scan_reference` |
| Activation condition | `use_fused_kernel ∧ HAS_MAMBA_SSM ∧ x.is_cuda` | Otherwise (CPU tensors, missing package, or config opt-out) |
| Throughput | Fused hardware scan; fastest on GPU | Sequential Python loop over positions; slower |
| Memory | Handled internally by the kernel | Bounded by per-64-step gradient checkpointing |
| Discretization | Identical recurrence; `delta_softplus=False` (softplus pre-applied), `z=None` (gating external) | Explicit recurrence, identical math |
| Checkpoint compatibility | **Interchangeable with the reference backend** | **Interchangeable with the fused backend** |

> [!TIP]
> The parameterization is deliberately identical in both backends — same projections, same initialization, same gating done outside the scan. This means checkpoints trained on a CPU-only machine (or one without `mamba_ssm` installed) deploy transparently on a GPU with the fused kernel, and vice versa. It also means the reference scan serves as a human-readable ground truth for the fused kernel, useful when auditing numerics or debugging masking behavior.

Sources: [layers.py](models/layers.py#L24-L29), [layers.py](models/layers.py#L306-L313), [layers.py](models/layers.py#L259-L260)

## Stacking and Configuration

The stack depth and SSM dimensions flow from `FlexBind`'s constructor through each `TaskBranch` into every `MambaBlock`. With the shipped defaults and d_plm = 1024, the effective derived quantities are d_inner = expand × d_model = 2048 and dt_rank = ⌈d_model / 16⌉ = 64 — the latter is computed inside `MambaMixer` and is not a config key.

| Parameter | Config key | Default | Meaning |
|---|---|---|---|
| Blocks per branch | `n_mamba` | 3 | Number of stacked `MambaBlock`s in each of the 4 branches |
| State size | `d_state` | 16 | SSM state dimension N per inner channel |
| Conv kernel | `d_conv` | 4 | Causal depthwise conv width before the scan |
| Expansion | `expand` | 2 | d_inner = 2 × d_model = 2048 |
| Kernel switch | `use_fused_kernel` | true | Prefer fused CUDA scan when environment allows |
| Δ range | (not exposed) | dt_min=10⁻³, dt_max=10⁻¹ | Log-uniform initialization range for step sizes |
| Δ rank | (derived) | ⌈1024/16⌉ = 64 | Low-rank bottleneck for input-dependent Δ |
| Gate | — | SiLU(z) | Multiplicative output gate from `in_proj`'s second half |

To change the stack, edit the `model:` section of `configs/default_config.yaml` or pass the corresponding keyword arguments when constructing `FlexBind` programmatically; both paths feed the same constructor parameters, and `FlexBind` stores the resolved values in its `config` dict so checkpoints remain self-describing.

Sources: [configs/default_config.yaml](configs/default_config.yaml#L7-L19), [flexbind.py](models/flexbind.py#L21-L51), [layers.py](models/layers.py#L263-L271)

## Interaction Map and Reading Path

The class-level interaction above summarizes the ownership chain: `FlexBind` holds four independently parameterized `TaskBranch`es; each `TaskBranch` owns a `ModuleList` of `MambaBlock`s (one `LayerNorm` + one `MambaMixer` each) and drives them with the branch mask; each `MambaMixer` owns the five projections plus `A_log`/`D` and chooses its scan backend at every forward call. The Mamba stage is the last learnable stage before the head — everything upstream (wavelet extraction, scale attention, complex alignment, fusion) is documented on the preceding pages of this section.

To continue through the catalog: the upstream producer of the Mamba input is covered in [Complex Axis Alignment and Dual-Stream Fusion](10-complex-axis-alignment-and-dual-stream-fusion), and the logits these blocks produce flow directly into the objective described in [Asymmetric Focal Loss](12-asymmetric-focal-loss). If you need the full semantics of the mask tensor that threads through every `MambaBlock.forward` call, see [Padding and Masking Strategy](14-padding-and-masking-strategy).
