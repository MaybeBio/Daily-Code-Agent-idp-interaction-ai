

Complex Axis Alignment (CAA) and its downstream dual-stream fusion are the two stages where FlexBind's **complex-valued wavelet features re-enter the real-valued residue stream**. CAA applies a learnable, per-channel complex scalar — a joint phase rotation and amplitude scaling — to align the real and imaginary context vectors produced by residue-wise scale attention into a common complex coordinate frame. The fusion stage then compresses the two aligned axes with a single linear layer and injects them back into the frozen ProtT5 embedding via a residual add, producing the initial state `E₀` that feeds the Mamba stack. This page documents the exact mathematics, tensor flow, parameterization, initialization, and design rationale of these two modules, using the repository's default configuration (`d_plm=1024`, `d2=128`, `S=7` scales).

Sources: [layers.py](models/layers.py#L182-L217), [flexbind.py](models/flexbind.py#L14-L18), [default_config.yaml](configs/default_config.yaml#L8-L10)

## Position in the Branch Pipeline

Each of FlexBind's four task branches (IDR, protein, RNA, DNA — independently parameterized) executes the identical five-stage sequence. CAA and fusion occupy the narrow waist between the multi-scale attention stage and the sequence-modeling stage: everything upstream operates on the `(scale, channel)` plane of wavelet coefficients, and everything downstream operates on the plain `(B, L, d1)` residue sequence. The diagram below shows this data flow with tensor shapes at the default configuration; the shared CWT stage is described in [Complex Morlet Wavelet Transform](8-complex-morlet-wavelet-transform) and the attention stage in [Residue-Wise Scale Attention](9-residue-wise-scale-attention).

```mermaid
flowchart LR
    subgraph Shared["Shared stage — computed once per forward pass"]
        H["H — ProtT5 embeddings<br/>(B, L, 1024)"] --> MCR["MultiScaleComplexRepresentation"]
        MCR --> HR["H_real — (B, 128, 7, L)"]
        MCR --> HI["H_imag — (B, 128, 7, L)"]
    end
    subgraph Branch["TaskBranch — ×4 independent"]
        RWSA["RWSA<br/>c_real, c_imag — (B, L, 128)"]
        CAA["ComplexAxisAlignment<br/>learnable (a_k + i·b_k), k ∈ 1..128"]
        DSI["DualStreamIntegration<br/>W_F : 256→128, W_O : 128→1024"]
        MB["MambaBlock × 3"]
    end
    H --> RWSA
    HR --> RWSA
    HI --> RWSA
    RWSA --> CAA
    CAA --> AX1["axis1 — (B, L, 128)"]
    CAA --> AX2["axis2 — (B, L, 128)"]
    AX1 --> DSI
    AX2 --> DSI
    H -.residual.-> DSI
    DSI --> E0["E₀ = H_fused — (B, L, 1024)"]
    E0 --> MB
```

The CAA module is instantiated once per `TaskBranch` as `self.caa = ComplexAxisAlignment(d2)`, immediately after `self.rwsa`, and its outputs are consumed exclusively by `self.integration = DualStreamIntegration(d1, d2)`.

Sources: [layers.py](models/layers.py#L332-L344), [flexbind.py](models/flexbind.py#L44-L51), [layers.py](models/layers.py#L1-L15)

## The Alignment Operator: One Complex Scalar per Channel

CAA stores exactly two parameter vectors, `a` and `b`, each of shape `(d2,)`, and applies the following channel-wise transformation to the attention contexts `c_real` and `c_imag` (both `(B, L, d2)`):

```
axis1 = a ⊙ c_real − b ⊙ c_imag
axis2 = b ⊙ c_real + a ⊙ c_imag
```

In matrix form, for channel `k` and residue `l`, this is multiplication by the classic complex-number embedding matrix:

```
[axis1_k]   [a_k  −b_k] [c_real_k]
[axis2_k] = [b_k   a_k] [c_imag_k]
```

which is exactly the real-part/imaginary-part decomposition of the complex product `(a_k + i·b_k) · (c_real_k + i·c_imag_k)`. Because `a` and `b` are registered as bare `nn.Parameter` vectors with no projection matrices, the entire alignment stage costs only `2 · d2 = 256` parameters per branch — roughly 0.16% of the 165,248 parameters in the combined CAA + fusion block — yet it injects a structured degree of freedom that a plain concatenation-based fusion lacks.

Sources: [layers.py](models/layers.py#L185-L200)

> [!TIP]
> The complex-scalar matrix `[[a, −b], [b, a]]` is not an arbitrary 2×2 linear map: it is the unique 2×2 real matrix form closed under complex multiplication. This structural constraint guarantees that whatever the network learns remains a composition of rotations and dilations in the complex plane — the Re/Im coupling can never be broken into an unconstrained shear, which keeps the "complex" semantics of the wavelet features intact throughout training.

## Geometric Reading: Phase Rotation + Amplitude Scaling

Because the operator factors as `r_k · R(θ_k)` — dilation by `r_k = √(a_k² + b_k²)` composed with rotation by `θ_k = atan2(b_k, a_k)` — each of the 128 channels independently learns *how much* of its wavelet evidence to keep and *how to phase-align* it before fusion. The identity initialization (`a = ones(d2)`, `b = zeros(d2)`) means that at step 0 the operator is the exact identity: the phase rotation is discovered purely by gradient descent as downstream losses demand it. The table below summarizes the interpretive regimes a trained `(a_k, b_k)` pair can realize:

| Parameter regime | Geometric effect | Frequency-domain interpretation |
|---|---|---|
| `a_k = 1, b_k = 0` (init) | Identity — pass-through | Coefficients used as-is |
| `\|z_k\| = √(a_k²+b_k²) > 1` | Amplification of channel `k` | Scale-attended evidence weighted up |
| `\|z_k\| < 1` | Attenuation of channel `k` | Scale-attended evidence suppressed |
| `θ_k = atan2(b_k, a_k) ≠ 0` | Phase rotation between streams | Re/Im wavelet components re-mixed coherently |

Sources: [layers.py](models/layers.py#L186-L199)

> [!TIP]
> The identity initialization is load-bearing for training stability: since `H_fused = H + W_O(C̄)` starts as a standard additive projection of the unaligned (identity-rotated) contexts, early training behaves like a conventional residual adapter, and only later does the learned phase rotation begin to reshape what `W_F` sees. Had `b` been randomly initialized, every gradient signal into `W_F` would be rotated by an arbitrary, channel-dependent phase from step one.

## Dual-Stream Fusion into the Residue Stream

`DualStreamIntegration` performs the actual fusion in three operations, all at residue granularity:

1. **Concatenate** the two aligned axes along the feature dimension: `[axis1 ∥ axis2]` → `(B, L, 2·d2) = (B, L, 256)`.
2. **Compress** with `W_F ∈ ℝ^(d2 × 2·d2)`: `C̄ = W_F[axis1 ∥ axis2]` → `(B, L, 128)`. A single bilinear form over both axes lets the model learn *joint* interactions (e.g., canceling or reinforcing combinations of aligned Re/Im evidence) rather than weighting each axis independently.
3. **Inject residually** with `W_O ∈ ℝ^(d1 × d2)`: `H_fused = H + W_O(C̄)`, returning the stream to the frozen embedding dimension `d1 = 1024`. The output is then explicitly re-masked: `H_fused ⊙ mask`, so padded positions carry exact zeros into the Mamba stack (full treatment in [Padding-Aware Masking Strategy](12-padding-aware-masking-strategy)).

The residual add is essential: the frozen ProtT5 embedding `H` is the branch's only direct source of pretrained semantic content, and `E₀ = H_fused` is what the Mamba blocks receive as their input sequence.

Sources: [layers.py](models/layers.py#L203-L217), [layers.py](models/layers.py#L358-L361)

The complete shape and parameter budget per branch, at default configuration:

| Stage | Operation | Output shape | Parameters |
|---|---|---|---|
| CAA | `(a, b) ⊙ (c_real, c_imag)` | 2 × `(B, L, 128)` | 256 |
| Concat | `[axis1 ∥ axis2]` | `(B, L, 256)` | 0 |
| `W_F` | `Linear(256 → 128)` | `C̄ : (B, L, 128)` | 32,896 |
| `W_O` | `Linear(128 → 1024)` | `(B, L, 1024)` | 132,096 |
| Residual + mask | `H + W_O(C̄)` then `⊙ mask` | `E₀ : (B, L, 1024)` | 0 |

With four independently parameterized branches, the entire alignment-and-fusion machinery totals 660,992 parameters — a small fraction of the model, concentrated entirely at the complex-to-real interface.

Sources: [layers.py](models/layers.py#L206-L217), [configs/default_config.yaml](configs/default_config.yaml#L8-L10), [flexbind.py](models/flexbind.py#L46-L51)

## Module Interaction Flow

The wiring is a straight-line composition inside `TaskBranch.forward`; the sequence diagram below traces one call with the exact handoffs between the three modules involved in alignment and fusion:

```mermaid
sequenceDiagram
    participant TB as TaskBranch.forward
    participant RWSA as ResidueWiseScaleAttention
    participant CAA as ComplexAxisAlignment
    participant DSI as DualStreamIntegration
    TB->>RWSA: (H, H_real, H_imag, mask)
    Note over RWSA: softmax over scale axis per residue;<br/>mask applied multiplicatively
    RWSA-->>TB: c_real, c_imag, (α_real, α_imag)
    TB->>CAA: (c_real, c_imag)
    Note over CAA: per-channel complex scalar (a+ib),<br/>identity-initialized
    CAA-->>TB: axis1, axis2
    TB->>DSI: (H, axis1, axis2, mask)
    Note over DSI: W_F concat-compress → W_O project<br/>→ residual add → re-mask
    DSI-->>TB: E₀ = H_fused (B, L, 1024)
    Note over TB: E₀ enters MambaBlock × 3,<br/>then LayerNorm + MLP head
```

Two implementation details matter for anyone extending this path. First, the attention maps `(α_real, α_imag)` returned by RWSA are pure diagnostics — `FlexBind.forward(return_attention=True)` exposes them for analysis, and they play no role in CAA or fusion. Second, CAA receives no mask argument and needs none: it is a purely channel-local pointwise operation, so padded residues carry zeros into it and zeros out of it, with masking enforced only at the fusion output.

Sources: [layers.py](models/layers.py#L358-L366), [flexbind.py](models/flexbind.py#L53-L62), [layers.py](models/layers.py#L174-L179)

## Design Rationale: Why a Constrained Complex Scalar?

The Re and Im streams exit RWSA having been projected by **independent** key/value matrices (`W_K_real`/`W_V_real` vs. `W_K_imag`/`W_V_imag`), so their features may occupy representations that are individually useful but mutually misaligned. Concatenating them directly would force `W_F` to rediscover the correct Re/Im pairing from scratch in a 256-dimensional product space. CAA instead gives the model a minimal, structured mechanism to rotate each channel's two components into a coherent joint frame *before* the expensive linear fusion. The comparison below situates this choice among the plausible alternatives:

| Design | Parameters per channel | Preserves Re/Im complex structure? | Fusion expressivity |
|---|---|---|---|
| Direct concat, no alignment (baseline) | 0 | No — axes treated as unrelated features | Lower: `W_F` must learn pairing implicitly |
| **CAA (chosen)** | **2** | **Yes — rotation/dilation group only** | **Axis-aligned first, then jointly compressed by `W_F`** |
| Free 2×2 matrix per channel | 4 | No — admits shears that break complex semantics | Higher, but unstructured |
| Full complex-valued NN layers (complex weights/batch-norm) | O(d2²) | Yes, maximally | High, but heavy and harder to optimize |

The chosen design sits at the parameter-efficiency sweet spot: it retains the multiplicative complex structure that motivated the wavelet front-end ([Complex Morlet Wavelet Transform](8-complex-morlet-wavelet-transform)) while delegating all heavy mixing to a single, conventional real-valued linear layer — the standard "real network over complex features" recipe executed with a nearly free alignment stage in front.

Sources: [layers.py](models/layers.py#L182-L200), [layers.py](models/layers.py#L153-L159)

## Putting It in Context

Within the branch, CAA + fusion define the **only** pathway by which multi-scale wavelet information influences the sequence representation; everything after `E₀` — the selective-scan dynamics covered in [Mamba Selective Scan Implementation](11-mamba-selective-scan-implementation) and the head architecture in [Task Branch Design](13-task-branch-design) — consumes a purely real-valued `(B, L, 1024)` stream. This makes the CAA module the single point of failure for complex-feature propagation: its identity initialization guarantees that information *can* flow at step zero, and its 256 parameters determine how coherently the seven wavelet scales (spanning ~5–160 residues) are ultimately folded into each residue's representation.

Recommended reading progression: continue with [Mamba Selective Scan Implementation](11-mamba-selective-scan-implementation) to see how `E₀` is processed, or revisit [Residue-Wise Scale Attention](9-residue-wise-scale-attention) to understand exactly what `c_real`/`c_imag` summarize before alignment.
