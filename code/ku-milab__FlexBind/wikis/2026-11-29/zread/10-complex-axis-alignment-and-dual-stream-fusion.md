

This page documents the middle stages of every FlexBind task branch: **Complex Axis Alignment (CAA)**, which recombines the real and imaginary attention contexts through a learnable channel-wise complex scalar, and **Dual-Stream Integration (DSI)**, which fuses the two aligned axes back into the original ProtT5 embedding stream via a residual connection. Together they form the bridge between residue-wise scale attention (upstream) and the Mamba selective state-space stack (downstream). We verify every claim against the implementation in `models/layers.py`, using the default dimensions `d1 = 1024` (ProtT5) and `d2 = 128` (wavelet-channel width).

Sources: [layers.py](models/layers.py#L182-L217), [default_config.yaml](configs/default_config.yaml#L7-L11)

## Position in the Task Branch

Each of the four independently parameterized task branches (IDR / protein / RNA / DNA) executes the same five-stage pipeline, with CAA and DSI occupying stages two and three. The branch receives three inputs: the original embedding `H` (used both as the attention query source and as the residual base), and the per-stream attention contexts `c_real`, `c_imag` of shape `(B, L, d2)` produced by the upstream scale attention. The fused result `E₀ = H_fused` is what the Mamba stack consumes as its initial sequence state.

Sources: [layers.py](models/layers.py#L335-L367), [flexbind.py](models/flexbind.py#L46-L51)

```mermaid
flowchart TD
    H["ProtT5 embedding H (B, L, 1024)"] --> RWSA["ResidueWiseScaleAttention<br/>(see [Residue-Wise Scale Attention](9-residue-wise-scale-attention))"]
    HR["Real stream (B, 128, S, L)"] --> RWSA
    HI["Imag stream (B, 128, S, L)"] --> RWSA
    RWSA -->|"c_real, c_imag (B, L, 128)"| CAA["ComplexAxisAlignment<br/>per-channel 2x2 rotation"]
    CAA -->|"axis1, axis2 (B, L, 128)"| DSI["DualStreamIntegration<br/>concat → W_F → W_O"]
    H -.->|"residual base"| DSI
    DSI -->|"E0 = H_fused (B, L, 1024)"| MB["MambaBlock x M<br/>(see [Mamba Selective State-Space Blocks](11-mamba-selective-state-space-blocks))"]
    MB --> HEAD["LayerNorm + MLP head → logits"]
```

The branch driver makes the data contract explicit: `self.rwsa(...)` returns the two contexts, `self.caa(...)` returns the two aligned axes, and `self.integration(H, axis1, axis2, mask)` returns `E₀` — the comment in source marks it exactly as `E_0 = H_fused`, the input to the Mamba loop.

Sources: [layers.py](models/layers.py#L358-L363)

## Complex Axis Alignment: A Learnable Complex Scalar

CAA applies, independently to each of the `d2` channels `k`, the linear system:

```
[axis1_k]   [a_k  -b_k] [c^R_k]
[axis2_k] = [b_k   a_k] [c^I_k]
```

which is mathematically identical to multiplying the complex number `c^R + i·c^I` by the learnable complex scalar `a_k + i·b_k` (expanding: the real part is `a·c^R − b·c^I`, the imaginary part is `b·c^R + a·c^I`, exactly matching the forward computation). Geometrically this performs a **channel-wise phase rotation plus amplitude scaling** in the complex plane: the rotation angle is `atan2(b_k, a_k)` and the amplitude factor is `a_k² + b_k²`. Because `a_k` and `b_k` are unconstrained real parameters (not confined to the unit circle), each channel can independently control both how much and in which direction its complex coefficient is rotated.

Sources: [layers.py](models/layers.py#L185-L200)

The naming rationale — *axis alignment* — comes from what the parameters learn: the wavelet transform fixes the real/imaginary axes according to the complex Morlet mother wavelet's phase convention (shared across all tasks), but different prediction tasks may carry their discriminative signal at different phase orientations. CAA gives each task branch the freedom to rotate the complex plane per channel so that task-relevant content lands on the two axes that the subsequent fusion layer combines.

Sources: [layers.py](models/layers.py#L1-L15), [layers.py](models/layers.py#L42-L57)

> [!TIP]
> CAA is initialized to the identity transform: `a = ones(d2)`, `b = zeros(d2)` (layers.py#L194-L195). At step 0, `axis1 = c_real` and `axis2 = c_imag` exactly — no information is distorted before training begins, and the rotation is discovered purely by gradient descent. The total parameter cost is only `2·d2 = 256` scalars per task branch, making this one of the cheapest learnable components in the entire model.

```mermaid
flowchart LR
    subgraph CAA["ComplexAxisAlignment — per channel k"]
        CR["c_real_k"] --> M(("(a_k + i·b_k) · (c^R + i·c^I)"))
        CI["c_imag_k"] --> M
    end
    M --> A1["axis1 = a·c^R − b·c^I"]
    M --> A2["axis2 = b·c^R + a·c^I"]
```

Sources: [layers.py](models/layers.py#L186-L200)

## Dual-Stream Integration: Fuse, Project, Residual

DSI collapses the two aligned axes into a single sequence representation in three moves. First, the streams are concatenated along the feature dimension, `[axis1 ‖ axis2]`, yielding `(B, L, 2·d2) = (B, L, 256)`. Second, `W_F` (a `Linear(2·d2, d2)` with bias) fuses this into `C̄` of width 128 — this is the only place where the two streams interact before reaching the sequence model. Third, `W_O` (`Linear(d2, d1)` with bias) projects `C̄` back to the ProtT5 width, and the result is **added residually** to the original embedding: `H_fused = H + W_O(C̄)`. Finally, the output is multiplied elementwise by the `(B, L)` residue mask.

Sources: [layers.py](models/layers.py#L206-L217)

The residual formulation is architecturally deliberate: the branch never replaces the pretrained ProtT5 signal — it *injects* multi-scale complex evidence on top of it. The Mamba stack therefore operates on `H_fused`, a representation anchored by the frozen language-model embedding, with the wavelet-derived features acting as an additive, task-specific modulation. This also means the downstream dimensionality stays fixed at `d1 = 1024` regardless of `d2`, so Mamba hyperparameters are decoupled from the wavelet-channel width.

Sources: [layers.py](models/layers.py#L214-L217), [README.md](README.md#L26-L31)

> [!TIP]
> Masking invariants hold through both stages. CAA is a linear, parameter-only map, so a zero context vector at a padded residue (guaranteed by the multiplicative mask in RWSA) stays zero after rotation. DSI's final `H_fused * mask` then zeroes the padded positions anyway — this matters because `W_F`/`W_O` biases would otherwise leak nonzero values at padding, and the Mamba stage relies on `E₀` being exactly zero there (Δ = 0 keeps the recurrent state untouched; see [Padding and Masking Strategy](14-padding-and-masking-strategy)).

## Tensor Flow and Parameter Accounting

The following trace follows one residue through both stages with the shipped defaults (`d_plm = 1024`, `d2 = 128`):

Sources: [default_config.yaml](configs/default_config.yaml#L8-L9), [layers.py](models/layers.py#L185-L217)

| Step | Operation | Output shape | Learnable params (per task) |
|---|---|---|---|
| Input contexts | `c_real`, `c_imag` from RWSA | `(B, L, 128)` ×2 | — |
| CAA parameters | `a`, `b` | `(128,)` each | 256 |
| Rotation | `axis1 = a·c^R − b·c^I` | `(B, L, 128)` | — |
| Rotation | `axis2 = b·c^R + a·c^I` | `(B, L, 128)` | — |
| Concatenation | `[axis1 ‖ axis2]` | `(B, L, 256)` | — |
| Fusion | `C̄ = W_F(...)` | `(B, L, 128)` | 32,896 |
| Projection + residual | `H_fused = H + W_O(C̄)` | `(B, L, 1024)` | 132,096 |
| Masking | `H_fused · mask` | `(B, L, 1024)` | — |

The two stages together add only ~165 K parameters per branch — modest against the 132 K `W_O` projection, which dominates because it must lift the fused representation back to ProtT5's 1024 dimensions. Since all four task branches are independently parameterized (`nn.ModuleDict` keyed by task name), the total model carries four distinct CAA/DSI instances, each free to learn its own complex-plane orientation.

Sources: [flexbind.py](models/flexbind.py#L44-L51)

## Design Rationale: Why Rotate-Then-Fuse?

The CAA → DSI pair embodies several deliberate trade-offs compared with plausible alternatives:

Sources: [layers.py](models/layers.py#L182-L217)

| Design choice | Alternative rejected | Reason for FlexBind's choice |
|---|---|---|
| Per-channel complex scalar (2·d2 params) | Global rotation (2 params) or full per-channel 2×2 matrix (4·d2 params) | Per-channel phase freedom at negligible cost; the scalar form preserves the rotation-scaling algebra exactly |
| Learnable rotation before fusion | Fusing raw Re/Im contexts directly | Wavelet axes are fixed by the Morlet phase convention; tasks learn their own orientation before streams are merged |
| Residual injection `H + W_O(C̄)` | Replacing `H` with the fused features | Preserves the frozen ProtT5 anchor; Mamba sees a stable base representation (see [Architecture Overview](6-architecture-overview)) |
| Project back to `d1` before residual | Concatenating onto `H` (width `d1 + 2·d2`) | Keeps every downstream stage (Mamba, head) at a fixed `d_model = 1024` |
| Concatenation inside `W_F` | Elementwise sum of the two axes | Concatenation lets `W_F` learn asymmetric weighting of the two aligned axes rather than forcing symmetric addition |

## Module Interaction Map

At the model level, `FlexBind` owns one shared `MultiScaleComplexRepresentation` and one `TaskBranch` per task; CAA and DSI are attributes of each branch, so their interaction is strictly intra-branch while their inputs come from two shared sources — the original embedding `H` (residual base) and the shared wavelet streams (via RWSA).

Sources: [flexbind.py](models/flexbind.py#L37-L62), [layers.py](models/layers.py#L335-L356)

```mermaid
flowchart TB
    FB["FlexBind (models/flexbind.py)"]
    FB -->|"shared (1x)"| MSC["MultiScaleComplexRepresentation"]
    FB -->|"branches[t] x 4 tasks"| TB["TaskBranch (models/layers.py)"]
    MSC -->|"H_real, H_imag"| RWSA["ResidueWiseScaleAttention"]
    EMB["Input embedding H"] --> RWSA
    EMB -->|"residual base"| DSI["DualStreamIntegration"]
    TB --> RWSA
    RWSA -->|"c_real, c_imag"| CAA["ComplexAxisAlignment"]
    TB --> CAA
    CAA -->|"axis1, axis2"| DSI
    TB --> DSI
    DSI -->|"E0 = H_fused"| MB["MambaBlock x M"]
    TB --> MB
```

Sources: [flexbind.py](models/flexbind.py#L53-L62)

## Summary

CAA and DSI solve a precise problem: after scale attention, the model holds two real-valued streams whose relative orientation is an artifact of the wavelet's phase convention, and it must convert them into a single sequence representation suitable for the Mamba stack. CAA resolves the orientation question with 256 learnable scalars per task — a channel-wise complex multiplication initialized to identity — and DSI resolves the representation question with a two-linear fusion (`W_F`, `W_O`) that lands the result additively on the ProtT5 embedding, masked to guarantee clean padding semantics. The output `E₀ = H_fused` is the exact contract handed to the sequence model.

Sources: [layers.py](models/layers.py#L185-L217), [layers.py](models/layers.py#L358-L363)

**Where to go next**: upstream, see how `c_real`/`c_imag` are produced in [Residue-Wise Scale Attention](9-residue-wise-scale-attention); downstream, trace what happens to `E₀` in [Mamba Selective State-Space Blocks](11-mamba-selective-state-space-blocks); for the mask-invariant guarantees referenced above, consult [Padding and Masking Strategy](14-padding-and-masking-strategy).