

This page dissects the spectral front-end of FlexBind: the **complex Morlet continuous wavelet transform (CWT)** and its wrapper `MultiScaleComplexRepresentation`. It covers the exact analytic construction of the wavelet kernels, the conjugation trick that maps the continuous CWT integral onto a GPU-friendly depth-wise convolution, the padding semantics at this stage, and the learnable projection that turns raw wavelet coefficients into the real/imaginary feature streams shared by all four task branches. Downstream consumption of these streams — attention over the scale axis — is treated in [Residue-Wise Scale Attention](9-residue-wise-scale-attention).

## Position in the FlexBind Pipeline

The wavelet stage is the **first and only shared computation** in FlexBind: it runs once per forward pass, and its two output streams feed all four independently parameterized `TaskBranch` modules (disorder / protein / rna / dna). The module hierarchy is deliberately asymmetric — `MorletCWT` contains **zero learnable parameters** (only registered buffers), while the learnable capacity of the spectral stage is confined to two 1×1 convolutions:

```mermaid
flowchart TD
    EMB["ProtT5 embeddings H (B, L, d1=1024)"]
    MASK["padding mask (B, L)"]

    subgraph SHARED["FlexBind.shared = MultiScaleComplexRepresentation (computed once)"]
        CWT["MorletCWT<br/>7 fixed wavelet kernels<br/>non-persistent buffers, 0 learnable params"]
        PROJ["learnable 1x1 convs<br/>conv_real / conv_imag, d1 to d2"]
    end

    subgraph BRANCHES["TaskBranch x 4 (independently parameterised)"]
        RWSA["ResidueWiseScaleAttention"]
        REST["CAA, DualStreamIntegration, Mamba x 3, MLP"]
    end

    EMB --> CWT
    MASK --> CWT
    CWT -->|"Re / Im coefficients per scale"| PROJ
    PROJ --> HR["H_real (B, d2=128, S=7, L)"]
    PROJ --> HI["H_imag (B, d2=128, S=7, L)"]
    EMB --> RWSA
    HR --> RWSA
    HI --> RWSA
    RWSA --> REST
```

This shared-stage design means the expensive O(S·L·d1) transform is amortized across tasks; only the projection and everything downstream are duplicated per task. The file header states this contract explicitly: "complex-Morlet CWT → Re / Im streams → learnable 1x1 conv (d1 → d2), shared across tasks."

Sources: [layers.py](models/layers.py#L1-L15), [flexbind.py](models/flexbind.py#L45-L62)

## Mathematical Foundation: The Admissibility-Corrected Morlet Mother

FlexBind uses the complex Morlet mother wavelet **with the admissibility correction term**, as defined in the `MorletCWT` docstring:

> ψ(x) = π^(−1/4) · (e^(iω₀x) − e^(−ω₀²/2)) · e^(−x²/2)

The three factors each play a precise role. The Gaussian envelope `e^(−x²/2)` localizes the wavelet jointly in sequence position and frequency; the oscillation `e^(iω₀x)` makes it complex-valued so it captures phase; and the constant subtraction `e^(−ω₀²/2)` enforces the **admissibility condition** — the wavelet has exactly zero mean, which is what makes the transform invertible in theory. With the production setting ω₀ = 6.0, this correction is numerically e^(−18) ≈ 1.5×10⁻⁸, i.e., negligible in magnitude, but it is retained for mathematical exactness rather than dropped as a simplification.

A subtle implementation detail protects this exactness: the kernel is constructed in **float64** and only cast to float32 at the end (`morlet_kernel` computes `t` as `torch.float64`, returns `.float()` tensors). This matters because `cos(ω₀x) − correction` subtracts a ~10⁻⁸ quantity from an O(1) value — an operation that would be corrupted by float32 mantissa noise if evaluated at low precision.

Sources: [layers.py](models/layers.py#L45-L46), [layers.py](models/layers.py#L69-L80)

## Daughter Wavelets and Scale Geometry

For each scale `s`, the daughter wavelet ψ(t/s)/√s is sampled on an integer grid `t ∈ [−⌊K·s/2⌋, ⌊K·s/2⌋]`, giving a kernel of length `2·⌊K·s/2⌋ + 1` and a raw support of roughly **K·s residues**. Because the normalized coordinate is `x = t/s`, every daughter wavelet spans the same window of ±K/2 = ±2.5 normalized units — meaning `kernel_size` controls where the Gaussian tail is truncated (the envelope is still ≈4.4% of peak at |x| = 2.5), while `s` controls how wide that window is in residues. The `1/√s` factor (`norm = π^(−1/4)/√s`) is the standard L¹ normalization that keeps coefficients comparable across scales.

The production configuration uses a deliberately **non-uniform scale ladder** — dense at fine scales, sparse at coarse scales — which mirrors the multi-resolution nature of the biology:

| Scale `s` | Kernel length | Approx. support | Spectral role |
|---|---|---|---|
| 1 | 5 | ~5 residues | local motif periodicity |
| 3 | 15 | ~15 residues | short-range patterns |
| 4 | 21 | ~20 residues | short-range patterns |
| 5 | 25 | ~25 residues | short-range patterns |
| 8 | 41 | ~40 residues | mid-range structure |
| 16 | 81 | ~80 residues | long-range structure |
| 32 | 161 | ~160 residues | domain-scale periodicity |

The docstring summarizes this as "K = kernel_size = 5 → scales {1,…,32} span ~5–160 residues, as in the paper." Which scale matters at a given residue is not hardcoded — it is learned downstream via attention over the scale axis ([Residue-Wise Scale Attention](9-residue-wise-scale-attention)).

Sources: [layers.py](models/layers.py#L47-L53), [flexbind.py](models/flexbind.py#L25-L27), [default_config.yaml](configs/default_config.yaml#L10-L12)

## GPU Formulation: Depth-Wise Cross-Correlation

The continuous transform `W(s, b) = Σ_t x(t) · conj(ψ((t − b)/s)) / √s` is, after discretization, a 1-D **cross-correlation** with the conjugated wavelet. The implementation exploits the identity that conjugation leaves the real part of ψ untouched and negates its imaginary part: `morlet_kernel` therefore returns `(-im).float()` for the imaginary channel, so the raw `F.conv1d` — which computes correlation **without** an explicit flip — directly evaluates the conjugated integral. This is the single most load-bearing trick in the class:

> The conjugation trick: because `F.conv1d` computes cross-correlation (no kernel flip), storing the kernel as `(Re, −Im)` makes the convolution equal to Σₜ x(t)·conj(ψ(t−b)) exactly — the code comment states "cross-correlation with conj(psi): real part unchanged, imaginary part negated."

Three further implementation choices complete the picture, all visible in `forward_scale`:

| Concept (continuous CWT) | Code artifact | Line evidence |
|---|---|---|
| Correlation with conj(ψ) | Kernel stored as (Re, **−Im**); `F.conv1d` with no flip | [layers.py](models/layers.py#L79-L80) |
| Per-dimension transform (no channel mixing) | `groups=C` depth-wise convolution; weight expanded to `(2C, 1, K)` | [layers.py](models/layers.py#L87-L88) |
| Coefficient at every position `b` | `padding = K // 2` → output length L preserved, centered alignment | [layers.py](models/layers.py#L88) |
| Joint (Re, Im) output | Interleaved output channels `view(B, C, 2, L)`, split into two `(B, C, L)` tensors | [layers.py](models/layers.py#L89-L90) |

```mermaid
flowchart LR
    X["x (B, C, L)<br/>masked input"] --> CONV["F.conv1d<br/>groups=C, padding=K div 2"]
    W["weight (2C, 1, K)<br/>interleaved re/im kernels"] --> CONV
    CONV --> OUT["output (B, 2C, L)"]
    OUT --> VIEW["view (B, C, 2, L)"]
    VIEW --> RE["Re coefficients (B, C, L)"]
    VIEW --> IM["Im coefficients (B, C, L)"]
```

The depth-wise design (`groups=C`) is architecturally intentional: each of the 1024 embedding channels is transformed **independently**, deferring all channel mixing to the learnable 1×1 projections. The top-level `forward` loops over the 7 scales and reassembles the results into a native complex tensor of shape `(B, C, S, L)` via `torch.complex(stack(re), stack(im))`.

Sources: [layers.py](models/layers.py#L52-L53), [layers.py](models/layers.py#L82-L104)

## Padding Semantics at the Wavelet Stage

The CWT applies a **zero-before / zero-after** masking discipline: padded input positions are zeroed before the transform (so they contribute nothing to the receptive field of neighboring real residues — zeros are the neutral element of the convolution), and the resulting coefficients at padded positions are zeroed afterward (so no synthetic energy propagates downstream). The mask is broadcast as `(B, 1, L)` over the channel axis. This is the wavelet-local slice of the model-wide masking strategy; the full treatment across attention and the Mamba scan is covered in [Padding-Aware Masking Strategy](12-padding-aware-masking-strategy).

Sources: [layers.py](models/layers.py#L55-L56), [layers.py](models/layers.py#L94-L101)

## From Coefficients to Streams: MultiScaleComplexRepresentation

`MultiScaleComplexRepresentation` is the bridge between the fixed spectral analyzer and the learnable network. It transposes the ProtT5 embedding `H` from `(B, L, d1)` to `(B, d1, L)`, runs the CWT, and immediately projects each scale's coefficients through two **separate learnable 1×1 convolutions** — `conv_real` for the real stream, `conv_imag` for the imaginary stream — yielding `H_real` and `H_imag`, each of shape `(B, d2, S, L)` with the production shapes `(B, 128, 7, L)`.

> The scale-by-scale projection is a memory optimization, not a semantic choice: the 1×1 convolution is applied per scale (equivalent to a 1×1 Conv2d over the (S, L) plane) "so that the full d1-channel complex tensor never has to be materialised" — peak activation memory stays at `B × 1024 × L × 2` per scale instead of `B × 1024 × S × L × 2` for all scales at once.

Because the kernels are registered with `persistent=False`, they are **deterministic functions of the constructor arguments, not checkpoint state**: they are rebuilt at construction time, absent from `state_dict`, and therefore cannot drift or bloat saved models. A further consequence is that the scale axis `S` is entirely parameter-free — no learned weight depends on the number or values of the scales, so altering the scale set changes model behavior without breaking checkpoint compatibility for the learnable weights.

Sources: [layers.py](models/layers.py#L107-L138), [layers.py](models/layers.py#L64-L67), [layers.py](models/layers.py#L110-L112)

## Configuration Surface

The wavelet stage exposes five configuration knobs. All flow from `configs/default_config.yaml` through `FlexBind(**cfg["model"])` in the training entry point into `MultiScaleComplexRepresentation` → `MorletCWT`:

| Parameter | Config key | Default | Effect |
|---|---|---|---|
| `scales` | `model.scales` | `[1, 3, 4, 5, 8, 16, 32]` | Scale axis size S; each scale's kernel length ≈ 5·s |
| `kernel_size` | `model.kernel_size` | `5` | Normalized support ±K/2; truncates the Gaussian tail |
| `omega0` | `model.omega0` | `6.0` | Morlet center frequency; sets oscillation cycles per unit and the (tiny) admissibility correction |
| `d_plm` (d1) | `model.d_plm` | `1024` | Input ProtT5 width; depth-wise conv channel count |
| `d2` | `model.d2` | `128` | Stream width after the learnable 1×1 projections |

Each 1×1 projection carries `d1·d2 + d2` parameters (≈0.13 M per stream at production sizes); the CWT itself contributes none. Changing `scales`/`kernel_size`/`omega0` re-derives the buffers at construction and requires no checkpoint migration for the learned parameters, though the model's spectral behavior changes.

Sources: [default_config.yaml](configs/default_config.yaml#L7-L12), [flexbind.py](models/flexbind.py#L21-L36), [train.py](scripts/train.py#L94)

## Summary and Next Steps

The Complex Morlet Wavelet Transform in FlexBind is a strictly analytic, parameter-free spectral analyzer: seven admissibility-corrected Morlet kernels spanning ~5–160 residues, applied as depth-wise cross-correlations with conjugated kernels under exact zero-out/zero-back padding discipline, then compressed into learnable real and imaginary streams of width 128 that are shared across all four task branches. To continue through the building-block sequence: the streams produced here are weighted per residue in [Residue-Wise Scale Attention](9-residue-wise-scale-attention), rotated into aligned axes in [Complex Axis Alignment & Fusion](10-complex-axis-alignment-and-fusion), and the fused sequence is processed by [Mamba Selective Scan Implementation](11-mamba-selective-scan-implementation). For the wider system context, see [Architecture Overview](5-architecture-overview) and [Configuration Reference](7-configuration-reference).
