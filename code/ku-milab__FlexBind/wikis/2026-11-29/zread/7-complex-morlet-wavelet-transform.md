

This page documents the **fixed continuous wavelet transform (CWT) with a complex Morlet mother wavelet** — the `MorletCWT` module in `models/layers.py`. It is the analytical front end of FlexBind: it converts frozen ProtT5 residue embeddings `H (B, L, d1)` into complex-valued coefficients along the sequence axis, producing one coefficient pair (real, imaginary) per residue position and per wavelet scale. This page covers the mathematical definition, the exact kernel construction, the tensor mechanics of its depth-wise convolution implementation, masking semantics, and checkpoint behavior. It deliberately excludes the learnable 1×1 projections that follow the transform (covered in [Shared Multi-Scale Representation](8-shared-multi-scale-representation)) and the attention over scales (covered in [Residue-Wise Scale Attention](9-residue-wise-scale-attention)).

Sources: [layers.py](models/layers.py#L39-L57), [layers.py](models/layers.py#L1-L15)

## Position in the FlexBind Architecture

`MorletCWT` is instantiated once inside the shared stage (`MultiScaleComplexRepresentation`) and is therefore shared across all four task branches (disorder, protein, RNA, DNA). The transform itself contains **zero learnable parameters** — it is a deterministic, analytically defined operator, which is what allows a single shared multi-scale representation to serve independently parameterized task branches. The following diagram shows the module interaction and where this page's scope begins and ends:

```mermaid
flowchart TB
    E["Frozen ProtT5 embeddings H<br/>(B, L, 1024) + mask (B, L)"] --> MS["MultiScaleComplexRepresentation<br/>(shared stage - page 8)"]
    MS --> CWT["MorletCWT<br/>THIS PAGE: fixed kernels,<br/>non-persistent buffers, zero parameters"]
    CWT -- "Re / Im coefficients<br/>per scale" --> MS
    MS -- "H_real, H_imag (B, d2, S, L)" --> T1["TaskBranch: disorder<br/>RWSA -> CAA -> Mamba -> MLP<br/>pages 9-11"]
    MS --> T2["TaskBranch: protein"]
    MS --> T3["TaskBranch: rna"]
    MS --> T4["TaskBranch: dna"]
```

The scale axis `S` produced by this transform is precisely what the task branches later attend over residue-by-residue, making the choice of the scale ladder a first-order architectural decision rather than a preprocessing detail.

Sources: [flexbind.py](models/flexbind.py#L12-L18), [flexbind.py](models/flexbind.py#L44-L45), [layers.py](models/layers.py#L107-L116)

## Mathematical Definition

The mother wavelet is the **complex Morlet wavelet with the admissibility correction term**:

```
psi(x) = pi^(-1/4) * (exp(i*w0*x) - exp(-w0^2 / 2)) * exp(-x^2 / 2)
```

with central frequency `omega0 = 6.0`. The correction term `exp(-w0^2/2)` subtracts the wavelet's DC component; integrating over the real line shows the corrected wavelet has **exactly zero mean** (the Fourier transform of the Gaussian envelope at frequency `w0` equals the correction term scaled by the same Gaussian integral), which satisfies the admissibility condition required for a stable, invertible CWT. Each **daughter wavelet** at scale `s` is the normalized dilation `psi(t/s) / sqrt(s)`, and the transform at scale `s` and position `b` is the inner product

```
W(s, b) = sum_t x(t) * conj(psi((t - b) / s)) / sqrt(s)
```

Because the mother wavelet oscillates at `w0` in normalized units, the daughter at scale `s` oscillates at `w0 / s` — scale 1 probes the highest frequencies (short-range residue patterns) while scale 32 probes the lowest (long-range patterns). The transform is **fixed (non-learnable)** by explicit design, as stated in the class docstring.

Sources: [layers.py](models/layers.py#L42-L57), [layers.py](models/layers.py#L59-L63)

## Kernel Construction: `morlet_kernel`

Kernels are built once at construction time, discretized on an integer grid that scales with `s`: `t` ranges over `[-floor(K*s/2), floor(K*s/2)]` with `x = t / s`, so the kernel support covers approximately `K*s` residues. The construction runs in **float64** for numerical accuracy of the Gaussian and sinusoid evaluation, then casts to float32 for the convolution (a subtle but deliberate precision choice). The mapping from formula to code is one-to-one:

| Mathematical object | Code expression | Location |
|---|---|---|
| Gaussian envelope `exp(-x^2/2)` | `gauss = torch.exp(-0.5 * x ** 2)` | [layers.py](models/layers.py#L74) |
| L2 normalization `pi^(-1/4) / sqrt(s)` | `norm = math.pi ** -0.25 / math.sqrt(scale)` | [layers.py](models/layers.py#L75) |
| Admissibility correction `exp(-w0^2/2)` | `correction = math.exp(-0.5 * omega0 ** 2)` | [layers.py](models/layers.py#L76) |
| Real part `norm*(cos(w0*x) - corr)*gauss` | `re = norm * (torch.cos(omega0 * x) - correction) * gauss` | [layers.py](models/layers.py#L77) |
| Imaginary part `norm*sin(w0*x)*gauss` | `im = norm * torch.sin(omega0 * x) * gauss` | [layers.py](models/layers.py#L78) |
| Conjugation for cross-correlation | `return re.float(), (-im).float()` | [layers.py](models/layers.py#L80) |

For `omega0 = 6.0`, the correction term is `exp(-18) ≈ 1.5e-8` — numerically negligible per-sample, yet mathematically essential for the zero-mean (admissible) wavelet property.

Sources: [layers.py](models/layers.py#L69-L80)

## Evaluation as Depth-Wise Cross-Correlation

The CWT integral is evaluated as a **depth-wise 1-D cross-correlation** (`F.conv1d` with `groups=C`), which is the key implementation insight: `torch.conv1d` computes cross-correlation, not convolution, so the definition `W(s,b) = Σ x(t)·conj(ψ((t−b)/s))/√s` requires kernels that carry the **conjugated** wavelet. Since conjugation leaves the real part unchanged and negates the imaginary part, the kernel factory returns `(-im)` directly — this is why line 80 negates the imaginary component, and it means no runtime conjugation is ever needed. Per scale, the `(2, K)` kernel pair is expanded to `(2C, 1, K)` with interleaved rows `[re_0, im_0, re_1, im_1, ...]`, the grouped convolution produces `(B, 2C, L)`, and a reshape to `(B, C, 2, L)` splits the channel dimension cleanly into real and imaginary halves. Because the kernel length `2·floor(K·s/2) + 1` is always odd, `padding=K//2` equals exactly half the kernel length, guaranteeing **same-length output** (`L_out = L_in`) at every scale:

```mermaid
flowchart LR
    X["x (B, C, L)<br/>input embeddings"] --> Z["x * m<br/>padded positions zeroed"]
    Z --> P1["depthwise conv1d<br/>scale 1, kernel len 5"]
    Z --> P2["depthwise conv1d<br/>scale s, kernel len ~5*s"]
    Z --> P7["depthwise conv1d<br/>scale 32, kernel len 161"]
    P1 --> R["reshape (B, C, 2, L)<br/>split Re / Im"]
    P2 --> R
    P7 --> R
    R --> ZC["coefficients * m<br/>padded positions zeroed"]
    ZC --> O["complex tensor (B, C, S, L)"]
```

> [!TIP]
> The conjugation trick at [layers.py](models/layers.py#L79-L80) is the correctness-critical detail: if you reuse `morlet_kernel` in your own convolution code without negating the imaginary part, you compute a correlation with `ψ` instead of `conj(ψ)`, silently flipping the sign of all imaginary coefficients and breaking the complex phase relationships that downstream complex-alignment modules depend on.

Sources: [layers.py](models/layers.py#L79-L90), [layers.py](models/layers.py#L82-L90)

## The Scale Ladder and Its Receptive Fields

The deployed configuration uses seven scales `[1, 3, 4, 5, 8, 16, 32]` with `kernel_size K = 5` and `omega0 = 6.0`. The support of each daughter wavelet grows linearly with scale, giving FlexBind an explicit multi-resolution view from local motifs to long-range segments — the class docstring summarizes this as spanning **~5–160 residues** across scales `{1,...,32}`:

| Scale `s` | Kernel half-width `⌊5s/2⌋` | Kernel length `2·⌊5s/2⌋+1` | Residue span (~`K·s`) | Oscillation `w0/s` (rad/residue) |
|---|---|---|---|---|
| 1 | 2 | 5 | ~5 | 6.00 |
| 3 | 7 | 15 | ~15 | 2.00 |
| 4 | 10 | 21 | ~20 | 1.50 |
| 5 | 12 | 25 | ~25 | 1.20 |
| 8 | 20 | 41 | ~40 | 0.75 |
| 16 | 40 | 81 | ~80 | 0.375 |
| 32 | 80 | 161 | ~160 | 0.1875 |

A structural consequence of using an analytically fixed transform rather than learnable filters is worth making explicit, since it shapes several downstream design decisions:

| Property | Fixed Morlet CWT (this design) | Learnable convolutional alternative |
|---|---|---|
| Trainable parameters contributed | 0 (kernels are buffers) | `K·C` per filter layer |
| Gradient flow | through input only | through kernels and input |
| Scale semantics | exact analytic frequency correspondence | empirical, shifts during training |
| Checkpoint footprint | kernels not stored (non-persistent) | kernel weights stored |
| Determinism across runs/seeds | exact (closed-form construction) | initialization-dependent |

Sources: [flexbind.py](models/flexbind.py#L21-L27), [default_config.yaml](configs/default_config.yaml#L7-L12), [layers.py](models/layers.py#L49-L50)

## Masking: Zero Before, Zero After

The transform applies masking **twice**, and the distinction matters. Before the convolution, the input is multiplied by the mask (`x * m`), so padded positions contribute exact zeros to the wavelet sums of their valid-position neighbors — no garbage embedding values leak across sequence boundaries. After the convolution, the resulting coefficients are again multiplied by the mask (`r * m, j * m`), zeroing the coefficients computed **at** padded positions themselves. The output contract is therefore: a padded residue has zero real and imaginary coefficients at every scale, and a valid residue near a boundary has coefficients computed only from valid input. This local guarantee is what the downstream attention and integration modules rely on; the repository-wide padding strategy is documented separately in [Padding and Masking Strategy](14-padding-and-masking-strategy).

Sources: [layers.py](models/layers.py#L92-L104)

## Non-Persistent Buffers: Deterministic, Checkpoint-Free Kernels

Each scale's kernel pair is registered via `register_buffer(..., persistent=False)`. This has two concrete consequences. First, the kernels consume GPU memory and move with `.to(device)` like parameters, but they are **not serialized into checkpoints** — the state dict stays lean. Second, because the kernels are a pure function of `(scales, kernel_size, omega0)`, they are recomputed identically at module construction, so any checkpoint can be loaded into a freshly constructed model without kernel mismatch. This is why the configuration triple must be reproduced exactly at inference time: the weights say nothing about the wavelet geometry.

> [!TIP]
> When loading a pretrained FlexBind checkpoint, construct the model with the same `scales`/`kernel_size`/`omega0` values as training (the defaults in [configs/default_config.yaml](configs/default_config.yaml#L10-L12) match the released configuration). Loading with `strict=True` will still succeed even if the wavelet config differs, because non-persistent buffers are absent from both state dicts — a silently wrong scale ladder would only surface as degraded predictions, not as a load error. Verify the config explicitly; see [Checkpoint Anatomy and Cross-Set Evaluation](21-checkpoint-anatomy-and-cross-set-evaluation).

Sources: [layers.py](models/layers.py#L59-L67), [layers.py](models/layers.py#L64-L67)

## Output Contract and the Downstream Interface

The module exposes two entry points with a precise contract. `forward(x, mask)` takes `(B, C, L)` float input and returns a single `torch.complex` tensor of shape `(B, C, S, L)` — stacking the per-scale real and imaginary results along a new scale axis. `forward_scale(x, i)` is the finer-grained API returning the `(Re, Im)` pair for a single scale; the shared stage consumes exactly this API, applying its learnable 1×1 projections to each scale's coefficients *before* stacking, so the full `d1`-channel complex tensor is never materialized. This scale-by-scale streaming is the interface design that keeps memory bounded, and it is the natural hand-off point to the next page.

Sources: [layers.py](models/layers.py#L92-L104), [layers.py](models/layers.py#L107-L112), [layers.py](models/layers.py#L124-L138)

## Key Takeaways

The Complex Morlet Wavelet Transform in FlexBind is a parameter-free, analytically exact operator: an admissibility-corrected Morlet mother wavelet, discretized at seven scales spanning ~5–160 residues, evaluated as depth-wise cross-correlation with pre-conjugated kernels, with masking applied at both input and output and kernels held as deterministic non-persistent buffers. Its fixed nature is what lets one shared complex representation feed four independently parameterized task branches, and its explicit scale axis is the substrate over which residue-wise scale attention operates.

**Suggested reading progression**: continue to [Shared Multi-Scale Representation](8-shared-multi-scale-representation) for the learnable 1×1 projections that immediately follow this transform, then [Residue-Wise Scale Attention](9-residue-wise-scale-attention) for how the scale axis is consumed. For the surrounding context, return to [Architecture Overview](6-architecture-overview); for tuning the wavelet parameters, see [Configuration Reference](15-configuration-reference).
