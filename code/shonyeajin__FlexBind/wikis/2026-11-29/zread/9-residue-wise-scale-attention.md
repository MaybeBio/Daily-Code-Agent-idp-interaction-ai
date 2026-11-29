

Residue-Wise Scale Attention (**RWSA**) is FlexBind's mechanism for letting each amino-acid residue decide — independently and task-specifically — which wavelet **scales** (i.e., which sequence-context granularities) matter for its annotation. Rather than attending across residues (the standard transformer pattern), RWSA performs a softmax over the **scale axis**: for every residue position, the S wavelet representations produced by the shared multi-scale stage are mixed into a single context vector, once for the real stream and once for the imaginary stream. This page dissects the module's placement in the pipeline, its exact tensor algebra, its dual-stream parameterization, and its deliberately multiplicative padding semantics.

Sources: [layers.py](models/layers.py#L141-L179), [flexbind.py](models/flexbind.py#L12-L18)

## Role in the FlexBind Pipeline

RWSA is the **first learnable stage of every task branch** and is the only component where the raw ProtT5 embedding `H` directly generates an attention query. The pipeline decomposition is explicit in the module docstring: the shared, task-agnostic stage (`MultiScaleComplexRepresentation`) computes the complex Morlet wavelet coefficients and projects them to `d2` channels, producing `H_real` and `H_imag`, each shaped `(B, d2, S, L)`; then four independently parameterized `TaskBranch` modules (IDR / protein / RNA / DNA) each run **RWSA → CAA → dual-stream integration → M Mamba blocks → MLP head**. Because the branches are separate `nn.Module` instances in a `ModuleDict`, there are four distinct RWSA parameter sets in the model — each task learns its own scale-preference profile from identical wavelet inputs.

Sources: [layers.py](models/layers.py#L1-L15), [layers.py](models/layers.py#L335-L356), [flexbind.py](models/flexbind.py#L44-L51), [flexbind.py](models/flexbind.py#L8)

```mermaid
flowchart TB
    subgraph Shared["Shared stage — task-agnostic"]
        H["H : ProtT5 embeddings<br/>(B, L, d1)"]
        MSC["MultiScaleComplexRepresentation<br/>Morlet CWT + 1x1 convs (d1→d2)"]
        HR["H_real<br/>(B, d2, S, L)"]
        HI["H_imag<br/>(B, d2, S, L)"]
        H --> MSC --> HR
        MSC --> HI
    end
    subgraph Branches["TaskBranch × 4 (IDR / protein / RNA / DNA)"]
        RWSA["1. ResidueWiseScaleAttention<br/>softmax over scale axis"]
        CAA["2. ComplexAxisAlignment<br/>phase rotation"]
        DSI["3. DualStreamIntegration<br/>H + W_O C̄"]
        MB["4. MambaBlock × M"]
        HEAD["5. MLP head → logits (B, L)"]
        RWSA --> CAA --> DSI --> MB --> HEAD
    end
    H -- "W_Q → query" --> RWSA
    HR -- "W_K/W_V (real stream)" --> RWSA
    HI -- "W_K/W_V (imag stream)" --> RWSA
    RWSA -- "c_real, c_imag<br/>(B, L, d2)" --> CAA
```

This placement establishes a clean division of labor: the wavelet transform ([Complex Morlet Wavelet Transform](8-complex-morlet-wavelet-transform)) manufactures multi-resolution views of each residue; RWSA **selects** among them per residue and per task; the fusion stage ([Complex Axis Alignment & Fusion](10-complex-axis-alignment-and-fusion)) recombines the selections into the residual stream. All cross-residue interaction is deliberately deferred to the Mamba blocks downstream — RWSA is strictly position-local in its outputs.

Sources: [layers.py](models/layers.py#L358-L364), [flexbind.py](models/flexbind.py#L15-L18)

## Mathematical Formulation

For residue index `l` and scale index `s`, with stream ∈ {real, imag}, the computation is:

```
Q_l        = H_l · W_Q                                  # query from the PLM embedding
K_{l,s}    = X_{l,s} · W_K^{stream}                     # X = wavelet coeffs, (L, S, d2)
V_{l,s}    = X_{l,s} · W_V^{stream}
score_{l,s} = ⟨Q_l, K_{l,s}⟩ / √d2
α_{l,s}    = M_l · softmax_s(score_{l,s})               # mask multiplicative, AFTER softmax
c_l^{stream} = Σ_s α_{l,s} · V_{l,s}                    # context vector, (B, L, d2)
```

The docstring pins the contract precisely: *Q is shared by both streams; K/V are stream-specific projections of the wavelet coefficients*, and *attention is a softmax over the scale axis*. The `dim=-1` in `torch.softmax(scores, dim=-1)` operates on the `S` dimension of the `(B, L, S)` score tensor, so the weights of each residue across scales sum to 1 — but the weights of a scale **across residues** are unconstrained. Each residue's scale distribution is a private probability profile, which is exactly what makes the module "residue-wise."

Sources: [layers.py](models/layers.py#L144-L150), [layers.py](models/layers.py#L161-L172), [layers.py](models/layers.py#L174-L179)

## Tensor-Shape Walkthrough

The `_attend` helper executes one stream end-to-end; the table below traces every intermediate with the production dimensions (`d1=1024`, `d2=128`, `S=7` scales `{1, 3, 4, 5, 8, 16, 32}`).

| Step | Operation | Tensor shape | Note |
|---|---|---|---|
| Input | `H` (PLM embedding) | `(B, L, 1024)` | raw, unmodified |
| Input | `H_real` / `H_imag` | `(B, 128, 7, L)` | from shared stage |
| Query | `W_Q(H)` | `(B, L, 128)` | bias-free linear |
| Rearrange | `Ht.permute(0, 3, 2, 1)` | `(B, L, 7, 128)` | scales become a per-residue token axis |
| Keys / Values | `W_K(X)`, `W_V(X)` | `(B, L, 7, 128)` | per-stream projections |
| Scores | `einsum("bld,blsd->bls")` | `(B, L, 7)` | scaled by `1/√d2`, **no** learnable temperature |
| Weights | `softmax(dim=-1)` × mask | `(B, L, 7)` | softmax over `S` |
| Context | `einsum("bls,blsd->bld")` | `(B, L, 128)` | weighted scale mixture |

Sources: [layers.py](models/layers.py#L160-L172), [layers.py](models/layers.py#L174-L179), [configs/default_config.yaml](configs/default_config.yaml#L7-L12), [flexbind.py](models/flexbind.py#L25)

**Complexity profile**: the two einsums and the two value/key projections each scale as `O(B · L · S · d2)`, and `W_Q` as `O(B · L · d1 · d2)`. Critically, there is **no `L × L` score matrix anywhere** — cost grows linearly with sequence length, which matters for proteins routinely exceeding 1000 residues. The attention weight tensor `alpha` is only `(B, L, S)` (e.g., `8 × 1000 × 7` floats), so the module's activation memory footprint is negligible compared to the wavelet stage feeding it.

Sources: [layers.py](models/layers.py#L165-L171)

## RWSA vs. Standard Self-Attention

The module deliberately inverts the usual attention axes. This comparison clarifies what RWSA is *not*, and why the architecture still works:

| Property | Standard self-attention | Residue-Wise Scale Attention |
|---|---|---|
| Attention axis | residue × residue (`L × L`) | scale axis per residue (`S` per position) |
| Complexity in `L` | `O(L² · d)` | `O(L · S · d2)` — linear |
| Context source | other residues | wavelet scales **at the same residue** |
| Cross-residue mixing | built into the layer | absent — delegated to Mamba blocks |
| Query source | residue representations | **raw ProtT5 embedding** (projected `d1 → d2`) |
| Key/value source | other residues | multi-scale complex wavelet coefficients |
| Role in model | primary sequence mixer | scale-selector / channel router |

Sources: [layers.py](models/layers.py#L144-L150), [layers.py](models/layers.py#L162-L171)

This division is architecturally coherent: wavelet scales encode *context width* (scale 1 ≈ 5 residues, scale 32 ≈ 160 residues of Morlet support), so a per-residue choice among scales answers "how wide a neighborhood matters here" — a question solvable from the residue's own embedding, without consulting neighbors. Long-range residue-to-residue reasoning then proceeds sequentially through the selective-scan blocks documented in [Mamba Selective Scan Implementation](11-mamba-selective-scan-implementation).

Sources: [layers.py](models/layers.py#L48-L50), [layers.py](models/layers.py#L345-L349)

## Dual-Stream Parameterization: Shared Query, Split K/V

The parameter inventory reveals a precise symmetry-breaking design. `W_Q` consumes the `d1`-dimensional PLM embedding and is **singular** — the real and imaginary streams are queried by the *same* vector. The four `d2 → d2` projections (`W_K_real`, `W_V_real`, `W_K_imag`, `W_V_imag`) are **stream-exclusive**. Every projection is bias-free.

| Component | Shape | Bias | Scope | Rationale |
|---|---|---|---|---|
| `W_Q` | `(1024, 128)` | no | shared both streams | one "what does this residue need" signal |
| `W_K_real` | `(128, 128)` | no | real stream only | real-part coefficients need their own matching space |
| `W_V_real` | `(128, 128)` | no | real stream only | real-part values |
| `W_K_imag` | `(128, 128)` | no | imag stream only | imaginary-part coefficients |
| `W_V_imag` | `(128, 128)` | no | imag stream only | imaginary-part values |

Sources: [layers.py](models/layers.py#L152-L159), [layers.py](models/layers.py#L176-L178)

> [!TIP]
> The asymmetry is load-bearing: the query derives from the **language-model** embedding (frozen at inference, precomputed), while keys/values derive from the **wavelet** coefficients. A single `W_Q` forces both streams to answer the same question about a residue, while separate `K/V` spaces preserve the physical distinction between real and imaginary CWT components — the imaginary part carries phase information the real part cannot express, and collapsing them before attention would forfeit exactly what the downstream `ComplexAxisAlignment` phase-rotation is designed to exploit.

Note also that RWSA and the final residual fusion (`H_fused = H + W_O(C̄)` in `DualStreamIntegration`) are the **only two sites in a task branch where the raw `d1` embedding re-enters** the computation; everything between them operates in the compressed `d2` space.

Sources: [layers.py](models/layers.py#L358-L361), [layers.py](models/layers.py#L214-L217)

## Padding Semantics: Multiplicative, Not Additive

Masking is the module's most subtle engineering decision, and the source comments document the reasoning explicitly. The `(B, L)` mask is converted via `_mask_like` to a float tensor (all-ones when no mask is supplied) and applied **after** the softmax: `alpha = alpha * m.unsqueeze(-1)`. Padded residues therefore receive an all-zero attention distribution and, by the einsum in the next line, an exactly-zero context vector.

Sources: [layers.py](models/layers.py#L32-L36), [layers.py](models/layers.py#L166-L172)

> [!TIP]
> Why multiplicative rather than the conventional additive `−inf` pre-softmax? The softmax runs over the **scale axis** (`dim=-1` of `(B, L, S)`), while the mask lives on the **residue axis** `(B, L)`. Broadcasting a `−inf` mask into the score tensor would fill an entire padded residue's score row with `−inf` along every scale, and `softmax(−inf, …, −inf)` evaluates to `exp(−inf)/Σexp(−inf) = 0/0 = NaN` — poisoning gradients for the whole batch element. Multiplicative masking after the softmax is dimensionally consistent, NaN-free, and leaves valid positions untouched (their mask entries are 1). One corollary: the masked distribution is deliberately **not renormalized** — a padded residue's weights are exactly zero rather than redistributed, which is semantically correct since padded positions should carry no signal into fusion.

The full lifecycle of this mask — where it is created, how it threads through wavelet zeroing, Mamba state updates, and output zeroing — is catalogued in [Padding-Aware Masking Strategy](12-padding-aware-masking-strategy); this page covers only its application *inside* RWSA.

Sources: [layers.py](models/layers.py#L167-L170), [layers.py](models/layers.py#L92-L104)

## Attention Maps as First-Class Outputs

RWSA returns three values — the two context vectors *and* the attention maps `a_real, a_imag`, each `(B, L, S)`. `TaskBranch.forward` propagates them when `return_attention=True`, and `FlexBind.forward` collects them into a per-task dictionary keyed by task name, so a single forward pass can yield, e.g., `att["rna"] = (alpha_real, alpha_imag)` alongside all four tasks' logits.

Sources: [layers.py](models/layers.py#L174-L179), [layers.py](models/layers.py#L358-L366), [flexbind.py](models/flexbind.py#L53-L62)

This turns RWSA into the model's primary **interpretability surface**: because each `alpha` row is a proper probability distribution over the seven scales (≈ context widths from ~5 to ~160 residues), one can inspect which granularity a task relied on at each position — for instance, whether a predicted RNA-binding residue attended to short local motifs (scale 1–4) or broad structural context (scales 16–32). The per-task parameterization sharpens this further: since the four branches share identical wavelet inputs but own disjoint `W_Q/W_K/W_V` weights, divergent attention patterns between tasks are attributable to the branches themselves, not to input differences. Note that the standard `predict.py` inference path uses `predict_proba` and does not emit attention maps — extracting them requires an explicit `forward(..., return_attention=True)` call.

Sources: [flexbind.py](models/flexbind.py#L53-L66), [layers.py](models/layers.py#L48-L50), [predict.py](scripts/predict.py#L52-L66)

## Module Interaction Summary

```mermaid
sequenceDiagram
    participant FB as FlexBind.forward
    participant MS as shared: MultiScaleComplexRepresentation
    participant TB as TaskBranch (×4)
    participant RWSA as ResidueWiseScaleAttention
    participant CAA as ComplexAxisAlignment
    FB->>MS: emb (B,L,d1), mask
    MS-->>FB: H_real, H_imag (B,d2,S,L)
    FB->>TB: H, H_real, H_imag, mask
    TB->>RWSA: H, H_real, H_imag, mask
    RWSA->>RWSA: Q = W_Q(H); per-stream softmax over S
    RWSA-->>TB: c_real, c_imag (B,L,d2), α_real, α_imag (B,L,S)
    TB->>CAA: c_real, c_imag
    CAA-->>TB: axis1, axis2 → DualStreamIntegration
```

The attention maps `(α_real, α_imag)` exit the training graph as a side-channel; only the context vectors `c_real, c_imag` feed the differentiable path. With defaults (`d1=1024`, `d2=128`, `S=7`), each RWSA instance carries ≈196.6K parameters (`131,072` for `W_Q` + `4 × 16,384` for the stream projections), all bias-free — ×4 task branches ≈786K parameters for scale selection across the model.

Sources: [layers.py](models/layers.py#L152-L159), [layers.py](models/layers.py#L358-L361), [flexbind.py](models/flexbind.py#L53-L62)

## Where to Go Next

RWSA consumes what the wavelet stage produces and feeds what the complex-alignment stage expects, so the natural reading order brackets this page on both sides:

- **Upstream — how `H_real`/`H_imag` are manufactured**: [Complex Morlet Wavelet Transform](8-complex-morlet-wavelet-transform) covers the fixed Morlet kernels, the scale geometry, and the conv1d realization.
- **Downstream — what happens to `c_real`/`c_imag`**: [Complex Axis Alignment & Fusion](10-complex-axis-alignment-and-fusion) details the learnable complex scalar `(a_k + i·b_k)` and the residual fusion `H + W_O(C̄)`.
- **Cross-cutting — mask semantics in full**: [Padding-Aware Masking Strategy](12-padding-aware-masking-strategy) generalizes the multiplicative-masking pattern you saw here to every module.
- **Bigger picture — why four independent branches**: [Task Branch Design](13-task-branch-design) explains the per-task parameterization strategy, and [Architecture Overview](5-architecture-overview) situates the whole pipeline.
