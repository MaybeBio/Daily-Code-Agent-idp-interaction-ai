

Residue-Wise Scale Attention (RWSA) is the first, and task-specific, stage of every FlexBind task branch. It takes the task-agnostic multi-scale complex wavelet tensor produced by the shared representation stage and converts it into a per-residue weighted summary of wavelet scales — separately for the real and imaginary streams. This page explains exactly what RWSA computes, why its attention axis is the scale axis rather than the residue axis, how padding is handled without NaNs, and what the module exposes as outputs. Upstream scale semantics are covered in [Shared Multi-Scale Representation](8-shared-multi-scale-representation); the consumers of RWSA's output are detailed in [Complex Axis Alignment and Dual-Stream Fusion](10-complex-axis-alignment-and-dual-stream-fusion).

## Where RWSA Sits in the Task Branch

FlexBind instantiates four `TaskBranch` modules — one each for `disorder`, `protein`, `rna`, `dna` — in an `nn.ModuleDict`, and each branch is **independently parameterised**: no weights are shared between tasks inside the branch (Sources: [flexbind.py](models/flexbind.py#L44-L51), [flexbind.py](models/flexbind.py#L8)). Every branch follows the same fixed pipeline documented in the model docstring: RWSA → Complex Axis Alignment (CAA) → dual-stream integration → M Mamba blocks → MLP head (Sources: [flexbind.py](models/flexbind.py#L14-L18)). Within `TaskBranch`, the RWSA module is constructed first (`self.rwsa = ResidueWiseScaleAttention(d1, d2)`) and is the first operation applied in `forward` (Sources: [layers.py](models/layers.py#L342), [layers.py](models/layers.py#L358-L359)).

Concretely, RWSA receives three inputs per forward pass: the frozen ProtT5 residue embeddings `H` of shape `(B, L, d1)` (query source), and the two wavelet tensors `H_real` / `H_imag`, each of shape `(B, d2, S, L)`, produced by the shared `MultiScaleComplexRepresentation` stage (Sources: [layers.py](models/layers.py#L124-L138)). With the default configuration `d1 = d_plm = 1024`, `d2 = 128`, and `S = 7` scales (Sources: [default_config.yaml](configs/default_config.yaml#L8-L10)).

Before reading the diagram: the shared stage collapses each residue's 1024-d embedding into complex wavelet coefficients at 7 scales; the branch stage then must decide, **for each residue and each task**, how much to trust each scale. RWSA is the only component in the branch that performs this scale-vs-residue arbitration.

```mermaid
flowchart TB
    H["H — frozen ProtT5 embeddings<br/>(B, L, 1024)"]
    subgraph shared["Shared stage — task-agnostic"]
        CWT["MultiScaleComplexRepresentation<br/>Morlet CWT → 1×1 conv"]
    end
    HR["H_real (B, 128, S=7, L)"]
    HI["H_imag (B, 128, S=7, L)"]
    subgraph branch["TaskBranch × 4 — independently parameterised"]
        RWSA["ResidueWiseScaleAttention<br/>softmax over scale axis, per residue"]
        CAA["ComplexAxisAlignment"]
        DSI["DualStreamIntegration"]
        MMB["MambaBlock × 3"]
        HEAD["MLP → logits (B, L)"]
    end
    H --> CWT
    CWT --> HR & HI
    H -->|"query"| RWSA
    HR & HI -->|"keys / values"| RWSA
    RWSA -->|"(c_real, c_imag)"| CAA
    CAA --> DSI
    H -->|"residual"| DSI
    DSI --> MMB --> HEAD
    style RWSA fill:#f9f,stroke:#333
```

Sources: [layers.py](models/layers.py#L4-L15), [layers.py](models/layers.py#L335-L367), [flexbind.py](models/flexbind.py#L46-L51)

## Attention Semantics: The Scale Axis Is the Softmax Axis

RWSA is a cross-attention in which **each residue is a query and the 7 wavelet scales are the keys/values**. The computation per stream `s ∈ {real, imag}` is:

```
Q_l        = H_l W_Q                        # (B, L, d2) — shared by both streams
K^s        = permute(H^s) W_K^s             # (B, L, S, d2)
V^s        = permute(H^s) W_V^s             # (B, L, S, d2)
score_{l,k} = Q_l · K^s_{l,k} / √d2         # einsum "bld,blsd->bls" → (B, L, S)
α^s_{l,k}   = softmax_k(score_{l,k}) ⊙ m_l  # softmax over the SCALE axis
c^s_l       = Σ_k α^s_{l,k} V^s_{l,k}       # (B, L, d2) — context vector
```

The critical implementation detail is in `_attend`: scores are computed with `torch.einsum("bld,blsd->bls", Q, K) / math.sqrt(self.d2)` and normalised with `torch.softmax(scores, dim=-1)` — `dim=-1` is the **scale** dimension, so the weights of one residue across all 7 scales sum to 1 (Sources: [layers.py](models/layers.py#L161-L167)). The context is then assembled as `torch.einsum("bls,blsd->bld", alpha, V)`, yielding one `d2`-dim context vector per residue per stream (Sources: [layers.py](models/layers.py#L171-L172)).

This contrasts sharply with standard Transformer self-attention, and the distinction matters for understanding both the cost profile and the interpretability of the module:

| Property | RWSA | Standard residue self-attention |
|---|---|---|
| Attention axis | Scale axis (S = 7) per residue | Sequence axis (L) across residues |
| Query source | Frozen PLM embedding `H_l` | The layer's own input tokens |
| Normalisation | `softmax` over scales (`dim=-1`) | `softmax` over sequence positions |
| Score tensor | `(B, L, S)` — 7 scores per residue | `(B, L, L)` — L scores per residue |
| Cost | O(B·L·S·d2) | O(B·L²·d) |
| Masking mechanism | Multiplicative on α (see below) | Additive −inf on key positions |
| Output | Stream context pair `(c_real, c_imag)` + attention maps | Contextualised token sequence |

Sources: [layers.py](models/layers.py#L144-L179)

The practical consequence: RWSA answers the question *"for this residue at this task, which temporal granularity of the wavelet decomposition is informative?"* — because scale `s` in the Morlet CWT covers a support of roughly `K·s` residues (kernel `K = 5`, so the default scales span windows of about 5 to 160 residues; Sources: [layers.py](models/layers.py#L44-L53)). A high `α_{l,k}` means residue `l` relies on the `k`-th local-context window width, not on any neighbouring residue's embedding.

## Projections and Parameter Budget

RWSA owns exactly five linear projections, all with `bias=False` (Sources: [layers.py](models/layers.py#L152-L159)):

| Projection | Mapping | Bias | Stream | Role |
|---|---|---|---|---|
| `W_Q` | 1024 → 128 | ✗ | shared | projects PLM embedding into query space |
| `W_K_real` | 128 → 128 | ✗ | real | projects real-stream coefficients into keys |
| `W_V_real` | 128 → 128 | ✗ | real | projects real-stream coefficients into values |
| `W_K_imag` | 128 → 128 | ✗ | imaginary | projects imaginary coefficients into keys |
| `W_V_imag` | 128 → 128 | ✗ | imaginary | projects imaginary coefficients into values |

The derived parameter budget per branch is `W_Q` (1024 × 128 = 131,072) plus four square projections (4 × 128 × 128 = 65,536), totalling **196,608 parameters per task branch and 786,432 across all four branches** — a small fraction of the model, since the heavy lifting happens in the shared CWT stage and the Mamba blocks operating at `d1 = 1024`. Note also that the query projection consumes `d1`-dim PLM features while the key/value projections consume `d2`-dim wavelet features: the query lives in the PLM embedding space, and `W_Q` is what transports it into the wavelet space where scores are formed (Sources: [layers.py](models/layers.py#L152-L159), [layers.py](models/layers.py#L174-L176)).

## Design Rationale: One Shared Query, Stream-Specific Keys and Values

The docstring states the contract precisely: *"Q_l = H_l W_Q (shared by both streams); K/V are stream-specific projections of the wavelet coefficients"* (Sources: [layers.py](models/layers.py#L145-L150)). Because the score is a dot product of a shared query with stream-specific keys, the real and imaginary streams produce **different attention distributions** `α_real` and `α_imag` for the same residue. The query encodes a single stream-agnostic notion of "what does this residue need", while each stream is free to answer "at which scale" independently.

```mermaid
flowchart TB
    H["H (B, L, 1024)"] -->|"W_Q — shared"| Q["Q (B, L, 128)"]
    subgraph SR["Real stream"]
        HR["H_real (B, 128, S, L)"] -->|"permute (B, L, S, 128)<br/>W_K_real / W_V_real"| KVR["K_R, V_R"]
        Q -->|"scores_R = Q·K_R / √128"| AR["α_R (B, L, S)"]
        KVR --> AR
        AR -->|"Σ α_R · V_R"| CR["c_real (B, L, 128)"]
    end
    subgraph SI["Imaginary stream"]
        HI["H_imag (B, 128, S, L)"] -->|"permute (B, L, S, 128)<br/>W_K_imag / W_V_imag"| KVI["K_I, V_I"]
        Q -->|"scores_I = Q·K_I / √128"| AI["α_I (B, L, S)"]
        KVI --> AI
        AI -->|"Σ α_I · V_I"| CI["c_imag (B, L, 128)"]
    end
    CR & CI --> OUT["c = c_real + i·c_imag<br/>handed to CAA → integration"]
    AR & AI -.->|"attention maps"| OUT
```

Sources: [layers.py](models/layers.py#L145-L150), [layers.py](models/layers.py#L161-L179)

This pairing is what makes the RWSA output interpretable as a **complex vector** `c = c^R + i·c^I`: two `d2`-dim contexts, one derived from real coefficients, one from imaginary coefficients, both queried by the same residue. The downstream `ComplexAxisAlignment` then treats that pair as a complex number per channel and applies a learnable complex scalar (Sources: [layers.py](models/layers.py#L185-L200) — covered fully in [Complex Axis Alignment and Dual-Stream Fusion](10-complex-axis-alignment-and-dual-stream-fusion)).

> [!TIP]
> Because `K_R ≠ K_I`, the two softmax distributions differ per residue: the same residue can weight the long-range scale (s = 32) most heavily in the real stream while concentrating on the local scale (s = 1) in the imaginary stream. When you visualise `α_real` and `α_imag` side by side, divergent peaks are a signal of genuine real/imaginary asymmetry — not a plotting bug.

## Padding Handling: Multiplicative Masking, Not −inf

RWSA's masking strategy is deliberately non-standard, and the code comment documents why. After the softmax, the attention is multiplied by the residue mask: `alpha = alpha * m.unsqueeze(-1)`, where `m` is a `(B, L)` float mask built by `_mask_like` (all-ones when no mask is passed) (Sources: [layers.py](models/layers.py#L167-L170), [models/layers.py](models/layers.py#L32-L36)). The stated rationale: the softmax runs over the scale axis, so padded residues cannot be suppressed with additive −inf scores on that axis — a fully padded residue would have every scale set to −inf, producing a `0/0` NaN in `softmax` (Sources: [layers.py](models/layers.py#L167-L169)).

The multiplicative approach instead lets the padded row softmax to a well-defined uniform distribution (its scores are finite), then zeroes the entire row. The net effect is exact: **padded residues receive zero attention weight on every scale, and therefore a zero context vector `c_real` and `c_imag`** (Sources: [layers.py](models/layers.py#L145-L150)). This zero-context invariant is what downstream modules rely on — the dual-stream integration multiplies its fused output by the same mask, and the branch's Mamba blocks zero inputs, step sizes, and outputs at padded positions, so padding contamination never propagates past RWSA (Sources: [layers.py](models/layers.py#L214-L217)). The full masking contract across all modules is consolidated in [Padding and Masking Strategy](14-padding-and-masking-strategy).

> [!TIP]
> Since `mask` may arrive as a `bool` tensor (as constructed in `scripts/predict.py`), the `.to(dtype=x.dtype)` cast inside `_mask_like` is what makes the multiplication valid — do not bypass `_mask_like` when calling `ResidueWiseScaleAttention.forward` directly, or a dtype mismatch will surface inside `alpha * m.unsqueeze(-1)` (Sources: [predict.py](scripts/predict.py#L61-L66)).

## Attention Maps as an Output Contract

Unlike most attention implementations that discard weights, RWSA returns them as part of its forward signature: `return c_real, c_imag, (a_real, a_imag)` — each map shaped `(B, L, S)` (Sources: [layers.py](models/layers.py#L174-L179)). The plumbing extends through the whole stack: `TaskBranch.forward` accepts `return_attention` and returns `(logits, att)`, and `FlexBind.forward` aggregates per-task maps into an `att` dict keyed by task name when `return_attention=True`, returning `(out, att)` instead of `out` alone (Sources: [layers.py](models/layers.py#L358-L366), [flexbind.py](models/flexbind.py#L53-L62)). Because the four branches are independent, each task carries its own scale-attention profile for the same protein — `att["rna"]` and `att["dna"]` can differ at identical residues.

```mermaid
flowchart LR
    FB["FlexBind.forward<br/>(return_attention=True)"] -->|"shared(emb, mask)"| SH["MultiScaleComplexRepresentation"]
    FB -->|"branches[t](emb, H_real, H_imag, mask, …)"| TB["TaskBranch[t] × 4"]
    TB -->|"self.rwsa(H, H_real, H_imag, mask)"| RWSA["ResidueWiseScaleAttention"]
    RWSA -->|"(c_real, c_imag, (a_real, a_imag))"| TB
    RWSA -.->|"a_real, a_imag : (B, L, S)"| ATT["att dict<br/>keyed by task"]
    TB -->|"logits"| OUTD["out dict keyed by task"]
    FB -->|"(out, att)"| CALLER
    CALLER["Caller — interpretability / analysis"]
```

Sources: [flexbind.py](models/flexbind.py#L53-L62), [layers.py](models/layers.py#L358-L366), [layers.py](models/layers.py#L174-L179)

Each entry `a^s[b, l, k]` reads as: *"for protein b, residue l, task t, the stream s relies on wavelet scale k with weight α"*. Combined with the scale-to-window mapping (~5·k residues per scale), the maps localise which context granularity each task's prediction draws on, residue by residue — effectively a built-in interpretability probe at no inference-time cost, since the maps are produced anyway and only suppressed by default (Sources: [layers.py](models/layers.py#L145-L150)).

## Configuration Surface

RWSA has no dedicated hyperparameters of its own; every knob that affects it is inherited from the shared model config (Sources: [default_config.yaml](configs/default_config.yaml#L7-L12)):

| Config key | Default | Effect on RWSA |
|---|---|---|
| `d_plm` | 1024 | Width of the query source `H`; sets `W_Q` input dim |
| `d2` | 128 | Q/K/V width, context width, score scaling `√d2` |
| `scales` | `[1, 3, 4, 5, 8, 16, 32]` | Sets `S` — the softmax normalisation width (produced upstream by the CWT) |
| `kernel_size` | 5 | Indirectly: sets the residue support per scale (~K·s), i.e. what a unit of attention weight means |
| runtime `mask` | `(B, L)` | Multiplicative zeroing of padded α rows |

Sources: [layers.py](models/layers.py#L152-L159), [layers.py](models/layers.py#L124-L138), [layers.py](models/layers.py#L44-L53)

## Where to Go Next

The natural continuation is [Complex Axis Alignment and Dual-Stream Fusion](10-complex-axis-alignment-and-dual-stream-fusion), which explains how the `(c_real, c_imag)` pair RWSA emits is rotated and fused back into the PLM stream. For the tensor shapes entering RWSA and the per-scale window semantics, revisit [Shared Multi-Scale Representation](8-shared-multi-scale-representation); for how the mask reaches RWSA and every other module, see [Padding and Masking Strategy](14-padding-and-masking-strategy); for the per-task branching topology that gives each task its own RWSA, see [Architecture Overview](6-architecture-overview).