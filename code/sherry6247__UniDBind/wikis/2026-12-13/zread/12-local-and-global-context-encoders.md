

This page documents the two sequence-context encoders that sit between the Mixture-of-Experts layer and the prediction heads in `MultiViewMoEModel`. After per-residue views are fused and routed through experts, the resulting representation `Z` is still *context-free at the mixing level* — each token has been transformed independently. The two encoders reviewed here restore sequence context at two complementary scales: a **multi-scale 1D CNN** (`LocalContextEncoder`) captures short contiguous binding motifs, and a **Pre-LN Transformer stack** (`SequenceContextEncoder`) propagates long-range dependencies across the full protein. Both are applied with residual connections, and their joint output `Z_ctx` is the sole input to both prediction heads.

## Position In The Pipeline

The context encoders occupy stage 3.5 of the forward pass — immediately after MoE mixing and immediately before the residue and protein heads. To read the diagram below: solid boxes are computational modules, `H`/`Z`/`Z_ctx` are the three successive representations of shape `(B, L, d)` where `d = hidden_dim`, and the two `+` nodes mark the residual additions that wrap each encoder.

```mermaid
flowchart LR
    subgraph S1["Stages 1-3 (see prior pages)"]
        VIEWS["ESM-2 / PSSM / PhysChem views"] --> FUSION["GatedFusion"] --> H["H (B,L,d)"] --> MOE["MoELayer"] --> Z["Z (B,L,d)"]
    end
    subgraph S2["Stage 3.5: Context Encoders (this page)"]
        Z --> LC["LocalContextEncoder<br/>multi-scale Conv1d k=3,5,7,11"] --> P1(("+")) --> Z2["Z + Z_local"] --> SC["SequenceContextEncoder<br/>Transformer ×2, Pre-LN"] --> P2(("+")) --> ZCTX["Z_ctx (B,L,d)"]
    end
    subgraph S3["Stage 4 (see next page)"]
        ZCTX --> RES["res_head → (B,L)"]
        ZCTX --> POOL["MaskedAttentionPooling"] --> PROT["prot_head → (B,)"]
    end
```

The exact wiring is four lines in `forward`: the local encoder runs first on the raw MoE output, its result is added residually into `Z`, then the Transformer runs on that refined tensor, and its output is again added residually into `Z_ctx`. Because the Transformer consumes `Z + Z_local` (not the original `Z`), the two encoders compose **sequentially, not in parallel** — local motifs are consolidated before global attention aggregates them [model.py](mv_dbrpred/model.py#L588-L592).

Sources: [model.py](mv_dbrpred/model.py#L588-L592), [model.py](mv_dbrpred/model.py#L595-L597)

## The Local Context Encoder: Multi-Scale Convolutional Feature Extraction

`LocalContextEncoder` is a multi-branch 1D CNN designed to detect binding-site patterns of varying span. DNA-binding residues tend to cluster in short contiguous tracts whose length varies by mechanism — the four parallel branches let the model learn motif detectors at each scale simultaneously rather than committing to a single receptive field [model.py](mv_dbrpred/model.py#L252-L254).

Each branch is a triplet of `Conv1d → BatchNorm1d → GELU`. All four branches map `hidden_dim → hidden_dim // 4` channels, so their concatenated outputs restore the original width exactly. Every convolution uses `padding = k // 2` ("same" padding), which preserves sequence length `L` — this is what makes the channel-wise concatenation and the subsequent residual add shape-compatible. A final `Linear(hidden_dim → hidden_dim)` followed by dropout projects the concatenated multi-scale features back into the shared hidden space [model.py](mv_dbrpred/model.py#L256-L268).

| Branch | Kernel `k` | Receptive field | Output channels | Padding |
|---|---|---|---|---|
| 1 | 3 | ±1 residue | `d // 4` | `k // 2 = 1` |
| 2 | 5 | ±2 residues | `d // 4` | `k // 2 = 2` |
| 3 | 7 | ±3 residues | `d // 4` | `k // 2 = 3` |
| 4 | 11 | ±5 residues | `d // 4` | `k // 2 = 5` |
| **Concat** | — | — | `d` (4 × `d//4`) | length-preserving |
| **Projection** | — | — | `d` | `Linear + Dropout(0.1)` |

The forward pass is mask-aware at the input boundary: `Z` is transposed to `(B, d, L)`, and padded positions are zeroed via `x * mask.unsqueeze(1).float()` before the convolutions run. After the branches concatenate, the tensor is transposed back to `(B, L, d)` and projected [model.py](mv_dbrpred/model.py#L270-L280).

> [!TIP]
> The mask zeroes the conv *input* at padded positions, but two artifacts remain downstream: (1) `BatchNorm1d` computes running statistics over the full padded length across the batch, and (2) conv outputs at padded positions are not re-masked after convolution. Both are harmless in practice because every subsequent consumer of the representation (loss functions, attention key-padding mask, pooling) applies the mask independently — but this is why the encoder's own `mask` argument is only applied once, at the input.

Sources: [model.py](mv_dbrpred/model.py#L252-L280), [model.py](mv_dbrpred/model.py#L463)

## The Global Context Encoder: Pre-LN Transformer Stack

`SequenceContextEncoder` wraps a standard `nn.TransformerEncoder` and provides the long-range counterpart to the CNN: every residue can attend to every other valid residue in the sequence, capturing dependencies the local receptive fields cannot reach — for example, a binding pocket shaped by residues dozens of positions apart [model.py](mv_dbrpred/model.py#L165-L166).

The layer configuration makes three deliberate stability-oriented choices. **First, Pre-LN normalization** (`norm_first=True`) places LayerNorm inside the residual stream rather than after it, which is the empirically stable configuration for training Transformers without warmup. **Second, GELU activation** matches the rest of the network (`ViewProjector`, `Expert`, and the local encoder's conv branches all use GELU). **Third, `batch_first=True`** matches the `(B, L, d)` tensor convention used throughout the pipeline, avoiding transposes inside the forward pass. The stack is finalized by an explicit `nn.LayerNorm(hidden_dim)` applied after the encoder blocks [model.py](mv_dbrpred/model.py#L176-L188).

| Parameter | Value | Where set |
|---|---|---|
| `d_model` | `hidden_dim` (256 in practice) | forwarded from `MultiViewMoEModel` |
| `nhead` | 8 (default `num_heads_ctx`) | [model.py](mv_dbrpred/model.py#L434-L435) |
| `num_layers` | 2 (default `num_layers_ctx`) | [model.py](mv_dbrpred/model.py#L434-L435) |
| `dim_feedforward` | `hidden_dim * 4` = 1024 | [model.py](mv_dbrpred/model.py#L456-L462) |
| Activation | `gelu` | [model.py](mv_dbrpred/model.py#L181) |
| Normalization | Pre-LN (`norm_first=True`) + final LayerNorm | [model.py](mv_dbrpred/model.py#L183-L188) |

Mask handling follows PyTorch's inverted convention: the pipeline's `mask` is `True` for valid positions, but `src_key_padding_mask` expects `True` for *ignored* positions, so the encoder computes `key_padding_mask = ~mask`. Padded tokens are therefore excluded as attention keys, and the final LayerNorm output is returned unmodified [model.py](mv_dbrpred/model.py#L198-L201).

> [!TIP]
> The Transformer is built **without positional encodings** — the forward pass feeds tokens straight into the encoder with no additive positional signal. Self-attention is permutation-equivariant by default, so "global context" here is purely content-addressed: residues attend to each other based on feature similarity, not sequence distance. All positional specificity is inherited from upstream inputs — ESM-2 embeddings and PSSM profiles already encode positional structure learned during pretraining — and from the local CNN's fixed-window convolutions.

Sources: [model.py](mv_dbrpred/model.py#L165-L201)

## Residual Composition: Local-First, Global-Second

The two encoders are not stacked bare — each one's output is **added back to its input** before the next stage. Tracing the tensor identities: the CNN sees the raw expert output `Z` and produces `Z ← Z + CNN(Z)`; the Transformer then sees that refined tensor and produces `Z_ctx = Z + Transformer(Z)` where `Z` inside this expression is already the locally-refined version [model.py](mv_dbrpred/model.py#L588-L592).

```mermaid
flowchart TD
    Z["Z — MoE output<br/>(B, L, d)"] --> MASK1["zero padding channels<br/>x · mask"]
    MASK1 --> BR["4 parallel Conv1d branches<br/>k ∈ {3,5,7,11}, each → d/4"]
    BR --> CAT["channel concat → d"] --> PROJ["Linear d→d + Dropout"]
    PROJ --> ADD1(("⊕ residual"))
    Z -.-> ADD1
    ADD1 --> ZL["Z_local-refined<br/>(B, L, d)"]
    ZL --> KPM["key_padding_mask = ~mask"]
    KPM --> TF["TransformerEncoderLayer ×2<br/>Pre-LN · 8 heads · GELU · ff=4d"]
    TF --> LN["final LayerNorm(d)"]
    LN --> ADD2(("⊕ residual"))
    ZL -.-> ADD2
    ADD2 --> ZCTX["Z_ctx — context-rich representation<br/>(B, L, d)"]
```

This design has two consequences worth internalizing. **Gradient safety**: the residual additions create identity paths around both encoders, so if either submodule's parameters are poorly initialized early in training, information from the MoE layer still reaches the heads unimpeded. **Effective context growth**: the composition is monotone in scope — first a maximum 11-residue local window, then two attention layers over the full (masked) sequence — so the final `Z_ctx` at position *i* blends a short-range motif summary with content-selected evidence from anywhere in the protein.

Sources: [model.py](mv_dbrpred/model.py#L588-L592)

## Encoder Comparison At A Glance

The two modules are complementary by construction — one optimizes for spatial locality with cheap, length-linear computation; the other for content-based long-range mixing with quadratic attention cost. At the production configuration (`hidden_dim = 256`), the local encoder holds roughly **0.49M trainable parameters** and the Transformer stack roughly **1.58M** (2 layers × ~0.79M + final LayerNorm), so global context costs about 3× the parameters and asymptotically `O(L²)` versus `O(L)` compute.

| Dimension | `LocalContextEncoder` | `SequenceContextEncoder` |
|---|---|---|
| Mechanism | Multi-branch Conv1d + BN + GELU | `nn.TransformerEncoder`, Pre-LN |
| Context scope | Fixed windows, 3–11 residues | Full sequence, content-addressed |
| Compute complexity | `O(L · d² · Σk / 4)` per sample | `O(h·L²·d/h + L·d·4d)` per layer |
| Mask application | Input zeroing only (`x * mask`) | `key_padding_mask = ~mask` (keys ignored) |
| Normalization | BatchNorm1d per branch | Pre-LN inside layers + final LayerNorm |
| Positional signal | Implicit via fixed kernels | None — inherited from upstream features |
| Residual wrap | Yes (`Z = Z + Z_local`) | Yes (`Z_ctx = Z + Z_ctx`) |
| Approx. params @ d=256 | ~0.49M | ~1.58M |

Sources: [model.py](mv_dbrpred/model.py#L252-L280), [model.py](mv_dbrpred/model.py#L165-L201), [model.py](mv_dbrpred/model.py#L588-L592)

## Configuration Surface

The context encoders are the least-exposed part of the model's configuration surface. The CNN's kernel sizes are hardcoded at the instantiation site as `(3, 5, 7, 11)` [model.py](mv_dbrpred/model.py#L463), and although the model constructor accepts `num_layers_ctx` and `num_heads_ctx` with defaults of 2 and 8 [model.py](mv_dbrpred/model.py#L434-L435), the training CLI never exposes them — `train.py` instantiates `MultiViewMoEModel` without these arguments [train.py](mv_dbrpred/train.py#L147-L160), so the defaults always apply. The Transformer's feed-forward width is likewise pinned to `hidden_dim * 4` at the construction site [model.py](mv_dbrpred/model.py#L460).

| Setting | Default | Configurable via CLI? | Effect |
|---|---|---|---|
| `kernel_sizes` | `(3, 5, 7, 11)` | No — hardcoded | Widest local receptive field = 11 residues |
| `num_layers_ctx` | 2 | No — default only | Attention depth (2-hop token mixing) |
| `num_heads_ctx` | 8 | No — default only | Attention head count per layer |
| `ff_dim` | `hidden_dim * 4` | No — derived | Transformer FFN width |
| `hidden_dim` | 256 | Yes (`--hidden_dim`, run script) | Shared width `d` for both encoders |
| `dropout` | 0.1 | Yes (`--dropout`) | CNN projection + Transformer layers |

To change encoder depth or head count you would edit the `MultiViewMoEModel(...)` call in `train.py` or the constructor defaults — a fact worth knowing before attempting ablation studies on context modeling capacity.

Sources: [model.py](mv_dbrpred/model.py#L434-L435), [model.py](mv_dbrpred/model.py#L456-L463), [train.py](mv_dbrpred/train.py#L147-L160), [run_train.sh](scripts/run_train.sh#L14)

## How The Encoders Shape Training And Inference

Because both heads consume `Z_ctx` exclusively, every gradient signal in the training objective — residue-level focal/dice/OHEM losses, protein-level BCE, hierarchical consistency between `prot_prob` and the max residue probability, and the logit distillation from the privileged branches — flows through both encoders. The hierarchical consistency loss is a particularly direct pressure on the global encoder: it compares `max(res_probs)` over the sequence against the pooled protein probability, so the Transformer must produce representations whose masked-attention pooling agrees with its strongest residue activation [model.py](mv_dbrpred/model.py#L629-L633). At inference the encoders are deterministic and mask-driven, so variable-length proteins are handled without padding-sensitive behavior beyond what the loss masks and `key_padding_mask` already exclude [model.py](mv_dbrpred/model.py#L198-L201).

Sources: [model.py](mv_dbrpred/model.py#L629-L633), [model.py](mv_dbrpred/model.py#L198-L201)

## Suggested Next Reading

The context encoders are best understood as the bridge between the fusion/routing stages upstream and the prediction stages downstream:

- **Upstream representation production**: [Gated Multi-View Fusion](10-gated-multi-view-fusion) explains how the three per-residue views become `H`, and [Mixture-of-Experts Routing](11-mixture-of-experts-routing) covers how `H` becomes `Z` — the exact tensor the local encoder consumes.
- **Downstream consumption**: [Dual Prediction Heads](13-dual-prediction-heads) details how `Z_ctx` is converted into residue logits and pooled protein logits, including the `MaskedAttentionPooling` step visible in the pipeline diagram.
- **Where the encoders sit overall**: [Architecture Overview](5-architecture-overview) gives the full-system map, and [Configuration And Scripts Reference](21-configuration-and-scripts-reference) consolidates every CLI flag relevant to the training script that instantiates these encoders.