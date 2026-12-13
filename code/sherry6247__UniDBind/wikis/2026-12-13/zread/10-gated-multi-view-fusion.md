
This page explains the central fusion mechanism of UniDBind's `MultiViewMoEModel`: how three heterogeneous per-residue feature streams — ESM-2 language-model embeddings, PSSM evolutionary profiles, and physicochemical descriptors — are projected into a shared hidden space and merged into a single fused representation `H` by a content-based, per-residue softmax gate. The gate is the first computational stage after raw feature ingestion and the single point where all inference-available evidence about a residue is consolidated; everything downstream (expert routing, context encoding, both prediction heads) consumes its output.

Sources: [model.py](/mv_dbrpred/model.py#L50-L69), [model.py](/mv_dbrpred/model.py#L577-L584)

## The Fusion Problem: Three Views, Three Scales
The three views entering the gate are radically incommensurable. ESM-2 embeddings are dense 2560-dimensional contextual vectors from a pretrained protein language model; PSSM profiles are 20-dimensional log-odds-style evolutionary statistics; physicochemical descriptors are 10-dimensional hand-engineered per-amino-acid properties ([data.py](/mv_dbrpred/data.py#L1-L6)). Naively concatenating or summing such vectors would let the high-dimensional, high-magnitude ESM-2 stream dominate the signal. UniDBind solves this with a two-stage design: each view is first mapped onto a *common* hidden space of identical dimensionality and normalized scale, and only then is the merge performed — as an adaptive convex combination rather than a fixed arithmetic one.

Sources: [model.py](/mv_dbrpred/model.py#L35-L48), [model.py](/mv_dbrpred/model.py#L420-L436)

## Stage 1 — ViewProjector: Normalizing the Input Contract
Each view owns a private `ViewProjector` instance that performs the dimensional and statistical alignment. The module is a two-layer MLP with normalization in the middle: `Linear(in_dim → hidden_dim)` → `LayerNorm` → `GELU` → `Dropout` → `Linear(hidden_dim → hidden_dim)`. The LayerNorm placement is deliberate: it rescales each view *before* the second linear transform, so no view can enter the fusion stage with a systematically larger activation norm than another.

| View | Raw input dim | Projector path | Output shape |
|------|--------------|----------------|--------------|
| ESM-2 embedding | 2560 | Linear → LN → GELU → Dropout → Linear | `(B, L, 512)` |
| PSSM profile | 20 | Linear → LN → GELU → Dropout → Linear | `(B, L, 512)` |
| Physicochemical | 10 | Linear → LN → GELU → Dropout → Linear | `(B, L, 512)` |

The raw dimensions come from the model constructor defaults (`esm_dim=2560`, `pssm_dim=20`, `phys_dim=10`, `hidden_dim=512`), and the three projectors plus the fusion module are wired together during `MultiViewMoEModel.__init__` ([model.py](/mv_dbrpred/model.py#L444-L450)). Note that the *content* of each view is produced upstream by separate pipelines; for details on how these tensors are generated and loaded, see [ESM-2 Embedding Extraction](6-esm-2-embedding-extraction), [PSSM And Evolutionary Features](7-pssm-and-evolutionary-features), [Physicochemical Descriptor Encoding](8-physicochemical-descriptor-encoding), and [Dataset Loader Internals](20-dataset-loader-internals).

Sources: [model.py](/mv_dbrpred/model.py#L35-L48), [model.py](/mv_dbrpred/model.py#L420-L436), [model.py](/mv_dbrpred/model.py#L444-L450)

## Stage 2 — GatedFusion: Content-Based Soft Weighting
The `GatedFusion` module itself is remarkably compact — a single `Linear(hidden_dim*3 → 3)` followed by a `Softmax` — yet its semantics are precise. The forward pass computes, for every residue position independently:

1. **Concatenate** the three projected views along the feature axis: `(B, L, 3d)` where `d = 512`.
2. **Score and normalize**: a linear layer maps the 1536-d concatenation to 3 scalars, and softmax converts them to gate weights `g = (g_esm, g_pssm, g_phys)` of shape `(B, L, 3)`, summing to 1.
3. **Stack** the views along a new trailing axis: `(B, L, d, 3)`.
4. **Weighted sum**: multiply by the gate (broadcast across the feature axis) and reduce — yielding the fused representation `H` of shape `(B, L, d)`.

Sources: [model.py](/mv_dbrpred/model.py#L50-L69)

Mathematically, per residue `i`:

```
g_i = softmax(W_g · [h_esm_i ; h_pssm_i ; h_phys_i] + b_g)   ∈ ℝ³, Σg = 1
H_i = g_esm,i · h_esm_i + g_pssm,i · h_pssm_i + g_phys,i · h_phys_i
```

Because the gate weights are produced by a softmax, `H_i` always lies in the **convex hull** of the three projected view embeddings. This has two consequences worth internalizing: the fused output can never exceed the activation scale established by the LayerNorm-backed projectors, and the gate can only *reweight* evidence — it cannot synthesize features outside the span of its inputs. Gate weights are strictly per-residue: two adjacent residues in the same protein can weight evolutionary evidence very differently depending on their content.

Sources: [model.py](/mv_dbrpred/model.py#L54-L68)

## Data Flow Through the Fusion Pipeline
The following diagram traces the exact tensor transformations implemented in `GatedFusion.forward`, annotated with shapes for a batch of `B` proteins with maximum length `L` and hidden dimension `d = 512`:

```mermaid
flowchart TB
    subgraph RAW["Raw views (per residue)"]
        E["esm2<br/>(B, L, 2560)"]
        P["pssm<br/>(B, L, 20)"]
        PH["phys<br/>(B, L, 10)"]
    end
    subgraph PROJ["Stage 1 — ViewProjector ×3"]
        PE["proj_esm: Linear→LN→GELU→Drop→Linear"]
        PP["proj_pssm: same architecture"]
        PPP["proj_phys: same architecture"]
    end
    subgraph HE["Projected views"]
        HE1["h_esm (B, L, 512)"]
        HE2["h_pssm (B, L, 512)"]
        HE3["h_phys (B, L, 512)"]
    end
    CAT["concat along features → (B, L, 1536)"]
    GATE["gate: Linear(1536→3) + Softmax → g (B, L, 3)"]
    STACK["stack views on axis −1 → (B, L, 512, 3)"]
    FUSE["weighted sum over views → H (B, L, 512)"]

    E --> PE --> HE1 --> CAT
    P --> PP --> HE2 --> CAT
    PH --> PPP --> HE3 --> CAT
    CAT --> GATE
    HE1 --> STACK
    HE2 --> STACK
    HE3 --> STACK
    GATE --> FUSE
    STACK --> FUSE
```

In the model's `forward`, this pipeline occupies steps 1–2 of six: the raw tensors arrive from the collated `Batch` dataclass (`esm2`, `pssm`, `phys` fields), pass through the projectors, and the fused `H` is produced with a single call — `H = self.fusion(h_esm, h_pssm, h_phys)` ([model.py](/mv_dbrpred/model.py#L577-L584)).

Sources: [model.py](/mv_dbrpred/model.py#L50-L69), [model.py](/mv_dbrpred/model.py#L577-L584), [model.py](/mv_dbrpred/model.py#L18-L30)

## Position in the Overall Architecture
`GatedFusion` is the *convergence point* of the multi-view front end and the *departure point* for everything mechanism-aware. Its output `H` feeds the MoE layer (`Z, alpha = self.moe(H)`), then the local CNN context encoder and Transformer context encoder, and finally both prediction heads ([model.py](/mv_dbrpred/model.py#L586-L597)). Critically, the H produced here is also the *student* representation in the privileged-information distillation scheme: during training, hidden-state MSE aligns `H` with representations from the structure branch (`_masked_mse(H, H_struct, struct_mask)`) and the disorder branch (`_masked_mse(H, H_dis, dis_mask)`).

```mermaid
flowchart LR
    subgraph VIEWS["Multi-view front end (this page)"]
        VP["ViewProjector ×3"]
        GF["GatedFusion"]
        VP --> GF
    end
    H(("H<br/>(B,L,512)"))
    subgraph CORE["Model core (next pages)"]
        MOE["MoELayer<br/>→ Z, alpha"]
        ENC["Local CNN + Transformer<br/>context encoders"]
        HEADS["Residue head +<br/>MaskedAttentionPooling + protein head"]
        MOE --> ENC --> HEADS
    end
    subgraph PRIV["Privileged branches (training only)"]
        SB["struct_branch<br/>(SS+SASA)"]
        DB["dis_branch<br/>(disorder)"]
    end
    GF --> H --> MOE
    SB -. "MSE/KL/contrastive<br/>distill onto H" .-> H
    DB -. "MSE/KL/contrastive<br/>distill onto H" .-> H
```

> [!TIP]
> The gate deliberately sees **only inference-available views**. Secondary structure, SASA, and disorder annotations never enter `GatedFusion` — they are routed into separate `PrivilegedBranch` modules that shape `H` exclusively through distillation losses active during `self.training`. This is why a single deployed model can process both structure-annotated and disorder-annotated proteins without an input-availability branch at inference time.

Sources: [model.py](/mv_dbrpred/model.py#L586-L597), [model.py](/mv_dbrpred/model.py#L645-L691), [model.py](/mv_dbrpred/model.py#L480-L485)

## Gated Fusion vs. Mixture-of-Experts Routing
It is easy to conflate the fusion gate with the MoE router that immediately follows it, since both emit softmax-normalized weights and both perform weighted sums. They are architecturally distinct mechanisms operating at different granularity and on different objects:

| Dimension | GatedFusion (this page) | MoELayer routing ([Mixture-of-Experts Routing](11-mixture-of-experts-routing)) |
|-----------|------------------------|-----------------------------------|
| Object being weighted | The three input *views* | Four feed-forward *experts* |
| Input to the gating function | Concatenated raw projections `(B, L, 1536)` | The already-fused `H` `(B, L, 512)` |
| Number of weights per residue | 3 | 4 (`num_experts`) |
| Nonlinear capacity of weighted units | None (linear projections only) | Each expert is a 2-layer MLP with GELU + LayerNorm |
| Regularization | None (driven purely by task gradients) | Load-balance + entropy-target routing loss |
| Role in pipeline | Evidence consolidation | Mechanism-specialized computation |

The ordering is not interchangeable: the MoE router consumes the *consolidated* representation, so view weighting decisions have already been committed before any expert specialization occurs. This means the fusion gate owns the full responsibility for resolving view conflict, and the MoE layer inherits its judgment.

Sources: [model.py](/mv_dbrpred/model.py#L50-L69), [model.py](/mv_dbrpred/model.py#L86-L101), [model.py](/mv_dbrpred/model.py#L519-L542)

## Implementation Nuances for Advanced Users
Three subtle properties of the implementation deserve attention when modifying or extending the fusion. First, the gating function is purely **content-based and position-local**: it receives no explicit mask, positional encoding, or protein-level context, so its decision for residue `i` depends only on that residue's three projected embeddings. Second, the gate is a *single linear layer* — there is no hidden layer or temperature parameter between the concatenation and softmax, which keeps the gate cheap (1536 × 3 parameters) but also bounds its expressiveness to linear decision boundaries in the concatenated projection space. Third, the stacking trick (`stack(dim=-1)` followed by broadcast-multiply and `sum(dim=-1)`) is the idiomatic implementation of a convex combination that avoids explicit Python-level looping over views.

> [!TIP]
> Padding positions are not excluded inside `GatedFusion` — padded residues still receive normalized gate weights and a fused vector, because the gate never inspects `batch.mask`. Correctness is preserved downstream: the `LocalContextEncoder` explicitly multiplies input by the mask, the `SequenceContextEncoder` passes `key_padding_mask` to attention, and every loss is mask-weighted. If you refactor the fusion, retain this invariant or you will leak padding statistics into valid positions through the context encoders.

Sources: [model.py](/mv_dbrpred/model.py#L54-L68), [model.py](/mv_dbrpred/model.py#L252-L280), [model.py](/mv_dbrpred/model.py#L188-L200), [model.py](/mv_dbrpred/model.py#L494-L499)

## Summary and Design Rationale
The gated multi-view fusion is best understood as three deliberate commitments: (1) **normalize-then-fuse** — dimensional and statistical alignment precedes any mixing, eliminating scale dominance by construction; (2) **adaptive convex combination** — per-residue softmax weighting lets the model learn, for example, to trust evolutionary signals at conserved motifs while leaning on physicochemical descriptors elsewhere; (3) **inference-completeness** — only signals computable for any protein at test time enter the gate, while privileged structural knowledge influences `H` indirectly through training-time distillation (see [Privileged Information Distillation](14-privileged-information-distillation)). With `H` in hand, the model is ready for mechanism-aware specialization — the natural next reading is [Mixture-of-Experts Routing](11-mixture-of-experts-routing), followed by [Local And Global Context Encoders](12-local-and-global-context-encoders). For the bigger picture of how this stage fits the full pipeline, revisit [Architecture Overview](5-architecture-overview).
