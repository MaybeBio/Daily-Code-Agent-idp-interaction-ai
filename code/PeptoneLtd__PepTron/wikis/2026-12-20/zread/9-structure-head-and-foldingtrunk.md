

The **StructureHead** and **FoldingTrunk** form the two-stage geometric reasoning pipeline at the core of PepTron's structure generation architecture. The StructureHead orchestrates the full forward pass — from ESM2 encoder outputs through pairwise feature construction to 3D coordinate prediction — while the FoldingTrunk performs the heavy representational refinement through stacked triangular self-attention blocks before handing off to OpenFold's StructureModule for SE(3) frame and atom position output. Together, they bridge sequence-level semantics with pair-wise geometric reasoning, consuming noised distance inputs from the flow matching process and producing full all-atom structure predictions.

Sources: [model.py](peptron/model/model.py#L152-L509), [trunk.py](peptron/model/trunk.py#L70-L178)

## Architecture Overview

The data flow through these two modules follows a precise staging pattern. The StructureHead serves as the **outer orchestration layer** — it constructs single-sequence and pairwise representations from ESM2 embeddings, injects flow-matching time and distance signals, handles recycling from previous structure predictions, and delegates to the FoldingTrunk. The FoldingTrunk serves as the **inner representational engine** — it applies relative positional encodings, runs the stack of `TriangularSelfAttentionBlock` instances, and projects the refined representations into OpenFold's `StructureModule` for final coordinate generation.

```mermaid
flowchart TD
    subgraph StructureHead
        ESM2["ESM2 Encoder<br/>B × L × Layers × C"]
        COMB["esm_s_combine<br/>(softmax-weighted layer mix)"]
        MLP["esm_s_mlp<br/>LayerNorm → Linear → ReLU → Linear"]
        EMB["embedding(aa)<br/>Amino acid token embed"]
        SUM_S["s_s_0 = mlp(esm_s) + embed(aa)"]

        DIST["noised_pseudo_beta_dists<br/>from flow matching"]
        DGRAM["Distance gram<br/>binning + input_pair_embedding"]
        PSTACK["InputPairStack<br/>(4 triangular blocks)"]
        TPROJ["GaussianFourierProjection(t)"]
        TEMB["input_time_embedding<br/>time → c_z"]
        SUM_Z["s_z_0 = pair_embed + time_embed"]

        PREV["prev_outputs<br/>(recycle signals)"]
        RECYCLE["Recycle injection<br/>LayerNorm + distogram embed"]
    end

    subgraph FoldingTrunk
        RPE["RelativePosition<br/>pairwise positional embed"]
        BLOCKS["×48 TriangularSelfAttentionBlock<br/>(checkpointed)"]
        PROJ_S["trunk2sm_s<br/>Linear: c_s → sm.c_s"]
        PROJ_Z["trunk2sm_z<br/>Linear: c_z → sm.c_z"]
        SM["StructureModule<br/>(IPA → frames → atoms)"]
    end

    ESM2 --> COMB --> MLP --> SUM_S
    EMB --> SUM_S
    DIST --> DGRAM --> PSTACK --> SUM_Z
    TPROJ --> TEMB --> SUM_Z
    PREV --> RECYCLE
    SUM_S --> RECYCLE
    SUM_Z --> RECYCLE
    RECYCLE --> RPE
    RPE --> BLOCKS
    BLOCKS --> PROJ_S --> SM
    BLOCKS --> PROJ_Z --> SM
    SM --> OUT["structure dict<br/>{sm, s_s, s_z}"]
```

Sources: [model.py](peptron/model/model.py#L313-L427), [trunk.py](peptron/model/trunk.py#L132-L178)

## StructureHead: The Orchestration Layer

### Sequence Representation Construction

The StructureHead begins by converting amino acid indices from OpenFold's residue ordering to ESM2's token vocabulary via the `_af2_idx_to_esm_idx` mapping. The ESM2 encoder produces hidden states across all layers with shape `[B, L, Layers, C]`. Rather than using only the final layer, PepTron applies a **learned softmax-weighted combination** across all layers through `esm_s_combine` — a parameter vector of shape `[num_layers + 1]` whose softmax produces mixing weights. This allows the model to dynamically attend to the most informative ESM2 layer for each training stage. The combined representation passes through `esm_s_mlp` (LayerNorm → Linear → ReLU → Linear) to project from ESM2's feature dimension (2560) to the trunk's sequence state dimension (c_s = 1024), and is summed with a direct amino acid embedding.

Sources: [model.py](peptron/model/model.py#L350-L364)

### Pairwise Representation Construction with Time Conditioning

The pairwise channel is where PepTron's flow matching integration enters the architecture. When noised distances are present in the batch (during flow-matched training or inference), the StructureHead constructs the initial pairwise state `s_z_0` through three components:

1. **Distance gram embedding**: The noised pairwise pseudo-beta distances are binned into `no_bins=39` histogram bins spanning `[3.25, 50.75]` Å, then projected through `input_pair_embedding` (Linear: 39 → 128) and refined by `InputPairStack` — a 4-block triangular update stack that applies starting/ending node attention, outgoing/incoming multiplicative updates, and pair transitions.

2. **Time embedding**: The flow matching time scalar `t ∈ [0, 1]` is projected through `GaussianFourierProjection` (sinusoidal encoding to 256 dimensions) then `input_time_embedding` (Linear: 256 → 128), and **broadcast-added** across all L × L pairwise positions. This globally conditions every pair on the current diffusion timestep.

3. **Extra input (optional)**: When `flow_matching.extra_input=True`, an additional pairwise embedding is constructed from ground-truth or template pairwise distances via a separate `extra_input_pair_embedding` and `extra_input_pair_stack`, and added to the primary pairwise state. This provides structural conditioning from known conformations.

Sources: [model.py](peptron/model/model.py#L267-L401), [layers.py](peptron/model/layers.py#L14-L28), [input_stack.py](peptron/model/input_stack.py#L184-L303)

### Recycling Mechanism

When `prev_outputs` are provided (from a previous structure prediction iteration), the StructureHead injects three recycling signals into the initial representations:

| Signal | Target | Mechanism |
|--------|--------|-----------|
| `prev_outputs['s_s']` | Sequence state `s_s_0` | LayerNorm → additive |
| `prev_outputs['s_z']` | Pairwise state `s_z_0` | LayerNorm → additive |
| `prev_outputs['sm']["positions"][-1]` | Pairwise state `s_z_0` | Distogram (15 bins, 3.375–21.375 Å) → Embedding → additive |

The distogram is computed from the last StructureModule iteration's N/CA/C backbone positions by inferring Cβ coordinates and binning pairwise Cβ–Cβ distances. When no previous outputs exist, zero-valued recycling terms are added to maintain DDP compatibility without affecting the computation.

Sources: [model.py](peptron/model/model.py#L404-L424), [trunk.py](peptron/model/trunk.py#L100-L104), [trunk.py](peptron/model/trunk.py#L180-L198)

### Auxiliary Heads

After the FoldingTrunk returns the refined structure dictionary, the StructureHead applies four auxiliary prediction heads:

- **Distogram head**: Linear projection from `s_z` (128) to `distogram_bins` (64) logits, symmetrized by averaging with its transpose.
- **Language modeling head**: Linear projection from `s_s` (1024) to token vocabulary logits.
- **pLDDT head**: `PerResidueLDDTCaPredictor` operating on the StructureModule's single representation (c_s = 384), predicting per-residue confidence in 50 bins, scaled to [0, 100].
- **pTM head**: Linear projection from `s_z` to distogram bins, followed by `compute_tm` to produce predicted TM-scores and predicted aligned error.

The final all-atom positions are converted from atom14 to atom37 representation, and the StructureModule's final SE(3) frames are extracted as `final_affine_tensor`.

Sources: [model.py](peptron/model/model.py#L429-L504)

## FoldingTrunk: The Representational Engine

### Internal Architecture

The FoldingTrunk encapsulates three sub-components: the **relative positional embedding**, the **triangular self-attention block stack**, and the **StructureModule** with its projection layers. Its configuration is governed by `TrunkConfig`:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `num_blocks` | 48 | Number of TriangularSelfAttentionBlock instances |
| `sequence_state_dim` (c_s) | 1024 | Single representation channel dimension |
| `pairwise_state_dim` (c_z) | 128 | Pair representation channel dimension |
| `sequence_head_width` | 32 | Attention head width for sequence attention (→ 32 heads) |
| `pairwise_head_width` | 32 | Attention head width for pair attention (→ 4 heads) |
| `position_bins` | 32 | Bins for relative positional encoding |
| `dropout` | 0.0 | Dropout rate within blocks |
| `chunk_size` | None | Axial attention chunk size (None = no chunking) |

The head counts are derived implicitly: `sequence_num_heads = c_s / sequence_head_width = 32` and `pairwise_num_heads = c_z / pairwise_head_width = 4`.

Sources: [trunk.py](peptron/model/trunk.py#L70-L111), [model.py](peptron/model/model.py#L530-L560)

### Relative Positional Encoding

The `RelativePosition` module embeds pairwise residue distance into the pair representation. Given residue indices, it computes `diff = residx[:, None, :] - residx[:, :, None]`, clamps to `[-bins, bins]`, offsets by `bins + 1` (reserving index 0 for masked pairs), and looks up a learned embedding of shape `[2 * bins + 2, c_z]`. For masked positions, the diff is set to 0 (the padding index). This encoding is **added** to the pairwise state at the beginning of each trunk iteration, providing the blocks with positional awareness.

Sources: [trunk.py](peptron/model/trunk.py#L35-L67), [trunk.py](peptron/model/trunk.py#L150)

### Forward Pass and Gradient Checkpointing

The FoldingTrunk's forward method performs a single pass through the block stack (no internal recycling — recycling is handled at the StructureHead level). The blocks are executed through OpenFold's `checkpoint_blocks` utility with `blocks_per_ckpt=1`, meaning **each TriangularSelfAttentionBlock is individually gradient-checkpointed**. This trades computation for memory, reducing the trunk's memory footprint from O(L² × num_blocks) to approximately O(L²) at the cost of recomputing activations during the backward pass.

After the block stack produces refined `s_s` and `s_z`, two projection layers map from the trunk's dimensions to the StructureModule's dimensions: `trunk2sm_s`: Linear(1024 → 384) and `trunk2sm_z`: Linear(128 → 128). The StructureModule then produces the final SE(3) frames and atom positions. The trunk returns a dictionary containing the StructureModule output (`sm`), the refined single representation (`s_s`), and the refined pairwise representation (`s_z`) — the latter two are critical for the recycling mechanism and auxiliary heads.

Sources: [trunk.py](peptron/model/trunk.py#L132-L178)

## Representation Flow and Dimensionality

The following table traces the tensor shapes through the complete StructureHead → FoldingTrunk → StructureModule pipeline for a batch of size B and sequence length L:

| Stage | Tensor | Shape | Notes |
|-------|--------|-------|-------|
| ESM2 output | `esm_s` | B × L × 37 × 2560 | All hidden states |
| Layer combination | `esm_s` | B × L × 2560 | Softmax-weighted mix |
| MLP projection | `s_s_0` | B × L × 1024 | Sequence state |
| Distance gram | `inp_z` | B × L × L × 128 | After InputPairStack |
| Time injection | `inp_z` | B × L × L × 128 | Add broadcast time embed |
| After recycling | `s_s_0, s_z_0` | B×L×1024, B×L×L×128 | Recycle signals added |
| After RPE | `z` | B × L × L × 128 | Relative position added |
| After 48 blocks | `s_s, s_z` | B×L×1024, B×L×L×128 | Refined representations |
| SM projection | `sm_s, sm_z` | B×L×384, B×L×L×128 | Dimension adaptation |
| StructureModule | `positions, frames` | B×L×14×3, B×L×(iter) | All-atom output |

Sources: [model.py](peptron/model/model.py#L313-L504), [trunk.py](peptron/model/trunk.py#L132-L178)

## The ESMFoldSeqModel Container

The `ESMFoldSeqModel` wraps the ESM2 encoder and StructureHead into a single model class that inherits from `ESM2Model`. It supports two critical freezing strategies:

- **`encoder_frozen=True`** (default): Freezes all ESM2 parameters, training only the structure head. This is the standard PepTron training regime.
- **`structure_frozen=True`**: Freezes specific fold layers (`esm_s_combine`, `af2_to_esm`, `positional_encoding`, `esm_s_mlp`, `embedding`, `trunk`, `distogram_head`, `ptm_head`, `lm_head`, `lddt_head`) while keeping other parameters trainable.

The model's forward method is a thin wrapper that delegates to `structure_head(batch, prev_outputs)`, returning `{"structure_output": structure_output}`. This clean interface allows the flow matching engine (`FlowSteps.predictor_fn`) to invoke the model by constructing a batch with `t` and `noised_pseudo_beta_dists`, running a forward pass, and extracting pseudo-beta coordinates from the predicted atom positions.

Sources: [model.py](peptron/model/model.py#L56-L149), [flowmoco.py](peptron/model/flowmoco.py#L126-L154)

> [!TIP]
> The `trunk2sm_s` and `trunk2sm_z` projection layers are the **only** interface between the FoldingTrunk's representation dimensions (c_s=1024, c_z=128) and the StructureModule's dimensions (c_s=384, c_z=128). If modifying the trunk's channel widths, these projections must be updated accordingly — the c_z dimension happens to match by default, but c_s requires an explicit 1024→384 down-projection.

> [!TIP]
> When `noised_pseudo_beta_dists` is absent from the batch (e.g., during non-flow-matched evaluation), the StructureHead still runs the input pair embedding pathway with **zero distances and zero masks** to maintain DDP parameter synchronization. This is not a no-op — the InputPairStack still applies its learned transformations to the zero input, producing a non-zero bias term from the layer biases. For pure sequence-only inference, this implicit bias should be accounted for.

## Configuration Reference

The `ESMFoldSeqConfig` dataclass composes all sub-configurations. The key config classes relevant to StructureHead and FoldingTrunk are:

| Config Class | Key Fields | Default Values |
|-------------|------------|----------------|
| `TrunkConfig` | `num_blocks`, `sequence_state_dim`, `pairwise_state_dim` | 48, 1024, 128 |
| `StructureModuleConfig` | `c_s`, `c_z`, `c_ipa`, `no_heads_ipa`, `no_blocks` | 384, 128, 16, 12, 8 |
| `InputPairEmbedderConfig` | `min_bin`, `max_bin`, `no_bins`, `time_emb_dim` | 3.25, 50.75, 39, 256 |
| `FlowMatchingConfig` | `noise_prob`, `extra_input`, `self_cond_prob` | 0.5, False, 0.5 |
| `ESM2Config` | `feats`, `num_layers`, `attention_heads` | 2560, 36, 40 |

The trunk configuration is extracted from the global `ConfigDict` via `get_esmfoldconfig()`, which separates the `structure_module` sub-dict from the trunk config before constructing `TrunkConfig`. The cuequivariance override flags are explicitly propagated to ensure checkpoint-loaded configs don't silently revert the attention backend selection.

Sources: [model.py](peptron/model/model.py#L511-L732), [config.py](peptron/model/config.py#L599-L629), [config.py](peptron/model/config.py#L734-L786)

## Relationship to Adjacent Components

The StructureHead and FoldingTrunk sit at the center of PepTron's architecture, with well-defined interfaces to surrounding systems:

- **Upstream**: The [ESM2 Sequence Encoder](8-esm2-sequence-encoder) provides the multi-layer hidden states that the StructureHead consumes via `esm_s_combine` and `esm_s_mlp`.
- **Internal**: The [Triangular Self-Attention Blocks](10-triangular-self-attention-blocks) are the core computational units within the FoldingTrunk, performing the paired sequence→pair and pair→sequence updates.
- **Downstream**: The [Continuous Flow Matching](5-continuous-flow-matching) engine calls `FlowSteps.predictor_fn`, which constructs the noised batch and invokes the StructureHead to obtain structure predictions at each integration step.
- **Training**: The [Loss Functions and Validation Metrics](13-loss-functions-and-validation-metrics) consume the StructureHead's output dictionary — distogram logits, pLDDT, pTM, FAPE on StructureModule frames, and atom positions — to compute the training signal.
