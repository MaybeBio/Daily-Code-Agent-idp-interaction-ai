

The **TriangularSelfAttentionBlock** is the core iterative primitive of PepTron's `FoldingTrunk` — a dual-state transformer block that jointly refines per-residue sequence representations and residue-pair geometric representations through a carefully orchestrated cycle of cross-pollination, triangular reasoning, and residual transitions. Stacked 48 times by default, these blocks constitute the deep reasoning engine that transforms ESM2 embeddings and flow-matching noise conditions into structurally resolved pair representations suitable for the OpenFold `StructureModule`.

## Dual-State Representation

Every block operates on two coupled tensors that encode fundamentally different geometric information. The **sequence state** `s ∈ ℝ^{B×L×C_s}` carries per-residue features — a blend of ESM2 language-model representations, flow-matching time embeddings, and recycled structural signals. The **pairwise state** `z ∈ ℝ^{B×L×L×C_z}` encodes relational information between every residue pair — distance priors, relative position embeddings, and recycled distogram signals. These two representations are not processed independently; rather, the block's architecture ensures continuous bidirectional information flow between them.

| Representation | Symbol | Shape | Default Dim | Semantic Content |
|---|---|---|---|---|
| Sequence state | `s` | B × L × C_s | 1024 | Per-residue embeddings (ESM2 + flow time + recycle) |
| Pairwise state | `z` | B × L × L × C_z | 128 | Residue-pair geometric features (distance + relpos + distogram) |

Sources: [tri_self_attn_block.py](peptron/model/tri_self_attn_block.py#L26-L50), [config.py](peptron/model/config.py#L599-L608)

## Block Architecture and Information Flow

The forward pass follows a strict ordering that establishes a **pair→sequence→pair** information cycle. This ordering is not arbitrary — it ensures that pairwise geometric context informs sequence-level attention before the updated sequence state is broadcast back into the pair representation. The complete data flow within a single block is:

```mermaid
flowchart TD
    subgraph Input
        S_IN["s (sequence state)"]
        Z_IN["z (pairwise state)"]
    end

    subgraph "Pair → Sequence Channel"
        P2S["PairToSequence<br/>z → bias"]
        LN1["LayerNorm(s)"]
        SA["Gated Self-Attention<br/>with pairwise bias"]
        DROP1["Dropout + Residual"]
        MLP_S["ResidueMLP(s)"]
    end

    subgraph "Sequence → Pair Channel"
        S2P["SequenceToPair<br/>s → Δz"]
    end

    subgraph "Triangular Pair Update"
        TRI_OUT["TriangleMulOutgoing"]
        TRI_IN["TriangleMulIncoming"]
        TRI_ATT_S["TriangleAttStartingNode"]
        TRI_ATT_E["TriangleAttEndingNode"]
        MLP_Z["ResidueMLP(z)"]
    end

    S_IN --> LN1 --> SA
    Z_IN --> P2S --> SA
    SA --> DROP1 --> MLP_S
    S_IN --> DROP1
    S_IN --> MLP_S

    MLP_S --> S2P
    Z_IN --> S2P

    S2P --> TRI_OUT
    Z_IN --> TRI_OUT
    S2P --> TRI_IN
    Z_IN --> TRI_IN
    TRI_OUT --> TRI_ATT_S
    TRI_IN --> TRI_ATT_S
    TRI_ATT_S --> TRI_ATT_E
    TRI_ATT_E --> MLP_Z

    MLP_S --> S_OUT["s' (updated)"]
    MLP_Z --> Z_OUT["z' (updated)"]
```

The forward method enforces shape invariants at runtime: sequence state must be 3-dimensional, pairwise state 4-dimensional, and the sequence length dimension must be consistent across both inputs. A boolean mask `B × L` is expanded into an axial mask `B × L × L` for the triangular operations via outer product: `tri_mask = mask.unsqueeze(2) * mask.unsqueeze(1)`.

Sources: [tri_self_attn_block.py](peptron/model/tri_self_attn_block.py#L113-L193)

## Pair → Sequence: PairToSequence and Biased Attention

The first phase extracts a **pairwise attention bias** from the pair representation and injects it into standard multi-head self-attention over the sequence. The `PairToSequence` module applies `LayerNorm` to `z` followed by a linear projection `ℝ^{C_z} → ℝ^{H_s}` where `H_s` is the number of sequence attention heads. This produces a tensor of shape `B × L × L × H_s` that is added directly to the attention logits, allowing structural/geometric context to modulate which residues attend to which.

The sequence attention itself is a **gated multi-head self-attention** with an external bias mechanism. Given projected queries, keys, and values (via a single `Linear(C_s, 3·C_s)`), the attention logits are computed as `a = (q · k^T) / √d + bias`. After softmax and value aggregation, the output is gated: `y = σ(g_proj(x)) ⊙ o_proj(attn_output)`, where `g_proj` is a learned linear gate initialized to produce sigmoid ≈ 1 at start. This gating mechanism provides gradient stability and allows the network to dynamically suppress attention contributions.

| Parameter | Formula | Default Value |
|---|---|---|
| Sequence heads (H_s) | C_s / sequence_head_width | 1024 / 32 = **32** |
| Sequence head width | — | **32** |
| Pairwise bias dim | = H_s | **32** |

Sources: [tri_self_attn_block.py](peptron/model/tri_self_attn_block.py#L146-L152), [layers.py](peptron/model/layers.py#L31-L92), [layers.py](peptron/model/layers.py#L156-L174)

## Sequence → Pair: SequenceToPair

After the sequence state has been updated by biased self-attention and the residual MLP, the `SequenceToPair` module broadcasts the refined per-residue information into the pair representation. This is achieved through a **product-and-difference** mechanism that captures both multiplicative interactions and additive divergences between residue pairs:

1. Apply `LayerNorm` and project: `s' = Linear(s) ∈ ℝ^{B×L×2·C_{inner}}` where `C_{inner} = C_z / 2`
2. Split into two halves: `q, k = chunk(s', 2)`
3. Compute outer products and differences: `prod = q[:, None, :, :] ⊙ k[:, :, None, :]` and `diff = q[:, None, :, :] - k[:, :, None, :]`
4. Concatenate and project: `Δz = Linear(cat([prod, diff])) ∈ ℝ^{B×L×L×C_z}`

The **product** term captures cooperative interactions (e.g., correlated structural preferences), while the **difference** term captures asymmetric relationships (e.g., directional dependencies along the chain). The pairwise state is then updated as `z ← z + Δz`.

Sources: [layers.py](peptron/model/layers.py#L118-L153), [tri_self_attn_block.py](peptron/model/tri_self_attn_block.py#L155)

## Triangular Multiplicative Updates

With the pair representation now enriched by sequence-level information, two **triangular multiplicative update** operations restructure the pairwise features according to geometric constraints inherent in 3D space. These are the operations that give the block its name and its most distinctive computational character.

The **outgoing** update (`TriangleMultiplicationOutgoing`) processes the pair representation along one axis of the L×L matrix, while the **incoming** update (`TriangleMultiplicationIncoming`) processes along the transposed axis. Together, they enforce a form of **transitivity**: if residue *i* is close to *k* and residue *k* is close to *j*, then the (i, j) pair representation should be informed by this transitive path. This is critical for propagating local structural constraints into global fold decisions.

Both operations are imported from OpenFold's implementation and support an optional **cu-equivariance** accelerated backend (`use_cuequivariance_multiplicative_update`). Row-wise and column-wise structured dropout (`2 × dropout` rate) is applied independently to each update, with the dropout mask shared across the entire row or column to preserve the axial structure of the pair representation.

Sources: [tri_self_attn_block.py](peptron/model/tri_self_attn_block.py#L157-L172), [tri_self_attn_block.py](peptron/model/tri_self_attn_block.py#L61-L68)

## Triangular Attention

Two **triangular attention** operations follow the multiplicative updates, providing the pair representation with learned axial attention mechanisms. `TriangleAttentionStartingNode` performs attention along rows of the L×L pair matrix (fixing the "starting" residue index), while `TriangleAttentionEndingNode` performs attention along columns (fixing the "ending" residue index). The triangular attention modules from OpenFold use the pairwise state itself to construct **triangular biases** — a form of position-dependent attention modulation where the bias at position (i, j, k) depends on the pair features at (i, k) and (k, j), further reinforcing geometric transitivity.

| Parameter | Formula | Default Value |
|---|---|---|
| Pairwise heads (H_z) | C_z / pairwise_head_width | 128 / 32 = **4** |
| Pairwise head width | — | **32** |
| Infinity clamp (inf) | — | **1e9** |

Like the multiplicative updates, triangular attention supports the **cu-equivariance** accelerated backend (`use_cuequivariance_attention`) and is wrapped with axial dropout (row-wise for starting-node, column-wise for ending-node). A `chunk_size` parameter controls memory-efficient chunked computation, reducing memory from O(L²) to approximately O(L) for long sequences.

Sources: [tri_self_attn_block.py](peptron/model/tri_self_attn_block.py#L173-L188), [tri_self_attn_block.py](peptron/model/tri_self_attn_block.py#L69-L80)

## Residual MLPs and Output

Both the sequence and pairwise states are finalized through `ResidueMLP` transition layers — two-layer feed-forward networks with pre-norm, ReLU activation, and a residual connection: `x ← x + Dropout(ReLU(LayerNorm(x) · W₁) · W₂)`. The inner dimension is `4 × embed_dim` for both, providing the standard 4× expansion factor common in transformer architectures. The sequence MLP operates per-residue (over the last dimension of `B × L × C_s`), and the pair MLP operates per-pair (over the last dimension of `B × L × L × C_z`), both sharing the same `ResidueMLP` class.

Sources: [layers.py](peptron/model/layers.py#L177-L190), [tri_self_attn_block.py](peptron/model/tri_self_attn_block.py#L82-L83), [tri_self_attn_block.py](peptron/model/tri_self_attn_block.py#L190-L193)

## Zero Initialization: Gradual Unlock Pattern

A critical architectural detail is the **zero-initialization of all output projections** within the block. Every module that contributes a residual update — the sequence attention output projection, the `SequenceToPair` output, the `PairToSequence` linear, both triangular multiplicative update `linear_z` projections, both triangular attention `linear_o` projections, and both MLP final linear layers — has its weights and biases explicitly set to zero at construction time.

This means that at initialization, every `TriangularSelfAttentionBlock` behaves as an **identity function**: `s' = s`, `z' = z`. Gradient flow begins immediately, but the network starts from a state where stacked blocks impose no transformation. This is a well-established technique (sometimes called "gradual unlocking" or "zero-init residual") that stabilizes early training by preventing deep stacks of randomly initialized modules from producing destructively large updates. The 48-block stack can thus be trained without the exploding-gradient pathologies that would otherwise plague such depth.

The following table enumerates every zero-initialized parameter and its role:

| Module | Zero-Init Parameter | Effect |
|---|---|---|
| `tri_mul_in` | `linear_z.weight`, `linear_z.bias` | Incoming multiplicative update starts as identity |
| `tri_mul_out` | `linear_z.weight`, `linear_z.bias` | Outgoing multiplicative update starts as identity |
| `tri_att_start` | `mha.linear_o.weight`, `mha.linear_o.bias` | Starting-node attention starts as identity |
| `tri_att_end` | `mha.linear_o.weight`, `mha.linear_o.bias` | Ending-node attention starts as identity |
| `sequence_to_pair` | `o_proj.weight`, `o_proj.bias` | Sequence→Pair broadcast starts as identity |
| `pair_to_sequence` | `linear.weight` | Pair→Sequence bias starts as identity |
| `seq_attention` | `o_proj.weight`, `o_proj.bias` | Sequence attention starts as identity |
| `mlp_seq` | `mlp[-2].weight`, `mlp[-2].bias` | Sequence MLP starts as identity |
| `mlp_pair` | `mlp[-2].weight`, `mlp[-2].bias` | Pair MLP starts as identity |

Sources: [tri_self_attn_block.py](peptron/model/tri_self_attn_block.py#L90-L107)

## Structured Axial Dropout

The block employs three distinct dropout regimes, each designed to preserve the geometric structure of the representations:

- **Standard dropout** (`self.drop`): Applied to the sequence attention output at rate `dropout`. Shared across all positions.
- **Row-wise dropout** (`self.row_drop`): Applied at rate `2 × dropout` with the mask shared along dimension 2 (the "column" index of the L×L pair matrix). All positions in a given row receive the same dropout decision.
- **Column-wise dropout** (`self.col_drop`): Applied at rate `2 × dropout` with the mask shared along dimension 1 (the "row" index). All positions in a given column receive the same dropout decision.

This axial dropout strategy is essential for triangular operations: sharing the mask along an axis ensures that the multiplicative update or attention computed along that axis sees a consistent subset of the pair representation, rather than independently dropping entries and breaking the axial computation structure. The doubled rate for axial dropout compensates for the reduced effective dropout probability caused by mask sharing. A hard assertion (`dropout < 0.4`) prevents the doubled axial rate from exceeding 0.8.

Sources: [tri_self_attn_block.py](peptron/model/tri_self_attn_block.py#L85-L88), [layers.py](peptron/model/layers.py#L95-L115)

## cu-Equivariance Acceleration

Two optional optimization backends can replace the standard PyTorch implementations of the triangular operations:

| Flag | Replaces | Backend |
|---|---|---|
| `use_cuequivariance_attention` | `TriangleAttentionStartingNode`, `TriangleAttentionEndingNode` | `cuequivariance-torch` |
| `use_cuequivariance_multiplicative_update` | `TriangleMultiplicationOutgoing`, `TriangleMultiplicationIncoming` | `cuequivariance-torch` |

These flags can be set at construction time or overridden globally via the module-level variables `_CUEQ_ATTN_OVERRIDE` and `_CUEQ_MUL_OVERRIDE` in `peptron.cueq_override`. The global override mechanism exists specifically to handle **checkpoint loading**: a saved model may have `use_cuequivariance=False` in its config, but inference may benefit from the accelerated backend. The override takes precedence when set to a non-`None` value, allowing runtime switching without modifying the checkpoint.

Sources: [tri_self_attn_block.py](peptron/model/tri_self_attn_block.py#L109-L131), [cueq_override.py](peptron/cueq_override.py#L15-L28)

## Configuration and Deployment in FoldingTrunk

The `FoldingTrunk` instantiates `num_blocks` identical `TriangularSelfAttentionBlock` modules as a `nn.ModuleList`, with each block receiving the same hyperparameters. The default configuration for PepTron's trunk is:

| Config Key | Default | Derived Quantity |
|---|---|---|
| `num_blocks` | 48 | — |
| `sequence_state_dim` (C_s) | 1024 | — |
| `pairwise_state_dim` (C_z) | 128 | — |
| `sequence_head_width` | 32 | H_s = 32 heads |
| `pairwise_head_width` | 32 | H_z = 4 heads |
| `position_bins` | 32 | Relative position embedding range |
| `dropout` | 0 | Axial dropout = 0 |
| `chunk_size` | None | No chunking (full materialization) |

The blocks are executed sequentially within `trunk_iter`, wrapped by OpenFold's `checkpoint_blocks` utility with `blocks_per_ckpt=1` for gradient checkpointing — trading one forward pass per block for a ~48× reduction in peak activation memory. The pairwise positional embedding from `RelativePosition` is added to `z` before the blocks execute, providing the initial distance-aware bias that the triangular operations then refine.

> [!TIP]
> When `chunk_size` is set (e.g., 128), each axial attention is computed over 128-length chunks of the sequence, reducing peak memory from O(L²) to O(L·chunk_size). This is critical for inference on sequences exceeding ~500 residues.

> [!TIP]
> The zero-initialization pattern means that adding more blocks never hurts at initialization — a freshly initialized 48-block stack is functionally identical to a 0-block stack. This enables stable training of very deep pair stacks without layer-wise learning rate schedules.

Sources: [config.py](peptron/model/config.py#L599-L628), [trunk.py](peptron/model/trunk.py#L70-L98), [trunk.py](peptron/model/trunk.py#L149-L158)

## Where to Go Next

The triangular self-attention blocks are the final transformation before structure prediction. To understand how their inputs are assembled, see [Structure Head and FoldingTrunk](9-structure-head-and-foldingtrunk). For the loss landscape that trains these 48 blocks, consult [Loss Functions and Validation Metrics](13-loss-functions-and-validation-metrics). For the distributed infrastructure that makes training 48 deep blocks feasible, see [Megatron Distributed Training](14-megatron-distributed-training).