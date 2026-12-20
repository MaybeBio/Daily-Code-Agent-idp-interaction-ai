

PepTron's ESM2 Sequence Encoder is a Megatron-distributed protein language model that converts amino acid sequences into rich per-residue representations, serving as the frozen perceptual backbone for the downstream structure prediction pipeline. Built on NVIDIA's BioNeMo framework, it extends `MegatronBioBertModel` with three critical ESM2-specific customizations—**token dropout scaling**, **attention masking in embeddings**, and **unnormalized softmax attention**—that preserve fidelity to the original ESM2 pre-training while enabling tensor and pipeline parallelism at scale.

Sources: [model.py](/esm2/model/model.py#L1-L669), [api.py](/esm2/api.py#L17-L28)

## Architectural Lineage and Design Rationale

The ESM2 Sequence Encoder occupies a precise architectural niche: it is **not** a general-purpose language model fine-tuned for structure prediction, but rather a **frozen feature extractor** whose pre-trained representations are consumed verbatim by the `StructureHead`. This design decision is encoded directly in the model constructor—when `config.training.encoder_frozen` is `True`, all ESM2 parameters have their `requires_grad` flag set to `False`. The encoder's output is further detached from the computation graph via `esm_s = esm_s.detach()` before being projected into the trunk's sequence state space.

The class hierarchy is: `ESM2Model → MegatronBioBertModel → MegatronModel`. The `ESMFoldSeqModel` then extends `ESM2Model` by composing the encoder with a `StructureHead`, forming the complete PepTron architecture. This composition pattern ensures that the ESM2 forward pass produces all intermediate hidden states (`include_hiddens=True`), which the structure head then recombines through a learned layer-weighting mechanism.

```mermaid
classDiagram
    direction TB
    class MegatronBioBertModel {
        +embedding: LanguageModelEmbedding
        +encoder: TransformerBlock
        +lm_head: BertLMHead
        +forward(input_ids, attention_mask)
    }
    class ESM2Model {
        +embedding: ESM2Embedding
        +encoder: TransformerBlock
        +embedding_forward(input_ids, position_ids, tokentype_ids, attention_mask)
        +encoder_forward(hidden_states, attention_mask, ...)
    }
    class ESMFoldSeqModel {
        +structure_head: StructureHead
        -_compute_language_model_representations(tokenizer, esmaa)
        +forward(batch, prev_outputs)
    }
    class ESM2Embedding {
        +token_dropout: bool
        +use_attention_mask: bool
        +mask_token_id: int
        -_apply_esm2_customization(word_embeddings, input_ids, attention_mask)
    }
    class ESM2DotProductAttention {
        +esm2_scale_mask_softmax(input, mask, scale)
    }
    class ESM2TEDotProductAttention {
        +softmax_scale: float = 1.0
    }
    class StructureHead {
        +esm_s_combine: Parameter
        +esm_s_mlp: Sequential
        +trunk: FoldingTrunk
        +embedding: Embedding
    }
    MegatronBioBertModel <|-- ESM2Model
    ESM2Model <|-- ESMFoldSeqModel
    ESM2Model --> ESM2Embedding : replaces LanguageModelEmbedding
    ESM2Model --> ESM2DotProductAttention : custom attention path
    ESM2Model --> ESM2TEDotProductAttention : TE-accelerated path
    ESMFoldSeqModel --> StructureHead : composes
```

Sources: [model.py](/peptron/model/model.py#L60-L118), [model.py](/esm2/model/model.py#L67-L199)

## Three ESM2 Customizations Over Standard BioBERT

The ESM2 model diverges from the standard `MegatronBioBertModel` in three precisely scoped areas. Each customization exists to match the original ESM2 pre-training behavior, ensuring that loaded checkpoints produce identical outputs.

### 1. ESM2Embedding — Token Dropout and Attention Masking

The `ESM2Embedding` class replaces `LanguageModelEmbedding` and introduces two interdependent mechanisms that operate on the raw word embeddings before positional encoding is added:

**Token Dropout Scaling** compensates for the variable masking ratio encountered during inference. During ESM2 pre-training, 15% of tokens were masked, and of those, 80% were replaced with the mask token—yielding an expected mask ratio of `0.15 × 0.8 = 0.12`. At inference time, the actual mask ratio may differ, so the embeddings are scaled by `(1 - ESM2_MASK_RATIO_TRAIN) / (1 - mask_ratio_observed)`. Additionally, masked token positions are zeroed out in the embedding space to prevent information leakage. This scaling ensures that the expected magnitude of the input to the transformer remains constant regardless of how many tokens are masked.

**Attention Mask Zeroing** multiplies the word embeddings by the attention mask, ensuring that padding positions contribute zero signal before they enter the transformer stack. This is applied both to the raw word embeddings (before positional encoding) and again to the combined embeddings (after positional encoding is added), providing a double-guard against padding contamination.

| Customization | Purpose | Affected Stage | Config Flag |
|---|---|---|---|
| Token dropout scaling | Normalize embedding magnitude under variable masking | Pre-positional encoding | `token_dropout: bool = True` |
| Mask token zeroing | Remove information at masked positions | Pre-positional encoding | `token_dropout: bool = True` |
| Attention mask zeroing | Suppress padding signal | Pre- and post-positional encoding | `use_attention_mask: bool = True` |

Sources: [embedding.py](/esm2/model/embedding.py#L31-L157)

### 2. ESM2DotProductAttention — Custom Softmax and Masking

The `ESM2DotProductAttention` overrides the standard `DotProductAttention` with two behavioral changes. First, when `use_esm_attention` is enabled, the attention masking uses ESM2's convention: padding positions are filled with `finfo(dtype).min` (rather than a multiplicative mask), and the mask is sliced to shape `[b, np, 1, sk]` to match ESM2's extended attention mask format. Second, the `esm2_scale_mask_softmax` method performs softmax in optional fp32 precision (controlled by `attention_softmax_in_fp32`) before casting back, providing numerical stability for half-precision training.

The `ESM2TEDotProductAttention` provides the Transformer Engine–accelerated equivalent. Its sole customization is forcing `softmax_scale = 1.0`, which disables the default `1/√d_k` scaling in the TE backend. This matches ESM2's pre-training behavior where attention scores are **not** normalized by the key dimension.

> [!TIP]
> When `use_esm_attention = False` (the default), the model uses standard Megatron attention with Transformer Engine acceleration, which still passes golden-value tests. Enable `use_esm_attention = True` only when exact bitwise reproduction of original ESM2 attention behavior is required.

Sources: [attention.py](/esm2/model/attention.py#L44-L369)

### 3. Full Hidden State Collection — Multi-Layer Representation Extraction

The `encoder_forward` method overrides the standard transformer block forward to collect hidden states from **every layer** (not just the final output). After each transformer layer, the hidden states are permuted from `[s, b, h]` to `[b, s, h]` format and appended to `all_hidden_states`. After the final layer norm, the last hidden state is also appended. This collection is essential for the downstream `StructureHead`, which uses a learned softmax-weighted combination across all layers.

Sources: [model.py](/esm2/model/model.py#L309-L398), [model.py](/esm2/model/model.py#L435-L448)

## Representation Flow: From Tokens to Structure Features

The complete data flow from amino acid tokens to structure-ready features follows a precise pipeline. Understanding this flow is essential for diagnosing representation quality issues and for configuring the encoder correctly.

```mermaid
flowchart TD
    AA["Amino acid tokens<br/>(AF2 indexing)"] --> AF2ESM["_af2_idx_to_esm_idx<br/>Reindex to ESM vocabulary"]
    AF2ESM --> BOS["Add BOS/EOS tokens<br/>_compute_lm_repr"]
    BOS --> FWD["ESM2 forward pass<br/>All hidden states collected"]
    FWD --> PERM["Permute to [B, L, Layers, C]<br/>Append duplicate last layer"]
    PERM --> TRIM["Trim BOS/EOS positions<br/>esm_s[:, 1:-1]"]
    TRIM --> COMB["Learned layer combination<br/>softmax(esm_s_combine) @ esm_s"]
    COMB --> DETACH["Detach from graph<br/>esm_s.detach()"]
    DETACH --> MLP["esm_s_mlp: LayerNorm → Linear → ReLU → Linear<br/>[B, L, C_esm] → [B, L, c_s]"]
    MLP --> ADD["Add residue embedding<br/>s_s_0 += embedding(aa)"]
    ADD --> TRUNK["Feed to FoldingTrunk<br/>[B, L, c_s]"]

    style AA fill:#e8f4f8,stroke:#2196F3
    style TRUNK fill:#f3e8f8,stroke:#9C27B0
    style DETACH fill:#fff3e0,stroke:#FF9800
```

The `_compute_language_model_representations` method orchestrates the first half of this pipeline. It adds BOS (`cls_token_id`) and EOS (`eos_token_id`) tokens around the residue sequence, runs the full ESM2 forward pass with an all-ones attention mask, and extracts the `all_hidden_states` tensor. A subtle but important detail: the last layer's hidden states are **duplicated and appended** (`esm_s = torch.cat([esm_s, last], dim=2)`), making the representation compatible with HuggingFace ESM checkpoints which include the final layer norm output as an extra entry.

The learned layer combination uses `esm_s_combine`, a parameter vector of length `num_layers + 1`. Its softmax produces a probability distribution over layers, and the weighted sum collapses the layer dimension: `esm_s = (softmax(esm_s_combine) @ esm_s).squeeze(2)`. This allows the model to learn which ESM2 layers are most informative for structure prediction—a form of differentiable layer selection.

Sources: [model.py](/peptron/model/model.py#L120-L155), [model.py](/peptron/model/model.py#L289-L341)

## Configuration Reference

The `ESM2GenericConfig` dataclass provides all tunable parameters for the encoder. The defaults correspond to the ESM2-650M architecture. PepTron uses the `ESM2Config` subclass (inherited from `ESM2GenericConfig`) which adds training-specific fields including `encoder_frozen` and `structure_frozen` flags.

| Parameter | Default | Description |
|---|---|---|
| `num_layers` | 33 | Number of transformer layers (650M model) |
| `hidden_size` | 1280 | Hidden dimension per layer |
| `num_attention_heads` | 20 | Number of multi-head attention heads |
| `ffn_hidden_size` | 5120 | Feed-forward network hidden size (4× hidden) |
| `hidden_dropout` | 0.0 | ESM2 removes dropout from hidden layers |
| `attention_dropout` | 0.0 | ESM2 removes dropout from attention |
| `token_dropout` | True | Enable ESM2 token dropout scaling |
| `use_attention_mask` | True | Apply attention mask to embeddings |
| `use_esm_attention` | False | Use ESM2-custom attention (disables TE accel.) |
| `normalize_attention_scores` | False | Disable 1/√d_k scaling in attention |
| `attention_softmax_in_fp32` | False | Compute attention softmax in fp32 |
| `position_embedding_type` | `"rope"` | Rotary position embeddings for length extrapolation |
| `share_embeddings_and_output_weights` | True | Tie input/output embeddings |
| `seq_length` | 1024 | Maximum input sequence length |
| `biobert_spec_option` | `esm2_bert_layer_with_transformer_engine_spec` | Transformer layer specification |

> [!TIP]
> The `biobert_spec_option` field controls which attention implementation is used. `esm2_bert_layer_with_transformer_engine_spec` (default) selects `ESM2TEDotProductAttention` with `apply_query_key_layer_scaling = False`. The deprecated `esm2_bert_layer_local_spec` selects `ESM2DotProductAttention` with `apply_query_key_layer_scaling = True`.

Sources: [model.py](/esm2/model/model.py#L483-L649), [config_models.py](/esm2/run/config_models.py#L147-L229)

## Encoder Freezing and Selective Training

The `ESMFoldSeqModel` supports two levels of freezing that are critical for PepTron's training strategy:

**Full Encoder Freeze** (`config.training.encoder_frozen = True`): Every parameter in the ESM2 model—including embeddings, all transformer layers, and output heads—is frozen. The representations flow through as fixed features, and only the `StructureHead` parameters are updated during training. This is the standard operating mode.

**Structure Partial Freeze** (`config.training.structure_frozen = True`): Within the `StructureHead`, specific sub-modules can be frozen by name. The configurable freeze set includes `esm_s_combine`, `af2_to_esm`, `positional_encoding`, `esm_s_mlp`, `embedding`, `trunk`, `distogram_head`, `ptm_head`, `lm_head`, and `lddt_head`. Any parameter whose dotted name path intersects this set will have `requires_grad = False`. This enables fine-grained ablation studies—for example, freezing the trunk while training only the heads.

Sources: [model.py](/peptron/model/model.py#L70-L96)

## Inference Interface

For standalone ESM2 inference (without the structure head), the `infer_esm2.py` script provides a complete entry point. It supports three output modes controlled by boolean flags: `include_hiddens` (all layer hidden states), `include_embeddings` (mean-pooled per-sequence embeddings), and `include_logits` (token-level logits). The inference pipeline constructs an `ESM2Config` with `skip_logits = not include_logits` to avoid unnecessary computation when logits are not requested.

The model supports multiple configuration classes for inference: `ESM2Config` (pre-trained encoder), `ESM2FineTuneSeqConfig` (sequence-level regression head), and `ESM2FineTuneTokenConfig` (token-level classification head). Each can be selected via the `--config-class` CLI argument.

Sources: [infer_esm2.py](/esm2/scripts/infer_esm2.py#L26-L200)

## Relationship to Downstream Components

The ESM2 Sequence Encoder produces two categories of output that feed into subsequent pipeline stages. The **per-residue sequence features** (`s_s_0`, shape `[B, L, c_s]`) enter the `FoldingTrunk` as initial single-state representations, where they are refined through triangular self-attention blocks. The **pairwise features** (`s_z_0`, shape `[B, L, L, c_z]`) are constructed independently from distance-based input pair embeddings and time embeddings (from the flow matching schedule), then similarly refined in the trunk. The ESM2 encoder does not directly produce pairwise features—this separation of concerns ensures that the sequence encoder remains purely a unidirectional feature extractor, while pairwise relationships emerge from the geometric and temporal inputs processed by the `InputPairStack`.

For a deeper understanding of how these representations are consumed, see [Structure Head and FoldingTrunk](9-structure-head-and-foldingtrunk). For the attention mechanisms that refine them, see [Triangular Self-Attention Blocks](10-triangular-self-attention-blocks). For the complete training setup including encoder initialization, see [Mixed PDB-IDRome Training Strategy](12-mixed-pdb-idrome-training-strategy).