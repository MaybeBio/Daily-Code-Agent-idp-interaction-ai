

This page explains the architecture of the downstream transformer encoder — the small, trainable attention stack that sits between the frozen protein language model embeddings and the LLPS classification heads. The central artifact is the `SequenceTransformer` class in `src/models/attention.py`, together with the three classifier wrappers in `src/models/model.py` that consume it. The goal is to give you a precise mental model of what is trainable, what is frozen, how padding flows through, and how the same encoder is reused across the repository's model families.

## Architectural Position: Why a Downstream Encoder

The repository follows a frozen-backbone paradigm: a foundation model (ESM2, ESM C, ESM3, or SaProt) produces contextual per-residue embeddings, and those embeddings are detached before reaching any trainable component. The downstream transformer encoder exists because the foundation model's token representations are trained for masked-language modeling objectives, not for phase-separation classification. A lightweight stack of multi-head self-attention layers re-mixes these tokens — letting, for example, an arginine-rich token attend to nearby acidic tokens — so that a single pooled vector becomes discriminative for LLPS propensity.

The data flow is strictly one-directional per forward pass, with a hard gradient boundary at the embedding detach step:

```mermaid
flowchart LR
    A["Protein sequence<br/>(B amino-acid tokens)"] --> B["Frozen foundation model<br/>eval + no_grad"]
    B --> C["Embeddings (B, L, D)<br/>+ attention mask (B, L)<br/>detached — no gradients"]
    C --> D["PositionalEmbedding<br/>sinusoidal, buffer"]
    D --> E["SequenceTransformer<br/>nn.TransformerEncoder"]
    E --> F["Pooling head<br/>CLS-slot or max-pool"]
    F --> G["Linear classifier<br/>logits (B,)"]
    G -.->|"BCEWithLogitsLoss<br/>gradients stop at detach"| C
```

Only the blocks after the detach line — positional embedding dropout, the transformer encoder, and the classification head — receive optimizer updates. This is why the entire downstream encoder can be trained in four epochs on modest hardware while the backbone stays byte-identical.

Sources: [model.py](src/models/model.py#L72-L77), [model.py](src/models/model.py#L79-L84), [attention.py](src/models/attention.py#L7-L11), [train_config.yml](src/experiments/esm2/train_config.yml#L37-L45)

## SequenceTransformer Anatomy

`SequenceTransformer` composes three sub-components in a fixed order: a sinusoidal positional embedding, a stack of PyTorch-standard encoder layers, and an attention-weight capture buffer. Its constructor accepts five hyperparameters, all of which are surfaced as YAML config keys in the training scripts:

| Parameter | Default | Role | YAML key |
|---|---|---|---|
| `embedding_dim` | required | Token dimension; must match the frozen backbone's output width | `sqn_embed_dim` |
| `num_layers` | 4 | Number of `nn.TransformerEncoderLayer` blocks stacked | `n_layer` |
| `num_heads` | 8 | Heads per multi-head self-attention block | `n_head` |
| `dim_feedforward` | 320 | Hidden width of each block's position-wise FFN | `feedforward_dim` |
| `dropout` | 0.1 | Applied in positional embedding, attention, and FFN | `dropout` |

Sources: [attention.py](src/models/attention.py#L12-L28), [attention.py](src/models/attention.py#L33-L45), [train.py](src/scripts/train.py#L53-L58)

The positional embedding is notably **not learned**. `PositionalEmbedding` precomputes the classic sinusoidal table — sine on even dimensions, cosine on odd dimensions, frequencies spanning a 10000-period range — and registers it as a buffer, meaning it participates in `state_dict()` for shape consistency but never receives gradients. It supports sequences up to `max_tokens=6000`, which comfortably covers the full human proteome lengths handled by the proteome-scanning experiments. Dropout is applied only after the positional table is added, not to the table itself.

```mermaid
flowchart TB
    subgraph S["SequenceTransformer"]
        direction TB
        P["PositionalEmbedding<br/>pe: buffer (1, 6000, D)<br/>x + pe → dropout"]
        C["cls_token: nn.Parameter<br/>(declared, currently unused)"]
        T["nn.TransformerEncoder<br/>num_layers × TransformerEncoderLayer<br/>batch_first=True, d_model=D"]
        W["encoder_weights: list<br/>attention capture buffer"]
        P --> T
        C -.->|"prepending disabled<br/>(commented out)"| T
        T --> W
    end
```

The encoder itself is deliberately unmodified PyTorch: `nn.TransformerEncoderLayer` instantiated with `batch_first=True`, wrapped in `nn.TransformerEncoder`. No custom attention kernel, no layer-norm reordering, no architecture tricks. This matters for interpretability and maintenance — anyone familiar with the standard Transformer encoder knows exactly what lives inside, and the design effort was spent instead on the boundary contracts (padding masks, input dtypes, pooling positions) documented below.

Sources: [attention.py](src/models/attention.py#L31-L47), [attention.py](src/models/attention.py#L96-L105), [attention.py](src/models/attention.py#L38-L45)

## Padding Semantics and the Nested-Tensor Fastpath

The encoder's input contract is a padded embedding tensor of shape `(B, L, D)` plus a binary attention mask of shape `(B, L)` where **1 marks real tokens and 0 marks padding**. Since PyTorch's `TransformerEncoder` expects the opposite polarity in its `src_key_padding_mask` (True = ignore), the forward pass performs an explicit inversion: `key_padding_mask = ~attention_mask.bool()`. Batched datasets arrive with right-padded sequences (shorter proteins zero-padded to the batch maximum), so this mask is what prevents garbage tokens from diluting the attention distribution.

One subtle implementation detail is the nested-tensor fastpath toggle:

```python
self.transformer_encoder.use_nested_tensor = True if self.training else False
```

This switches PyTorch's fused nested-tensor execution path on during training and off at inference. The asymmetry is deliberate configuration rather than accident — the flag is assigned on every forward call, so each mode deterministically gets its designated path.

Sources: [attention.py](src/models/attention.py#L49-L73), [attention.py](src/models/attention.py#L61-L71)

> [!TIP]
> The mask contract (1 = keep, 0 = pad) is inverted exactly once, inside `SequenceTransformer.forward`. If you write custom pooling or extract per-token outputs downstream, the embeddings themselves are **not** zeroed at padding positions by the encoder — PyTorch's key padding mask only excludes padded positions from *attention*, so always re-apply `attention_mask` before any manual pooling over token outputs.

## Sequence Pooling and Classification Heads

After encoding, the `(B, L, D)` token matrix must collapse to one logit per protein, and the repository implements two distinct pooling strategies on top of the same encoder. There is an important subtlety in what "position 0" means. `SequenceTransformer` declares a learnable `cls_token` parameter, but the code that expands and prepends it in `forward` is commented out — so the prepending never happens. What does occupy position 0 in practice is the frozen backbone's own beginning-of-sequence special token: the embedding wrapper comments document output shapes as `(sqn_length+2, D)`, i.e., two special tokens framing the sequence. Consequently, `TransformerClassifier`'s `x[:, 0, :]` pools the *contextually re-encoded foundation-model CLS slot*, and `MaxPoolClassifier`'s `x[:, 1:, :]` explicitly excludes that slot before pooling, treating it as a summary token rather than a residue token.

> [!TIP]
> Read the pooling code assuming "index 0 = PLM special token, not a residue." If you enable the commented-out [CLS] prepending in `SequenceTransformer.forward` (lines 62–69), you must shift the pooling indices in *every* consumer — `TransformerClassifier` (`x[:, 0, :]`), `MaxPoolClassifier` (`x[:, 1:, :]`), and `EnsembleClassifier` (`x1[:, 0, :]`) — or the heads will silently pool the wrong position. The dormant `cls_token` parameter still exists in `state_dict()` and in `parameters()`, so old checkpoints load without error either way.

The two head designs trade off parameter efficiency versus residue-coverage sensitivity:

| Design | Encoder | Pooling | Head | Output |
|---|---|---|---|---|
| `TransformerClassifier` | `SequenceTransformer` | Slot-0 (PLM CLS position) | `Linear(D, 1)` | logit (B,) |
| `MaxPoolClassifier` | `SequenceTransformer` | Max over residue tokens (slot 0 excluded) | `Linear(D, 48)` → ReLU → `Linear(48, 1)` | logit (B,) |
| `DenseClassifier` *(no encoder)* | — | Slot-0 directly on frozen embeddings | Dropout → Linear(D, D) → Tanh → Dropout → Linear(D, 1) | logit (B,) |

Max-pooling makes the head sensitive to the single most LLPS-indicative local region — a sensible inductive bias for phase separation, which is often driven by short compositionally biased motifs rather than global structure. The slot-0 pooling instead relies on the encoder to compress everything into one summary vector, and pays for it with a strictly linear read-out. `DenseClassifier` is included in the same file as the no-encoder control; its architecture and benchmark role are covered in [Single-Modality Baseline Classifiers](12-single-modality-baseline-classifiers).

Sources: [model.py](src/models/model.py#L33-L41), [model.py](src/models/model.py#L79-L84), [model.py](src/models/model.py#L114-L153), [model.py](src/models/model.py#L146-L152), [model.py](src/models/model.py#L162-L171), [attention.py](src/models/attention.py#L62-L69)

## Class and Module Interaction Map

The downstream encoder is a shared building block wired into different model families. The dependency graph below shows how the pieces interlock: model classes own an embedding wrapper plus one or more `SequenceTransformer` instances, the trainer is model-agnostic, and the shell-script pipelines per experiment family instantiate the same classes with different YAML configs.

```mermaid
classDiagram
    class get_sqn_embed_model {
        <<embed_seq.py>>
        frozen PLM wrapper
    }
    class SequenceTransformer {
        <<attention.py>>
        +PositionalEmbedding pos_embed
        +TransformerEncoder transformer_encoder
        +forward(x, attention_mask)
    }
    class TransformerClassifier {
        <<model.py>>
        +embed_model
        +encoder
        +classifier Linear(D,1)
    }
    class MaxPoolClassifier {
        <<model.py>>
        +encoder
        +pool AdaptiveMaxPool1d
    }
    class EnsembleClassifier {
        <<model_ensemble.py>>
        +encoder1 SequenceTransformer
        +encoder2 SequenceTransformer
    }
    class train {
        <<trainer.py>>
        +save_partial_model()
    }
    TransformerClassifier *-- get_sqn_embed_model
    TransformerClassifier *-- SequenceTransformer
    MaxPoolClassifier *-- get_sqn_embed_model
    MaxPoolClassifier *-- SequenceTransformer
    EnsembleClassifier *-- get_sqn_embed_model
    EnsembleClassifier *-- "2" SequenceTransformer
    train ..> TransformerClassifier : trains, saves partial state_dict
```

Checkpoint hygiene is where this design pays off. `trainer.py` defines `SQN_EMBED_MODEL_PARTS = ('embed_model.model', 'embed_model1.model', 'embed_model2.model')` and strips every key with those prefixes before saving. The result: a trained checkpoint contains only the positional-embedding buffers, the transformer encoder weights, and the classifier head — a few megabytes instead of gigabytes, with no duplicate copies of the backbone. At load time, scripts re-instantiate the full model (pulling the backbone from the local cache or hub) and call `load_state_dict(..., strict=False)`, which silently skips the absent backbone keys.

Sources: [trainer.py](src/utils/trainer.py#L5-L17), [trainer.py](src/utils/trainer.py#L48-L54), [model_ensemble.py](src/models/model_ensemble.py#L45-L58), [train.py](src/scripts/train.py#L103-L105)

## Training Behavior and Reference Hyperparameters

Gradient flow during training is governed entirely by the forward pass of the classifier class, not by optimizer groups: because embeddings are computed under `torch.no_grad()` and then `.detach()`ed, `optimizer.step()` only ever moves the encoder and head. The training loop is the minimal standard recipe — `model.zero_grad()`, forward, `BCEWithLogitsLoss`, `loss.backward()`, `optimizer.step()` — with Adam configured over `classifier.parameters()`.

The reference configuration for the ESM2-650M single-modality variant shows the tuned operating point for this encoder:

| Config key | Value | Interpretation |
|---|---|---|
| `sqn_embed_model` / `sqn_embed_dim` | `esm2_650m` / `1280` | Frozen backbone and its token width |
| `n_layer` / `n_head` | `1` / `4` | A single transformer block, 4 heads of width 320 |
| `feedforward_dim` | `1280` | FFN hidden width equal to token width |
| `dropout` | `0.6` | Aggressive regularization of the only trainable attention stack |
| `epochs` / `batch_size` | `4` / `64` | Short schedule, enabled by the frozen backbone |
| `lr` / `weight_decay` / `seed` | `1e-4` / `0` / `1` | Plain Adam, no L2 penalty |

The pattern here is instructive: the trainable stack is kept *shallow* (one layer) but *heavily regularized* (dropout 0.6, the highest in the repository's configs). With a frozen 650M-parameter backbone supplying rich features, the downstream encoder's job is adaptation, not representation learning — so capacity is spent on one wide attention pass rather than depth, and dropout guards against the small training set overfitting the only flexible layers. Evaluation instantiates the identical classes from the same config schema (`n_layer`, `n_head`, `feedforward_dim`), which is what allows checkpoints to load strictly by architecture match.

Sources: [train.py](src/scripts/train.py#L91-L113), [trainer.py](src/utils/trainer.py#L21-L55), [train_config.yml](src/experiments/esm2/train_config.yml#L24-L45), [test.py](src/scripts/test.py#L58-L70)

## Reuse Across Model Families

The same `SequenceTransformer` class serves three distinct pipelines, which is the clearest evidence of its role as a standardized adapter:

| Pipeline | File | Encoder usage |
|---|---|---|
| Single-modality (ESM2 / SaProt / ESM C) | `model.py` | One encoder per backbone modality |
| Sequence-pair ensemble (ESM2 + SaProt) | `model_ensemble.py` | Two independent encoders (`encoder1`, `encoder2`), one per modality, fused afterward by cross-attention |
| Mutagenesis / critical-region scoring | `utils/window.py` | Consumes the ensemble model unchanged through `model(...)` calls on sliding windows |

Note the deliberate exclusion: the FINCHES interaction-map CNN pipeline (`IntermapClassifier`) does **not** use this encoder at all — it operates on `(B, L, L)` force-field maps with a convolutional architecture, a fundamentally different tokenization of the protein. The ensemble fusion mechanics between the two encoders (query/key/value roles, residual fusion) are covered in [Cross-Attention Sequence-Structure Fusion](9-cross-attention-sequence-structure-fusion), and the CNN alternative in [Interaction Map CNN Encoder](10-interaction-map-cnn-encoder).

Sources: [model_ensemble.py](src/models/model_ensemble.py#L9-L58), [model_ensemble.py](src/models/model_ensemble.py#L85-L95), [model_intermap.py](src/models/model_intermap.py#L7-L34), [window.py](src/utils/window.py#L211-L221)

## Attention Introspection API

`SequenceTransformer.forward` carries an `output_attentions: bool = False` flag: when True, it clears `self.encoder_weights`, runs the encoder, and returns `(x, self.encoder_weights)` — and the docstring of `TransformerClassifier.forward` likewise advertises per-layer `(L, L)` attention matrices as an optional second return value. However, across every model file examined (`attention.py`, `model.py`, `model_ensemble.py`), nothing registers the forward hooks that would populate `encoder_weights`; the current implementation returns an empty list. Treat this as scaffolding for a planned interpretability feature rather than a working API: attention-based residue attribution is not currently part of any active pipeline, and the residue-level analyses that *do* run today (`compute_critical_region`, `compute_mutagenesis`) use pure prediction-delta scoring through the sliding-window utilities instead.

Sources: [attention.py](src/models/attention.py#L46-L47), [attention.py](src/models/attention.py#L74-L77), [model.py](src/models/model.py#L60-L70), [window.py](src/utils/window.py#L211-L241)

## Summary

The downstream transformer encoder is a study in disciplined minimalism: unmodified `nn.TransformerEncoder` blocks, fixed sinusoidal positions, an explicit inverted padding mask, and a training/inference fastpath toggle. All architectural opinion lives at the boundaries — which token position is pooled, how aggressively dropout regularizes the single trainable layer, and which weights get stripped from checkpoints. Understanding those contracts is sufficient to extend the encoder (deeper stacks, learned positions, enabled CLS tokens) without breaking any consumer, from single-modality classifiers to the dual-encoder ensemble.

For continued reading, the natural progression is: the fusion layer built on top of two of these encoders in [Cross-Attention Sequence-Structure Fusion](9-cross-attention-sequence-structure-fusion), the no-encoder ablation baseline in [Single-Modality Baseline Classifiers](12-single-modality-baseline-classifiers), the full rationale for keeping backbones frozen in [Frozen Backbone Training Strategy](16-frozen-backbone-training-strategy), and the sliding-window analyses that consume these models residue-by-residue in [Sliding Window Critical Region Profiling](13-sliding-window-critical-region-profiling).
