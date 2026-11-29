

This page documents the central fusion mechanism of LLPS_Predict: how sequence-modality embeddings and structure-modality embeddings are combined inside a single trainable classifier before binary LLPS prediction. The fusion logic lives in `src/models/model_ensemble.py`, which defines three variants — token-level **cross-attention fusion**, vector-level **additive fusion**, and **cross-attention + concatenation** fusion. We cover the architectural contracts, the exact attention directionality, trainability boundaries, and the configuration surface exposed to training scripts. Details of the underlying encoders (PLM wrappers, SaProt 3Di encoding, the interaction-map CNN) and the downstream self-attention transformer are intentionally deferred to their dedicated pages and referenced via catalog links.

## Architectural Hypothesis: Why Cross-Attention at the Token Level

Both branches of the fusion model produce token-aligned representations of the same protein: an amino-acid sequence embedded by a protein language model, and a structure-aware sequence embedded by a second foundation model. Because these two token grids are positionally aligned (same protein, same length after tokenization), the repository fuses them with a single `nn.MultiheadAttention` layer where one modality's tokens form the query stream and the other's tokens form the key/value stream, followed by a **residual addition** back into the sequence branch. This lets every structure token decide, per head, which sequence tokens are informative — a strictly richer interaction than late vector averaging, while keeping only one extra attention layer in the trainable parameter budget.

Sources: [model_ensemble.py](/src/models/model_ensemble.py#L12-L64), [model_ensemble.py](/src/models/model_ensemble.py#L85-L95)

```mermaid
flowchart LR
    A["AA sequence<br/>(Sequence)"] --> B["PLM 1<br/>e.g. ESM2, frozen"]
    C["3Di sequence<br/>(SaProtSeq)"] --> D["PLM 2<br/>e.g. SaProt, frozen"]
    B -->|"embeddings1"| E["Self-Attn<br/>Encoder 1"]
    D -->|"embeddings2"| F["Self-Attn<br/>Encoder 2"]
    E -->|"key, value = x1"| G["Cross-Attention<br/>nn.MultiheadAttention"]
    F -->|"query = x2"| G
    G -->|"attn_output"| H["Residual fusion<br/>x1 = x1 + attn_output"]
    E -->|"x1"| H
    H -->|"CLS slot x1[:, 0, :]"| I["Linear classifier"]
    I --> J["Logits (B,)"]
```

The prerequisite for reading this diagram: each `SequenceTransformer` is the self-attention encoder documented in [Downstream Transformer Encoder Design](11-downstream-transformer-encoder-design); each PLM block is one of the wrappers from [Protein Language Model Embedding Wrappers](6-protein-language-model-embedding-wrappers) or [SaProt Structure-Aware 3Di Sequences](7-saprot-structure-aware-3di-sequences).

## The Core Class: `EnsembleClassifier`

`EnsembleClassifier` composes two frozen embedding wrappers (`embed_model1`, `embed_model2`), two independent `SequenceTransformer` encoders of identical hyperparameters, one cross-attention layer, and a single linear binary head. The constructor accepts the two embedding-model names plus the shared `embedding_dim`, `num_layers`, `num_heads`, `dim_feedforward`, and `dropout`; crucially, both branches must project to the same `embedding_dim` because the cross-attention layer's `embed_dim` is that single shared dimension.

Sources: [model_ensemble.py](/src/models/model_ensemble.py#L12-L64), [model_ensemble.py](/src/models/model_ensemble.py#L45-L62)

The forward pass enforces three invariants worth internalizing. First, both embedding wrappers run under `eval()` and `torch.no_grad()`, and their outputs are explicitly `.detach()`ed — the foundation models contribute fixed features, never gradients. Second, the two encoders process their own attention masks independently, so variable-length batching works per modality. Third, the fusion is a one-line residual: `attn_output` computed with `query=x2, key=x1, value=x1` is added back onto `x1`, and only the first token of the fused sequence feeds the classifier.

```python
attn_output, _ = self.cross_attention(query=x2, key=x1, value=x1)
x1 = x1 + attn_output   # residual fusion
cls_output = x1[:, 0, :]  # (B, D)
logits = self.classifier(cls_output).squeeze(-1)
```

Sources: [model_ensemble.py](/src/models/model_ensemble.py#L74-L95)

> [!TIP]
> Read the fusion direction carefully: the code passes `query=x2, key=x1, value=x1`, so the **structure branch (SaProt) queries the sequence branch (ESM2)**, and the attention result is residually written into the sequence branch `x1` whose CLS slot is then classified. The inline comment "enc1 attends to enc2" describes the information flow (sequence features flow into the fused representation), not the QKV wiring — trust the code over the comment.

> [!TIP]
> The `[CLS]` token used for classification is *not* the learnable `cls_token` parameter defined in `SequenceTransformer` — the prepending code is commented out in the encoder, so `x[:, 0, :]` is actually the foundation model's BOS-token output passing through the downstream transformer. See [attention.py](/src/models/attention.py#L31-L36) and [attention.py](/src/models/attention.py#L61-L66).

## Three Fusion Variants and When Each Applies

`model_ensemble.py` implements a progression of fusion designs, all sharing the frozen-backbone contract:

| Class | Modalities | Fusion mechanism | Classifier input | Trainable beyond encoders |
|---|---|---|---|---|
| `EnsembleClassifier` | 2 sequence models (e.g. ESM2 + SaProt) | Token-level cross-attention + residual add onto `x1` | `Linear(embedding_dim, 1)` on CLS slot | Cross-attention only |
| `EnsembleIntermapClassifier` | 1 sequence model + FINCHES intermap CNN | **Additive**: CNN vector (pooled) added to CLS embedding | `Linear(embedding_dim, 1)` | CNN (`embed_model2`, kept in `.train()` mode) |
| `EnsembleIntermapClassifier2` | 2 sequence models + intermap CNN | Cross-attention fusion **then vector concatenation** | `Linear(2*embedding_dim, 1)` on concat | Cross-attention + CNN (`embed_model3`) |

The additive variant bypasses token-level interaction entirely: the intermap is compressed to a single vector by `IntermapEmbed` (documented in [Interaction Map CNN Encoder](10-interaction-map-cnn-encoder)) and added to the sequence branch's CLS vector before the linear head. The triple variant runs the same cross-attention as `EnsembleClassifier`, then widens the head to accept the CNN embedding concatenated along the feature dimension.

Sources: [model_ensemble.py](/src/models/model_ensemble.py#L98-L163), [model_ensemble.py](/src/models/model_ensemble.py#L166-L250), [model_ensemble.py](/src/models/model_ensemble.py#L212-L217)

```mermaid
flowchart TB
    A["Sequence"] --> B["PLM 1 (frozen)"] --> C["Encoder 1"]
    D["3Di sequence"] --> E["PLM 2 (frozen)"] --> F["Encoder 2"]
    C -->|"key, value"| G["Cross-Attention"]
    F -->|"query"| G
    G --> H["Residual add to x1"] --> I["CLS vector (B, D)"]
    J["AA sequence"] --> K["FINCHES intermap<br/>(L, L)"] --> L["IntermapEmbed CNN<br/>(trainable)"] --> M["Vector (B, D)"]
    I --> N["torch.cat → (B, 2D)"]
    M --> N
    N --> O["Linear(2D, 1) → logits"]
```

A pattern-level comparison of the three mechanisms, grounded strictly in the code:

| Pattern | Interaction granularity | Strengths | Limitations visible in code |
|---|---|---|---|
| Cross-attention + residual | Token × token, learned per head | Position-aware modality mixing; single extra attention layer | Direction fixed at QKV wiring time; one layer only |
| Additive vector fusion | Single vector | Minimal parameters; CNN end-to-end trainable | No positional interaction; assumes CLS vector and CNN vector live in compatible spaces |
| Cross-attention + concat | Token × token, then feature concat | Combines fine-grained and global signals; wider head | Head sees a detached concat (`.detach()` on `cls_output` at L247); two attention masks reused across branches |

Sources: [model_ensemble.py](/src/models/model_ensemble.py#L155-L162), [model_ensemble.py](/src/models/model_ensemble.py#L241-L249)

## Module Interaction and Data Flow

The fusion models never see raw tensors alone; they consume tuple-packed batches produced by a pair dataset and are driven by a generic trainer that unpacks `batch[:-1]` as model inputs. This contract is what lets the same `train()` loop serve single, pair, and triple-input models without modification.

Sources: [dataset_pair.py](/src/loaders/dataset_pair.py#L6-L45), [trainer.py](/src/utils/trainer.py#L21-L41)

```mermaid
flowchart TB
    CSV["CSV: Sequence / SaProtSeq / Label"] --> DS["LLPSDatasetPair<br/>(seq1, seq2, label)"]
    DS --> DL["DataLoader"]
    DL --> TR["train()<br/>utils/trainer.py"]
    TR -->|"x = batch[:-1]; model(*x)"| M["EnsembleClassifier<br/>model_ensemble.py"]
    M --> W1["embed_seq wrappers<br/>(frozen, no_grad)"]
    M --> W2["IntermapEmbed<br/>(variant-dependent)"]
    M --> AT["SequenceTransformer<br/>attention.py"]
    TR --> CKPT["save_partial_model<br/>strips embed_model*.model keys"]
    M -->|"logits"| LOSS["BCEWithLogitsLoss"]
```

Two interaction details deserve precision. The dataset yields raw strings for both modalities (with optional transforms), and the trainer converts only non-string leaves to device tensors — this is why string sequences pass straight into `EnsembleClassifier.forward(sequence_list1, sequence_list2)`. Loss is `BCEWithLogitsLoss` over squeezed logits of shape `(B,)`, applied identically across all three fusion variants.

Sources: [trainer.py](/src/utils/trainer.py#L29-L41), [train_ensemble.py](/src/scripts/train_ensemble.py#L114-L128)

## Trainability Boundary: Frozen Backbones by Construction

The fusion models freeze their foundation-model branches **structurally**, not through optimizer flags. Every wrapper call is wrapped in `self.embed_model*.eval()` plus `torch.no_grad()`, outputs are `.detach()`ed, and the checkpoint saver filters out any state-dict key starting with `embed_model.model`, `embed_model1.model`, or `embed_model2.model` via `SQN_EMBED_MODEL_PARTS`. Consequently, saved checkpoints contain only the downstream encoders, the cross-attention layer, the classifier, and (for the CNN variants) the small interaction-map CNN — which is why checkpoint files remain small and resumable with `strict=False`.

Sources: [trainer.py](/src/utils/trainer.py#L5-L17), [trainer.py](/src/utils/trainer.py#L48-L55), [model_ensemble.py](/src/models/model_ensemble.py#L76-L84), [train_ensemble.py](/src/scripts/train_ensemble.py#L104-L107)

This mirrors the strategy described in [Frozen Backbone Training Strategy](16-frozen-backbone-training-strategy); the fusion-specific consequence is that all learning pressure concentrates on the two self-attention encoders, the single cross-attention layer, and the linear head. The reference configuration allocates a high dropout of `0.6` precisely because these are the only layers that can overfit the training split.

## Configuration Surface

Training is driven by YAML configs plus optional CLI overrides, instantiated directly into `EnsembleClassifier`. The reference experiment (`src/experiments/ensemble`) uses ESM2-650M and SaProt-650M at a shared 1280-dim projection:

| Parameter | Default (ensemble) | Role in fusion |
|---|---|---|
| `sqn_embed_model1` / `sqn_embed_model2` | `esm2_650m` / `saprot_650m` | Branch 1 = queries' key/value source; branch 2 = query source |
| `sqn_embed_dim` | `1280` | Must match both PLM output dims and cross-attention `embed_dim` |
| `n_layer` / `n_head` | `1` / `4` | Depth/heads of each `SequenceTransformer` and the cross-attention layer |
| `feedforward_dim` | `1280` | FFN width inside each encoder |
| `dropout` | `0.6` | Encoder + cross-attention dropout |
| `batch_size` / `lr` / `epochs` | `16` / `0.0001` / `4` | Training schedule |
| `checkpoint_path` | `checkpoints/trained_models/ensemble_baseline_h4_l1.pth` | Partial checkpoint (no backbone weights) |

Sources: [train_config.yml](/src/experiments/ensemble/train_config.yml#L25-L53), [train_ensemble.py](/src/scripts/train_ensemble.py#L26-L59)

The parallel experiment directories map one-to-one onto the fusion variants: `esm2intermapcnn` trains `EnsembleIntermapClassifier` (columns `Sequence` + `Sequence`, the second feeding the CNN), and `esm2saprotintermapcnn` trains `EnsembleIntermapClassifier2` (columns `Sequence` + `SaProtSeq` + `Sequence`). The checkpoint naming convention `*_h4_l1.pth` encodes the heads/layers of the downstream attention stack.

Sources: [train_config.yml](/src/experiments/esm2intermapcnn/train_config.yml#L7-L15), [train_config.yml](/src/experiments/esm2saprotintermapcnn/train_config.yml#L7-L15), [train_config.yml](/src/experiments/esm2saprotintermapcnn/train_config.yml#L52-L55)

The `__main__` block of `model_ensemble.py` doubles as a live reference for legal embedding-model pairings and their dims — any two models whose output dims equal `embedding_dim` can be fused, including ESMC/ESM3 variants listed there.

Sources: [model_ensemble.py](/src/models/model_ensemble.py#L253-L293)

## Where to Go Next

- To understand what happens inside each branch before fusion, read [Downstream Transformer Encoder Design](11-downstream-transformer-encoder-design) and [Interaction Map CNN Encoder](10-interaction-map-cnn-encoder).
- For how the two modalities' inputs are produced, see [Protein Language Model Embedding Wrappers](6-protein-language-model-embedding-wrappers) and [SaProt Structure-Aware 3Di Sequences](7-saprot-structure-aware-3di-sequences); the pair/triple dataset contracts are detailed in [Dataset Loaders and Pair Inputs](15-dataset-loaders-and-pair-inputs).
- For how the fusion checkpoints are evaluated and ensembled downstream, continue to [Single-Modality Baseline Classifiers](12-single-modality-baseline-classifiers), [Evaluation Metrics and Test Loops](18-evaluation-metrics-and-test-loops), and [Experiment Configs and Shell Pipelines](17-experiment-configs-and-shell-pipelines).