

This page maps the end-to-end architecture of LLPS_Predict — how frozen protein foundation models, a lightweight trainable head stack, and a config-driven orchestration layer combine to predict liquid-liquid phase separation (LLPS) propensity. It is the architectural anchor for the Deep Dive section: every subsequent page zooms into one of the layers documented here. The evidence presented is drawn directly from the source tree; no behavior is described that cannot be traced to code.

Sources: [README.md](README.md#L1-L3), [src/models/model.py](src/models/model.py#L1-L6)

## The Central Design Decision: Frozen Backbones, Trainable Heads

LLPS_Predict is built on a single, pervasive pattern: **protein foundation models are used exclusively as frozen embedding providers, and all learning happens in small task-specific heads**. Every classifier's forward pass runs its backbone under `eval()` inside `torch.no_grad()`, then explicitly `.detach()`s the returned embeddings before they reach the encoder head — three redundant layers of guarantee that no gradient ever flows into an ESM2, ESMC, ESM3, or SaProt checkpoint. This is visible uniformly across the single-modality models and all ensemble variants.

Sources: [model.py](src/models/model.py#L72-L77), [model_ensemble.py](src/models/model_ensemble.py#L76-L84)

The consequence is deliberate and economical: **only head parameters are trained and checkpointed**. The trainer filters the state dict with `SQN_EMBED_MODEL_PARTS = ('embed_model.model', 'embed_model1.model', 'embed_model2.model')`, so a shipped checkpoint like `ensemble_baseline_h4_l1.pth` contains only the transformer encoder, cross-attention, and classifier weights — the 650M-parameter backbone is rehydrated from HuggingFace at load time. The four released checkpoints (Ensemble, Ensemble_Driver, Ensemble_Partner, Ensemble Critical Region) therefore stay small despite riding on large foundation models.

> [!TIP]
> When resuming training, `train.py` loads the checkpoint with `strict=False` precisely because the state dict is partial — the backbone keys are absent by design. If you add a new frozen encoder, its parameters will be silently excluded from checkpoints unless you also extend `SQN_EMBED_MODEL_PARTS` in `trainer.py`.

Sources: [trainer.py](src/utils/trainer.py#L5-L17), [train.py](src/scripts/train.py#L103-L105), [README.md](README.md#L27-L30)

## System Flow: One Pipeline, Many Degenerate Cases

The architecture is best understood as a single fusion pipeline of which all other models are simplified variants. The full pipeline feeds three modality branches — an amino-acid sequence encoder (ESM2), a structure-aware sequence encoder (SaProt 3Di tokens), and a FINCHES force-field interaction map — into a shared head stack, and collapses to a single branch for baseline models.

```mermaid
flowchart TB
    CSV["data/*.csv<br/>Sequence / SaProtSeq / Label"]
    DS["LLPSDataset<br/>+ seq_transform hook"]
    FF["FINCHES force-field transform<br/>L×L intermap tensor"]
    E1["Frozen ESM2 encoder<br/>eval() + no_grad + detach"]
    E2["Frozen SaProt encoder<br/>eval() + no_grad + detach"]
    CNN["IntermapEmbed CNN<br/>(trainable, NOT detached)"]
    S1["SequenceTransformer → x1"]
    S2["SequenceTransformer → x2"]
    CA["Cross-attention<br/>query=x2, key=value=x1"]
    RES["Residual fusion<br/>x1 ← x1 + attn_output"]
    CLS["Index-0 pooling → Linear → logits"]
    MET["predictor.py → sigmoid probs<br/>metrics.py: AUROC/PRAUC/MCC/F1"]

    CSV --> DS
    DS --> E1
    DS --> E2
    DS -->|transform| FF
    FF --> CNN
    E1 -->|B×L×D detached| S1
    E2 -->|B×L×D detached| S2
    S1 --> CA
    S2 --> CA
    CA --> RES --> CLS
    CNN -->|B×D| CLS
    CLS --> MET
```

To read this diagram: solid boxes are modules, arrows are tensor hand-offs with shapes annotated where they matter. The `B×L×D` tensors (batch × length × embedding-dim) flow from frozen encoders into the trainable `SequenceTransformer`; the CNN branch emits a pooled `B×D` vector instead. Single-modality baselines (`TransformerClassifier`, `IntermapClassifier`) simply omit the second branch; the two-encoder ensemble omits the CNN branch. The superset shown here is `EnsembleIntermapClassifier2`.

Sources: [model_ensemble.py](src/models/model_ensemble.py#L225-L250), [model.py](src/models/model.py#L60-L84), [predictor.py](src/utils/predictor.py#L7-L29)

## Repository Layout as Architectural Layers

The directory tree mirrors the runtime pipeline one-to-one. `loaders` produces raw inputs, `models` owns both frozen encoders and trainable heads, `utils` provides framework-agnostic loops and analysis primitives, `scripts` composes them behind a uniform CLI, and `experiments` pins one `.sh`/`.yml` pair per study.

| Layer | Path | Responsibility | Key Modules |
|---|---|---|---|
| Data | `src/loaders/` | CSV → PyTorch Dataset with transform hooks | `dataset.py`, `dataset_pair.py`, `dataset_triplet.py` |
| Encoders | `src/models/` | Frozen foundation-model wrappers + intermap CNN | `embed_seq.py`, `embed_intermap.py` |
| Heads | `src/models/` | Transformer encoder, fusion, classifiers | `attention.py`, `model.py`, `model_ensemble.py`, `model_intermap.py` |
| Primitives | `src/utils/` | Train/predict loops, metrics, sliding window, FINCHES bridge | `trainer.py`, `predictor.py`, `metrics.py`, `window.py`, `force_field.py` |
| Entry points | `src/scripts/` | YAML-configured train/test CLI per architecture | `train.py`, `test.py`, `train_ensemble.py`, … |
| Studies | `src/experiments/` | One shell script + config trio per experiment | `ensemble/`, `esm2/`, `saprot/`, `clinvar/`, … |

Sources: [README.md](README.md#L41-L55)

## Encoder Layer: A Factory, Not a Zoo

All sequence/structure encoders are reached through one factory, `get_sqn_embed_model`, which dispatches on the model-name **prefix**: `esmc_*` → `ESMC_Embed`, `esm3_*` → `ESM3_Embed`, `esm2_*` → `ESM2_Embed`, and — notably — `saprot_*` → `ESM2_Embed` as well. This works because SaProt is an ESM2 fine-tuned on intertwined amino-acid/3Di-token sequences: it shares the HuggingFace `AutoModel` interface, differing only in its input token format (structure tokens interleaved with `#` as a low-confidence placeholder). Adding a new backbone therefore means adding one map entry and one path string, not a new wrapper class.

> [!TIP]
> First-time online loads are side-effect-cached: each wrapper saves the downloaded backbone to `checkpoints/foundation_models/<name>.pth`, so `checkpoints/download_ckpts.sh` only seeds project weights while foundation models materialize lazily on first use.

Sources: [embed_seq.py](src/models/embed_seq.py#L318-L331), [embed_seq.py](src/models/embed_seq.py#L15-L36), [model_ensemble.py](src/models/model_ensemble.py#L271-L272)

The selectable encoder catalog spans 320–1536 embedding dimensions:

| Model Name | Family | Embedding Dim | Notes |
|---|---|---|---|
| `esm2_8m` / `35m` / `150m` / `650m` | ESM2 (HF) | 320 / 480 / 640 / 1280 | AA-sequence tokens |
| `saprot_35m` / `saprot_650m` | SaProt (HF, ESM2 class) | 480 / 1280 | AA+3Di intertwined tokens |
| `esmc_300m` / `esmc_600m` | ESM Cambrian (ESM SDK) | 960 / 1152 | `LogitsConfig` embeddings |
| `esm3_sm` | ESM3 (ESM SDK) | 1536 | `forward_and_sample` API |

Sources: [model.py](src/models/model.py#L162-L171), [embed_seq.py](src/models/embed_seq.py#L340-L349)

## The Downstream Head: SequenceTransformer

The trainable head over frozen embeddings is a compact `SequenceTransformer`: sinusoidal positional embedding (capped at 6000 tokens) followed by a configurable `nn.TransformerEncoder` stack, with the padding mask inverted into `src_key_padding_mask`. Classification pools the encoded output at **index 0**, treating the language model's leading BOS token as the [CLS] summary vector before a `Linear(D, 1)` binary head. One implementation subtlety: a learnable `cls_token` parameter is declared, but the code that prepends it is currently commented out — the class relies on the backbone's own leading token instead.

Sources: [attention.py](src/models/attention.py#L29-L79), [attention.py](src/models/attention.py#L62-L69), [model.py](src/models/model.py#L80-L84)

## Fusion Layer: Three Ensemble Patterns

The ensembles differ in *how* modalities meet, and this is the most consequential architectural distinction in the codebase:

```mermaid
flowchart LR
    subgraph A["Pattern 1 — Cross-Attention Residual<br/>EnsembleClassifier (ESM2 + SaProt)"]
        x1["x1 (encoder1)"] -->|"key, value"| CA1["MultiheadAttention"]
        x2["x2 (encoder2)"] -->|"query"| CA1
        CA1 -->|"x1 ← x1 + attn"| C1["Linear(D, 1)"]
    end
    subgraph B["Pattern 2 — Additive<br/>EnsembleIntermapClassifier (ESM2 + FINCHES)"]
        cls["index-0 of x1"] -->|"+="| C2["Linear(D, 1)"]
        cnn["IntermapEmbed CNN<br/>(trainable)"] -->|"+="| C2
    end
    subgraph C["Pattern 3 — Concatenated<br/>EnsembleIntermapClassifier2 (ESM2 + SaProt + FINCHES)"]
        res2["cross-attention residual → index-0"] -->|"cat(2D)"| C3["Linear(2D, 1)"]
        cnn2["IntermapEmbed CNN<br/>(trainable)"] -->|"cat(2D)"| C3
    end
```

Pattern 1 fuses sequence and structure *token-by-token* via `nn.MultiheadAttention(query=x2, key=x1, value=x1)` plus a residual sum, then reads index 0. Pattern 2 fuses *late and coarsely*: the CNN's pooled `B×D` vector is simply added to the sequence model's pooled vector. Pattern 3 combines both — cross-attention between the two PLM branches, then **concatenation** (not addition) with the CNN embedding, which doubles the classifier input width to `2*embedding_dim`. All three released checkpoint families map onto these patterns (`ensemble_*`, the additive variant, and the concatenated variant correspond to the three `train_ensemble*` scripts).

Sources: [model_ensemble.py](src/models/model_ensemble.py#L85-L95), [model_ensemble.py](src/models/model_ensemble.py#L145-L163), [model_ensemble.py](src/models/model_ensemble.py#L225-L250), [model_ensemble.py](src/models/model_ensemble.py#L213-L217)

A second asymmetry matters for training: the FINCHES CNN branch runs in `train()` mode and its output is **not** detached (the detach lines are commented out), making it the only encoder in the system that learns end-to-end. The lightweight 3-conv-block CNN (`Conv2d 1→16→32→64`, adaptive average pool, `Linear 64→256→D`) is cheap enough to co-train while the 650M-parameter PLMs stay frozen.

Sources: [model_ensemble.py](src/models/model_ensemble.py#L148-L153), [embed_intermap.py](src/models/embed_intermap.py#L20-L42)

## Orchestration Layer: Config + CLI + Experiment Folders

Every entry point in `src/scripts/` follows one contract: a required `--config` YAML file, optional CLI flags (`--data_path`, `--batch_size`, `--dropout`, `--epochs`, `--lr`, `--weight_decay`) that override the YAML, then a straight-line composition of `LLPSDataset → DataLoader → Classifier → Adam + BCEWithLogitsLoss → trainer.train()`. The `src/experiments/<name>/` folders pin the exact configuration per study — e.g., `ensemble/train_config.yml` selects `esm2_650m` + `saprot_650m` with `n_layer: 1`, `n_head: 4` (hence the `h4_l1` checkpoint suffix), `dropout: 0.6`, and writes to `checkpoints/trained_models/`.

Sources: [train.py](src/scripts/train.py#L27-L45), [train.py](src/scripts/train.py#L81-L113), [train_config.yml](src/experiments/ensemble/train_config.yml#L25-L52)

Evaluation closes the loop symmetrically: `predictor.py` runs a `torch.no_grad()` test loop emitting sigmoid probabilities, and `metrics.py` reports AUROC, PRAUC, MCC, and F1 at a 0.5 decision threshold plus classification report and confusion matrix.

Sources: [predictor.py](src/utils/predictor.py#L7-L29), [metrics.py](src/utils/metrics.py#L13-L38)

## Data Flow: From CSV Rows to Residue-Level Profiles

The data layer is deliberately thin. `LLPSDataset` wraps a CSV via pandas and returns `(sequence, label)` pairs, delegating all modality-specific heavy lifting to an injected `seq_transform` callable — this is exactly how the FINCHES branch plugs in: `force_field_transform_factory` builds an `Mpipi_frontend` intermap from `intermolecular_idr_matrix`, replaces unknown residues `X→G`, and resizes the `L×L` matrix to a fixed tensor. `dataset_pair.py` and `dataset_triplet.py` extend the same idea to the two- and three-input ensemble models.

Sources: [dataset.py](src/loaders/dataset.py#L6-L35), [force_field.py](src/utils/force_field.py#L9-L20)

The same `(sequence, label)` substrate powers residue-level analysis through `window.py`: a 21-residue sliding window (`WINDOW_SIZE = 21`) is swept across a sequence — with a 2× token stride for SaProt's intertwined format — so each residue's local context can be classified independently, enabling the critical-region and mutagenesis workflows built on the ensemble checkpoint.

Sources: [window.py](src/utils/window.py#L6-L46), [README.md](README.md#L36-L40)

## Architectural Invariants

Across every model variant, four properties hold constant and constitute the system's contract: (1) PLM backbones are frozen and detached; (2) checkpoints contain head weights only; (3) all classification is binary via a single logit and `BCEWithLogitsLoss`, applied in a staged pipeline (LLPS vs. non-LLPS first, then driver vs. partner roles); (4) every architecture is reachable through the same config-driven script contract. Any new model you add should preserve all four to remain compatible with the trainer, predictor, and released checkpoints.

Sources: [model_ensemble.py](src/models/model_ensemble.py#L1-L4), [README.md](README.md#L27-L30), [trainer.py](src/utils/trainer.py#L5-L17)

## Where to Go Next

This page is the map; the Deep Dive section is the territory. The natural progression follows the data's path through the pipeline: start with the encoders — [Protein Language Model Embedding Wrappers](6-protein-language-model-embedding-wrappers), [SaProt Structure-Aware 3Di Sequences](7-saprot-structure-aware-3di-sequences), and [FINCHES Force-Field Interaction Maps](8-finches-force-field-interaction-maps) — then descend into the heads with [Cross-Attention Sequence-Structure Fusion](9-cross-attention-sequence-structure-fusion), [Interaction Map CNN Encoder](10-interaction-map-cnn-encoder), [Downstream Transformer Encoder Design](11-downstream-transformer-encoder-design), and [Single-Modality Baseline Classifiers](12-single-modality-baseline-classifiers). For the analysis machinery built on top, continue with [Sliding Window Critical Region Profiling](13-sliding-window-critical-region-profiling) and [Mutagenesis Delta-LLPS Scoring](14-mutagenesis-delta-llps-scoring), and finish with the operational layer in [Dataset Loaders and Pair Inputs](15-dataset-loaders-and-pair-inputs), [Frozen Backbone Training Strategy](16-frozen-backbone-training-strategy), [Experiment Configs and Shell Pipelines](17-experiment-configs-and-shell-pipelines), and [Evaluation Metrics and Test Loops](18-evaluation-metrics-and-test-loops).
