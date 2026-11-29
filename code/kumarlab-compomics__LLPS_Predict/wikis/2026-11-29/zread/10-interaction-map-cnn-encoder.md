

This page explains the **Interaction Map CNN Encoder** — the structure-modality pathway of LLPS_Predict that converts FINCHES force-field interaction maps into predictive embeddings. It covers the core `IntermapEmbed` CNN backbone, the standalone `IntermapClassifier` variant, the ensemble fusion classes that combine interaction maps with frozen protein language models (PLMs), and the data transformation pipeline that produces the CNN's fixed-size tensor inputs. For the upstream map-generation mathematics, see [FINCHES Force-Field Interaction Maps](8-finches-force-field-interaction-maps); for the sequence-side fusion counterpart, see [Cross-Attention Sequence-Structure Fusion](9-cross-attention-sequence-structure-fusion).

## Architectural Role in the Prediction Stack

The Interaction Map CNN Encoder is the only component in the repository that learns directly from **2D spatial representations** of protein interactions rather than token sequences. It serves two distinct roles depending on the model class that instantiates it: as a complete standalone binary classifier (output dimension of 1), or as a trainable projection head that compresses interaction maps into a 1280-dimensional vector for fusion with PLM embeddings. This dual role is achieved through a single parameterized design — the `IntermapEmbed` base class accepts an `output_dim` argument, and the classifier simply specializes it to `output_dim=1`.

The class hierarchy reflects this: `IntermapClassifier` inherits from `IntermapEmbed` and passes `output_dim=1` to the parent constructor, meaning the standalone classifier and the ensemble projection share identical convolutional weights architecture and differ only in the final linear layer's width [model_intermap.py](src/models/model_intermap.py#L7-L20), [embed_intermap.py](src/models/embed_intermap.py#L5-L19).

```mermaid
classDiagram
    class IntermapEmbed {
        +Conv2d conv_block (1→16→32→64)
        +AdaptiveAvgPool2d global_pool
        +Sequential fc
        +forward(x) tensor (B, output_dim)
    }
    class IntermapClassifier {
        +forward(x) logits (B,)
    }
    class EnsembleIntermapClassifier {
        +embed_model1 PLM (frozen)
        +embed_model2 IntermapEmbed (trainable)
        +encoder1 SequenceTransformer
        +classifier Linear(D, 1)
    }
    class EnsembleIntermapClassifier2 {
        +embed_model1 PLM (frozen)
        +embed_model2 PLM (frozen)
        +embed_model3 IntermapEmbed (trainable)
        +classifier2 Linear(2D, 1)
    }
    IntermapEmbed <|-- IntermapClassifier : output_dim=1
    IntermapEmbed <-- EnsembleIntermapClassifier : embed_model2
    IntermapEmbed <-- EnsembleIntermapClassifier2 : embed_model3
```

Sources: [model_intermap.py](src/models/model_intermap.py#L7-L20), [embed_intermap.py](src/models/embed_intermap.py#L5-L19), [model_ensemble.py](src/models/model_ensemble.py#L104-L137), [model_ensemble.py](src/models/model_ensemble.py#L194-L217)

## IntermapEmbed: The Core CNN Backbone

`IntermapEmbed` implements a compact three-stage pipeline: a **convolutional feature extractor**, a **global average pooling** layer, and a **two-layer MLP head**. The conv block stacks three `Conv2d` layers (1→16→32→64 channels), each with kernel size 3 and padding 1 — a configuration that **preserves spatial dimensions** throughout the network, so a 320×320 input remains 320×320 through all three convolutions. Each convolution is followed by ReLU activation and `BatchNorm2d` normalization [embed_intermap.py](src/models/embed_intermap.py#L20-L32).

Because the convolutions never downsample, spatial compression happens entirely at the pooling stage: `nn.AdaptiveAvgPool2d((1, 1))` collapses every 64-channel spatial map to a single scalar by global averaging, yielding a 64-dimensional descriptor regardless of input resolution. The MLP head then expands this through `Linear(64→256)` with ReLU and dropout, before projecting to the target embedding dimension via `Linear(256→output_dim)`. The default `output_dim=1280` deliberately matches the embedding width of ESM2 650M and SaProt 650M, enabling the dimension-compatible fusion used by the ensemble classes [embed_intermap.py](src/models/embed_intermap.py#L34-L42).

| Stage | Operation | Output Shape | Design Note |
|---|---|---|---|
| Input | — | (B, 1, 320, 320) | Single channel; fixed by transform |
| Conv 1 | Conv2d(1→16, k=3, pad=1) + ReLU + BN | (B, 16, 320, 320) | Spatial size preserved |
| Conv 2 | Conv2d(16→32, k=3, pad=1) + ReLU + BN | (B, 32, 320, 320) | Spatial size preserved |
| Conv 3 | Conv2d(32→64, k=3, pad=1) + ReLU + BN | (B, 64, 320, 320) | Spatial size preserved |
| Pool | AdaptiveAvgPool2d((1, 1)) | (B, 64, 1, 1) | Length-agnostic bottleneck |
| FC 1 | Linear(64→256) + ReLU + Dropout | (B, 256) | Regularized intermediate |
| FC 2 | Linear(256→output_dim) | (B, output_dim) | 1280 for fusion; 1 for logits |

Sources: [embed_intermap.py](src/models/embed_intermap.py#L20-L42), [model_intermap.py](src/models/model_intermap.py#L11-L20)

## From Sequence to Tensor: The FINCHES Transform Pipeline

The CNN never sees amino acid strings directly. Raw sequences enter the pipeline through `force_field_transform_factory(img_size)`, which closes over a FINCHES `Mpipi_frontend` instance and a torchvision resize composition. Internally, the transform performs four operations in sequence: non-standard residues `X` are substituted with glycine `G`; the intermolecular IDR matrix is computed between the sequence and itself with `window_size=1`; the resulting matrix is converted to a tensor; and it is resized to the configured image size (320 in all shipped configs). The returned tensor is a float map of shape (1, 320, 320), ready for the conv block [force_field.py](src/utils/force_field.py#L9-L20).

This transform is injected into the dataset layer as a callable. The single-input `LLPSDataset` applies it to every sequence in `__getitem__`, meaning the interaction-map computation happens lazily per sample rather than as a preprocessing pass [dataset.py](src/models/../loaders/dataset.py#L30-L35). For ensemble training, the pair dataset routes raw sequences to slot one (for the PLM) and transform-processed maps to slot two (for the CNN) — the ensemble training script wires `force_field_transform_factory` into `LLPSDatasetPair` as `seq2_transform` [train_ensemble_intermap.py](src/scripts/train_ensemble_intermap.py#L84-L89).

> [!TIP]
> The fixed `Resize(img_size)` makes the CNN strictly **length-agnostic**: proteins of 50 and 2000 residues both produce 320×320 maps, so the encoder requires no padding masks or length bucketing — a structural contrast with the token-level PLM pathway, which carries attention masks through every downstream stage.

Sources: [force_field.py](src/utils/force_field.py#L9-L20), [dataset.py](src/loaders/dataset.py#L30-L35), [train_ensemble_intermap.py](src/scripts/train_ensemble_intermap.py#L84-L89), [train_intermap.py](src/scripts/train_intermap.py#L80-L87)

## IntermapClassifier: Standalone Binary Head

As a single-modality model, `IntermapClassifier` is a complete LLPS predictor that consumes only interaction maps. Its forward pass chains the parent pipeline — conv block, global pooling, MLP — and then applies `.squeeze(-1)` to collapse the (B, 1) output into a (B,) vector of raw logits. The class is trained with `nn.BCEWithLogitsLoss`, so the final linear layer's scalar output is interpreted directly as a log-odds of phase separation without a sigmoid inside the model [model_intermap.py](src/models/model_intermap.py#L22-L34), [train_intermap.py](src/scripts/train_intermap.py#L105).

Note the conceptual symmetry with the fusion use-case: the same conv→pool→MLP machinery that emits a 1280-dim projection in ensembles emits a 1-dim logit here. The module even ships a self-test under `__main__` that instantiates the classifier with a random (3, 1, 320, 320) input and asserts the expected (3,) logit shape [model_intermap.py](src/models/model_intermap.py#L37-L62).

Sources: [model_intermap.py](src/models/model_intermap.py#L22-L34), [model_intermap.py](src/models/model_intermap.py#L37-L62), [train_intermap.py](src/scripts/train_intermap.py#L100-L105)

## Ensemble Integration: Global Fusion with Frozen PLMs

The interaction-map CNN reaches its full expressive role inside the ensemble classes of `model_ensemble.py`, where it fuses with frozen sequence encoders. Both variants follow the same **gradient asymmetry**: PLM embeddings are computed under `torch.no_grad()`, explicitly `.detach()`ed, and their modules set to `.eval()`, while the `IntermapEmbed` branch remains in train mode and receives gradients from the classification loss [model_ensemble.py](src/models/model_ensemble.py#L145-L154).

The two variants differ in **how** the CNN's global vector enters the prediction:

- **`EnsembleIntermapClassifier`** (FINCHES + one PLM, e.g., ESM2): the PLM stream passes through a `SequenceTransformer`, its `[CLS]` token (B, D) is extracted, and the CNN's (B, D) embedding is **broadcast-added** element-wise (`cls_output += embeddings2`) before a single `Linear(D, 1)` classifier [model_ensemble.py](src/models/model_ensemble.py#L156-L163).
- **`EnsembleIntermapClassifier2`** (FINCHES + two PLMs, e.g., ESM2 + SaProt): the two PLM streams are each transformer-encoded and combined via cross-attention with residual fusion (the mechanism detailed in [Cross-Attention Sequence-Structure Fusion](9-cross-attention-sequence-structure-fusion)). The resulting `[CLS]` vector is then **concatenated** with the CNN embedding (`torch.cat(..., dim=-1)`) and fed to a wider `Linear(2*embedding_dim, 1)` classifier [model_ensemble.py](src/models/model_ensemble.py#L238-L250).

```mermaid
flowchart TB
    subgraph frozen ["Frozen PLM Pathway — no_grad + detach"]
        SQN["Sequence (B, L)"] --> PLM["PLM Encoder<br/>e.g. ESM2 650M"]
        PLM --> ST["SequenceTransformer"]
        ST --> CLS["CLS token (B, D)"]
    end
    subgraph trainable ["Trainable CNN Pathway"]
        IM["Intermap (B, 1, 320, 320)"] --> CNN["IntermapEmbed<br/>conv → pool → MLP"]
        CNN --> VEC["Global vector (B, D)"]
    end
    ADD["Variant 1: CLS + VEC<br/>(broadcast add)"] --> LIN1["Linear(D, 1)"] --> OUT["Logits (B,)"]
    CAT["Variant 2: concat CLS‖VEC<br/>(B, 2D)"] --> LIN2["Linear(2D, 1)"] --> OUT
    CLS --> ADD
    VEC --> ADD
    CLS --> CAT
    VEC --> CAT
```

A notable semantic distinction: in both variants the CNN contributes **one vector per protein** — a global summary — rather than per-residue features. This makes fusion a global bias/prior adjustment on the sequence representation rather than a token-level blend.

> [!TIP]
> The frozen-backbone pattern means that in ensemble variants, the interaction-map CNN is the **only structure-modality component whose weights are updated** — all loss gradients flowing through the add/concat fusion stop at the PLM `detach()` boundary. This is the concrete mechanism behind the strategy described in [Frozen Backbone Training Strategy](16-frozen-backbone-training-strategy).

Sources: [model_ensemble.py](src/models/model_ensemble.py#L98-L163), [model_ensemble.py](src/models/model_ensemble.py#L166-L250)

| Fusion Aspect | `EnsembleIntermapClassifier` | `EnsembleIntermapClassifier2` |
|---|---|---|
| Frozen PLM backbones | 1 (e.g., ESM2 650M) | 2 (e.g., ESM2 + SaProt) |
| Intermap CNN instance | `embed_model2` (trainable) | `embed_model3` (trainable) |
| PLM stream combination | Single `SequenceTransformer` | Two encoders + cross-attention residual |
| CNN fusion operator | Broadcast add on CLS: `+=` | Concatenation: `torch.cat(dim=-1)` |
| Classifier head | `Linear(D, 1)` | `Linear(2D, 1)` |
| Shipped experiment | `src/experiments/esm2intermapcnn/` | `src/experiments/esm2saprotintermapcnn/` |

Sources: [model_ensemble.py](src/models/model_ensemble.py#L126-L163), [model_ensemble.py](src/models/model_ensemble.py#L195-L250), [model_ensemble.py](src/models/model_ensemble.py#L212-L217)

## Training and Evaluation Workflow

Standalone training follows the repository's standard config-driven pattern. `train_intermap.py` builds the transform from the config's `img_size`, wraps it in `LLPSDataset` with a shuffled `DataLoader` (`drop_last=True`), instantiates `IntermapClassifier`, optionally resumes from a checkpoint via `load_state_dict(..., strict=False)`, and runs the shared `train` loop with Adam (`BCEWithLogitsLoss`) [train_intermap.py](src/scripts/train_intermap.py#L79-L118). Evaluation mirrors this structure in `test_intermap.py`: the checkpoint is reloaded, the shared `predict` loop produces per-sequence scores, results are exported as a three-column CSV (`Sequence`, `Label`, `Prediction`), and `classification_metrics` reports performance at the configured threshold [test_intermap.py](src/scripts/test_intermap.py#L71-L111).

Both scripts accept CLI overrides (`--data_path`, `--batch_size`, `--dropout`, `--epochs`, `--lr`, `--weight_decay`) that merge over the YAML config, and each experiment directory (`intermapcnn/`, `esm2intermapcnn/`, `esm2saprotintermapcnn/`) packages matching `train.sh` / `test.sh` / `val.sh` shells that resolve the project root and invoke the module with its config — the pipeline pattern detailed in [Experiment Configs and Shell Pipelines](17-experiment-configs-and-shell-pipelines) [train_intermap.py](src/scripts/train_intermap.py#L29-L46), [train.sh](src/experiments/intermapcnn/train.sh#L1-L20).

| Parameter | `intermapcnn` (standalone) | `esm2intermapcnn` (FINCHES + ESM2) |
|---|---|---|
| Dataset columns | `sqn_column`: Sequence | `sqn_column1` + `sqn_column2`: Sequence |
| `img_size` | 320 | 320 |
| `sqn_embed_model` | — | `esm2_650m` (local checkpoints) |
| `sqn_embed_dim` | — | 1280 |
| `batch_size` | 64 | 16 |
| `dropout` | 0.2 | 0.6 |
| `epochs` / `lr` / `weight_decay` | 4 / 1e-4 / 0 | 4 / 1e-4 / 0 |
| `seed` | 1 | 1 |
| Checkpoint output | `intermapcnn_baseline_h4_l1.pth` | `esm2intermapcnn_baseline_h4_l1.pth` |

Sources: [train_intermap.py](src/scripts/train_intermap.py#L79-L118), [test_intermap.py](src/scripts/test_intermap.py#L71-L111), [train_config.yml](src/experiments/intermapcnn/train_config.yml#L7-L36), [train_config.yml](src/experiments/esm2intermapcnn/train_config.yml#L7-L53), [test_config.yml](src/experiments/intermapcnn/test_config.yml#L7-L34)

## Reading Progression

To build complete understanding around this encoder: start upstream with [FINCHES Force-Field Interaction Maps](8-finches-force-field-interaction-maps) to understand how the 320×320 maps are computed, then study the sequence-side counterpart [Protein Language Model Embedding Wrappers](6-protein-language-model-embedding-wrappers) and the transformer machinery in [Downstream Transformer Encoder Design](11-downstream-transformer-encoder-design). To see where this CNN sits among simpler models, compare with [Single-Modality Baseline Classifiers](12-single-modality-baseline-classifiers), and to understand training dynamics, continue to [Frozen Backbone Training Strategy](16-frozen-backbone-training-strategy) and [Dataset Loaders and Pair Inputs](15-dataset-loaders-and-pair-inputs).
