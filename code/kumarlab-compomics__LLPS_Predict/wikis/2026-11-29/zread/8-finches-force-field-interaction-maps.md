

This page explains how the LLPS_Predict repository generates and consumes **FINCHES force-field interaction maps** — residue × residue interaction heatmaps computed by the Mpipi statistical force field from the [idptools/finches](https://github.com/idptools/finches) package. These maps are the third input modality in the architecture: where protein language models (ESM2/ESMC) contribute learned sequence embeddings and SaProt contributes structure-aware 3Di sequences, FINCHES contributes a physics-derived picture of *which residues interact strongly with which*. The implementation is intentionally minimal — a single 22-line helper module — because FINCHES does the heavy lifting. What this page covers: the transform factory, map generation semantics, fixed-size normalization, downstream consumers, and pipeline wiring. The CNN architecture that processes these maps is detailed separately in [Interaction Map CNN Encoder](10-interaction-map-cnn-encoder).

Sources: [force_field.py](/src/utils/force_field.py#L1-L22), [requirements.txt](/requirements.txt#L7)

## Architectural Context: A Physics-Based Interaction Modality

The repository treats interaction maps as a *foundation-model-grade* input alongside PLM embeddings. FINCHES is installed directly from the idptools git repository (`finches @ git+https://git@github.com/idptools/finches.git`), and only its `Mpipi_frontend` class is imported. The key architectural decision is that map computation lives **outside** the model — it is a dataset *transform*, applied lazily per sample inside the DataLoader, exactly like tokenization for the sequence encoders. This means the map is computed once per `(sequence, epoch)` pass and never stored, keeping the data directory free of large intermediate artifacts while making the map resolution (`img_size`) a runtime config parameter rather than a baked-in data property.

Sources: [requirements.txt](/requirements.txt#L2-L7), [force_field.py](/src/utils/force_field.py#L4-L13), [train_intermap.py](/src/scripts/train_intermap.py#L80-L87)

```mermaid
flowchart TB
    subgraph ENC["Foundation Model Encoders"]
        direction TB
        A["ESM2 / ESMC<br/>sequence embeddings<br/>(Page 6)"]
        B["SaProt<br/>structure-aware 3Di sequences<br/>(Page 7)"]
        C["FINCHES Mpipi force field<br/>residue x residue interaction maps<br/>(this page)"]
    end
    A --> FUS["Cross-attention fusion models<br/>(Page 9)"]
    B --> FUS
    C --> CNN["Interaction Map CNN branch<br/>(Page 10)"]
    C --> FUS
    FUS --> OUT["LLPS propensity logits"]
    CNN --> OUT
```

The map flows from a CSV column through the transform closure into either a standalone classifier or a fusion ensemble:

```mermaid
flowchart LR
    CSV["Dataset CSV<br/>Sequence column"] --> DS["LLPSDataset / LLPSDatasetPair"]
    DS -->|"seq_transform per __getitem__"| TF["force_field_transform_factory closure<br/>src/utils/force_field.py"]
    TF --> MF["Mpipi_frontend.intermolecular_idr_matrix"]
    MF --> MAT["L x L interaction matrix"]
    MAT --> RS["ToTensor + Resize img_size"]
    RS --> TEN["1 x img_size x img_size float tensor"]
    TEN --> DL["DataLoader collation<br/>B x 1 x img_size x img_size"]
    DL --> M1["IntermapClassifier<br/>standalone baseline"]
    DL --> M2["EnsembleIntermapClassifier<br/>sequence + intermap fusion"]
```

Sources: [force_field.py](/src/utils/force_field.py#L9-L20), [dataset.py](/src/loaders/dataset.py#L30-L35), [train_ensemble_intermap.py](/src/scripts/train_ensemble_intermap.py#L84-L92)

## Anatomy of the Transform Factory

The entire FINCHES integration is `force_field_transform_factory(img_size: int)` in `src/utils/force_field.py`. It follows a **factory + closure** pattern: the expensive objects (`Mpipi_frontend` and the torchvision resize pipeline) are constructed once at factory-call time, and the returned `transform` closure captures them for repeated per-sample invocation. This design matters because dataset transforms in PyTorch are called on every `__getitem__` — instantiating a force-field frontend per sample would be wasteful, whereas one frontend instance serves the entire dataset across DataLoader worker processes.

The closure performs five operations in sequence on each raw amino acid string:

| Stage | Operation | Code | Input → Output | Purpose |
|---|---|---|---|---|
| 1. Sanitize | `seq.replace('X', 'G')` | L16 | string with `X` → 20-letter AA string | Unknown residues replaced by glycine so the force field stays valid |
| 2. Compute map | `mf.intermolecular_idr_matrix(seq, seq, window_size=1)` | L17 | string → tuple of 3 values | Residue-level (`window_size=1`) interaction matrix between the sequence and itself |
| 3. Select | `[0]` on the returned tuple | L17 | tuple → `L × L` matrix | Keep only the interaction matrix from FINCHES's multi-output API |
| 4. Tensorize + resize | `Compose([ToTensor(), Resize(img_size)])` | L13, L18 | `L × L` array → `1 × img_size × img_size` tensor | Add channel dimension, then normalize to fixed resolution |
| 5. Cast | `.float()` | L19 | any dtype → `float32` | Guarantee the dtype `nn.Conv2d` expects |

Sources: [force_field.py](/src/utils/force_field.py#L9-L20)

> [!TIP]
> The `Mpipi_frontend` instance and the `Compose([ToTensor(), Resize(...)])` pipeline are built **once inside the factory**, not inside the closure. Every call to `force_field_transform_factory` in a training or test script therefore pays the FINCHES initialization cost exactly once, and all subsequent per-sequence invocations are pure matrix computation plus a resize.

## Map Generation Semantics: Three Subtle Design Choices

Three details in the closure deserve explicit attention because they shape the information content of every map the models ever see.

**Self-vs-self through the intermolecular API.** The call is `mf.intermolecular_idr_matrix(seq, seq, ...)` — the same sequence is passed for both axes. The repository thus produces a *homo*-interaction profile (residue *i* against residue *j* of the same chain) using FINCHES's intermolecular machinery. For LLPS prediction this is a deliberate abstraction: the force field characterizes how strongly two disordered segments would attract, and a protein's self-compatibility is used as a proxy for condensate-driving multivalency. The result is what the training scripts describe as the input to "a CNN model that predicts LLPS propensity from force field intermaps."

**Residue-level granularity.** `window_size=1` means each matrix cell corresponds to a single residue pair rather than a windowed average, giving the CNN maximal spatial detail before downsampling.

**Glycine as the neutral fallback.** Non-standard residues (`X`, which can appear in UniProt-derived sequences as modified or unknown positions) are silently replaced by glycine — the smallest, least-interacting amino acid — rather than raising an error. This keeps large-scale scans (e.g., proteome-wide analysis) robust, at the cost of losing the true identity at those positions.

Sources: [force_field.py](/src/utils/force_field.py#L15-L17), [train_intermap.py](/src/scripts/train_intermap.py#L1-L8)

## Why Fixed-Size Maps Matter

Protein length varies from dozens to thousands of residues, so raw maps have arbitrary `L × L` dimensions and cannot be collated into a tensor batch. The `Resize(img_size)` stage solves this: every map — whether from a 60-residue or a 900-residue protein — becomes a `1 × img_size × img_size` tensor. Because the input is square, the resize preserves the aspect ratio, though spatial frequency content changes: long proteins are *downsampled* (interacting residue pairs compress together) and short proteins are *upsampled* (pairs spread out). The experiments standardize on `img_size: 320`, which appears identically in both the standalone-intermap and fusion config files.

Two shape facts are worth pinning down precisely. First, `ToTensor()` converts the FINCHES numpy matrix from `(L, L)` to a channel-first `(1, L, L)` tensor, so after DataLoader collation the model receives a **4-D** batch `(B, 1, img_size, img_size)` — exactly what `nn.Conv2d` requires. Second, the per-sample `.float()` cast plus the generic tensor-to-device handling in the prediction loop (`x[i].to(device).float()` for non-string inputs) means the same `predict` utility serves string-tokenized sequence models and tensor-intermap models without modification.

Sources: [force_field.py](/src/utils/force_field.py#L13-L19), [experiments/intermapcnn/train_config.yml](/src/experiments/intermapcnn/train_config.yml#L14), [experiments/esm2intermapcnn/train_config.yml](/src/experiments/esm2intermapcnn/train_config.yml#L15), [predictor.py](/src/utils/predictor.py#L15-L19)

> [!TIP]
> `IntermapEmbed.forward` documents its input as shape `(B, L, L)` (two dimensions), but the transform's `ToTensor()` guarantees the collated batch actually arrives as `(B, 1, S, S)` — four dimensions with an explicit channel axis. When writing custom datasets that feed this CNN, produce per-sample tensors of shape `(1, img_size, img_size)`; a raw `(L, L)` tensor would fail inside the first `Conv2d`.

## Consumers: From Maps to Embeddings and Logits

Two PyTorch classes consume the maps, sharing a CNN trunk defined in `IntermapEmbed`:

| Class | File | Trunk | Output | Role |
|---|---|---|---|---|
| `IntermapEmbed` | [embed_intermap.py](/src/models/embed_intermap.py#L5-L56) | 3× (Conv2d 3×3, pad 1 → ReLU → BatchNorm2d) growing 1→16→32→64 channels, then `AdaptiveAvgPool2d((1,1))`, then MLP 64→256→`output_dim` | `(B, output_dim)`, default 1280 | Map→vector embedding for fusion architectures |
| `IntermapClassifier` | [model_intermap.py](/src/models/model_intermap.py#L7-L34) | Inherits the same trunk with `output_dim=1`, then `squeeze(-1)` | `(B,)` logits | Single-modality LLPS baseline classifier |

The convolutions use `padding=1` throughout, so spatial resolution is preserved until global average pooling collapses each of the 64 feature channels to a scalar — this keeps the head's parameter count independent of `img_size`. The channel-growth schedule (1→16→32→64) progressively enlarges the receptive field over the resized map, letting later layers integrate distant residue-pair interactions.

```mermaid
classDiagram
    class force_field_transform_factory {
        +Mpipi_frontend mf
        +Compose_ToTensor_Resize resize
        +transform(seq) Tensor_1xSxS
    }
    class LLPSDataset {
        +seq_transform
        +__getitem__(index) seq_label
    }
    class LLPSDatasetPair {
        +seq1_transform
        +seq2_transform
        +__getitem__(index) seq1_seq2_label
    }
    class IntermapEmbed {
        +conv_block_Conv2d_x3
        +global_pool_AdaptiveAvgPool2d
        +fc_MLP
        +forward(x) BxD
    }
    class IntermapClassifier {
        +output_dim = 1
        +forward(x) B_logits
    }
    LLPSDataset --> force_field_transform_factory : applies seq_transform
    LLPSDatasetPair --> force_field_transform_factory : applies seq2_transform
    IntermapClassifier --|> IntermapEmbed : subclasses
    IntermapEmbed ..> force_field_transform_factory : consumes tensor output
```

Both consumers are exercised with `IMG_SIZE = 320` random-tensor stand-ins in their `__main__` self-tests, which double as shape-contract documentation: `(3, 1, 320, 320)` in → `(3, 1280)` embedding or `(3,)` logits out.

Sources: [embed_intermap.py](/src/models/embed_intermap.py#L9-L56), [embed_intermap.py](/src/models/embed_intermap.py#L66-L83), [model_intermap.py](/src/models/model_intermap.py#L11-L62)

## Wiring into Training and Evaluation Pipelines

The transform is instantiated in three scripts, all reading `img_size` from a YAML config:

- **Standalone baseline — [train_intermap.py](/src/scripts/train_intermap.py#L80-L87)**: wraps `force_field_transform_factory(img_size=IMG_SIZE)` as the `seq_transform` of a single-column `LLPSDataset`, trains `IntermapClassifier` with `BCEWithLogitsLoss` and Adam.
- **Evaluation — [test_intermap.py](/src/scripts/test_intermap.py#L72-L111)**: identical dataset wiring (no shuffling), loads the trained checkpoint with `strict=False`, runs the shared `predict` loop, writes per-sequence scores to CSV, then calls `classification_metrics(target, pred, threshold=THRESHOLD)`.
- **Sequence + map fusion — [train_ensemble_intermap.py](/src/scripts/train_ensemble_intermap.py#L84-L92)**: attaches the factory as the `seq2_transform` of `LLPSDatasetPair`, so each sample yields `(raw sequence, intermap tensor, label)`; `EnsembleIntermapClassifier` combines PLM embeddings with the map branch. Config confirms both pair columns point at the same `Sequence` field.

The config files reveal one housekeeping quirk: `intermapcnn/train_config.yml` carries `n_layer`, `n_head`, and `feedforward_dim` keys that `train_intermap.py` *reads* (lines 54–57) but never passes into `IntermapClassifier`, whose constructor only accepts `in_channels` and `dropout`. These are inert template fields retained for config-file compatibility across script families. The operative settings for the baseline run are:

| Config key | Baseline value | Consumed by |
|---|---|---|
| `data_path` | `data/training/llps_vs_non_llps_train.csv` | `LLPSDataset` |
| `sqn_column` / `label_column` | `Sequence` / `Label` | column selection |
| `img_size` | `320` | `force_field_transform_factory` |
| `batch_size` | `64` (`drop_last=True`) | `DataLoader` |
| `epochs` / `lr` / `weight_decay` | `4` / `1e-4` / `0` | Adam + `train()` |
| `dropout` | `0.2` | final MLP of the CNN |
| `seed` / `checkpoint_path` | `1` / `checkpoints/trained_models/intermapcnn_baseline_h4_l1.pth` | reproducibility / I/O |

Sources: [train_intermap.py](/src/scripts/train_intermap.py#L48-L118), [test_intermap.py](/src/scripts/test_intermap.py#L72-L111), [train_ensemble_intermap.py](/src/scripts/train_ensemble_intermap.py#L84-L100), [experiments/intermapcnn/train_config.yml](/src/experiments/intermapcnn/train_config.yml#L7-L36), [experiments/esm2intermapcnn/train_config.yml](/src/experiments/esm2intermapcnn/train_config.yml#L8-L15)

## Practical Considerations

| Situation | Behavior in this codebase | Implication |
|---|---|---|
| Non-standard residue `X` in a sequence | Replaced with `G` before map computation | Never crashes on UniProt-style sequences; identity at those positions is lost |
| Very long proteins | `L × L` map downsampled to 320 × 320 | High-frequency interaction detail is compressed; the CNN compensates via learned channels |
| Very short proteins | Map upsampled to 320 × 320 | Pair-level information is spread over more pixels; no data is invented, only interpolated |
| Per-sample map cost | Computed inside `__getitem__`, not precomputed | Trades epoch-repeat CPU work for zero storage; scale `num_workers` in the DataLoader accordingly |
| Dtype safety | `.float()` in the transform; `.to(device).float()` in `predict` | Float32 throughout, safe for `BatchNorm2d` and `Conv2d` |
| Package source | Installed from `idptools/finches` git URL | Pin or vendor FINCHES for reproducible builds, since `Mpipi_frontend` behavior follows upstream |

Installation requires both `finches` (from git) and `torchvision` — the latter solely for the `ToTensor`/`Resize`/`Compose` trio, so torchvision is a hard dependency of the intermap data path even though the models themselves are pure `torch.nn`.

Sources: [force_field.py](/src/utils/force_field.py#L6), [requirements.txt](/requirements.txt#L2-L7), [predictor.py](/src/utils/predictor.py#L11-L29)

## Summary and Reading Path

FINCHES force-field interaction maps give the architecture a physics-grounded view of residue-pair chemistry with a remarkably small integration surface: one factory function, two consumer classes, and a config key. The transform sanitizes unknown residues, computes a residue-level self-interaction matrix via `Mpipi_frontend`, and normalizes it into a `1 × 320 × 320` float tensor produced lazily per sample — a contract that both the standalone baseline and the sequence-fusion ensembles rely on.

Recommended progression from here:

- **Backward**: [SaProt Structure-Aware 3Di Sequences](7-saprot-structure-aware-3di-sequences) — the other structure-aware encoder, for contrast between learned and physics-derived representations.
- **Forward**: [Interaction Map CNN Encoder](10-interaction-map-cnn-encoder) — the full architectural walkthrough of the trunk summarized above; then [Downstream Transformer Encoder Design](11-downstream-transformer-encoder-design) for the sequence side of fusion.
- **Applied**: [Single-Modality Baseline Classifiers](12-single-modality-baseline-classifiers), [Frozen Backbone Training Strategy](16-frozen-backbone-training-strategy), and [Evaluation Metrics and Test Loops](18-evaluation-metrics-and-test-loops) — where `IntermapClassifier` scores are produced and judged.
