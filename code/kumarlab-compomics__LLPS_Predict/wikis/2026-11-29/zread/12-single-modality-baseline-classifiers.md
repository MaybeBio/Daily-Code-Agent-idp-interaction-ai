

This page explains the **single-modality baseline classifiers** in LLPS_Predict: lightweight binary classifiers that each consume exactly **one** protein representation — amino-acid sequence embeddings (ESM2), structure-aware sequence embeddings (SaProt), or force-field interaction maps (FINCHES) — to predict liquid–liquid phase separation (LLPS) propensity. These baselines are the scientific control group of the project: by training one model per modality, the authors can measure how much predictive power each representation carries *on its own* before any multimodal fusion is introduced. The training script's own header states this intent explicitly: *"Script for training single-modality model, e.g., sequence model (ESM2) alone or structure language model (SaProt) alone for predicting LLPS propensity."*

Sources: [train.py](/src/scripts/train.py#L1-L12), [train_intermap.py](/src/scripts/train_intermap.py#L1-L12)

## Why Single-Modality Baselines Exist

Every fusion model in this repository (cross-attention sequence–structure models, ensemble pipelines) is ultimately judged against these baselines. If a fused model cannot beat a single-modality baseline, the extra modality adds cost without adding signal. The repository ships **three** single-modality baselines, organized around three experiment folders:

| Baseline | Modality | Input column | Core model class | Train script | Experiment folder |
|---|---|---|---|---|---|
| Sequence baseline | Amino-acid sequence → ESM2 embeddings | `Sequence` | `TransformerClassifier` | `src.scripts.train` | `src/experiments/esm2/` |
| Structure baseline | 3Di+sequence (SaProt tokenization) → SaProt embeddings | `SaProtSeq` | `TransformerClassifier` | `src.scripts.train` | `src/experiments/saprot/` |
| Interaction-map baseline | FINCHES force-field intermap | `Sequence` (transformed) | `IntermapClassifier` | `src.scripts.train_intermap` | `src/experiments/intermapcnn/` |

Notice that the first two baselines share the *same* code path (`train.py` + `TransformerClassifier`); only the input column and the frozen encoder checkpoint differ. This is a deliberate design choice — swapping modalities is a **configuration change, not a code change**.

Sources: [train.py](/src/scripts/train.py#L47-L58), [esm2/train_config.yml](/src/experiments/esm2/train_config.yml#L1-L52), [saprot/train_config.yml](/src/experiments/saprot/train_config.yml#L1-L52), [intermapcnn/train_config.yml](/src/experiments/intermapcnn/train_config.yml#L1-L37)

The three pipelines run in parallel and never interact at this stage:

```mermaid
flowchart LR
    CSV["CSV dataset<br/>sequence + label rows"]
    CSV -->|Sequence column| E2["ESM2_Embed<br/>(frozen ESM2 650M)"]
    CSV -->|SaProtSeq column| SP["ESM2_Embed class<br/>(frozen SaProt 650M)"]
    CSV -->|Sequence column| FF["FINCHES Mpipi_frontend<br/>IDR matrix → resized 320×320"]
    E2 --> EMB["Per-residue embeddings<br/>(B, L, 1280)"]
    SP --> EMB2["Per-residue embeddings<br/>(B, L, 1280)"]
    FF --> CNN["IntermapClassifier<br/>CNN → pool → MLP"]
    EMB --> HEAD["TransformerClassifier<br/>1-layer encoder → CLS → Linear"]
    EMB2 --> HEAD
    HEAD --> LOG["logits (B,)"]
    CNN --> LOG
```

Prerequisites for reading the diagram: **(B, L, D)** means batch size × sequence length × embedding dimension; "frozen" means the foundation model's weights never update during training; "logits" are raw model scores later passed through a sigmoid-equivalent loss.

Sources: [embed_seq.py](/src/models/embed_seq.py#L196-L259), [model.py](/src/models/model.py#L15-L93), [model_intermap.py](/src/models/model_intermap.py#L8-L29)

## The Shared Baseline Recipe: Frozen Features + Trainable Head

All three baselines follow one architectural pattern that is essential to understand before reading any model code: **a frozen foundation model produces features, and only a small head is trained**. In the sequence models this is enforced twice in code — the embedding call runs under `torch.no_grad()` and its output is `.detach()`-ed before reaching the trainable layers:

```python
self.embed_model.eval()
with torch.no_grad():
    embeddings, attention_masks = self.embed_model(sequence_list)
embeddings = embeddings.detach()
```

Sources: [model.py](/src/models/model.py#L81-L86), [model.py](/src/models/model.py#L146-L152)

The training loop itself is shared by every baseline through `src/utils/trainer.py`: batches are unpacked generically (`batch[:-1]` is the input, `batch[-1]` the label), optimized with **Adam**, and scored with **`nn.BCEWithLogitsLoss`** (binary cross-entropy applied directly to logits). One subtle but important detail is how checkpoints are saved: `get_partial_state_dict` filters out any parameter whose name starts with `embed_model.model` (or `embed_model1/2.model`), so **only the trainable head is written to disk**. This keeps checkpoints tiny and is why test scripts reload with `strict=False` — the frozen encoder weights are intentionally absent from the file and are reconstructed from the HuggingFace hub or local cache instead.

> [!TIP]
> If you load a baseline checkpoint without `strict=False`, PyTorch will crash with missing-key errors. That crash is not a bug — the checkpoint genuinely does not contain the frozen backbone, by design ([trainer.py](/src/utils/trainer.py#L7-L14)).

Sources: [trainer.py](/src/utils/trainer.py#L21-L56), [train.py](/src/scripts/train.py#L101-L123), [test.py](/src/scripts/test.py#L90-L92)

The full train→save→test lifecycle for any baseline looks like this:

```mermaid
flowchart TD
    A["bash src/experiments/&lt;baseline&gt;/train.sh"] --> B["python -m src.scripts.train<br/>--config train_config.yml"]
    B --> C["YAML config, CLI args override"]
    C --> D["LLPSDataset reads CSV<br/>(seq/intermap, label)"]
    D --> E["DataLoader: batch 64, shuffle, drop_last"]
    E --> F["Baseline forward pass<br/>(frozen features → head)"]
    F --> G["BCEWithLogitsLoss"]
    G --> H["Adam optimizer step"]
    H --> I{"epochs done?"}
    I -->|no| F
    I -->|yes| J["torch.save: head weights only<br/>(embed_model.model keys filtered out)"]
    J --> K["bash test.sh → predict() →<br/>CSV of scores + classification_metrics"]
```

Sources: [train.py](/src/scripts/train.py#L78-L123), [trainer.py](/src/utils/trainer.py#L23-L56), [test.py](/src/scripts/test.py#L70-L114), [dataset.py](/src/loaders/dataset.py#L10-L34)

## Sequence-Based Baselines: Three Head Designs

`src/models/model.py` defines three classifier heads that all consume frozen PLM embeddings. They differ in *how* the per-residue embedding matrix `(B, L, D)` is collapsed into a single score per protein:

| Head | Architecture | Sequence pooling | Trainable depth | Status in experiments |
|---|---|---|---|---|
| `TransformerClassifier` | `SequenceTransformer` encoder → position-0 token → `Linear(D, 1)` | Transformer self-attention | 1 attention layer + linear | **Used by `train.py` / `test.py`** |
| `DenseClassifier` | No encoder → position-0 token → 2-layer MLP with `Tanh` | None (CLS token only) | 2 linear layers | Alternative head |
| `MaxPoolClassifier` | `SequenceTransformer` → skip position 0 → `AdaptiveMaxPool1d` → MLP (D→48→1) | Max over all residue tokens | 1 attention layer + small MLP | Alternative head |

Sources: [model.py](/src/models/model.py#L15-L93), [model.py](/src/models/model.py#L96-L121), [model.py](/src/models/model.py#L123-L165), [train.py](/src/scripts/train.py#L90-L99)

The class relationships form a clean composition hierarchy — the factory `get_sqn_embed_model` supplies the frozen encoder, and each head layers a different read-out strategy on top:

```mermaid
classDiagram
    class TransformerClassifier {
        -embed_model: frozen PLM wrapper
        -encoder: SequenceTransformer
        -classifier: Linear(D, 1)
        +forward(sequence_list) logits (B,)
    }
    class DenseClassifier {
        -embed_model: frozen PLM wrapper
        -classifier: Dropout→Linear→Tanh→Dropout→Linear
        +forward(sequence_list) logits (B,)
    }
    class MaxPoolClassifier {
        -embed_model: frozen PLM wrapper
        -encoder: SequenceTransformer
        -pool: AdaptiveMaxPool1d
        +forward(sequence_list) logits (B,)
    }
    class SequenceTransformer {
        -pos_embed: sinusoidal PositionalEmbedding
        -transformer_encoder: nn.TransformerEncoder
        +forward(x, attention_mask) token embeddings
    }
    class ESM2_Embed {
        -tokenizer: HF AutoTokenizer
        -model: HF AutoModel
        +forward(sequence_list) (B, L, D) + masks
    }
    class IntermapClassifier {
        -conv_block: 3× Conv2d + BN + ReLU
        -global_pool: AdaptiveAvgPool2d
        -fc: Linear(64,256)→ReLU→Dropout→Linear(256,1)
    }
    TransformerClassifier --> ESM2_Embed : frozen per-residue features
    DenseClassifier --> ESM2_Embed : frozen per-residue features
    MaxPoolClassifier --> ESM2_Embed : frozen per-residue features
    TransformerClassifier --> SequenceTransformer
    MaxPoolClassifier --> SequenceTransformer
    IntermapClassifier --> IntermapEmbed : inherits CNN trunk
```

Sources: [model.py](/src/models/model.py#L15-L165), [attention.py](/src/models/attention.py#L8-L80), [embed_seq.py](/src/models/embed_seq.py#L196-L259), [model_intermap.py](/src/models/model_intermap.py#L8-L29)

A beginner-friendly note on the "[CLS] token" read-out: both `TransformerClassifier` and `DenseClassifier` read `x[:, 0, :]` — the embedding at **position 0** of the sequence. Position 0 is occupied by the PLM tokenizer's native `<cls>` special token, which is prepended automatically by both the HuggingFace ESM2 tokenizer and the ESMC encoder, so position 0 carries a learned whole-protein summary. The custom learnable `cls_token` defined inside `SequenceTransformer` is currently *not* prepended — that code block is commented out — so the model relies entirely on the PLM's own special token. Contrast this with `MaxPoolClassifier`, which deliberately slices `x[:, 1:, :]` to *exclude* that special token before pooling over real residues.

> [!TIP]
> Because the learnable `cls_token` prepending in `SequenceTransformer.forward` is commented out, changing the encoder order or token layout would silently change which embedding position `x[:, 0, :]` reads. If you fork this code, re-check the comment blocks at the top of `SequenceTransformer.forward` before trusting the CLS read-out ([attention.py](/src/models/attention.py#L62-L74)).

Sources: [model.py](/src/models/model.py#L89-L92), [attention.py](/src/models/attention.py#L62-L74), [model.py](/src/models/model.py#L153-L160)

### Which PLM Can Serve as the Frozen Encoder?

The factory `get_sqn_embed_model` maps a short model name to a pretrained checkpoint and wrapper class. SaProt reuses the `ESM2_Embed` class because its HuggingFace checkpoints share the ESM2 architecture — only the input alphabet differs (amino acids interleaved with 3Di structure tokens, see [SaProt Structure-Aware 3Di Sequences](7-saprot-structure-aware-3di-sequences)):

| Model name | Wrapper class | Source | Embedding dim (D) |
|---|---|---|---|
| `esm2_8m` | `ESM2_Embed` | `facebook/esm2_t6_8M_UR50D` | 320 |
| `esm2_35m` | `ESM2_Embed` | `facebook/esm2_t12_35M_UR50D` | 480 |
| `esm2_150m` | `ESM2_Embed` | `facebook/esm2_t30_150M_UR50D` | 640 |
| `esm2_650m` | `ESM2_Embed` | `facebook/esm2_t33_650M_UR50D` | 1280 |
| `saprot_35m` | `ESM2_Embed` | `westlake-repl/SaProt_35M_AF2` | 480 |
| `saprot_650m` | `ESM2_Embed` | `westlake-repl/SaProt_650M_AF2` | 1280 |
| `esmc_300m` / `esmc_600m` | `ESMC_Embed` | EvolutionaryScale ESMC | 960 / 1152 |
| `esm3_sm` | `ESM3_Embed` | `esm3_sm_open_v1` | 1536 |

The prefix-matching dispatch (`esmc` → ESMC, `esm2` → ESM2, `saprot` → ESM2, `esm3` → ESM3) means the *same* training script covers every sequence-family baseline; setting `sqn_embed_dim` correctly in the YAML config is the only extra responsibility of the experimenter. The shipped configs use `esm2_650m` and `saprot_650m`, both with `sqn_embed_dim: 1280`.

Sources: [embed_seq.py](/src/models/embed_seq.py#L262-L321), [embed_seq.py](/src/models/embed_seq.py#L326-L338), [esm2/train_config.yml](/src/experiments/esm2/train_config.yml#L24-L32), [saprot/train_config.yml](/src/experiments/saprot/train_config.yml#L24-L32)

## Interaction-Map Baseline: A Pure-Vision CNN

The third baseline abandons language models entirely. `IntermapClassifier` inherits from `IntermapEmbed` and simply pins the final linear layer's output dimension to 1, turning the CNN embedder into a direct binary classifier:

```mermaid
flowchart LR
    SEQ["raw sequence"] -->|replace X→G| MA["FINCHES Mpipi_frontend<br/>intermolecular_idr_matrix"]
    MA -->|ToTensor + Resize| IMG["(1, 320, 320) intermap tensor"]
    IMG --> C1["Conv2d 1→16, 3×3<br/>ReLU + BatchNorm"]
    C1 --> C2["Conv2d 16→32, 3×3<br/>ReLU + BatchNorm"]
    C2 --> C3["Conv2d 32→64, 3×3<br/>ReLU + BatchNorm"]
    C3 --> POOL["AdaptiveAvgPool2d (1, 1)"]
    POOL --> FC["Flatten → Linear(64→256)<br/>ReLU → Dropout → Linear(256→1)"]
    FC --> OUT["logits (B,)"]
```

Two preprocessing details matter for beginners reproducing this baseline. First, the `force_field_transform_factory` replaces every non-standard residue `X` with glycine `G` before FINCHES computes its intermolecular IDR matrix, then resizes the resulting matrix to the configured `img_size` (320×320 in the shipped config) so CNN memory cost is independent of protein length. Second, unlike the sequence baselines, **nothing is frozen here** — the CNN trains end-to-end from random initialization, which is why its config uses a gentler dropout (0.2) than the transformer heads (0.6): a 3-layer CNN overfits less and needs less regularization than an attention encoder sitting on 1280-dimensional features.

Sources: [model_intermap.py](/src/models/model_intermap.py#L8-L29), [embed_intermap.py](/src/models/embed_intermap.py#L9-L60), [force_field.py](/src/utils/force_field.py#L8-L22), [intermapcnn/train_config.yml](/src/experiments/intermapcnn/train_config.yml#L14-L31), [train_intermap.py](/src/scripts/train_intermap.py#L76-L90)

One housekeeping observation: the `intermapcnn/train_config.yml` still carries `n_layer`, `n_head`, and `feedforward_dim` keys, but `train_intermap.py` reads only `IMG_SIZE` and `DROPOUT` for model construction — the transformer keys are inert leftovers in this baseline's pipeline and can be ignored.

Sources: [train_intermap.py](/src/scripts/train_intermap.py#L51-L55), [train_intermap.py](/src/scripts/train_intermap.py#L88-L90)

## Running a Baseline End to End

Each experiment folder ships paired shell scripts and YAML configs; the shell scripts auto-resolve the repository root and invoke the right Python module, so the entire workflow is two commands per baseline. Configuration follows a strict precedence rule: YAML values first, then any CLI flags override them.

| Config key (sequence baselines) | Intermap equivalent | Meaning | Shipped value |
|---|---|---|---|
| `data_path` | `data_path` | Training CSV | `data/training/llps_vs_non_llps_train.csv` |
| `sqn_column` | `sqn_column` | Input column | `Sequence` (esm2) / `SaProtSeq` (saprot) |
| `sqn_embed_model` | `img_size` | Frozen encoder / map resolution | `esm2_650m` / `saprot_650m` / `320` |
| `sqn_embed_dim` | — (CNN infers from conv stack) | Head input dimension D | `1280` |
| `n_layer`, `n_head`, `feedforward_dim` | (inert) | Transformer head shape | 1 layer, 4 heads, 1280 FF |
| `epochs`, `batch_size`, `lr`, `seed` | same | Optimization | 4, 64, 0.0001, 1 |
| `dropout` | `dropout` | Head regularization | 0.6 (sequence) / 0.2 (CNN) |
| `checkpoint_path` | `checkpoint_path` | Output .pth file | `..._baseline_h4_l1.pth` |

Example session for the ESM2 baseline (the SaProt and intermap flows are identical up to the folder name and test script):

```bash
cd LLPS_Predict
bash src/experiments/esm2/train.sh                        # train 4 epochs
bash src/experiments/esm2/test.sh                         # score test set + metrics
# ad-hoc override example:
python -m src.scripts.train --config src/experiments/esm2/train_config.yml --epochs 8 --lr 0.00005
```

Sources: [esm2/train.sh](/src/experiments/esm2/train.sh#L15-L19), [train.py](/src/scripts/train.py#L24-L45), [test.py](/src/scripts/test.py#L28-L45), [intermapcnn/train_config.yml](/src/experiments/intermapcnn/train_config.yml#L1-L37)

At test time, `test.py` and `test_intermap.py` rebuild the identical model object, load the partial checkpoint, run `predict()` to collect per-protein logits, dump a `Sequence / Label / Prediction` CSV to `score_path`, and finish by calling `classification_metrics` with the configured decision `threshold`. The metric computation and test-loop conventions are documented in [Evaluation Metrics and Test Loops](18-evaluation-metrics-and-test-loops); the CSV/pair dataset conventions behind `LLPSDataset` are covered in [Dataset Loaders and Pair Inputs](15-dataset-loaders-and-pair-inputs).

Sources: [test.py](/src/scripts/test.py#L80-L114), [test_intermap.py](/src/scripts/test_intermap.py#L70-L112)

## How the Baselines Fit the Bigger Picture

Conceptually, the single-modality baselines are the leaves of a modality ablation tree: each establishes an isolated performance ceiling for one representation, and the fusion architectures must justify their complexity by exceeding it. The same frozen-encoder components you met here are recombined downstream — the `SequenceTransformer` encoder is dissected in [Downstream Transformer Encoder Design](11-downstream-transformer-engine-design), the interaction-map CNN trunk is extended in [Interaction Map CNN Encoder](10-interaction-map-cnn-encoder), and the cross-attention model that fuses both modalities is explained in [Cross-Attention Sequence-Structure Fusion](9-cross-attention-sequence-structure-fusion). The training-side pattern (frozen backbone, partial checkpointing, head-only optimization) is generalized in [Frozen Backbone Training Strategy](16-frozen-backbone-training-strategy), and the ensemble experiments in `src/experiments/ensemble*/` treat these baselines as members rather than rivals.

Sources: [model.py](/src/models/model.py#L15-L93), [model_intermap.py](/src/models/model_intermap.py#L8-L29), [attention.py](/src/models/attention.py#L8-L80), [embed_intermap.py](/src/models/embed_intermap.py#L9-L60)

A suggested reading progression from this page: go upstream to the encoders first — [Protein Language Model Embedding Wrappers](6-protein-language-model-embedding-wrappers) for the `ESM2_Embed`/`ESMC_Embed`/`ESM3_Embed` wrappers, [FINCHES Force-Field Interaction Maps](8-finches-force-field-interaction-maps) for the intermap transform — then downstream to how single-modality signals are combined in [Cross-Attention Sequence-Structure Fusion](9-cross-attention-sequence-structure-fusion). If you want the runnable walkthrough instead of the conceptual map, [Tutorial Notebook Use Cases](4-tutorial-notebook-use-cases) and [Experiment Configs and Shell Pipelines](17-experiment-configs-and-shell-pipelines) operationalize everything covered here.
