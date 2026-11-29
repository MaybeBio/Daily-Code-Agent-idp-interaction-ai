

This page introduces **LLPS_Predict** at a high level: what the tool does, how its architecture is organized, what pretrained assets you will download, and how the repository is laid out on disk. It is written for developers who are new to the codebase and to protein machine learning. No prior familiarity with liquid-liquid phase separation is assumed — every concept referenced here is expanded in later pages of this catalog. By the end, you should know exactly where to go next: [Quick Start](2-quick-start) to run your first prediction, or [Architecture Overview](5-architecture-overview) to understand the internals.

## What is LLPS_Predict?

Liquid-liquid phase separation (LLPS) is the biophysical process by which proteins condense into droplet-like compartments inside cells, driving organization of the cellular interior. LLPS_Predict is an ensemble model that **integrates both protein sequence and structure information** to predict how likely a protein is to undergo LLPS. The pipeline works in two steps: first it distinguishes LLPS proteins from non-LLPS proteins, then it characterizes the role of proteins predicted to phase-separate. Because the predictions are grounded in large pretrained protein language models, the tool works directly from raw amino-acid sequences — no experimental structures or lab assays are required as input.

The project ships as a standard PyTorch package: a `src/` tree containing model definitions, dataset loaders, training/testing scripts, and utility code, plus a `data/` tree with processed benchmark and analysis datasets, and a `checkpoints/` tree where pretrained weights are downloaded.

Sources: [README.md](README.md#L1-L3), [README.md](README.md#L41-L55)

## The Two-Step Prediction Framework

The system is organized as a **decision cascade** rather than a single classifier. Before you read the architecture, keep this mental model in mind: the same ensemble backbone is reused at each stage, but each stage answers a different biological question.

```mermaid
flowchart LR
    P["Protein amino-acid sequence"] --> S1["Step 1: Ensemble model<br/>(LLPS vs non-LLPS)"]
    S1 -->|"predicted LLPS+"| S2A["Step 2a: Ensemble Driver<br/>(homotypic LLPS)"]
    S1 -->|"predicted LLPS+"| S2B["Step 2b: Ensemble Partner<br/>(LLPS partner)"]
    S1 -->|"predicted LLPS-"| X["No further step"]
```

Step 1 answers *"will this protein phase separate?"*. Step 2 refines positive predictions along two complementary axes: the **Driver** model predicts propensity for homotypic LLPS (a protein condensing with copies of itself), while the **Partner** model predicts propensity to act as a partner in LLPS (joining droplets through interactions with other proteins). A fourth checkpoint extends the analysis from the protein level down to the residue level, identifying which regions of the sequence are critical for phase separation.

Sources: [README.md](README.md#L26-L30), [checkpoints/download_ckpts.sh](checkpoints/download_ckpts.sh#L41-L48)

## Core Capabilities at a Glance

The following table maps each user-facing capability to where you enter the codebase. The tutorial notebook is the recommended entry point for library usage; the scripts under `src/scripts/` are the entry points for command-line workflows.

| Capability | What it produces | Entry point |
|---|---|---|
| Protein-level LLPS score | A propensity score that an entire protein undergoes LLPS | `tutorial.ipynb` / `predict_*.py` scripts |
| Driver / Partner classification | Role of a phase-separating protein (homotypic driver vs partner) | Ensemble Driver / Partner checkpoints |
| Residue-level critical regions | Per-residue LLPS profile highlighting critical regions | `predict_critical_region.py` |
| Mutagenesis analysis | Effect of point mutations on LLPS propensity | `predict_mutagenesis.py` |
| Delta-LLPS scoring | Change in LLPS propensity caused by variants (e.g., ClinVar, de novo) | `predict_delta_llps.py` |
| Model training / evaluation | Train the heads from scratch or evaluate on held-out data | `train.py`, `test.py`, and ensemble variants |

The training entry points follow a uniform convention: each script takes a YAML config file plus optional command-line overrides, as documented in the usage header of `src/scripts/train.py`. Applied-analysis pipelines (ClinVar variants, de novo mutations, proteome scanning) live under `src/experiments/`, one folder per analysis, each pairing shell scripts with YAML configs.

Sources: [README.md](README.md#L34-L40), [src/scripts/train.py](src/scripts/train.py#L1-L12)

## Architecture at a Glance

The unifying design pattern of LLPS_Predict is **frozen foundation-model encoders feeding a lightweight trainable head**. To read the diagram below, know three terms first: *foundation models* are large pretrained protein language models (ESM2, ESMC, ESM3 for sequence; SaProt for structure-aware sequences); *intermaps* are L×L force-field interaction matrices computed from sequence (via FINCHES, see [FINCHES Force-Field Interaction Maps](8-finches-force-field-interaction-maps)); and *[CLS]* is a special summary token whose output vector is used for classification.

```mermaid
flowchart TB
    subgraph Inputs["Input representations"]
        AA["Amino-acid sequence"]
        SA["SaProt 3Di sequence<br/>(structure-aware tokens)"]
        FF["Force-field intermap<br/>(L x L matrix)"]
    end
    subgraph Encoders["Frozen encoders (no gradients)"]
        ESM2["ESM2 (up to 650M)"]
        SAPROT["SaProt (up to 650M)"]
        CNN["IntermapEmbed CNN"]
    end
    subgraph Head["Trainable downstream head"]
        ENC1["SequenceTransformer"]
        ENC2["SequenceTransformer"]
        CA["Cross-Attention"]
        CLF["Linear classifier on [CLS] token"]
    end
    AA --> ESM2 --> ENC1
    SA --> SAPROT --> ENC2
    FF --> CNN
    ENC1 --> CA
    ENC2 --> CA
    CNN --> CLF
    CA --> CLF
```

In the flagship `EnsembleClassifier`, two frozen embedding models (e.g., ESM2 and SaProt) each produce per-residue embeddings; a separate `SequenceTransformer` encoder processes each stream; then a `nn.MultiheadAttention` cross-attention module fuses the streams via a residual connection before the [CLS] token is classified. Variants extend this: `EnsembleIntermapClassifier` adds a CNN-embedded intermap vector to the [CLS] output, and `EnsembleIntermapClassifier2` combines three modalities (two sequence streams via cross-attention plus a concatenated intermap embedding through a wider `2*embedding_dim` classifier). Single-modality baselines in `model.py` (Transformer, Dense, MaxPool classifiers) let you benchmark one foundation model at a time.

> [!TIP]
> **Why GPU memory stays modest:** every embedding model is explicitly run in `eval()` mode inside `torch.no_grad()` with outputs `.detach()`ed before the trainable encoder — the foundation models never receive gradients. Only the small downstream head (e.g., 1 layer, 4 heads, dimension 1280) is optimized, which is why the released checkpoints are compact files like `ensemble_baseline_h4_l1.pth` (h4 = 4 heads, l1 = 1 layer).

Sources: [src/models/model_ensemble.py](src/models/model_ensemble.py#L12-L17), [src/models/model_ensemble.py](src/models/model_ensemble.py#L86-L95), [src/models/model_ensemble.py](src/models/model_ensemble.py#L166-L171), [src/models/model.py](src/models/model.py#L72-L84), [src/models/embed_intermap.py](src/models/embed_intermap.py#L5-L18)

## Pretrained Checkpoints

Four project-specific checkpoints are published on Hugging Face and fetched by a single script. The download script creates two folders: `trained_models` (the four weights below) and `foundation_models` (cached automatically the first time a script runs, so later runs work offline).

| Checkpoint | File | Task |
|---|---|---|
| Ensemble | `ensemble_baseline_h4_l1.pth` | Step 1 — LLPS propensity (LLPS vs non-LLPS) |
| Ensemble Driver | `ensemble_driver_baseline_h4_l1.pth` | Step 2a — homotypic LLPS propensity |
| Ensemble Partner | `ensemble_partner_baseline_h4_l1.pth` | Step 2b — propensity to act as an LLPS partner |
| Ensemble Critical Region | `ensemble_critical_region_h4_l1.pth` | Residue-level LLPS profile / critical regions |

Installation is a three-command affair: create a virtual environment, clone the repository and `pip install -r requirements.txt`, then run `./checkpoints/download_ckpts.sh` on a GPU machine. The script itself is defensive — it checks for `wget` or `curl`, creates the target directories if missing, and downloads all four files into `trained_models`.

Sources: [README.md](README.md#L19-L33), [checkpoints/download_ckpts.sh](checkpoints/download_ckpts.sh#L10-L33), [checkpoints/download_ckpts.sh](checkpoints/download_ckpts.sh#L36-L48)

## Foundation Model Support

All sequence- and structure-based encoders are instantiated through one factory function, `get_sqn_embed_model`, which maps short names to local paths or Hugging Face hub identifiers. Every wrapper class (`ESMC_Embed`, `ESM3_Embed`, `ESM2_Embed`) exposes the same interface — `tokenize()` returning padded token ids and attention masks, and `forward()` returning padded per-residue embeddings — which is what allows models to be swapped into any classifier by editing a config string.

| Model name | Family | Hugging Face identifier |
|---|---|---|
| `esmc_300m` / `esmc_600m` | ESM Cambrian (sequence) | local checkpoint cache |
| `esm3_sm` | ESM3 (sequence) | local checkpoint cache |
| `esm2_8m` / `esm2_35m` / `esm2_150m` / `esm2_650m` | ESM2 (sequence) | `facebook/esm2_t*_UR50D` variants |
| `saprot_35m` / `saprot_650m` | SaProt (structure-aware 3Di) | `westlake-repl/SaProt_*_AF2` |

SaProt inputs look different from plain sequences because they interleave amino acids with structure tokens — for example `'M#EvVpQpL#VyQdYaKv'` — reflecting predicted or known 3D structure per residue. Structure maps enter the ensemble models through a separate CNN pathway: `IntermapEmbed` applies three convolution blocks, global average pooling, and a final MLP that projects each L×L intermap into a D-dimensional vector matching the language-model embedding dimension.

Sources: [src/models/embed_seq.py](src/models/embed_seq.py#L272-L297), [src/models/embed_seq.py](src/models/embed_seq.py#L38-L63), [src/models/model_ensemble.py](src/models/model_ensemble.py#L271-L272), [src/models/embed_intermap.py](src/models/embed_intermap.py#L20-L56)

## Repository Layout

The directory tree below mirrors what you will find after cloning. Reading it top-to-bottom matches the runtime flow: data and checkpoints feed the `src/` code, which is organized by responsibility.

```
LLPS_Predict/
├── checkpoints/              # download_ckpts.sh -> foundation_models/ + trained_models/
├── data/                     # processed CSVs (see breakdown below)
└── src/
    ├── experiments/          # one folder per model or analysis: *.sh + *_config.yml
    ├── loaders/              # PyTorch Dataset classes (single, pair, triplet inputs)
    ├── models/               # embeddings (embed_*.py) + classifiers (model*.py)
    ├── notebooks/            # tutorial.ipynb — library usage walkthrough
    ├── scripts/              # train*.py / test*.py / predict_*.py entry points
    └── utils/                # trainer loop, predictor, metrics, windowing, force field
```

The `data/` directory is split into **model-development splits** (`training/`, `validation/`, `test/`, each containing `llps_vs_non_llps_*.csv` and `driver_vs_partner_*.csv`) and **applied-analysis corpora** (`clinvar/`, `denovo_db/`, `human_proteome/`, `llps_driving_region/`, `cellular_localization/`). The full downloadable dataset is hosted externally; the download instructions place it inside `data/`. Each `experiments/` subfolder follows the same convention — a shell script paired with a YAML config — so once you understand one folder (e.g., `ensemble/`), every other folder reads the same way.

Sources: [README.md](README.md#L41-L55), [README.md](README.md#L57-L68)

## Suggested Reading Pathway

For a beginner, the catalog is ordered as a learning path, and this Overview is step one. The recommended progression:

1. **[Quick Start](2-quick-start)** — run your first end-to-end prediction with the tutorial notebook.
2. **[Checkpoints and Dataset Download Guide](3-checkpoints-and-dataset-download-guide)** — understand what `download_ckpts.sh` fetches and how to place the full datasets.
3. **[Tutorial Notebook Use Cases](4-tutorial-notebook-use-cases)** — protein-level scores, residue-level profiles, and mutagenesis analysis, each illustrated in `tutorial.ipynb`.
4. **[Architecture Overview](5-architecture-overview)** — then descend into the Deep Dive: encoders ([Protein Language Model Embedding Wrappers](6-protein-language-model-embedding-wrappers), [SaProt Structure-Aware 3Di Sequences](7-saprot-structure-aware-3di-sequences), [FINCHES Force-Field Interaction Maps](8-finches-force-field-interaction-maps)), prediction models ([Cross-Attention Sequence-Structure Fusion](9-cross-attention-sequence-structure-fusion)), residue-level analysis ([Sliding Window Critical Region Profiling](13-sliding-window-critical-region-profiling), [Mutagenesis Delta-LLPS Scoring](14-mutagenesis-delta-llps-scoring)), and training/evaluation ([Dataset Loaders and Pair Inputs](15-dataset-loaders-and-pair-inputs), [Frozen Backbone Training Strategy](16-frozen-backbone-training-strategy), [Evaluation Metrics and Test Loops](18-evaluation-metrics-and-test-loops)).

> [!TIP]
> **Prediction, not just training code:** the highest-level inference loop lives in `src/utils/predictor.py` — a single `predict()` function that runs a model over a dataloader in `eval()` mode, applies sigmoid to logits, and returns probabilities. If you only want to use the tool as a library, you never need to touch `experiments/` or the training loop at all.
