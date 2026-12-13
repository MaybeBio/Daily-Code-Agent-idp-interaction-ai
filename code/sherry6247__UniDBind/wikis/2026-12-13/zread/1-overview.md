
This page introduces **UniDBind**, the official implementation of *"Unified sequence-based prediction of DNA-binding across structured and disordered proteins"*. Here you will learn what problem the tool solves, what lives inside this repository, how the pieces fit together at a high level, and where to go next in the documentation. No prior experience with protein bioinformatics is required — every concept is explained before it is used.

## What Problem Does UniDBind Solve?

DNA-binding is a fundamental protein function: knowing *which residues* of a protein contact DNA helps biologists understand gene regulation and helps engineers design safer therapeutics. The hard part is that DNA-binding happens in two very different protein worlds. Most existing tools focus on **structured proteins** — proteins with a stable, well-folded 3D shape whose binding evidence can be traced in the BioLiP database. But a large class of proteins, called **intrinsically disordered proteins (IDPs)**, lack a fixed structure altogether; their binding regions are annotated in the DisProt database instead. A model trained only on folded proteins typically fails on IDPs, and vice versa.

UniDBind attacks both worlds with a *single sequence-based model*: you give it an amino acid sequence (a string of letters such as `MKTAYIAKQRQ...`), and it predicts, residue by residue and protein by protein, whether DNA binding occurs. Because it relies on the sequence plus derived features — not an experimental 3D structure — it covers both structured proteins and IDPs under one unified framework.

Sources: [README.md](/README.md#L11-L17)

## Two Annotation Tracks, One Unified Model

The repository ships with ready-to-use training, validation, and test splits organized as two parallel **annotation tracks**. Each record is a three-line block: a header line with the protein ID, the amino acid sequence, and a label string with one digit per residue. The crucial convention to remember is that **only label `1` means DNA-binding positive in both tracks**; every other label acts as a negative during training and evaluation.

| Track | Protein IDs | Label scheme |
| --- | --- | --- |
| **Structure-annotated** (`datasets/structure_annotated_datasets/`) | UniProt IDs, evidence traceable through BioLiP | `0` non-binding · `1` DNA-binding (positive) · `2` binds a non-DNA ligand |
| **Disorder-annotated** (`datasets/disorder_annoted_datasets/`) | DisProt IDs | `0` non-disordered · `1` disordered + DNA-binding (positive) · `2` disordered + non-DNA ligand · `3` disordered, non-binding function · `4` disordered, no function annotation |

> [!TIP]
> Label `2` (binding a *non-DNA* ligand) exists so researchers can check whether a DNA-binding model accidentally fires on other ligands — a common failure mode. When reading evaluation results later, remember that everything except `1` is treated as negative.

Sources: [README.md](/README.md#L29-L36), [readme.txt](/datasets/readme.txt#L1-L12)

## What Is Inside the Repository?

The repository is organized into five functional areas. The table below maps each area to its purpose so you always know where to look:

| Area | Location | Purpose |
| --- | --- | --- |
| Datasets | `datasets/` | Ready-made train/validation/test splits for both annotation tracks (stored as RTF, to be exported to plain text) |
| Preprocessing | `preprocess_folder/` | Scripts that compute the four feature views from raw sequences: ESM-2 embeddings, PSSM scores, secondary structure, and SASA |
| Model & training code | `mv_dbrpred/` | The neural network (`model.py`), dataset loader (`data.py`), training loop (`train.py`), evaluation (`evaluate_hybrid.py`), and metrics (`metrics.py`) |
| Entry-point scripts | `scripts/` | One-command launchers: `run_train.sh` for training and `run_evalute_hybrid.sh` for testing |
| Environment | `environment.yml` | Complete conda dependency specification, created with `conda env create -f environment.yml` |

Sources: [README.md](/README.md#L19-L57), [README.md](/README.md#L59-L77)

## Architecture at a Glance

The core model class is `MultiViewMoEModel`, described in the code as a *"Mechanism-aware Multi-View MoE for DNA-binding prediction"*. The diagram below shows the data flow. Prerequisite concept: a **view** is one independent way of describing a residue; the model projects each view into a shared hidden space, blends them, routes them through experts, and finally makes predictions at two granularities.

```mermaid
flowchart TB
    subgraph Inputs["Four Feature Views (one vector per residue)"]
        E["ESM-2 embeddings (L × 1280)"]
        P["PSSM / BLOSUM62 scores (L × 20)"]
        PH["Physicochemical descriptors (L × 7)"]
        AUX["SS + SASA + disorder annotations"]
    end
    subgraph Model["MultiViewMoEModel"]
        PE["ViewProjector"] --> GF
        PP["ViewProjector"] --> GF
        PPP["ViewProjector"] --> GF
        GF["GatedFusion — learned per-residue weights"] --> MOE["MoELayer — 4 experts + router"]
        MOE --> SCE["SequenceContextEncoder — Transformer (global context)"]
        SCE --> LCE["LocalContextEncoder — multi-scale CNN (kernels 3/5/7/11)"]
        LCE --> RH["Residue head → per-residue binding score"]
        LCE --> POOL["MaskedAttentionPooling"] --> PH2["Protein head → per-protein binding score"]
    end
    AUX -.-> PB["PrivilegedBranch (training only)"]
    PB -.->|KL + contrastive distillation| RH
    E --> PE
    P --> PP
    PH --> PPP
```

Three design decisions are worth noticing as a newcomer. First, the three main sequence views (ESM-2, PSSM, physicochemical) are fused with a **learned gate** — the network itself decides, per residue, how much to trust each view, rather than a fixed weighting. Second, the **Mixture-of-Experts (MoE) layer** contains four small feed-forward experts and a router that softly mixes their outputs; a regularization term keeps expert usage balanced. Third, structure-derived signals (secondary structure, SASA, disorder annotations) enter through *auxiliary branches that exist only during training* — they teach the main model via distillation and are discarded at inference time.

> [!TIP]
> This training-only privileged-information design has a big practical consequence: once trained, UniDBind needs **only the protein sequence** to make predictions. You never need a PDB structure or DSSP at inference time — the expensive structure features were used solely as teachers during training.

Sources: [model.py](/mv_dbrpred/model.py#L50-L69), [model.py](/mv_dbrpred/model.py#L86-L114), [model.py](/mv_dbrpred/model.py#L165-L201), [model.py](/mv_dbrpred/model.py#L252-L280), [model.py](/mv_dbrpred/model.py#L414-L489)

## The Four Feature Views

Each residue is described from complementary angles before it ever reaches the model. The table summarizes where each view comes from and its documented dimensions:

| Feature view | Producer script | Description | Output shape |
| --- | --- | --- | --- |
| ESM-2 embeddings | `preprocess_folder/precompute_esm2_embeddings.py` | Contextual vectors from the pretrained protein language model `facebook/esm2_t33_650M_UR50D` (last layer, `last_hidden_state`) | `(L, 1280)` float32 |
| Evolutionary scores | `preprocess_folder/gen_pssm.py` | PSI-BLAST PSSMs, or a BLOSUM62 fallback when no homologs exist; sigmoid-normalized on load | `(L, 20)` |
| Physicochemical descriptors | Computed on-the-fly via `aa.py` lookup | Charge, hydrophobicity, polarity, flexibility, volume, molecular weight, pI — standardized per column | `(L, 7)` |
| Structure features | `preprocess_folder/precompute_ss_sasa_from_pdb.py` | DSSP secondary structure codes and solvent-accessible surface area, extracted with `mkdssp`; optional (privileged) | per-residue annotations |

Sources: [README.md](/README.md#L49-L57), [readme.md](/preprocess_folder/readme.md#L13-L21), [readme.md](/preprocess_folder/readme.md#L38-L59)

## End-to-End Workflow

Putting it all together, a full UniDBind session follows this lifecycle. The datasets bundled in the repo are RTF documents, so the first data step is exporting them to plain text with the exact directory layout the scripts expect (`Structure_annotated proteins/` and `Disorder_annotatred proteins/` under a common `--data_root`).

```mermaid
flowchart LR
    A["Create conda env<br/>conda env create -f environment.yml"] --> B["Export RTF splits<br/>to plain text"]
    B --> C["Precompute features<br/>ESM-2 · PSSM · SS/SASA"]
    C --> D["Train<br/>bash scripts/run_train.sh"]
    D --> E["Evaluate<br/>bash scripts/run_evalute_hybrid.sh"]
```

Training is launched with a single script that wires all feature directories together — the reference configuration uses 50 epochs, batch size 4, learning rate 2e-4, and hidden dimension 256. Evaluation reports standard binary-classification metrics at **both** the residue level and the protein level: AUROC, AUPRC, accuracy, balanced accuracy, MCC, F1, sensitivity, and specificity.

Sources: [README.md](/README.md#L38-L57), [run_train.sh](/scripts/run_train.sh#L4-L17), [metrics.py](/mv_dbrpred/metrics.py#L40-L73)

## Project Layout

For quick orientation, here is the full directory tree of the repository:

```text
UniDBind/
├── README.md                          # This guide's primary source
├── environment.yml                    # Conda environment specification
├── datasets/
│   ├── readme.txt                     # Label definitions for both tracks
│   ├── disorder_annoted_datasets/     # DisProt-annotated splits (train/val/test)
│   └── structure_annotated_datasets/  # BioLiP/UniProt-annotated splits (train/val/test)
├── preprocess_folder/                 # Feature extraction pipeline
│   ├── aa.py                          # Physicochemical lookup table
│   ├── gen_pssm.py                    # PSI-BLAST / BLOSUM62 features
│   ├── precompute_esm2_embeddings.py  # ESM-2 (1280-d) embeddings
│   ├── precompute_ss_sasa_from_pdb.py # DSSP SS + SASA extraction
│   └── readme.md                      # Preprocessing guide with exact commands
├── mv_dbrpred/                        # Model, training, and evaluation package
│   ├── model.py                       # MultiViewMoEModel + losses
│   ├── data.py                        # Dataset loader and batching
│   ├── train.py                       # Training loop entry point
│   ├── evaluate_hybrid.py             # Cross-track evaluation entry point
│   ├── metrics.py                     # Residue & protein metrics
│   ├── test.py                        # Inference utilities
│   └── utils.py                       # Shared helpers
└── scripts/
    ├── run_train.sh                   # One-command training
    └── run_evalute_hybrid.sh          # One-command evaluation
```

Sources: [README.md](/README.md#L1-L82)

## Where to Go Next

This overview gave you the 10,000-foot view. The recommended path through the rest of the documentation, tailored for getting hands-on quickly, is:

1. **[Quick Start](2-quick-start)** — run your first training and evaluation command end to end.
2. **[Environment Setup With Conda](3-environment-setup-with-conda)** — reproduce the exact software stack via `environment.yml`.
3. **[Dataset Format And Annotation Tracks](4-dataset-format-and-annotation-tracks)** — master the three-line record format and the label semantics introduced above.
4. **[Architecture Overview](5-architecture-overview)** — a deeper structural walkthrough of `MultiViewMoEModel` beyond today's glance.
5. **[Configuration And Scripts Reference](21-configuration-and-scripts-reference)** — every flag accepted by `run_train.sh` and `run_evalute_hybrid.sh`.

If you later want to understand *why* the model works — the fusion gates, expert routing, distillation, and imbalanced-loss machinery — continue into the **Multi-View Feature Engineering** ([ESM-2 Embedding Extraction](6-esm-2-embedding-extraction), [PSSM And Evolutionary Features](7-pssm-and-evolutionary-features)) and **Model Core** ([Gated Multi-View Fusion](10-gated-multi-view-fusion), [Mixture-of-Experts Routing](11-mixture-of-experts-routing)) sections of the Deep Dive catalog.
