

This page is the structural map of UniDBind's Deep Dive section: it explains *how the pieces fit together* before the specialized pages dissect each piece. UniDBind is a sequence-based predictor of DNA-binding proteins and residues that operates uniformly across **structured proteins** and **intrinsically disordered proteins (IDPs)**. The system combines four input representations, fuses them through a gated mechanism, routes the fused signal through a Mixture-of-Experts layer, and emits two coupled predictions — per-residue binding probabilities and a per-protein binding score. Everything here is traceable to the `mv_dbrpred` package, the `preprocess_folder` feature extractors, and the `scripts` entry points. For dataset formats and label semantics, first review [Dataset Format And Annotation Tracks](4-dataset-format-and-annotation-tracks); for installation, see [Environment Setup With Conda](3-environment-setup-with-conda).

Sources: [README.md](/README.md#L15-L18)

## System at a Glance: Repository Layout

The repository separates *offline feature manufacturing* (`preprocess_folder/`), *the learning system* (`mv_dbrpred/`), and *orchestration* (`scripts/`). The core package is compact — eight Python modules — with `model.py` as the architectural center of gravity, containing the network, all training losses, and the privileged distillation machinery in one file.

```text
UniDBind/
├── README.md                    # Project overview, dataset & usage guide
├── environment.yml              # Conda environment definition
├── datasets/                    # Two-track splits (RTF records)
│   ├── disorder_annoted_datasets/
│   └── structure_annotated_datasets/
├── preprocess_folder/           # Offline feature extraction
│   ├── precompute_esm2_embeddings.py   # ESM-2 (L, 1280) per residue
│   ├── gen_pssm.py                     # PSI-BLAST PSSM / BLOSUM62 fallback
│   ├── precompute_ss_sasa_from_pdb.py  # DSSP secondary structure + SASA
│   └── aa.py                           # Physicochemical lookup tables
├── mv_dbrpred/                  # Core learning system
│   ├── model.py                 # MultiViewMoEModel + all loss modules (725 lines)
│   ├── data.py                  # HybridDBRpred2024 dataset + collation (459 lines)
│   ├── train.py                 # Training loop orchestration
│   ├── evaluate_hybrid.py       # Stratified test evaluation + export
│   ├── metrics.py               # Accumulator: residue/protein/stratified metrics
│   ├── utils.py                 # Batch contract, seeding, path resolution
│   ├── aa.py                    # Amino-acid encoding (PAD_IDX, descriptors)
│   └── test.py
└── scripts/
    ├── run_train.sh             # Training entry point
    └── run_evalute_hybrid.sh    # Evaluation entry point
```

| Module | Responsibility | Key exports |
| --- | --- | --- |
| `model.py` | Network architecture, forward pass, loss stack | `MultiViewMoEModel`, `Batch` |
| `data.py` | Dataset parsing, feature lookup, batch collation | `HybridDBRpred2024`, `collate_batch` |
| `train.py` | Data/model wiring, optimization, checkpointing | CLI with ~25 hyperparameters |
| `evaluate_hybrid.py` | Test-split inference, prediction export | Stratified per-track metrics |
| `metrics.py` | Binary metrics + accumulation | `Accumulator`, `_bin_metrics` |

Sources: [README.md](/README.md#L36-L60), [scripts/run_train.sh](/scripts/run_train.sh#L1-L18), [mv_dbrpred/evaluate_hybrid.py](/mv_dbrpred/evaluate_hybrid.py#L1-L25)

## Architectural Thesis: One Model, Two Protein Regimes

UniDBind's central design decision is a **single sequence-centered trunk serving two annotation regimes**. Every example carries a `subset` tag — `"structure"` or `"disorder"` — and both tracks share one decoding rule: only label digit `1` means DNA-binding, so the disorder track's digits `2/3/4` (disordered but non-DNA-binding functions) are treated as negatives. This unification is what allows one network to learn across BioLiP-traceable structured proteins and DisProt-curated IDPs.

The second principle is **privileged information at training time only**. Structure annotations (secondary structure, SASA) exist only for the structured subset and disorder annotations only for the disorder subset — they are fed to auxiliary branches whose *gradients*, not whose inputs, shape the main trunk. At inference the model consumes only the three sequence-derived views, which is what makes it deployable on proteins with no structural data at all.

Sources: [mv_dbrpred/data.py](/mv_dbrpred/data.py#L164-L183), [mv_dbrpred/model.py](/mv_dbrpred/model.py#L414-L418), [README.md](/README.md#L26-L34)

## End-to-End Dataflow

Three feature families are precomputed offline (ESM-2 embeddings, PSSMs, DSSP SS/SASA), while the seventh physicochemical descriptors are computed in-memory from the sequence during loading. The `HybridDBRpred2024` dataset resolves feature files through multi-candidate path search, applies length filtering (`max_len`), and `collate_batch` pads each batch to its longest sequence with a validity mask that every downstream module respects.

```mermaid
flowchart LR
    subgraph RAW["Raw 3-line records"]
        S1["structure_annotated_*.txt"]
        S2["disorder_annotated_*.txt"]
    end
    subgraph OFFLINE["Offline preprocessing"]
        P1["ESM-2 cache<br/>(L, 1280)"]
        P2["PSSM cache<br/>(L, 20)"]
        P3["DSSP SS + SASA<br/>(L, 3) + (L, 1)"]
    end
    subgraph LOADER["HybridDBRpred2024"]
        L1["Sequence + label parsing<br/>in-memory physchem (L, 7)"]
        L2["collate_batch<br/>padding + mask"]
    end
    M["MultiViewMoEModel"]
    T["train.py<br/>AdamW + AMP + early stop"]
    E["evaluate_hybrid.py<br/>stratified metrics + export"]

    S1 --> L1
    S2 --> L1
    P1 --> L2
    P2 --> L2
    P3 --> L2
    L1 --> L2 --> M
    M --> T
    M --> E
```

Sources: [preprocess_folder/readme.md](/preprocess_folder/readme.md#L13-L36), [mv_dbrpred/data.py](/mv_dbrpred/data.py#L219-L264), [mv_dbrpred/train.py](/mv_dbrpred/train.py#L113-L141)

## The Feature Views

Each residue is represented by views of radically different dimensionality and provenance. The three inference views span four orders of magnitude in dimension (1280 vs 20 vs 7), which is precisely why the architecture begins with per-view projection into a shared hidden space. The three training-only views are the privileged annotations routed to auxiliary branches.

| View | Tensor shape | Dim | Origin | Availability |
| --- | --- | --- | --- | --- |
| ESM-2 embeddings | `(B, L, 1280)` | 1280 | `esm2_t33_650M_UR50D` final `last_hidden_state`, cached as `.npy` | Inference |
| PSSM scores | `(B, L, 20)` | 20 | PSI-BLAST or BLOSUM62 fallback; sigmoid-squashed on load | Inference |
| Physicochemical | `(B, L, 7)` | 7 | Charge, hydrophobicity, polarity, flexibility, volume, MW, pI — computed from sequence at load time | Inference |
| Secondary structure | `(B, L, 3)` | 3 | DSSP one-hot over H/E/C | Training-only (privileged) |
| SASA | `(B, L, 1)` | 1 | DSSP-derived solvent accessibility | Training-only (privileged) |
| Disorder | `(B, L, 1)` | 1 | Derived from label digits ≠ 0 in the disorder track | Training-only (privileged) |

The PSSM loader applies `sigmoid(x) = 1/(1+e^(-x))` element-wise so a raw score of zero maps to 0.5, and truncates or zero-pads to the sequence length — a normalization step baked into `data.py` rather than the preprocessing scripts.

Sources: [preprocess_folder/readme.md](/preprocess_folder/readme.md#L13-L30), [mv_dbrpred/data.py](/mv_dbrpred/data.py#L28-L70), [mv_dbrpred/data.py](/mv_dbrpred/data.py#L164-L183), [mv_dbrpred/train.py](/mv_dbrpred/train.py#L94-L98)

## Model Forward Pass: From Views to Dual Predictions

The forward pass is a five-stage pipeline. Note the two **residual additions** in the context stage: the local CNN output and the Transformer output are each added back to their inputs (`Z = Z + Z_local`, then `Z_ctx = Z + Z_ctx`), so the global encoder operates on locally refined features rather than replacing them.

```mermaid
flowchart TB
    subgraph VIEWS["Batch views"]
        ESM["esm2 (B, L, 1280)"]
        PSSM["pssm (B, L, 20)"]
        PHYS["phys (B, L, 7)"]
    end
    subgraph PROJ["Stage 1 - ViewProjector x3"]
        PE["proj_esm"]
        PP["proj_pssm"]
        PX["proj_phys"]
    end
    GF["Stage 2 - GatedFusion to H (B, L, d)"]
    MOE["Stage 3 - MoELayer to Z, alpha (B, L, K)"]
    LC["Stage 4a - LocalContextEncoder<br/>Conv1d k=3,5,7,11 (residual)"]
    SC["Stage 4b - SequenceContextEncoder<br/>pre-LN Transformer (residual)"]
    RH["res_head - res_logits (B, L)"]
    MP["MaskedAttentionPooling"]
    PH["prot_head - prot_logits (B,)"]
    subgraph PRIV["Training-only privileged branches"]
        SB["struct_branch<br/>SS + SASA"]
        DB["dis_branch<br/>disorder"]
    end

    ESM --> PE --> GF
    PSSM --> PP --> GF
    PHYS --> PX --> GF
    GF --> MOE --> LC --> SC
    SC --> RH
    SC --> MP --> PH
    PRIV -. "distillation losses" .-> GF
```

| Component | Signature | Design notes |
| --- | --- | --- |
| `ViewProjector` ×3 | `(B, L, in_dim) → (B, L, d)` | Linear → LayerNorm → GELU → Dropout → Linear |
| `GatedFusion` | 3 views → `H (B, L, d)` | Softmax gate over concatenated views; per-position weighting |
| `MoELayer` | `H → Z, α (B, L, K)` | Softmax router; expert outputs mixed by weights |
| `LocalContextEncoder` | `Z → Z_local` | Four parallel Conv1d branches (k=3,5,7,11), concatenated |
| `SequenceContextEncoder` | `Z → Z_ctx` | Pre-LN Transformer (`norm_first=True` for stability) |
| `MaskedAttentionPooling` | `Z_ctx → (B, d)` | Padding positions forced to `-inf` before softmax |
| `res_head` / `prot_head` | → `(B, L)` / `(B,)` | Two-layer MLP heads |

A critical routing property: the MoE router consumes only `H` — the fused *sequence* representation. The source marks this explicitly as "sequence-conditioned (no privileged info)", guaranteeing the expert structure learned during training remains valid at inference when privileged annotations are absent.

> [!TIP]
> The privileged branches inject information **only through the loss** — the forward trunk never receives SS/SASA/disorder tensors. This is why `evaluate_hybrid.py` can score IDPs that have no PDB structure: the architecture separates *what the model may see* from *what the trainer may know*.

Note that `model.py` also contains two stronger variants — `EnhancedResidueHead` (skip-connected 3-layer head) and `EnhancedPrivilegedBranch` (cross-attention from sequence queries to structure keys) — which are **not instantiated** by `MultiViewMoEModel`; the production path uses the plain `PrivilegedBranch` and simple two-layer heads.

Sources: [mv_dbrpred/model.py](/mv_dbrpred/model.py#L557-L597), [mv_dbrpred/model.py](/mv_dbrpred/model.py#L86-L116), [mv_dbrpred/model.py](/mv_dbrpred/model.py#L252-L280), [mv_dbrpred/model.py](/mv_dbrpred/model.py#L146-L166)

## Training-Time Extensions: Privileged Branches and the Loss Stack

During training, each privileged branch encodes its annotation (SS+SASA concatenation for the structured subset, disorder flags for the disorder subset) and is distilled into the main trunk through three masked channels: **representation MSE** on the fused features `H`, **temperature-scaled binary KL** on residue logits, and **InfoNCE contrastive alignment** restricted to positive binding residues. Crucially, each distillation term is masked to only the samples whose `subset` matches the branch — the structure branch never sees disorder examples and vice versa, and each branch's contribution is normalized by the number of active branches.

The total loss is a weighted composition of five objectives. Residue learning uses a deliberately aggressive imbalanced-loss cocktail (asymmetric focal + Dice + online hard example mining), while protein-level learning is plain BCE — the hierarchy between the two is then tied together by the consistency term penalizing divergence between the protein probability and the maximum residue probability.

| Loss term | Level | Composition | Weight |
| --- | --- | --- | --- |
| `loss_res` | Residue | `focal + 0.5·Dice + 0.3·OHEM` | 1.0 |
| `loss_prot` | Protein | BCE-with-logits | 0.5 |
| `loss_distill` | Representation | `masked MSE + temperature KL + 0.1·InfoNCE` | 0.3 |
| `loss_route` | Routing | Load-balance KL + deviation from target entropy ratio | `route_loss_weight` (0.1) |
| `loss_hier` | Consistency | `|sigmoid(prot_logits) − max masked residue prob|` | 0.2 |

At evaluation time the distillation terms vanish (they are computed inside `if self.training:`), and the returned loss reduces to `loss_res + loss_prot + route + hier` — the model object doubles as its own evaluator without architectural surgery.

Sources: [mv_dbrpred/model.py](/mv_dbrpred/model.py#L636-L704), [mv_dbrpred/model.py](/mv_dbrpred/model.py#L494-L517), [mv_dbrpred/model.py](/mv_dbrpred/model.py#L361-L387), [mv_dbrpred/model.py](/mv_dbrpred/model.py#L619-L633)

## Inference and Evaluation Flow

Evaluation loads a checkpoint into `MultiViewMoEModel`, sweeps the test loader under `torch.no_grad()`, and feeds both prediction levels into `Accumulator`. Beyond aggregate protein and residue metrics, the accumulator records each sample's `subset` tag, enabling **stratified cross-track evaluation** — the same model scored separately on structured and disordered proteins, which is the central experimental claim of the project. All per-protein residue probabilities are additionally exported to `predictions/{subset}/{split}/` as `.npy` arrays plus CSV summaries, keyed by protein ID.

The metric suite computed by `_bin_metrics` covers AUROC, AUPRC, balanced accuracy, MCC, accuracy, precision, F1, sensitivity, and specificity at a 0.5 threshold, with AUROC/AUPRC returning `None` gracefully when a class is absent (e.g., a protein with no binding residues).

Sources: [mv_dbrpred/evaluate_hybrid.py](/mv_dbrpred/evaluate_hybrid.py#L39-L94), [mv_dbrpred/evaluate_hybrid.py](/mv_dbrpred/evaluate_hybrid.py#L98-L120), [mv_dbrpred/metrics.py](/mv_dbrpred/metrics.py#L40-L65)

## Configuration Surface and Reproducibility Notes

The training CLI exposes the architecture directly: `hidden_dim` (default 256), `num_experts` (default 3), `distill_temperature` (4.0), and routing-regularization knobs (`route_loss_weight`, `route_entropy_target`). The reference `run_train.sh` fixes `hidden_dim=256`, `batch_size=4`, `lr=2e-4`, 50 epochs, and patience-15 early stopping keyed on the **mean of protein AUROC and residue AUROC** — a composite selection criterion that prevents either prediction level from dominating checkpoint choice.

| Parameter | `train.py` default | `run_train.sh` | `run_evalute_hybrid.sh` |
| --- | --- | --- | --- |
| `hidden_dim` | 256 | 256 | not shown (checkpoint) |
| `num_experts` | 3 | not set → 3 | **14** |
| `batch_size` | 8 | 4 | 4 |
| `lr` | 1e-4 | 2e-4 | — |
| `max_len` | 5500 | not set → 5500 | — |

> [!TIP]
> Two silent-failure hazards are documented in the repo itself: `run_evalute_hybrid.sh` warns that a `pssm_root` mismatch makes the PSSM loader return **all-zero features** (metrics look plausible but are wrong), and the evaluation script pins `--num_experts 14` while training defaults to 3 — any architecture hyperparameter passed at evaluation must match the checkpoint's saved `args`, since the MoE router shape is fixed at construction time.

Sources: [mv_dbrpred/train.py](/mv_dbrpred/train.py#L59-L105), [mv_dbrpred/train.py](/mv_dbrpred/train.py#L207-L241), [scripts/run_evalute_hybrid.sh](/scripts/run_evalute_hybrid.sh#L13-L20), [scripts/run_train.sh](/scripts/run_train.sh#L5-L18)

## Where to Go Next

The architecture decomposes naturally along its forward-pass stages and its training-time machinery. Recommended progression:

1. **Fusion and routing mechanics**: [Gated Multi-View Fusion](10-gated-multi-view-fusion) → [Mixture-of-Experts Routing](11-mixture-of-experts-routing)
2. **Context encoding and prediction**: [Local And Global Context Encoders](12-local-and-global-context-encoders) → [Dual Prediction Heads](13-dual-prediction-heads)
3. **Training objectives**: [Privileged Information Distillation](14-privileged-information-distillation) → [Imbalanced Loss Design](15-imbalanced-loss-design) → [Hierarchical Consistency Loss](16-hierarchical-consistency-loss) → [Training Loop And Optimization](17-training-loop-and-optimization)
4. **Measurement and inputs**: [Residue And Protein Metrics](18-residue-and-protein-metrics) → [Stratified Cross-Track Evaluation](19-stratified-cross-track-evaluation) → [Dataset Loader Internals](20-dataset-loader-internals)
5. **Operational reference**: [Configuration And Scripts Reference](21-configuration-and-scripts-reference)

If you need the upstream feature provenance first, branch to [ESM-2 Embedding Extraction](6-esm-2-embedding-extraction), [PSSM And Evolutionary Features](7-pssm-and-evolutionary-features), [Physicochemical Descriptor Encoding](8-physicochemical-descriptor-encoding), or [Structure Features From DSSP](9-structure-features-from-dssp).