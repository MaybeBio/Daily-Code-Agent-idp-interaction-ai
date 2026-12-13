

This page explains how UniDBind converts raw amino acid letters into **seven residue-level physicochemical descriptors** — one of the three "views" the model fuses for DNA-binding prediction. Unlike the ESM-2 and PSSM views, which require expensive offline preprocessing and disk caches, the physicochemical view is computed **deterministically, in-memory, on the fly** from the sequence itself. By the end of this page you will understand the descriptor table, its normalization scheme, how the feature tensor flows from the dataset loader into the model's fusion layer, and how to configure its dimensionality.

Sources: [aa.py](/mv_dbrpred/aa.py#L1-L4), [readme.md](/preprocess_folder/readme.md#L53-L55)

## Where This View Fits in the Architecture

UniDBind is a multi-view model: each protein sequence is represented from three complementary angles — a deep contextual view (ESM-2 embeddings), an evolutionary view (PSSM), and a **hand-crafted biophysical view** (the 7 physicochemical descriptors). Each view is projected into a shared hidden space by its own `ViewProjector`, then combined by a `GatedFusion` module that learns a per-residue weighted average. The physicochemical view supplies interpretable, sequence-intrinsic signals — charge, hydrophobicity, flexibility — that complement what the neural language model and evolutionary profiles capture. The concept relationship below shows how the descriptor table defined once in preprocessing is consumed at both training and inference time:

```mermaid
flowchart LR
    subgraph Preprocess["Preprocessing module"]
        T["_PHYSCHEM_TABLE<br/>(20 residues x 7 raw scales)"]
        N["Z-score normalization<br/>computed once at import"]
        T --> N
    end
    subgraph Runtime["mv_dbrpred runtime package"]
        A["mv_dbrpred/aa.py<br/>(identical module copy)"]
        D["data.py<br/>HybridDBRpred2024 dataset"]
        M["model.py<br/>MultiViewMoEModel"]
    end
    N -.->|"same table duplicated<br/>into runtime package"| A
    A -->|"physchem_features(seq_idx)"| D
    D -->|"Batch.phys (B, L, 7)"| M
    M -->|"proj_phys + GatedFusion"| O["Fused representation H"]
```

Sources: [data.py](/mv_dbrpred/data.py#L19-L24), [model.py](/mv_dbrpred/model.py#L444-L450)

## The Seven Descriptors

Each residue is characterized by seven scalar properties, stored in a lookup table of shape `(20, 7)`. The descriptors and their canonical sources are documented in the module comment block: **charge**, **hydrophobicity** (Kyte–Doolittle scale), **polarity** (Grantham scale), **flexibility** (Vihinen scale), **volume** (Zamyatnin scale), **molecular weight**, and **isoelectric point (pI)** — always in that column order. These are classical protein-informatics scales: for example, Kyte–Doolittle hydrophobicity measures how strongly a residue avoids water (DNA-binding interfaces often mix charged and hydrophobic patterns), while Vihinen flexibility correlates with loop regions where disordered binding frequently occurs.

| Column | Descriptor | Scale source | Intuitive meaning |
| --- | --- | --- | --- |
| 0 | Charge | Standard side-chain charge | Attraction to negatively charged DNA backbone |
| 1 | Hydrophobicity | Kyte–Doolittle | Water avoidance of the side chain |
| 2 | Polarity | Grantham | Tendency to form polar interactions |
| 3 | Flexibility | Vihinen | Local conformational mobility |
| 4 | Volume | Zamyatnin | Steric size of the residue |
| 5 | Molecular weight | Standard residue mass | Physical mass contribution |
| 6 | pI | Isoelectric point | pH at which the residue is charge-neutral |

A few concrete raw values from the table illustrate the dynamic range the normalization must handle — pI spans from 2.77 (Asp) to 10.76 (Arg), and volume from 60.1 (Gly) to 227.8 (Trp):

| AA | Charge | Hydrophobicity | Polarity | Flexibility | Volume | Mol. weight | pI |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A (Ala) | 0.0 | 1.8 | 8.1 | 0.360 | 88.6 | 89.09 | 6.01 |
| D (Asp) | −1.0 | −3.5 | 13.0 | 0.510 | 111.1 | 133.10 | 2.77 |
| R (Arg) | +1.0 | −4.5 | 10.5 | 0.530 | 173.4 | 174.20 | 10.76 |
| G (Gly) | 0.0 | −0.4 | 9.0 | 0.540 | 60.1 | 75.03 | 5.97 |
| W (Trp) | 0.0 | −0.9 | 5.4 | 0.310 | 227.8 | 204.23 | 5.89 |

Note that histidine receives a partial charge of **0.5**, reflecting its weakly basic imidazole side chain at physiological pH.

Sources: [aa.py](/mv_dbrpred/aa.py#L22-L52)

## From Raw Sequence to Feature Tensor

The full pipeline takes a raw sequence string and ends with a padded batch tensor ready for the model. Every step is deterministic and requires no external files:

```mermaid
flowchart TD
    A["Raw sequence string<br/>e.g. MKTAYIAK"] --> B["encode_sequence()<br/>uppercase, map to indices 0-21"]
    B --> C["seq_idx tensor of shape (L,)"]
    C --> D["physchem_features(seq_idx)<br/>row lookup in normalized (22, 7) table"]
    D --> E["phys tensor of shape (L, 7)"]
    E --> F["collate_batch()<br/>zero-padded to (B, L_max, 7)"]
    F --> G["ViewProjector<br/>Linear - LayerNorm - GELU - Dropout - Linear"]
    G --> H["h_phys (B, L, hidden_dim)"]
    H --> I["GatedFusion<br/>softmax-weighted sum with h_esm, h_pssm"]
```

**Step 1 — Sequence encoding.** `encode_sequence` uppercases the input and maps each character through `AA_TO_IDX`, built from the fixed alphabet `"ACDEFGHIKLMNPQRSTVWY"` (indices 0–19). Any non-standard character (e.g., `X`, `B`, `Z`) falls back to `UNK_IDX = 20`, and index 21 is reserved for batch padding, giving `VOCAB_SIZE = 22`.

Sources: [aa.py](/mv_dbrpred/aa.py#L7-L16)

**Step 2 — Table lookup.** `physchem_features` takes the `(L,)` index tensor and gathers rows from the precomputed `(22, 7)` numpy table (moved to the input's device for GPU efficiency). An index `clamp(0, VOCAB_SIZE - 1)` guards against out-of-range values. Its batch counterpart, `physchem_features_batch`, performs the identical lookup for a `(B, L)` tensor, producing `(B, L, 7)` in one vectorized gather.

Sources: [aa.py](/mv_dbrpred/aa.py#L63-L75)

**Step 3 — Batch padding.** The `collate_batch` function pre-allocates `torch.zeros(B, max_len, PHYSCHEM_DIM)` and copies each sample's features into `phys[i, :L]`, so padded trailing positions are guaranteed to be all-zero vectors — matching the table's zero rows for `UNK`/`PAD`.

Sources: [data.py](/mv_dbrpred/data.py#L403-L431)

> [!TIP]
> The runtime consumes the copy in `mv_dbrpred/aa.py`, while `preprocess_folder/aa.py` holds an identical standalone copy for offline/experimental use. If you ever edit the descriptor table, you **must** keep both copies in sync — the training pipeline imports only from `mv_dbrpred.aa` (see `data.py` line 19), so editing `preprocess_folder/aa.py` alone changes nothing at training time.

## Normalization: Z-Scoring Across the Amino Acid Alphabet

Raw descriptor scales are wildly heterogeneous — volume is in the hundreds, flexibility in the 0.3–0.5 range — so the table is standardized **once, at module import time**. The code stacks the 20 standard-amino-acid rows into a `(20, 7)` matrix, then applies a z-score per column: `(x - mean) / (std + 1e-8)`, where `std` is the *population* standard deviation across the 20 amino acids and the `1e-8` epsilon prevents division by zero for near-constant columns (e.g., charge, which only takes values −1, 0, 0.5, 1). Finally, two all-zero rows are appended for the `UNK` and `PAD` indices, producing the final `(22, 7)` lookup table.

A subtle but important consequence of this design: **statistics are computed over the amino acid alphabet, not over the dataset**. The result is fully deterministic — no data leakage across train/test splits, no dependency on dataset composition, and identical features regardless of which proteins you load.

Sources: [aa.py](/mv_dbrpred/aa.py#L54-L61), [readme.md](/preprocess_folder/readme.md#L55-L59)

## On-the-Fly Computation vs. Cached Feature Views

The physicochemical view is architecturally unique among the three fused views: it is the **only one derived purely from the sequence string at data-loading time**. This has practical consequences for beginners running the pipeline — you never need to precompute anything for this view, and it is always length-aligned with the sequence by construction. The comparison below summarizes how each view reaches the model:

| Property | Physicochemical view | PSSM view | ESM-2 view |
| --- | --- | --- | --- |
| Source | Lookup table in code | `.pssm` / `.npy` files (BLOSUM62 fallback or PSI-BLAST) | `.npy` per-residue embeddings (650M-param model) |
| Computed | At `__getitem__` time, in memory | Offline preprocessing script | Offline preprocessing (GPU recommended) |
| Output shape | `(L, 7)` | `(L, 20)` | `(L, 1280)` |
| Missing-data behavior | Impossible — always derivable | Zeros if file not found | `None` if file not found |
| Length alignment | Guaranteed by construction | Truncate/zero-pad on load | Truncate/zero-pad on load |

Because `physchem_features` only depends on the sequence itself, the dataset loader computes it as step 2 of `__getitem__`, immediately after integer encoding — with no disk I/O, no cache directories, and no configuration flags.

Sources: [data.py](/mv_dbrpred/data.py#L324-L343), [data.py](/mv_dbrpred/data.py#L345-L358)

## Downstream Consumption in the Model

Inside `MultiViewMoEModel`, the `(B, L, 7)` tensor flows through a dedicated projection branch and into fusion. The forward pass first projects all three views: `h_phys = self.proj_phys(batch.phys)`, then fuses them into the shared representation `H = self.fusion(h_esm, h_pssm, h_phys)`. The `ViewProjector` is a two-layer MLP (Linear → LayerNorm → GELU → Dropout → Linear) that lifts the 7 raw dimensions to `hidden_dim`, and `GatedFusion` computes a softmax gate over the concatenated views so each residue position can adaptively weight physicochemical vs. evolutionary vs. contextual evidence.

Sources: [model.py](/mv_dbrpred/model.py#L578-L584), [model.py](/mv_dbrpred/model.py#L35-L69)

### Configuring the Descriptor Dimensionality

There is one configuration subtlety beginners should know. The model constructor declares `phys_dim: int = 10` as its *internal* default, but the training script always overrides it via the command line: `--phys_dim` defaults to **7** in `train.py` and is passed explicitly to the constructor. Since the loader hard-codes `PHYSCHEM_DIM = 7` when allocating the padded batch, changing `--phys_dim` to any value other than 7 would cause a shape mismatch inside `proj_phys`. In practice, you should leave this flag at its default.

| Setting | Location | Value |
| --- | --- | --- |
| `PHYSCHEM_DIM` constant | `mv_dbrpred/aa.py` | 7 (hard-coded) |
| `--phys_dim` CLI default | `mv_dbrpred/train.py` | 7 |
| `phys_dim` model constructor default | `mv_dbrpred/model.py` | 10 (always overridden by CLI) |
| Batch allocation | `data.py` `collate_batch` | `zeros(B, max_len, PHYSCHEM_DIM)` |

Sources: [train.py](/mv_dbrpred/train.py#L94-L95), [train.py](/mv_dbrpred/train.py#L147-L150), [model.py](/mv_dbrpred/model.py#L420-L447)

> [!TIP]
> The mismatch between the model's constructor default (`phys_dim=10`) and the actual feature width (`PHYSCHEM_DIM=7`) is harmless only because `train.py` passes `args.phys_dim` explicitly. If you instantiate `MultiViewMoEModel` directly in a notebook or evaluation script, always pass `phys_dim=7` (or import `PHYSCHEM_DIM`) — otherwise the first forward pass will fail with a matrix-multiply dimension error inside `proj_phys`.

### Handling Unknown and Padded Positions

Both special vocabulary entries map to **all-zero descriptor rows**, which makes the encoding robust by construction. Non-standard residue characters become `UNK_IDX`, silently degrading to a neutral feature vector rather than crashing the loader; padded batch positions start from zero-filled tensors in `collate_batch`. Combined with the boolean `mask` that downstream encoders use to ignore invalid positions, zero physicochemical vectors ensure padded residues contribute no spurious signal to gated fusion or attention pooling.

Sources: [aa.py](/mv_dbrpred/aa.py#L54-L64), [data.py](/mv_dbrpred/data.py#L403-L407)

## API Reference

For quick lookup, the complete physicochemical encoding API consists of two constants, one vocabulary mapping, and two tensor functions — all defined in `mv_dbrpred/aa.py`:

| Symbol | Type / Shape | Description |
| --- | --- | --- |
| `AA_LIST` | 20-char string | Standard amino acids in order `ACDEFGHIKLMNPQRSTVWY` |
| `UNK_IDX` / `PAD_IDX` / `VOCAB_SIZE` | 20 / 21 / 22 | Fallback index, padding index, table height |
| `PHYSCHEM_DIM` | int = 7 | Descriptor count per residue |
| `encode_sequence(seq)` | str → `list[int]` | Uppercased character-to-index mapping with UNK fallback |
| `physchem_features(seq_idx)` | `(L,)` → `(L, 7)` | Per-residue normalized descriptor lookup |
| `physchem_features_batch(seq_idx)` | `(B, L)` → `(B, L, 7)` | Batched variant of the same lookup |

Sources: [aa.py](/mv_dbrpred/aa.py#L7-L20), [aa.py](/mv_dbrpred/aa.py#L52-L75)

## Summary and Reading Progression

Physicochemical descriptor encoding gives UniDBind a zero-cost, leakage-free, interpretable third view: a `(22, 7)` z-scored lookup table consulted on the fly at every data load, projected into the shared hidden space, and fused adaptively with ESM-2 and PSSM evidence. Its simplicity is deliberate — while the other views demand GPU inference or homology searches, this view costs a single tensor gather.

To continue your journey through the feature-engineering track, review the preceding evolutionary view in [PSSM And Evolutionary Features](7-pssm-and-evolutionary-features), then proceed to the structure-derived annotations in [Structure Features From DSSP](9-structure-features-from-dssp). To see exactly how the projected `h_phys` vector is combined with its sibling views, continue to [Gated Multi-View Fusion](10-gated-multi-view-fusion), and for the loader mechanics that produce `Batch.phys`, consult [Dataset Loader Internals](20-dataset-loader-internals).
