

`mv_dbrpred/data.py` is the single ingestion gateway of UniDBind: it converts raw hybridDBRpred2024 text records plus precomputed feature artifacts (ESM-2 embeddings, PSSM profiles, structure annotations) into padded, GPU-ready `Batch` objects. This page dissects the loader's three internal stages — **index-time discovery**, **sample-time assembly**, and **batch-time collation** — including its fallback resolution strategy, label semantics, and the silent-degradation behaviors you should know about before extending the pipeline. The model-side consumption of these tensors is out of scope here and covered in [Gated Multi-View Fusion](10-gated-multi-view-fusion).

Sources: [data.py](mv_dbrpred/data.py#L1-L6), [train.py](mv_dbrpred/train.py#L17)

## Position in the Data Pipeline

The loader follows a classic three-phase design. The `HybridDBRpred2024` class first builds an in-memory index of accepted examples in its constructor, then `__getitem__` assembles one sample dict per index on demand, and a custom `collate_batch` function merges dicts into a fixed-width `Batch` dataclass at DataLoader time. To read the diagram below: solid flow left-to-right shows artifacts on disk being consumed by the dataset, collated, and handed to `MultiViewMoEModel`; the feature stores (PSSM, ESM-2, SS, SASA) are probed per protein ID at sample time, not indexed up front.

```mermaid
flowchart TB
    subgraph DISK["On-disk artifacts"]
        FASTA["3-line records<br/>(>pid / seq / labels)"]
        PSSM["PSSM .npy / .pssm / .txt"]
        ESM2["ESM-2 .npy (L x D)"]
        SS["SS .ss / .txt / .npy"]
        SASA["SASA .npy / .txt"]
    end
    subgraph DS["HybridDBRpred2024 (Dataset)"]
        IDX["_load_examples()<br/>build index of dicts"]
        GET["__getitem__(idx)<br/>assemble sample dict"]
    end
    subgraph CB["collate_batch()"]
        PAD["dynamic pad to batch max L"]
        MASK["PAD_IDX fill + bool mask"]
    end
    BATCH["Batch dataclass<br/>(utils.py)"]
    MODEL["MultiViewMoEModel"]

    FASTA --> IDX --> GET
    PSSM --> GET
    ESM2 --> GET
    SS --> GET
    SASA --> GET
    GET --> CB --> BATCH --> MODEL
```

Sources: [data.py](mv_dbrpred/data.py#L187-L217), [data.py](mv_dbrpred/data.py#L390-L459)

Both entry-point scripts share this exact stack. `train.py` constructs `train` and `val` dataset instances with a shared `common_kwargs` bundle, then wraps them in `DataLoader(..., collate_fn=collate_batch, num_workers=4, pin_memory=True)` — shuffle enabled only for training. `evaluate_hybrid.py` reuses the same pair for the test split and additionally reads `batch.pids` and `batch.subset` from the collated output to export stratified per-protein predictions. Note also the `max_len` asymmetry: the dataset class defaults to 1500, but the training CLI raises the effective ceiling to 5500 via the same kwarg bundle.

Sources: [train.py](mv_dbrpred/train.py#L113-L141), [train.py](mv_dbrpred/train.py#L91-L92), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L19), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L48-L75)

## Indexing Stage: Discovery and Record Parsing

At construction time the loader resolves split names (`"val"` is mapped to the on-disk `"validation"` suffix) and iterates over the two annotation tracks — `["structure", "disorder"]` — building a flat list of example dicts, each holding `{pid, seq, labels, subset}`. Discovery is a **three-tier fallback**: the loader tries progressively less canonical layouts before giving up on a subset. In the flowchart below, the diamond nodes are existence checks evaluated in order; the combined-file fallback runs only if *no* subset yielded any example.

```mermaid
flowchart TB
    A["for subset in [structure, disorder]"] --> B{"data_root/subset/split/ exists?"}
    B -- yes --> C["_parse_fasta on every<br/>*.fasta + *.txt in dir"]
    B -- no --> D{"Kurgan layout file exists?<br/>'Disorder_annotatred proteins'/<br/>'Structure_annotated proteins'"}
    D -- yes --> E["parse single .txt file"]
    D -- no --> F["skip subset silently"]
    C --> G{"index still empty overall?"}
    E --> G
    F --> G
    G -- yes --> H{"data_root/{split}.txt exists?"}
    H -- yes --> I["_parse_combined:<br/>header token 2 selects subset"]
    H -- no --> J["empty dataset"]
    G -- no --> K["index ready"]
```

Sources: [data.py](mv_dbrpred/data.py#L219-L227), [data.py](mv_dbrpred/data.py#L228-L264)

The second tier deserves attention because its path strings reproduce the *original* Kurgan hybridDBRpred2024 release naming verbatim — including the typos `"Disorder_annotatred proteins"` and `"sturcture_annotated_{split}.txt"`. The third tier, `_parse_combined`, expects a single file where the FASTA header's second whitespace-separated token names the subset, defaulting to `"structure"` when absent. `_parse_fasta` and `_parse_combined` share an identical record grammar, so the subset provenance is the only real difference between the two parsers.

Sources: [data.py](mv_dbrpred/data.py#L231-L248), [data.py](mv_dbrpred/data.py#L293-L319)

Each record must be a **3-line FASTA-like block**: a `>` header (first token becomes `pid`), the amino-acid sequence, and a digit string of residue labels. Two validation filters run at index time — `len(seq) <= max_len` and `len(seq) == len(labels)` — and failures are dropped silently while the cursor still advances by 3 lines, so a malformed record consumes its slot without ever entering the index. The dataset's `__len__` therefore equals the count of *accepted* records, and this digit-string grammar is exactly what the shipped dataset files follow (DisProt IDs for the disorder track, UniProt IDs for the structure track).

Sources: [data.py](mv_dbrpred/data.py#L266-L291), [data.py](mv_dbrpred/data.py#L321-L322), [readme.txt](datasets/readme.txt#L1-L12), [disorder_annotated_train.txt.rtf](datasets/disorder_annoted_datasets/disorder_annotated_train.txt.rtf#L11-L13)

Label semantics differ per track, but both collapse onto a shared binary target in `_parse_labels`. Only digit `1` is positive DNA-binding on either track; `y_prot` is derived as "any residue positive". Crucially, the **disorder mask is a privileged annotation**, produced only when `subset == "disorder"`: every non-zero digit marks a disordered residue, including negatives — this is the tensor that feeds the privileged branch during training (see [Privileged Information Distillation](14-privileged-information-distillation)).

| Digit | Structure-track meaning | Disorder-track meaning | `y_res` | `disorder` mask (disorder subset only) |
|---|---|---|---|---|
| `0` | non-binding (negative) | non-disordered (negative) | 0.0 | 0.0 |
| `1` | DNA-binding (**positive**) | disordered DNA-binding (**positive**) | 1.0 | 1.0 |
| `2` | non-DNA ligand binding (negative) | disordered, non-DNA-binding (negative) | 0.0 | 1.0 |
| `3` / `4` | — | disordered, non-DNA-binding (negative) | 0.0 | 1.0 |

Sources: [data.py](mv_dbrpred/data.py#L164-L183), [readme.txt](datasets/readme.txt#L1-L12)

> [!TIP]
> The repository ships its datasets as RTF-encoded files (`disorder_annotated_train.txt.rtf` under `datasets/disorder_annoted_datasets/`). None of the loader's three discovery layouts match this arrangement: the glob only accepts `*.fasta`/`*.txt`, the Kurgan tier expects verbatim directory names, and there is no `{split}.txt`. Converted-plain-text files must be reorganized into one of the recognized layouts (e.g. `data_root/{structure,disorder}/{train,validation,test}/*.txt`) or the dataset will silently index zero examples.

## Sample Assembly Inside `__getitem__`

`__getitem__` returns a **plain dict** rather than a tensor tuple — a deliberate contract choice, since the custom `collate_fn` is the component that knows how to merge them. To read the sequence diagram below: each numbered block is a per-sample I/O or compute step; filesystem probes are the candidate-path helpers, and every probe degrades gracefully rather than raising.

```mermaid
sequenceDiagram
    participant DL as DataLoader (num_workers=4)
    participant DS as HybridDBRpred2024.__getitem__
    participant AA as aa.py
    participant FS as Path probes (_find_*)
    participant CB as collate_batch
    participant B as Batch (utils.py)

    DL->>DS: idx
    DS->>AA: encode_sequence(seq)
    AA-->>DS: seq_idx (L,)
    DS->>AA: physchem_features(seq_idx)
    AA-->>DS: phys (L, 7)
    DS->>FS: _find_pssm -> _load_pssm
    FS-->>DS: pssm (L, 20) or zeros
    DS->>FS: _find_esm2 -> np.load
    FS-->>DS: esm2 (L, D) or None
    DS->>DS: _parse_labels(labels, subset)
    DS->>FS: _find_ss / _find_sasa
    FS-->>DS: ss (L, 3) or None, sasa (L, 1) or None
    DS-->>CB: 12-key sample dict
    CB-->>B: padded tensors + mask + metadata
```

Sources: [data.py](mv_dbrpred/data.py#L324-L331), [train.py](mv_dbrpred/train.py#L132-L136)

The first two views are pure in-memory computation from `aa.py`. Sequences are mapped through a 22-token vocabulary (20 standard amino acids + `UNK` at index 20 + `PAD` at index 21), with unknown characters routed to `UNK`. Physicochemical descriptors are a static lookup over a 20×7 table — charge, Kyte-Doolittle hydrophobicity, Grantham polarity, Vihinen flexibility, Zamyatnin volume, molecular weight, and pI — z-score normalized across the 20 amino acids at import time, with zero rows appended for `UNK`/`PAD`. This lookup runs on the *unpadded* sequence inside `__getitem__`, so the (L, 7) tensor is exact per residue.

Sources: [aa.py](mv_dbrpred/aa.py#L12-L20), [aa.py](mv_dbrpred/aa.py#L22-L61), [aa.py](mv_dbrpred/aa.py#L63-L68), [data.py](mv_dbrpred/data.py#L332-L336)

PSSM loading is the most defensive path in the module. `_find_pssm` probes **nine candidate locations** in priority order — flat root files (`.npy`/`.txt`/`.pssm`), split-scoped `pssm/` directories, and the Kurgan per-track layout. `_load_pssm` then dispatches on extension: `.npy` is loaded directly, while `.pssm`/`.txt` files are line-parsed by accepting only rows with ≥22 whitespace-separated fields whose first field is an integer position, taking columns 2:22 as the 20 residue scores. Raw scores are squashed through a sigmoid (`1/(1+exp(-x))`) before any length reconciliation, and any failure mode — unknown extension, zero parseable rows, missing file — yields a zeros tensor of (L, 20) rather than an exception.

Sources: [data.py](mv_dbrpred/data.py#L75-L91), [data.py](mv_dbrpred/data.py#L41-L73), [data.py](mv_dbrpred/data.py#L338-L343)

ESM-2 embeddings follow a shorter probe chain (subset-scoped → split-scoped → flat root `.npy`). One-dimensional arrays are reshaped to a single row, then the usual **truncate-or-pad** reconciliation forces the tensor to length L. Unlike PSSM, a missing embedding stays `None` instead of degrading to zeros — the absence signal propagates through collation and lets downstream fusion code distinguish "feature unavailable" from "feature is zero", which matters for gating behavior (see [Gated Multi-View Fusion](10-gated-multi-view-fusion)).

Sources: [data.py](mv_dbrpred/data.py#L95-L105), [data.py](mv_dbrpred/data.py#L345-L358)

The privileged structure views have asymmetric strictness. Secondary structure accepts three formats — a `.ss`/`.txt` whose last non-empty line is an H/E/C string, or an `.npy` of integer codes (0→H, 1→E, 2→C) — with unknown characters mapped to coil during one-hot encoding; however, an SS string whose length does not equal L is **discarded entirely** (`ss=None`), not truncated. SASA, by contrast, is length-reconciled like PSSM and ESM-2. The resulting sample dict schema is the loader's public contract:

| Key | Shape | Producer | Missing-feature behavior |
|---|---|---|---|
| `pid` | str | index record | always present |
| `seq_idx` | (L,) | `encode_sequence` | always present |
| `phys` | (L, 7) | `physchem_features` | always present (computed) |
| `pssm` | (L, 20) | `_find_pssm` → `_load_pssm` | zeros (L, 20) |
| `esm2` | (L, D) | `_find_esm2` → `np.load` | stays `None` |
| `y_res` | (L,) | `_parse_labels` | always present |
| `y_prot` | scalar | `_parse_labels` | always present |
| `ss` | (L, 3) | `_find_ss` → `_encode_ss` | `None`; also `None` on length mismatch |
| `sasa` | (L, 1) | `_find_sasa` | `None` |
| `disorder` | (L, 1) | `_parse_labels` | `None` for structure-subset samples |
| `subset` / `length` | str / int | index record | always present |

Sources: [data.py](mv_dbrpred/data.py#L31-L37), [data.py](mv_dbrpred/data.py#L109-L136), [data.py](mv_dbrpred/data.py#L138-L160), [data.py](mv_dbrpred/data.py#L360-L388)

## Batching Stage: `collate_batch` and the `Batch` Container

Collation performs **dynamic padding** to the maximum length within the batch — not the global `max_len` — so sequence-length variance drives memory usage per batch. Token positions are filled with `PAD_IDX = 21`, feature planes with zeros, and a boolean `mask` marks the valid `:L` prefix of every row; this mask is what downstream loss and metric code uses to ignore padding (see [Residue And Protein Metrics](18-residue-and-protein-metrics)).

Sources: [data.py](mv_dbrpred/data.py#L390-L411), [data.py](mv_dbrpred/data.py#L424-L433), [aa.py](mv_dbrpred/aa.py#L14-L16)

Two collation decisions encode the loader's most subtle semantics. First, **sparse-optional privileged tensors**: `ss`, `sasa`, and `disorder` batch planes are allocated only if *at least one* sample in the batch carries them; otherwise the `Batch` fields remain `None`, and samples lacking a present feature simply occupy zero rows. Second, **per-batch ESM-2 dimension inference**: `esm2_dim` is taken from the first non-`None` sample, falling back to a 1280-wide zeros tensor when the whole batch lacks embeddings. The merged output is the typed `Batch` dataclass, whose `.to(device)` helper moves every tensor while preserving `None` optionals and Python-list metadata.

| `Batch` field | Shape / type | Optional |
|---|---|---|
| `seq_idx` | (B, L) long | no |
| `pssm` | (B, L, 20) float | no |
| `phys` | (B, L, 7) float | no |
| `esm2` | (B, L, D) float | never `None` after collation |
| `mask` | (B, L) bool | no |
| `y_res` / `y_prot` | (B, L) / (B,) float | no |
| `lengths` | (B,) long | no |
| `ss` / `sasa` / `disorder` | (B, L, 3) / (B, L, 1) / (B, L, 1) | yes — `None` if absent batch-wide |
| `subset` / `pids` | list[str] | yes |

Sources: [data.py](mv_dbrpred/data.py#L396-L419), [data.py](mv_dbrpred/data.py#L435-L459), [utils.py](mv_dbrpred/utils.py#L18-L54)

> [!TIP]
> The model's ESM-2 input width is fixed once at construction via `resolve_esm2_dim` (probing a single `.npy` under the embeddings root, defaulting to 1280), while `collate_batch` infers width per batch from the first available sample. If a split mixes embedding dimensions — or mixes `None` and non-`None` samples across differently-sized checkpoint runs — the collated tensor shape can drift from the model's expected width. Keep one uniform embedding dimension per split to keep these two resolutions consistent.

Sources: [data.py](mv_dbrpred/data.py#L396-L406), [utils.py](mv_dbrpred/utils.py#L80-L89), [train.py](mv_dbrpred/train.py#L143-L145)

## Design Patterns and Operational Invariants

The loader's behavior is best understood as a set of recurring patterns applied consistently across the five view types. Each trades robustness against observability in a characteristic way:

| Pattern | Where applied | Benefit | Trade-off |
|---|---|---|---|
| Candidate-path probing | `_find_pssm`, `_find_esm2`, `_find_ss`, `_find_sasa` | tolerates many repo layouts | per-sample I/O probing; missing data is invisible |
| Graceful degradation | zeros for PSSM, `None` for ESM-2/SS/SASA | training never crashes on partial features | silent zero-features can go unnoticed |
| Truncate-or-pad reconciliation | PSSM, ESM-2, SASA loaders | enforces length L invariants | stale artifacts are silently realigned, not flagged |
| Silent record filtering | `_parse_fasta`, `_parse_combined` | robust to malformed files | dropped proteins produce no warning |
| Sparse-optional batching | `collate_batch` privileged planes | no wasted memory for absent features | `None` vs. zero rows carry different semantics |
| Dict → dataclass contract | `__getitem__` → `collate_batch` → `Batch` | model code decoupled from file I/O | stringly-typed dict keys until collation |

Sources: [data.py](mv_dbrpred/data.py#L41-L160), [data.py](mv_dbrpred/data.py#L266-L319), [data.py](mv_dbrpred/data.py#L390-L459)

The unifying invariant downstream code relies on: everything the model touches is **fixed-width (B, L, C) with a validity mask**, where L is the batch maximum rather than a global constant. The loader never reshapes model-facing tensors after collation, so any length mismatch you observe at the model is always traceable to a sample-time reconciliation step (PSSM/ESM-2/SASA truncation or SS discard) — not to collation.

Sources: [data.py](mv_dbrpred/data.py#L403-L409), [utils.py](mv_dbrpred/utils.py#L21-L28)

## Where to Go Next

To understand the record grammar and per-track annotation digits from the data-consumer side, continue with [Dataset Format And Annotation Tracks](4-dataset-format-and-annotation-tracks); to see how the `ss`/`sasa`/`disorder` privileged tensors are consumed as teacher signals, read [Privileged Information Distillation](14-privileged-information-distillation). For how the loader's per-view tensors (including `None` ESM-2 absence) are projected and fused, see [Gated Multi-View Fusion](10-gated-multi-view-fusion), and for the exact CLI roots (`--data_root`, `--esm2_root`, `--pssm_root`, `--ss_root`, `--sasa_root`) that populate the loader's constructor, check [Configuration And Scripts Reference](21-configuration-and-scripts-reference).
