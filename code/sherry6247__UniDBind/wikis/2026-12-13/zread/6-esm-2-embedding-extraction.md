

This page documents the first view of UniDBind's multi-view feature pipeline: how raw protein sequences are converted into cached, per-residue ESM-2 embeddings of shape `(L, 1280)`, and how those caches are later consumed at training time. It covers the extraction script `preprocess_folder/precompute_esm2_embeddings.py` end-to-end — input parsing modes, the dual backend design, special-token handling, the on-disk artifact contract, the full CLI surface, and the exact alignment/padding rules enforced by the dataset loader. PSSM generation, physicochemical encoding, and DSSP features are covered by sibling pages and are only referenced here where the loader contract overlaps.

Sources: [precompute_esm2_embeddings.py](preprocess_folder/precompute_esm2_embeddings.py#L1-L16), [readme.md](preprocess_folder/readme.md#L13-L21)

## Why Embeddings Are Precomputed

Running a 650M-parameter language model on every sequence at every training epoch would dominate the GPU budget, so UniDBind hoists ESM-2 inference out of the training loop entirely. The script performs one forward pass per protein in `model.eval()` mode under `torch.no_grad()`, strips special tokens, and persists the per-residue matrix as a standalone `float32` NumPy file. Training never touches the language model: the dataset loader reads the `.npy` artifacts directly, which makes training cheaper, deterministic, and fully resumable — if a cache file exists and `--skip_existing` is passed, the export is skipped rather than recomputed.

Sources: [precompute_esm2_embeddings.py](preprocess_folder/precompute_esm2_embeddings.py#L86-L102), [readme.md](preprocess_folder/readme.md#L21)

The reference weights are `facebook/esm2_t33_650M_UR50D` — a 33-layer Transformer with 20 attention heads, hidden size 1280, feed-forward dimension 5120, and rotary position embeddings (RoPE). Because `EsmModel`'s `last_hidden_state` is taken as-is, the extraction layer is fixed at layer 33 for the default Hugging Face backend; the alternate fair-esm backend exposes `--layer` but also defaults to 33, keeping both backends numerically aligned on the final layer.

Sources: [readme.md](preprocess_folder/readme.md#L15-L21), [precompute_esm2_embeddings.py](preprocess_folder/precompute_esm2_embeddings.py#L200-L213)

## Extraction Pipeline at a Glance

The script operates in one of two mutually exclusive input modes — batch mode over the annotated dataset tree, or single-file mode over a FASTA-like file — and dispatches each `(pid, seq)` record through the selected backend. The prerequisite to reading the diagram: both backends produce the identical intermediate object, a `(1, T, 1280)` tensor of token representations, which is then reduced to `(L, 1280)` by removing the two special tokens.

```mermaid
flowchart TD
    A["Input source<br/>--data_root (batch) or --fasta (single)"] --> B{Mode}
    B -->|batch| C["hybrid_annotated_files<br/>6 tracked files:<br/>structure/disorder × train/validation/test"]
    B -->|single| D["read_fasta_records<br/>or parse_three_line"]
    C --> E["List of pid, seq records"]
    D --> E
    E --> F{--backend}
    F -->|transformers default| G["EsmTokenizer<br/>space-joined residues,<br/>special tokens added"]
    F -->|fair_esm| H["alphabet.batch_converter"]
    G --> I["Forward pass<br/>eval + torch.no_grad"]
    H --> I
    I --> J["Strip BOS/EOS<br/>tokens 1:-1"]
    J --> K["Cast float32<br/>min-length guard"]
    K --> L["np.save → pid.npy"]
    L --> M["Cache tree<br/>out_dir/track/split/"]
```

Sources: [precompute_esm2_embeddings.py](preprocess_folder/precompute_esm2_embeddings.py#L217-L257)

## Input Parsing Modes

Three parsing paths feed the exporters, and each makes a different assumption about file structure. `read_fasta_records` treats a record as a `>` header followed by exactly one sequence line, then skips past both — multi-line FASTA wrapping is not supported. `parse_three_line` implements the hybridDBRpred convention of `>` header, sequence, label string, advancing three lines per record. Batch mode bypasses both parsers at discovery time: `hybrid_annotated_files` probes for six files named `sturcture_annotated_{split}.txt` under `Structure_annotated proteins/` and `disorder_annotated_{split}.txt` under `Disorder_annotatred proteins/`, attaches the correct `structure`/`disorder` track to each, and prints `[skip]` for anything missing — aborting only if *no* files are found at all.

> [!TIP]
> The directory and filename typos are load-bearing: the script looks for `Structure_annotated proteins/sturcture_annotated_{split}.txt` (note "sturcture") and `Disorder_annotatred proteins/` verbatim. If you rebuild the dataset tree yourself with corrected spelling, batch mode will report `[skip]` for every split and exit with "No ... found under data_root".

| Parser / discovery | Input shape | Records produced | Line advance |
| --- | --- | --- | --- |
| `read_fasta_records` | FASTA, single-line sequences | `(pid, seq)` | 2 per record |
| `parse_three_line` | hybridDBRpred block (header/seq/labels) | `(pid, seq)` | 3 per record |
| `hybrid_annotated_files` | batch dataset root | `(split, path, track)` triples | probes 6 paths |

Sources: [precompute_esm2_embeddings.py](preprocess_folder/precompute_esm2_embeddings.py#L19-L49), [precompute_esm2_embeddings.py](preprocess_folder/precompute_esm2_embeddings.py#L52-L71)

In batch mode, records are deduplicated per `(track, split, pid)` key: a repeated ID triggers a `[warn] duplicate ... overwrite` message and the file is rewritten, since the last occurrence in file order wins. The final export destination per record is `out_root/{track}/{split}/{pid}.npy`, and the run ends by printing the resolved cache root so it can be passed verbatim as `--esm2_root` to the training pipeline.

Sources: [precompute_esm2_embeddings.py](preprocess_folder/precompute_esm2_embeddings.py#L259-L277)

## Dual Backend Design

The `--backend` flag selects between two interchangeable inference stacks with the same numeric output contract. The default, `transformers`, loads a **local** Hugging Face snapshot directory: it validates that the directory exists and contains `config.json`, auto-detects `model.safetensors`, and constructs both `EsmTokenizer` and `EsmModel` with `local_files_only=True`, guaranteeing no network calls at extraction time. The optional `fair_esm` backend either downloads the model by hub name (`esm2_t33_650M_UR50D` by default) or loads a local `.pt` checkpoint via `--checkpoint` — the script enforces that the checkpoint path ends in `.pt` and exists, and hard-rejects combining `--checkpoint` with the transformers backend.

| Dimension | `transformers` (default) | `fair_esm` |
| --- | --- | --- |
| Weight source | Local HF directory via `--hf_model` or `HF_ESM2_MODEL` env var | Hub name via `--model_name`, or local `.pt` via `--checkpoint` |
| Offline guarantee | `local_files_only=True`, enforced | Offline only when `--checkpoint` is supplied |
| Tokenization | `EsmTokenizer` on space-joined residues | `alphabet.get_batch_converter()` |
| Representation | `last_hidden_state` (always final layer) | `repr_layers=[--layer]`, default 33 |
| Extra dependency | `pip install transformers` (not pinned in `environment.yml`) | `pip install fair-esm` (not pinned in `environment.yml`) |
| Failure mode | `SystemExit` if directory/`config.json` missing | `SystemExit` with wheel-install hint on `ImportError` |

Sources: [precompute_esm2_embeddings.py](preprocess_folder/precompute_esm2_embeddings.py#L136-L179), [precompute_esm2_embeddings.py](preprocess_folder/precompute_esm2_embeddings.py#L217-L240)

Neither backend library appears in the conda environment file — `environment.yml` pins `torch==2.6.0+cu124` and `numpy==1.26.4` but leaves `transformers` and `fair-esm` as on-demand pip installs, which is why both loader functions translate an `ImportError` into an actionable `SystemExit` message rather than crashing with a traceback.

Sources: [environment.yml](environment.yml#L61-L129), [precompute_esm2_embeddings.py](preprocess_folder/precompute_esm2_embeddings.py#L157-L163)

## From Tokens to (L, 1280): Special-Token Handling

The transformers backend tokenizes the sequence character-by-character by joining residues with spaces (`" ".join(list(seq))`) — the HF `EsmTokenizer` splits on whitespace — with `add_special_tokens=True` prepending the BOS anchor and appending EOS. The forward output `last_hidden_state` therefore has `T = L + 2` positions, and the slice `[0, 1:-1]` removes exactly those two bookkeeping tokens. The fair-esm path is structurally identical: `batch_converter` produces the token tensor, `repr_layers=[layer]` requests only the target layer, and `tok[1:-1]` performs the same strip. Both exporters then apply a defensive length guard — if the representation row count diverges from `len(seq)` for any reason, it is clamped to `min(repr_len, L)` — before casting to `float32` and calling `np.save`.

| Stage | transformers path | fair-esm path |
| --- | --- | --- |
| Tokenize | `tokenizer("M K T ...", add_special_tokens=True)` | `batch_converter([(pid, seq)])` |
| Forward | `model(**inputs)` under `torch.no_grad()` | `model(batch_tokens, repr_layers=[33], return_contacts=False)` |
| Strip specials | `last_hidden_state[0, 1:-1]` | `representations[layer][0][1:-1]` |
| Length guard | `h = h[:min(h.shape[0], len(seq))]` | `rep = rep[:min(rep.shape[0], len(seq))]` |
| Persist | `np.save(path, h.astype(np.float32))` | `np.save(path, rep.astype(np.float32))` |

Sources: [precompute_esm2_embeddings.py](preprocess_folder/precompute_esm2_embeddings.py#L91-L102), [preprocess_folder/precompute_esm2_embeddings.py#L120-L133]

The reference configuration explicitly disables every mitigation for long inputs — tokenizer truncation, sliding windows, chunking, and overlap merging are all off. The full sequence, plus two special tokens, goes through a single forward pass regardless of length, and each successful export logs `pid  L=...  D=...` followed by the output path, giving a per-protein audit trail of shapes actually written to disk.

Sources: [readme.md](preprocess_folder/readme.md#L32-L36), [precompute_esm2_embeddings.py](preprocess_folder/precompute_esm2_embeddings.py#L101-L102)

## Output Artifacts and Storage Layout

Every artifact is a standalone `.npy` file holding a 2-D `float32` array whose row count equals the original sequence length and whose column count is the model's hidden size of 1280. The batch mode nests files under `track/split` so that the two annotation sources never collide; single-file mode writes flat into `--out_dir`. Both layouts are recognized downstream because the loader probes multiple candidate paths.

| Property | Value |
| --- | --- |
| File format | NumPy binary (`.npy`), one file per protein ID |
| dtype | `float32` |
| Shape | `(L, 1280)` — L is the unmodified sequence length |
| Batch-mode path | `out_dir/{structure\|disorder}/{train\|validation\|test}/{ID}.npy` |
| Single-file path | `out_dir/{ID}.npy` (flat, loader-supported via fallback candidate) |
| Special tokens | Removed before saving — never stored |
| Idempotency | `--skip_existing` skips files that already exist |

Sources: [readme.md](preprocess_folder/readme.md#L21-L30), [precompute_esm2_embeddings.py](preprocess_folder/precompute_esm2_embeddings.py#L86-L100)

The canonical invocation from the repository documentation wires all of this together — local snapshot, full batch mode, CUDA, and resumability:

```bash
python preprocess_folder/precompute_esm2_embeddings.py \
  --backend transformers --hf_model "$HF_ESM2_MODEL" \
  --data_root "$DATA_ROOT" --out_dir preprocess_folder/esm2_cache \
  --device cuda --skip_existing
```

Sources: [readme.md](preprocess_folder/readme.md#L23-L28)

## CLI Reference

Argument validation runs before any model loading: exactly one of `--data_root` or `--fasta` must be given, and the two backends guard their own flag combinations. `--device` defaults to CUDA when available and falls back to CPU automatically.

| Flag | Default | Constraint / effect |
| --- | --- | --- |
| `--data_root` | `None` | Batch mode over the 6-file annotated tree; mutually exclusive with `--fasta` |
| `--fasta` | `None` | Single-file mode; pair with `--out_dir` |
| `--out_dir` | *(required)* | Cache root; batch mode creates `track/split` subdirectories |
| `--device` | `cuda` if available else `cpu` | Passed to `torch.device` |
| `--three_line` | off | Single-file mode: parse header/seq/labels blocks |
| `--backend` | `transformers` | `transformers` \| `fair_esm` |
| `--model_name` | `esm2_t33_650M_UR50D` | fair-esm hub identifier |
| `--checkpoint` | `None` | fair-esm only; must end in `.pt` and exist; rejected by transformers backend |
| `--hf_model` | `$HF_ESM2_MODEL` or bundled default path | Must be a directory containing `config.json` |
| `--layer` | `33` | fair-esm only; transformers always uses `last_hidden_state` |
| `--skip_existing` | off | Resume: skip proteins whose `.npy` already exists |

Sources: [precompute_esm2_embeddings.py](preprocess_folder/precompute_esm2_embeddings.py#L182-L215), [preprocess_folder/precompute_esm2_embeddings.py#L217-L228]

## Consuming the Cache: the Loader Contract

The extraction script and the dataset class meet at a path-resolution and shape contract. On load, `_find_esm2` probes three candidate locations in priority order — `{esm2_root}/{subset}/{split}/{pid}.npy` (the batch-mode layout), then `{esm2_root}/{split}/{pid}.npy`, then a flat `{esm2_root}/{pid}.npy` (the single-file layout) — returning the first hit or `None`, in which case the sample simply ships with `esm2=None` and the rest of the multi-view pipeline degrades gracefully.

Sources: [mv_dbrpred/data.py](mv_dbrpred/data.py#L95-L105)

Once a file is found, `__getitem__` casts it to `float32`, reshapes a degenerate 1-D array to `(1, D)` defensively, and aligns it to the sequence length `L` parsed from the dataset file: rows are truncated from the end if the cache is longer, or zero rows are appended if shorter. At collation, every sample's tensor is written into a `(B, max_len_in_batch, D)` buffer padded to the longest sequence in the batch — with a fallback dimension of 1280 if no sample in the batch has an embedding — and a boolean `mask` marks the first `L` positions of each row as valid.

```mermaid
flowchart LR
    subgraph Cache["esm2_cache/"]
        S["structure/train/ID.npy"]
        D["disorder/train/ID.npy"]
    end
    S --> F["_find_esm2<br/>candidate order:<br/>root/track/split/ → root/split/ → root/"]
    D --> F
    G["alt candidates<br/>root/split/ID.npy<br/>root/ID.npy"] -.-> F
    F --> H["__getitem__<br/>float32 cast<br/>truncate / zero-pad to L"]
    H --> I["collate_batch<br/>pad to batch max_len<br/>bool residue mask"]
    I --> J["Batch.esm2<br/>B × T × 1280"]
```

Sources: [mv_dbrpred/data.py](mv_dbrpred/data.py#L345-L358), [mv_dbrpred/data.py](mv_dbrpred/data.py#L390-L407)

> [!TIP]
> The extractor caches everything it is given, but the loader silently filters at the other end: `HybridDBRpred2024` is constructed with `max_len=1500`, and `_parse_fasta` drops any record whose sequence exceeds it (or whose sequence/label lengths disagree). Embeddings for proteins longer than 1500 residues are computed and stored, yet never loaded — so trimming the extraction job to `max_len`-compliant proteins saves hours of GPU time with zero behavioral change.

The full mechanics of example indexing, subset routing, and mask semantics in `HybridDBRpred2024` are documented on the dedicated loader page; this page's contract ends at `Batch.esm2` with shape `(B, T, 1280)` plus the validity mask.

Sources: [mv_dbrpred/data.py](mv_dbrpred/data.py#L205-L214), [mv_dbrpred/data.py](mv_dbrpred/data.py#L279)

## Practical Considerations

The script is designed for interrupted, resumable batch runs on a single machine, and its observable behaviors follow from that premise.

| Situation | Script behavior |
| --- | --- |
| Rerun after interruption | `--skip_existing` prints `[skip exists] {file}` and continues |
| Duplicate ID within one track/split | `[warn] duplicate`, file overwritten (last occurrence wins) |
| Missing annotation file | `[skip]` printed; run proceeds unless *all* six files are absent |
| Wrong backend/flag combo | `SystemExit` with a corrective message before any I/O |
| No GPU | `--device` auto-falls back to CPU; same numeric output, slower |
| Very long sequence | Single full forward pass; no truncation or windowing applied |
| Cache file shorter/longer than L | Loader truncates or zero-pads silently (see contract above) |

Sources: [precompute_esm2_embeddings.py](preprocess_folder/precompute_esm2_embeddings.py#L86-L88), [preprocess_folder/precompute_esm2_embeddings.py#L217-L264], [mv_dbrpred/data.py](mv_dbrpred/data.py#L350-L358)

Because the default `--hf_model` points at a machine-specific snapshot path (overridable through the `HF_ESM2_MODEL` environment variable), always pass `--hf_model` explicitly in shared environments — the validation layer will otherwise abort with the resolved directory in the error message, which is the fastest way to diagnose a misconfigured extraction host.

Sources: [precompute_esm2_embeddings.py](preprocess_folder/precompute_esm2_embeddings.py#L13-L16), [preprocess_folder/precompute_esm2_embeddings.py#L207-L212]

## Where This Fits and What to Read Next

ESM-2 embeddings are the semantic backbone of view 1 in the fusion stack; the other feature views plug in alongside it at collation time, and the gated fusion mechanism decides how much each view contributes per residue. To continue through the feature-engineering track, follow the catalog order: the evolutionary view is covered in [PSSM And Evolutionary Features](7-pssm-and-evolutionary-features), the in-memory descriptor table in [Physicochemical Descriptor Encoding](8-physicochemical-descriptor-encoding), and the DSSP-derived annotations in [Structure Features From DSSP](9-structure-features-from-dssp). For how `Batch.esm2` is consumed once it reaches the model, see [Gated Multi-View Fusion](10-gated-multi-view-fusion), and for the complete loader behavior referenced in the consumption contract, see [Dataset Loader Internals](20-dataset-loader-internals).
