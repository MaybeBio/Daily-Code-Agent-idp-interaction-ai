

This page explains everything FlexBind needs to know about your **data**: what raw inputs the project expects, how they are converted into model-ready files, and the exact formats you must produce to train or evaluate the model. FlexBind is a sequence-only framework that jointly predicts four residue-level properties — intrinsically disordered regions (IDR), protein-binding, RNA-binding, and DNA-binding residues — so every data file ultimately revolves around one thing: a protein sequence and a per-residue binary label for each of the four tasks. By the end of this page you will know how to go from a raw FASTA file to the `.npz` + label TSV files that the training pipeline consumes.

Sources: [README.md](README.md#L1-L10), [scripts/dataset.py](scripts/dataset.py#L1-L9)

## The Data Pipeline at a Glance

FlexBind's data preparation is a three-stage pipeline. Stage 1 acquires raw FASTA files and removes near-duplicate sequences with CD-HIT clustering. Stage 2 converts each sequence into a **per-residue embedding** — a fixed-size numerical vector (1024 floats) describing each amino acid, produced by the frozen ProtT5 protein language model. Stage 3 pairs these embeddings with per-task label files and packs them into dynamically padded mini-batches at training time. You supply FASTA + labels; the repository scripts handle everything in between.

```mermaid
flowchart LR
    A["Raw FASTA<br/>(Google Drive / your file)"] -->|"data/preprocess.sh<br/>gdown + psi-cd-hit"| B["Clustered FASTA<br/>+ .clstr membership"]
    B -->|"scripts/extract_embeddings.py<br/>frozen ProtT5-XL"| C["Embeddings .npz<br/>ids, per_residue (L×1024)"]
    D["Label TSVs ×4<br/>disorder / protein / rna / dna"] --> C
    C -->|"scripts/dataset.py<br/>IDREmbDataset + collate_pad"| E["Padded batches<br/>emb + label + mask"]
    E --> F["scripts/train.py"]
```

Sources: [data/preprocess.sh](data/preprocess.sh#L21-L53), [scripts/extract_embeddings.py](scripts/extract_embeddings.py#L1-L9), [scripts/dataset.py](scripts/dataset.py#L114-L128)

## Step 1 — Acquire and De-redundify Raw Sequences

The script `data/preprocess.sh` bootstraps the benchmark datasets. It first downloads the raw dataset folder from Google Drive into `data/raw/` using `gdown`, expecting two FASTA files: `dp81_raw.fasta` and `dp93_raw.fasta` (the DP81 and DP93 benchmark sets). Before doing anything it verifies that four external tools are on your `PATH`: `gdown`, `psi-cd-hit.pl`, `blastp`, and `makeblastdb` — the last three ship with the CD-HIT and BLAST+ packages, since `psi-cd-hit.pl` calls BLAST+ internally to compute sequence similarities.

Sources: [data/preprocess.sh](data/preprocess.sh#L7-L24), [data/preprocess.sh](data/preprocess.sh#L11-L19)

The de-redundification step clusters each dataset with `psi-cd-hit.pl` at a low sequence-identity threshold: **30% for DP81** and **25% for DP93**. The output is a representative FASTA (`processed/dp81_clustered.fasta` / `processed/dp93_clustered.fasta`) plus a `.clstr` file recording cluster membership — a standard technique to remove near-identical sequences so that highly homologous proteins do not inflate evaluation results. Note one practical caveat for beginners: the final train/validation/test split-generation step in this script is **commented out and not yet implemented** (step 5), so after clustering you must produce the split files yourself following the directory layout described below.

Sources: [data/preprocess.sh](data/preprocess.sh#L39-L53), [data/preprocess.sh](data/preprocess.sh#L55-L65)

> [!TIP]
> The identity thresholds differ per dataset (0.3 vs 0.25) because they mirror the original benchmark construction protocols — if you re-run preprocessing, keep the two thresholds matched to the dataset you are building, and see [Benchmark Datasets & Clustering](18-benchmark-datasets-and-clustering) for the full protocol rationale.

## Step 2 — Convert FASTA into ProtT5 Embeddings (.npz)

`scripts/extract_embeddings.py` turns any FASTA file into the `.npz` embedding archive that the model consumes. A FASTA file is a plain-text format where each entry begins with a `>` header line followed by amino acid letters; the parser takes the **first whitespace-delimited token of the header as the sequence ID** (e.g. `>sp|P12345|NAME desc` yields ID `sp|P12345|NAME`). This ID convention matters: it is the join key that must match the IDs inside your label files exactly.

Sources: [scripts/extract_embeddings.py](scripts/extract_embeddings.py#L19-L34), [scripts/extract_embeddings.py](scripts/extract_embeddings.py#L5-L8)

Embedding uses the frozen ProtT5-XL encoder (`Rostlab/prot_t5_xl_uniref50`, downloaded automatically from Hugging Face, or loaded locally from `weights/prott5_weights.bin` produced by `weights/download_weights.sh`). Sequences are upper-cased, rare residues `U/Z/O` are remapped to the unknown token `X`, and each sequence is embedded **at full length with no truncation or chunking** — a deliberate design decision that preserves long-range residue context. Batches are formed by sorting sequences from longest to shortest and packing them up to 4000 residues per batch, which keeps GPU memory usage efficient; on GPU the model runs in half precision by default (pass `--fp32` to disable).

Sources: [scripts/extract_embeddings.py](scripts/extract_embeddings.py#L37-L51), [scripts/extract_embeddings.py](scripts/extract_embeddings.py#L54-L77), [scripts/extract_embeddings.py](scripts/extract_embeddings.py#L84-L92)

The output `.npz` archive contains four keys. Two are essential for training (`ids` and `per_residue`), one records the embedding width (`dim`), and one stores the raw sequences (`seqs`) for convenience:

| Key | Type | Shape | Meaning |
|---|---|---|---|
| `ids` | string array | `(N,)` | Sequence IDs, in FASTA order — must match label-file IDs |
| `per_residue` | object array | `(N,)` of `(L, 1024)` float arrays | One 1024-dim ProtT5 vector per residue; `L` = that protein's length |
| `dim` | int | scalar | Embedding width (1024), must equal config `model.d_plm` |
| `seqs` | string array | `(N,)` | Original amino-acid sequences (not used by training) |

Sources: [scripts/extract_embeddings.py](scripts/extract_embeddings.py#L94-L100), [scripts/dataset.py](scripts/dataset.py#L44-L46), [configs/default_config.yaml](configs/default_config.yaml#L8)

Usage is a single command — the same command works for your own FASTA files, not just the benchmarks:

```bash
python scripts/extract_embeddings.py --fasta proteins.fasta --out data/processed/my_set.npz
# optional: reuse locally downloaded weights instead of the Hugging Face download
python scripts/extract_embeddings.py --fasta proteins.fasta --out data/processed/my_set.npz \
    --state_dict weights/prott5_weights.bin
```

Sources: [scripts/extract_embeddings.py](scripts/extract_embeddings.py#L5-L8), [scripts/extract_embeddings.py](scripts/extract_embeddings.py#L80-L88), [weights/README.md](weights/README.md#L3-L5)

## Step 3 — Prepare Per-Task Label Files

Labels live in **one plain-text TSV file per task** — four files total, for `disorder`, `protein`, `rna`, and `dna` (this task list is fixed in code as `TASKS = ["disorder", "protein", "rna", "dna"]`). Each line has exactly two tab-separated fields: the sequence ID and a binary string of `0`/`1` characters, **one character per residue**, where `1` marks a positive residue (e.g. an RNA-binding position) and `0` a negative one:

```
sp|P12345|NAME	0011011010001110...   ← length must equal the sequence length L
sp|Q9XXXX|OTHER	0000001111000011...
```

Sources: [scripts/dataset.py](scripts/dataset.py#L1-L9), [scripts/dataset.py](scripts/dataset.py#L17), [scripts/dataset.py](scripts/dataset.py#L86-L100)

The parser is strict: a line is accepted only if its payload consists exclusively of the characters `0` and `1`; anything else raises a `ValueError` naming the offending line. Blank lines are skipped silently. This strictness is a safeguard — since the string is positional, a single stray character would silently misalign every downstream label.

Sources: [scripts/dataset.py](scripts/dataset.py#L79-L84), [scripts/dataset.py](scripts/dataset.py#L95-L99)

> [!TIP]
> The `-100` fill value used for label padding in `collate_pad` (see the next section) is the PyTorch convention for "ignore this position in the loss", and the training loop additionally requires the padding mask to be true — so you never need to mark unlabeled residues yourself; sequences are either fully labeled or dropped at load time.

## Organizing Splits and the Directory Layout

`scripts/train.py` expects a **separate test set** (its own `.npz` plus four label files) and optionally a separate validation set. If you do not pass an explicit validation set, the script deterministically carves one out of the training `.npz` using a seeded random split — `split_seed: 42` and `val_ratio: 0.1` from the config, i.e. 10% of training proteins held out — and this split is **identical across all model seeds**, which is what makes the 10-seed runs comparable. The mechanism is elegant: the full `.npz` is loaded twice, once filtered to the training IDs and once to the validation IDs via the `include_ids` parameter, so no duplicate files are needed.

Sources: [scripts/train.py](scripts/train.py#L184-L199), [scripts/train.py](scripts/train.py#L219-L228), [scripts/dataset.py](scripts/dataset.py#L29-L36), [configs/default_config.yaml](configs/default_config.yaml#L3-L4)

A conventional processed-data layout that matches all the CLI flags used in the README looks like this:

| Path | Contents |
|---|---|
| `data/raw/` | Downloaded `dp81_raw.fasta`, `dp93_raw.fasta` |
| `data/processed/<dataset>/train_val.npz` | ProtT5 embeddings for training + validation proteins |
| `data/processed/<dataset>/test.npz` | ProtT5 embeddings for the held-out test proteins |
| `data/processed/<dataset>/train_{disorder,protein,rna,dna}.txt` | Four label TSVs for train/val proteins |
| `data/processed/<dataset>/test_{disorder,protein,rna,dna}.txt` | Four label TSVs for test proteins |

Sources: [README.md](README.md#L90-L105), [scripts/train.py](scripts/train.py#L10-L14)

All files are wired together through training CLI arguments: `--npz_path` + four `--{task}_txt` flags for training, `--test_npz_path` + four `--test_{task}_txt` flags for testing, and optionally `--val_npz_path` + four `--val_{task}_txt` flags when the benchmark defines its own validation split (if supplied, all four must be provided or the script errors out).

Sources: [scripts/train.py](scripts/train.py#L174-L190), [scripts/train.py](scripts/train.py#L213-L223)

## What Happens at Load Time: Validation, Filtering, Dynamic Padding

The `IDREmbDataset` class performs integrity checks when it is constructed. For every sequence it verifies that each of the four tasks has a label entry, and that each label string's length equals the sequence length `L`. Sequences that are **missing labels for any task** or have a **length mismatch** are dropped, and the loader logs how many were dropped (listing up to 30 offending IDs with diagnostics) — so a silently shrunken dataset always announces itself in the log output.

Sources: [scripts/dataset.py](scripts/dataset.py#L55-L77), [scripts/dataset.py](scripts/dataset.py#L73-L77)

At batch-assembly time, `collate_pad` implements the project's **full-length, dynamic-padding** strategy: within each mini-batch, every sequence is zero-padded to the length of the longest member, padded label positions are filled with `-100`, and a boolean mask marks which positions are real residues. The mask then travels with the batch through the whole model — it gates the wavelet transform, attention, Mamba state updates, and the loss (`valid = mask & (label > -50)`) — which is why variable-length proteins can share a batch without contaminating each other's gradients. Each `__getitem__` call returns a dict with `id`, `emb` `(L, 1024)`, `label` `(L, 4)`, and `len`, where the label's second axis indexes the four tasks in fixed order.

Sources: [scripts/dataset.py](scripts/dataset.py#L102-L128), [scripts/train.py](scripts/train.py#L64-L72), [README.md](README.md#L86-L88)

```mermaid
flowchart TD
    Z["npz + 4 label TSVs"] --> A{"ID in include_ids?"}
    A -->|"no"| X["skip"]
    A -->|"yes"| B{"All 4 labels present<br/>and length == L?"}
    B -->|"no"| Y["drop + log"]
    B -->|"yes"| C["sample: emb (L,1024),<br/>label (L,4), len"]
    C --> D["collate_pad: pad batch to Lmax<br/>label→-100, mask→True"]
    D --> E["DataLoader batch:<br/>ids, emb, label, mask"]
```

Sources: [scripts/dataset.py](scripts/dataset.py#L55-L77), [scripts/dataset.py](scripts/dataset.py#L114-L128)

## Quick-Reference Checklist and Troubleshooting

Before launching training, confirm your data satisfies these requirements:

| Requirement | Checked by | Failure mode |
|---|---|---|
| ProtT5 tools on PATH (`gdown`, `psi-cd-hit.pl`, `blastp`, `makeblastdb`) | `preprocess.sh` step 0 | Script aborts with "not found in PATH" |
| `dp81_raw.fasta` / `dp93_raw.fasta` present and non-empty | `preprocess.sh` step 2 | Script aborts and lists what it found |
| Label IDs match FASTA header first-token IDs | `IDREmbDataset` | Sequence dropped with "missing labels" log |
| Label string length == sequence length | `IDREmbDataset` | Sequence dropped with mismatch log |
| Label payload only `0`/`1` characters | `_parse_label_line` | `ValueError` naming the bad TSV line |
| All four task files supplied to `train.py` | argparse `required=True` / explicit error | Script refuses to start |
| `npz` embedding width == `model.d_plm` (1024) | implicit via `dim` key | Dimension errors at first forward pass |

Sources: [data/preprocess.sh](data/preprocess.sh#L11-L37), [scripts/dataset.py](scripts/dataset.py#L55-L100), [scripts/train.py](scripts/train.py#L174-L183)

## Where to Go Next

With your data prepared, the natural next steps are:

- **Put it to work**: run single-sequence or bulk predictions with your own FASTA in [Inference from FASTA](4-inference-from-fasta).
- **Understand what the model does with your embeddings**: the frozen ProtT5 `(L, 1024)` tensors feed directly into the pipeline described in [Architecture Overview](5-architecture-overview).
- **Understand the padding mask you just read about**: its role inside the wavelet transform and Mamba blocks is detailed in [Padding-Aware Masking Strategy](12-padding-aware-masking-strategy).
- **Tune the data-related knobs** (`val_ratio`, `split_seed`, `num_workers`, `batch_size`): see [Configuration Reference](7-configuration-reference).
- **Go deeper on why sequences are clustered** before benchmarking: see [Benchmark Datasets & Clustering](18-benchmark-datasets-and-clustering).