

FlexBind is a **sequence-only** framework: every prediction starts from a raw protein sequence, with no structural data and no pre-annotated regions required. This page defines the exact file formats the framework consumes — ProtT5 residue-level embeddings stored in `.npz` archives and per-task binary label files in TSV format — and walks you through generating them from a plain FASTA file. By the end, you will be able to prepare data for both training and inference, and you will understand exactly what happens to your data inside the PyTorch `DataLoader`.

## The Data Contract at a Glance

Every experiment in FlexBind is built from **two artifacts that must agree on protein IDs and sequence lengths**. The first is an embedding archive created by freezing a pretrained protein language model over your sequences; the second is a set of label files, one per prediction task, where each protein is annotated residue-by-residue with a `0`/`1` string. The dataset loader joins these two sources by protein ID and refuses sequences whose lengths disagree.

```mermaid
flowchart LR
    A["proteins.fasta"] -->|"extract_embeddings.py"| B[("my_set.npz<br/>ids · per_residue (L, 1024) · dim · seqs")]
    B --> D["IDREmbDataset"]
    C1["disorder.txt"] --> D
    C2["protein.txt"] --> D
    C3["rna.txt"] --> D
    C4["dna.txt"] --> D
    D -->|"collate_pad"| E["Batch tensors<br/>emb (B, Lmax, 1024)<br/>label (B, Lmax, 4)<br/>mask (B, Lmax) bool"]
    E --> F["FlexBind model"]
```

The four tasks are fixed in code as `TASKS = ["disorder", "protein", "rna", "dna"]` — intrinsically disordered regions, protein-binding, RNA-binding, and DNA-binding residues — and every training or evaluation run must supply a label file for all four.

| Task | Meaning | Label file example |
|---|---|---|
| `disorder` | Residue lies in an intrinsically disordered region | `train_disorder.txt` |
| `protein` | Residue binds other proteins | `train_protein.txt` |
| `rna` | Residue binds RNA | `train_rna.txt` |
| `dna` | Residue binds DNA | `train_dna.txt` |

Sources: [dataset.py](/scripts/dataset.py#L1-L23), [README.md](/README.md#L1-L9)

## Extracting ProtT5 Embeddings from a FASTA File

If you have a FASTA file, producing the embedding archive is a single command:

```bash
python scripts/extract_embeddings.py --fasta proteins.fasta --out data/processed/my_set.npz
```

Internally, the script runs a four-stage pipeline. First, `read_fasta` parses the file and takes the **first whitespace-separated token of each header** as the protein ID (so `>sp|P12345|NAME desc` yields ID `sp|P12345|NAME`). Second, sequences are upper-cased and ambiguous residues `U`, `Z`, `O`, `B` are replaced with `X`. Third, sequences are embedded by the **frozen** ProtT5-XL encoder (`Rostlab/prot_t5_xl_uniref50`), with parameters disabled from gradient updates and fp16 precision used automatically on GPU (disable with `--fp32`). Fourth, only the first `L` positions of each encoder output are kept — the trailing end-of-sequence token and any padding are stripped — giving one `(L, 1024)` float array per protein.

```mermaid
flowchart TD
    R["read_fasta<br/>ID = first header token"] --> P["Uppercase sequence<br/>U, Z, O, B → X"]
    P --> S["Sort sequences by length<br/>longest first"]
    S --> G["Fill batches within budget:<br/>max_residues_per_batch = 4000"]
    G --> M["T5EncoderModel, frozen<br/>fp16 on CUDA"]
    M --> T["Keep h[k, :L]<br/>drop end-of-sequence + padding"]
    T --> O["np.savez: ids, per_residue, dim=1024, seqs"]
```

A notable engineering choice: sequences are **sorted longest-first** before batching, and a batch is only flushed when adding the next sequence would exceed the `max_residues_per_batch` budget (default 4000 residues). This keeps GPU memory predictable when your dataset mixes short peptides with proteins of thousands of residues.

| CLI parameter | Default | Effect |
|---|---|---|
| `--fasta` | *(required)* | Input FASTA file of protein sequences |
| `--out` | *(required)* | Output `.npz` path (parent directory is created automatically) |
| `--model_name` | `Rostlab/prot_t5_xl_uniref50` | Hugging Face model ID for the encoder |
| `--state_dict` | `None` | Optional local weights, e.g. `weights/prott5_weights.bin`; loaded with `strict=False` so decoder keys are ignored |
| `--max_residues_per_batch` | `4000` | Approximate residue budget per encoder forward pass |
| `--fp32` | off | Disables fp16 half precision on GPU |

Sources: [extract_embeddings.py](/scripts/extract_embeddings.py#L19-L34), [extract_embeddings.py](/scripts/extract_embeddings.py#L37-L51), [extract_embeddings.py](/scripts/extract_embeddings.py#L54-L76), [extract_embeddings.py](/scripts/extract_embeddings.py#L80-L87)

If you prefer not to download the encoder from Hugging Face at runtime, `weights/download_weights.sh` fetches the official `pytorch_model.bin` into `weights/prott5_weights.bin`, which you can then pass via `--state_dict`:

```bash
cd weights && bash download_weights.sh && cd ..
python scripts/extract_embeddings.py --fasta proteins.fasta --out my_set.npz \
    --state_dict weights/prott5_weights.bin
```

Sources: [download_weights.sh](/weights/download_weights.sh#L3-L7), [README.md](/README.md#L71-L77)

## The Embedding File Format (.npz)

The output archive is a NumPy compressed save (`np.savez`) with a small, stable schema. `ids` is a string array of protein IDs, `per_residue` is an **object array** whose element *k* is a `(L_k, 1024)` float array — meaning proteins of different lengths coexist in one file — plus `dim` recording the embedding width and `seqs` storing the original sequences (handy for reporting residue letters in downstream outputs).

| Key | Type | Shape / value | Purpose |
|---|---|---|---|
| `ids` | str array | `(N,)` | Protein identifiers, shared with label files |
| `per_residue` | object array | `(N,)` of `(L_k, 1024)` | One ProtT5 embedding per residue |
| `dim` | int | `1024` | Embedding width; falls back to inference from the first entry if absent |
| `seqs` | str array | `(N,)` | Original amino-acid sequences |

The 1024-dim width is not arbitrary: it matches `model.d_plm` in `configs/default_config.yaml`, which is the input dimension FlexBind expects. Because `per_residue` is an object array, the file is always opened with `allow_pickle=True` when loaded.

> [!TIP]
> Keep protein IDs **consistent across the FASTA, the `.npz`, and all four label files** — the join key everywhere is exact string equality of the ID, and the label-file parser takes the ID as everything before the first tab. A stray space in a FASTA header silently changes the ID.

Sources: [extract_embeddings.py](/scripts/extract_embeddings.py#L89-L99), [dataset.py](/scripts/dataset.py#L43-L47), [default_config.yaml](/configs/default_config.yaml#L7-L8)

## Label Files: One TSV per Task

Label files are deliberately simple: **one plain-text line per protein, tab-separated**, where the second field is a string of `0`/`1` characters whose length must equal the protein's residue count. Position *i* of the string annotates residue *i* of the sequence (0-based, aligned with the embedding rows). A concrete example for a 5-residue protein:

```
Q8WZ42	01011
```

The loader enforces three rules. Empty lines are skipped. A line whose payload contains anything other than `0`/`1` characters raises a `ValueError` immediately — partial annotations are not accepted. And each of the four tasks must have a file provided; a missing key aborts dataset construction before any data is touched.

| Rule | Behavior on violation |
|---|---|
| Payload must contain only `0` and `1` | `ValueError: Could not parse labels in TSV line` |
| All 4 task files must be supplied | `ValueError: Missing label file for task ...` |
| Label length must equal embedding length | Sequence is **dropped** (logged, not fatal) |
| Protein ID missing from a label file | Sequence is **dropped** (logged, not fatal) |

Sources: [dataset.py](/scripts/dataset.py#L50-L53), [dataset.py](/scripts/dataset.py#L78-L99), [README.md](/README.md#L80-L84)

> [!TIP]
> Length mismatches and missing IDs do **not** crash training — the loader quietly drops those sequences and prints a `Dropped N sequences...` log line showing up to 30 offenders. Always check the `kept=X / total=Y` line in your run log; a small `kept` fraction usually means an off-by-one in your label strings.

Sources: [dataset.py](/scripts/dataset.py#L55-L76)

## Dataset Loading and Validation

`IDREmbDataset` joins the two artifacts at construction time. For each protein it checks that labels exist in **all four** task maps and that each label string matches the embedding length; only fully consistent proteins enter `valid_indices`. Each `__getitem__` then returns a compact dictionary: the ID, the `(L, 1024)` embedding as float32, a stacked `(L, 4)` label tensor with one column per task, and the length `L`.

| Loader parameter (`build_loader`) | Default | Meaning |
|---|---|---|
| `batch_size` | — | Proteins per mini-batch |
| `shuffle` | — | Reshuffle order each epoch (with optional seeded generator) |
| `include_ids` | `None` | Restrict the dataset to a subset of IDs — this is how train/validation splits are carved from one `.npz` |
| `num_workers` | `2` | DataLoader worker processes |
| `seed` | `None` | Seeds the shuffle generator for reproducible batch order |

When you do not provide explicit validation files to `scripts/train.py`, the framework calls `split_ids` — a seeded `np.random.RandomState` shuffle with `val_ratio = 0.1` and `split_seed = 42` from the config — and feeds each half through `include_ids`. The split is therefore identical across all random seeds in a multi-seed experiment.

Sources: [dataset.py](/scripts/dataset.py#L104-L110), [dataset.py](/scripts/dataset.py#L130-L139), [dataset.py](/scripts/dataset.py#L29-L36), [default_config.yaml](/configs/default_config.yaml#L3-L5)

## Dynamic Batching: What the Model Actually Receives

Because sequences are always used at **full length** — no truncation, no chunking — mini-batches are padded at collation time to the longest sequence in that batch (`Lmax`). The `collate_pad` function initializes three tensors with task-appropriate fill values so that padded positions can be excluded everywhere downstream:

| Tensor | Shape | Fill value for padding | Real positions |
|---|---|---|---|
| `emb` | `(B, Lmax, 1024)` float32 | `0.0` | Copied from the embedding arrays |
| `label` | `(B, Lmax, 4)` float32 | `-100.0` (ignore sentinel) | `0` or `1` per task |
| `mask` | `(B, Lmax)` bool | `False` | `True` |

Along the training path, the loss simply treats positions with `Y > -50` intersected with the mask as valid, so padded residues never contribute gradients. How FlexBind's internal modules (wavelet convolution, attention, Mamba state updates) consume this mask is covered in [Padding and Masking Strategy](14-padding-and-masking-strategy).

Sources: [dataset.py](/scripts/dataset.py#L1-L9), [dataset.py](/scripts/dataset.py#L113-L127), [train.py](/scripts/train.py#L61-L71)

## Benchmark Data Download and Preprocessing

For the benchmark datasets (DP81, DP93), `data/preprocess.sh` automates acquisition and redundancy reduction. It downloads the raw FASTA files from the project's Google Drive folder into `data/raw/`, then clusters each dataset with `psi-cd-hit.pl` to remove near-duplicate sequences: DP81 at 30% sequence identity and DP93 at 25%. The script hard-fails early if `gdown`, `psi-cd-hit.pl`, `blastp`, or `makeblastdb` are missing from `PATH`, and verifies that `raw/dp81_raw.fasta` and `raw/dp93_raw.fasta` exist and are non-empty before clustering.

| Step | Tool | Key parameter | Output |
|---|---|---|---|
| Download raw data | `gdown --folder` | Google Drive folder URL | `raw/dp81_raw.fasta`, `raw/dp93_raw.fasta` |
| Cluster DP81 | `psi-cd-hit.pl` | `-c 0.3` (30% identity) | `processed/dp81_clustered.fasta` + `.clstr` |
| Cluster DP93 | `psi-cd-hit.pl` | `-c 0.25` (25% identity) | `processed/dp93_clustered.fasta` + `.clstr` |
| Generate splits | `generate_splits.py` | — | *Not yet implemented in the script (commented out)* |

The final split-generation step is currently commented out in the script, so after clustering you produce `.npz` + label files yourself using the extraction command from the previous section. The full benchmark lineage and per-dataset statistics are documented in [Benchmark Datasets and Preprocessing](19-benchmark-datasets-and-preprocessing).

Sources: [preprocess.sh](/data/preprocess.sh#L17-L22), [preprocess.sh](/data/preprocess.sh#L24-L36), [preprocess.sh](/data/preprocess.sh#L38-L58)

## Embeddings at Inference Time

`scripts/predict.py` accepts either input form via mutually exclusive flags: `--fasta` embeds on the fly by reusing `read_fasta` / `load_prott5` / `embed` from the extraction script, while `--npz` loads a precomputed archive directly (and recovers residue letters from the `seqs` key). Both paths converge on the same batching of padded embeddings, and the output TSV reports, for every residue: the protein ID, a **1-based position**, the residue letter, four probabilities `p_disorder … p_dna`, and four binary predictions `pred_disorder … pred_dna` obtained with the validation-selected thresholds stored in the checkpoint.

```bash
python scripts/predict.py --checkpoint checkpoints/DP81/seed42/best.pt \
    --fasta my_proteins.fasta --out predictions.tsv
```

> [!TIP]
> Prefer the `--npz` route in production or batch settings: embedding extraction is the expensive stage, and a precomputed archive lets you re-run prediction with different checkpoints (e.g. cross-set evaluation of the DP93 model on DP94) without touching ProtT5 again.

Sources: [predict.py](/scripts/predict.py#L1-L10), [predict.py](/scripts/predict.py#L24-L43), [predict.py](/scripts/predict.py#L45-L52)

## API Quick Reference

The data pipeline exposes a small, reusable surface. Everything below lives in two modules, so the whole format layer can be understood from this table.

| Function | Module | Purpose |
|---|---|---|
| `read_fasta(path)` | `extract_embeddings.py` | FASTA → list of `(id, sequence)` tuples |
| `load_prott5(model_name, state_dict, device, half)` | `extract_embeddings.py` | Frozen ProtT5 encoder + tokenizer |
| `embed(records, ...)` | `extract_embeddings.py` | Length-sorted, budgeted batch embedding |
| `load_npz_ids(npz_path)` | `dataset.py` | Read only the `ids` key |
| `split_ids(ids, val_ratio, seed)` | `dataset.py` | Deterministic train/validation ID split |
| `IDREmbDataset(npz_path, label_files, include_ids)` | `dataset.py` | Validated, join-checked per-sample dataset |
| `collate_pad(batch)` | `dataset.py` | Dynamic padding → `emb` / `label` / `mask` |
| `build_loader(npz_path, label_files, ...)` | `dataset.py` | End-to-end DataLoader construction |

Sources: [extract_embeddings.py](/scripts/extract_embeddings.py#L19-L99), [dataset.py](/scripts/dataset.py#L24-L139)

## Where to Go Next

With your `.npz` and label files in hand, the natural next step is running a training job — the exact CLI with all ten label-path flags is covered in [Training Your First Model](5-training-your-first-model). Two related pages will deepen what you just learned: [Padding and Masking Strategy](14-padding-and-masking-strategy) explains how the `mask` tensor from `collate_pad` propagates through every model component, and [Benchmark Datasets and Preprocessing](19-benchmark-datasets-and-preprocessing) details the DP81/DP93 datasets that `preprocess.sh` downloads. For tuning loader behavior such as `val_ratio`, `split_seed`, and `num_workers`, see the [Configuration Reference](15-configuration-reference).
