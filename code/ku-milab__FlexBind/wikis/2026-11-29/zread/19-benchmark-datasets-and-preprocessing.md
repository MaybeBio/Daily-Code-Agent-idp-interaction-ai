

This page documents the benchmark data backbone of FlexBind: the DP-family datasets (**DP81**, **DP93**, **DP94**), the scripted pipeline that downloads and clusters the raw data, and the exact artifact contract (NPZ embeddings + per-task label TSVs) that `train.py` and `evaluate.py` consume. The goal is that you can trace every tensor fed into the model back to a specific preprocessing step — a prerequisite for reproducing the paper's evaluation protocol. File-format details are covered in depth on [Data Formats and Embedding Extraction](4-data-formats-and-embedding-extraction); this page focuses on *which* benchmarks exist, *how* they are processed, and *how* the splits reach the DataLoaders.

Sources: [README.md](README.md#L50-L55), [preprocess.sh](data/preprocess.sh#L1-L65)

## The DP Benchmark Family: DP81, DP93, DP94

FlexBind is evaluated against three benchmark sets drawn from the IDR + binding-residue prediction literature. **DP81** is the training benchmark: the canonical training command embeds `data/processed/DP81/train_val.npz` as the training pool and `data/processed/DP81/test.npz` as its in-distribution test set, with one label TSV per task for each side. **DP93** and **DP94** serve as independent test sets — the baseline protocol states explicitly that all compared methods are evaluated on the *same* DP81, DP93 and DP94 test proteins with identical label definitions and metric computation, and DP94 additionally appears in the cross-set evaluation example (evaluating a DP93-trained checkpoint on DP94).

A subtle but important provenance fact: `data/preprocess.sh` downloads an entire Google Drive folder into `raw/`, yet only asserts the presence and non-emptiness of two files — `raw/dp81_raw.fasta` and `raw/dp93_raw.fasta`. DP94's raw FASTA is therefore *not* managed by this script; its test artifacts must exist under `data/processed/DP94/` before `evaluate.py` can run, exactly as shown in the README's cross-set example.

| Dataset | Role | Raw file in `preprocess.sh` | Clustering identity | Primary consumers |
|---|---|---|---|---|
| **DP81** | Training benchmark (`train_val.npz` + `test.npz`) | `raw/dp81_raw.fasta` (verified) | 30% (`-c 0.3`) | `train.py` |
| **DP93** | Independent test set; used to train/evaluate a second model family in the README examples | `raw/dp93_raw.fasta` (verified) | 25% (`-c 0.25`) | `train.py`, baseline protocol |
| **DP94** | Independent test set for cross-set evaluation | not checked by the script | — | `evaluate.py`, baseline protocol |

Sources: [README.md](README.md#L90-L104), [README.md](README.md#L105-L115), [baseline_instructions.md](baseline/baseline_instructions.md#L1-L3), [preprocess.sh](data/preprocess.sh#L29-L37)

## End-to-End Preprocessing Pipeline

The entire raw-to-clustered pipeline lives in a single script, `data/preprocess.sh`, which is explicitly listed in the README's reproducibility section as the authoritative entry point for "Preprocessing & split commands". The pipeline is strictly sequential and fail-fast (`set -euo pipefail`): tool availability is checked before anything is downloaded, and downloads are integrity-checked before clustering begins.

```mermaid
flowchart TD
    A["Google Drive folder<br/>(DRIVE_URL)"] -->|"gdown --folder → raw/"| B["raw/dp81_raw.fasta<br/>raw/dp93_raw.fasta"]
    B --> C{"Non-empty check<br/>( -s test )"}
    C -->|"fail"| X["Abort with full<br/>file listing"]
    C -->|"pass"| D["psi-cd-hit.pl -c 0.3<br/>DP81 clustering"]
    C -->|"pass"| E["psi-cd-hit.pl -c 0.25<br/>DP93 clustering"]
    D --> F["processed/dp81_clustered.fasta<br/>+ .clstr membership file"]
    E --> G["processed/dp93_clustered.fasta<br/>+ .clstr membership file"]
    F --> H["Step 5: split generation<br/>(commented-out stub)"]
    G --> H
    F -.->|"you run"| I["extract_embeddings.py<br/>→ .npz (L, 1024)"]
    I --> J["data/processed/&lt;SET&gt;/<br/>*.npz + per-task label TSVs"]
    J --> K["train.py / evaluate.py"]
```

The toolchain contract is worth internalizing: **`psi-cd-hit.pl` ships with the CD-HIT package but internally calls BLAST+**, which is why the script's step-0 probe requires all four executables — `gdown`, `psi-cd-hit.pl`, `blastp`, and `makeblastdb` — to be on `PATH`, and aborts with a clear error if any is missing. Clustering then proceeds at **different identity thresholds per dataset**: DP81 is clustered at 30% sequence identity and DP93 at a stricter 25%, each producing two artifacts — the clustered FASTA of representatives and a `.clstr` file recording cluster membership (the membership file is the intended input for split generation).

The most operationally significant detail is that **step 5 is a stub**: the split-generation invocation (`scripts/generate_splits.py`) is commented out, and the script terminates by printing *"Dataset splits have not been generated."* In other words, the repository scripts the *download and clustering* fully, but the train/validation/test partitioning is expected to be supplied externally or re-implemented — the training entry point consumes already-partitioned `processed/` artifacts, not clustered FASTAs.

| Step | Tool(s) | Input → Output |
|---|---|---|
| 0. Tool check | `gdown`, `psi-cd-hit.pl`, `blastp`, `makeblastdb` | `PATH` probe; hard abort on any miss |
| 1. Download | `gdown --folder … --continue` | Drive folder → `raw/` |
| 2. Verify | bash `[ ! -s … ]` | `raw/dp81_raw.fasta`, `raw/dp93_raw.fasta` must be non-empty |
| 3. Cluster DP81 | `psi-cd-hit.pl -c 0.3` | `raw/dp81_raw.fasta` → `processed/dp81_clustered.fasta` + `.fasta.clstr` |
| 4. Cluster DP93 | `psi-cd-hit.pl -c 0.25` | `raw/dp93_raw.fasta` → `processed/dp93_clustered.fasta` + `.fasta.clstr` |
| 5. Splits | *(commented out)* `generate_splits.py --*_clstr …` | stub — script exits noting splits are not generated |

Sources: [preprocess.sh](data/preprocess.sh#L13-L54), [preprocess.sh](data/preprocess.sh#L56-L65), [README.md](README.md#L50-L55)

> [!TIP]
> The asymmetry between DP81's 30% and DP93's 25% clustering thresholds mirrors the datasets' different redundancy profiles; if you re-run the pipeline, treat the `.clstr` files as the ground-truth cluster map — the split stub was designed to consume exactly these files (`--dp81_clstr`, `--dp93_clstr`), so custom splits should be derived from them rather than re-clustering.

## The Processed Artifact Contract

Everything downstream of clustering follows a fixed two-artifact contract per split. First, **embeddings**: an NPZ file created by `scripts/extract_embeddings.py`, which embeds full-length sequences with the frozen ProtT5 encoder (`Rostlab/prot_t5_xl_uniref50`) and stores four keys — `ids` (protein IDs), `per_residue` (object array of `(L, 1024)` float arrays), `dim=1024`, and the raw `seqs`. There is no truncation or chunking anywhere: sequences of any length are embedded whole. Second, **labels**: one TSV per task, where each line is `<id>\t<0/1 string of length L>` — a per-residue binary annotation string aligned one-to-one with the sequence.

The concrete directory layout expected by the training command is `data/processed/DP81/` containing `train_val.npz`, `test.npz`, and eight label TSVs (`train_{disorder,protein,rna,dna}.txt` and `test_{disorder,protein,rna,dna}.txt`). The README notes these paths are adjustable per experiment, but the *naming pattern* is what the example commands assume.

| Artifact | Format | Produced by | Consumed by |
|---|---|---|---|
| `train_val.npz` / `test.npz` | NPZ: `ids`, `per_residue` (object array `(L, 1024)`), `dim`, `seqs` | `scripts/extract_embeddings.py` | `IDREmbDataset` (`scripts/dataset.py`) |
| `train_{task}.txt` / `test_{task}.txt` / `val_{task}.txt` | TSV: `<id>\t<0/1 × L>` per line | benchmark annotations | `_load_label_txt` → per-task `label_maps` |

Sources: [extract_embeddings.py](scripts/extract_embeddings.py#L96-L106), [dataset.py](scripts/dataset.py#L1-L9), [README.md](README.md#L80-L88)

## Train/Validation/Test Wiring in the Training Entry Point

`scripts/train.py` supports two mutually exclusive split regimes, and the distinction matters for reproducibility. When `--val_npz_path` is supplied **together with all four `--val_{disorder,protein,rna,dna}_txt` label files**, the loader treats the benchmark's own validation partition as authoritative — omitting any one of the four label files triggers an argparse error rather than a silent partial split. When no validation set is given, the script falls back to a **fixed random split of `--npz_path`** using `split_ids()`, a NumPy `RandomState(42)` ID-level shuffle that carves off `val_ratio` (default 0.1) of proteins — and crucially, this split is computed once outside the seed loop, so it is *identical across all 10 model seeds* (only the DataLoader shuffle order varies per seed via a seeded `torch.Generator`).

The validation partition has a dual role that couples this page to the evaluation pages: it drives checkpoint selection and early stopping (validation AUPR averaged over the four tasks, patience 10), and it is the set on which each task's F1-maximizing decision threshold is chosen before being frozen into the checkpoint. The mechanics of those two roles are documented on [Metrics and Threshold Selection](16-metrics-and-threshold-selection) and [Multi-Seed Experiment Protocol](17-multi-seed-experiment-protocol).

```mermaid
flowchart LR
    A{"--val_npz_path<br/>provided?"} -->|"yes"| B["Benchmark-defined split<br/>requires ALL four --val_*_txt<br/>(argparse error otherwise)"]
    A -->|"no"| C["split_ids()<br/>RandomState(split_seed=42)<br/>val_ratio=0.1, ID-level"]
    B --> D["build_loader()"]
    C --> D
    D --> E["IDREmbDataset<br/>loads npz + 4 label TSVs<br/>applies include_ids filter"]
    E --> F["collate_pad()<br/>pad to batch Lmax<br/>labels filled with -100, boolean mask"]
    F --> G["3 DataLoaders:<br/>train (shuffle=True, seeded gen)<br/>val / test (shuffle=False)"]
    G --> H["run_seed() × N seeds<br/>→ checkpoints/&lt;name&gt;/seed&lt;k&gt;/"]
```

| Split mode | Trigger | Validation source | Determinism guarantee |
|---|---|---|---|
| **Benchmark-defined** | `--val_npz_path` + all four `--val_*_txt` | separate NPZ + TSV partition | fixed by the benchmark itself |
| **Fixed random split** | default (no val args) | same NPZ, protein-ID-level carve-out | `split_seed=42`, `val_ratio=0.1`, identical for every model seed |

Sources: [train.py](scripts/train.py#L219-L237), [dataset.py](scripts/dataset.py#L30-L37), [default_config.yaml](configs/default_config.yaml#L1-L5)

## Consistency Filtering and Dynamic Batch Assembly

`IDREmbDataset` acts as a strict gatekeeper between the two artifact types, and its filtering behavior explains why the benchmark partitions must be perfectly aligned. At construction, all four label files are mandatory (a missing task raises immediately), and every sequence is checked against every task's label map: sequences whose ID is absent from a label map, or whose label string length does not equal the embedding's residue count `L`, are **dropped** — with a diagnostic log reporting the drop count and up to 30 offending IDs (missing tasks are flagged as `-1`, length mismatches with the observed length). The remaining `valid_indices` define the dataset, and a summary line reports `kept / total` — this log line is your first diagnostic stop when a benchmark split loads with fewer proteins than expected.

Batch assembly then implements the dynamic-padding scheme that the rest of the model relies on. `collate_pad` pads each mini-batch to its own maximum length `Lmax` (never to a global maximum), fills label positions beyond each sequence's true length with **`-100.0`**, and produces a boolean mask marking valid residues. The training loop combines these: a residue contributes to a task's loss only when `mask & (label > -50)`, which simultaneously excludes padded positions and any explicitly unlabelled entries. The model-side treatment of these masks (CWT, attention, Mamba state updates) is covered on [Padding and Masking Strategy](14-padding-and-masking-strategy).

Sources: [dataset.py](scripts/dataset.py#L51-L78), [dataset.py](scripts/dataset.py#L115-L129), [train.py](scripts/train.py#L70-L72)

> [!TIP]
> If your processed benchmark loads with `kept < total`, read the dropped-sequence log before debugging the model — the two failure codes are unambiguous: `-1` means the ID is missing from that task's TSV, a positive number means the label string length disagrees with the ProtT5 embedding length (typically an off-by-one from special-token stripping during embedding extraction).

## Reproducibility Knobs for Data Handling

The data-handling surface of the pipeline is deliberately small and centralized in `configs/default_config.yaml`. Beyond the split parameters above, `random_seeds` defines the ten-seed repetition protocol whose aggregation into mean ± SD is described on [Multi-Seed Experiment Protocol](17-multi-seed-experiment-protocol), and `num_workers` controls DataLoader parallelism. The README's reproducibility section binds these knobs to the preprocessing script as the two pillars of benchmark reproduction: `data/preprocess.sh` for "Preprocessing & split commands" and the config for "Configuration & random seeds".

| Config key | Default | Effect on data handling |
|---|---|---|
| `random_seeds` | 10 seeds `[42, 1234, …, 3333]` | model seeds; per-seed DataLoader shuffle generators; summary aggregation |
| `split_seed` | `42` | seed of the fallback random train/val split (`split_ids`) |
| `val_ratio` | `0.1` | validation fraction in the fallback split (min. 1 protein) |
| `num_workers` | `2` | DataLoader worker processes for all three loaders |

Sources: [default_config.yaml](configs/default_config.yaml#L1-L5), [README.md](README.md#L50-L55), [dataset.py](scripts/dataset.py#L30-L37)

## Where to Go Next

With the benchmark provenance and artifact contract established, the natural reading paths depend on your goal. To understand how the `.npz` embeddings are produced — including non-standard-residue handling (`U/Z/O/B → X`) and length-sorted batching — continue with [Data Formats and Embedding Extraction](4-data-formats-and-embedding-extraction). To see how the DP81/DP93/DP94 test sets are reused for the thirteen compared baseline methods under an identical metric contract, follow [Baseline Comparison Protocol](20-baseline-comparison-protocol). For evaluating a checkpoint trained on one benchmark against another (e.g., DP93-trained model on DP94), see [Checkpoint Anatomy and Cross-Set Evaluation](21-checkpoint-anatomy-and-cross-set-evaluation), and for how thresholds and significance tests operate on these test sets, see [Metrics and Threshold Selection](16-metrics-and-threshold-selection) and [Paired Bootstrap Significance Testing](18-paired-bootstrap-significance-testing).
