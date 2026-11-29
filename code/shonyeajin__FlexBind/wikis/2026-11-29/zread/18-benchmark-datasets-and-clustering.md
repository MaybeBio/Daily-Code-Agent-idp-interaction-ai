

This page explains how FlexBind's empirical claims are anchored to data: which benchmarks the repository trains and evaluates on, how sequence-identity clustering shapes the train/validation/test partitions, and how the split artifacts flow into the training loop and the baseline comparison protocol. It sits between data preparation and evaluation — if [Data Format & Preparation](3-data-format-and-preparation) covers the file formats and [Micro-Averaged Metrics](19-micro-averaged-metrics) covers how scores are turned into numbers, this page covers *which proteins those numbers are computed on and why the partition is trustworthy*.

## The Benchmark Family: DP81, DP93, DP94

The repository evaluates against three named benchmarks — **DP81**, **DP93**, and **DP94** — whose raw sequences (`dp81_raw.fasta`, `dp93_raw.fasta`) are distributed as a Google Drive bundle and fetched by the preprocessing script. Their identities are defined by the pipeline rather than by in-code metadata: DP81 and DP93 ship as raw FASTA files that get clustered locally, while DP94 appears only as an independent test set evaluated with an existing checkpoint.
Sources: [preprocess.sh](data/preprocess.sh#L7-L37), [README.md](README.md#L118-L125)

Each benchmark plays a distinct role in the experimental matrix, reflected in the directory layout `data/processed/<BENCHMARK>/{train_val.npz, test.npz, train_<task>.txt, test_<task>.txt}` (with optional `val.npz` and `val_<task>.txt`):

| Benchmark | Raw input | Role in experiments | Typical consumption |
|---|---|---|---|
| **DP81** | `raw/dp81_raw.fasta` | Train + validation + test | `--name DP81` run; `train_val.npz` split internally, `test.npz` held out |
| **DP93** | `raw/dp93_raw.fasta` | Train + validation + test (optional explicit val) | `--name DP93` run; also source model for cross-dataset testing |
| **DP94** | not in preprocessing script | External test set only | `scripts/evaluate.py` with the DP93-trained checkpoint |

The DP93 → DP94 pairing is the repository's pattern for temporal generalization: a model trained on DP93 is evaluated unchanged on the newer DP94 test proteins, and the baseline protocol requires all methods to report on **all three** test sets.
Sources: [README.md](README.md#L93-L116), [README.md](README.md#L118-L125), [baseline_instructions.md](baseline/baseline_instructions.md#L1-L4)

## From Raw Sequences to Cluster Membership: The Preprocessing Pipeline

`data/preprocess.sh` is the single documented path from raw bundle to split-ready artifacts, and it makes **clustering** the central step rather than an afterthought. After downloading the Drive folder with `gdown --folder` into `raw/` and verifying that both raw FASTA files are non-empty, the script runs the PSI-CD-HIT program (the BLAST-based slow/accurate CD-HIT variant, which shells out to `blastp`/`makeblastdb` internally) at a different identity threshold per benchmark.
Sources: [preprocess.sh](data/preprocess.sh#L11-L24), [preprocess.sh](data/preprocess.sh#L26-L37)

```mermaid
flowchart TD
    A["Google Drive bundle<br/>gdown --folder"] --> B["raw/dp81_raw.fasta"]
    A --> C["raw/dp93_raw.fasta"]
    B --> D["psi-cd-hit.pl -c 0.30"]
    C --> E["psi-cd-hit.pl -c 0.25"]
    D --> F["dp81_clustered.fasta<br/>representatives"]
    D --> G["dp81_clustered.fasta.clstr<br/>cluster membership"]
    E --> H["dp93_clustered.fasta<br/>representatives"]
    E --> I["dp93_clustered.fasta.clstr<br/>cluster membership"]
    G --> J["Cluster-aware train/val/test splits<br/>scripts/generate_splits.py"]
    I --> J
    J --> K["data/processed/DP81 and DP93<br/>train_val.npz, test.npz, task TSVs"]
    K --> L["scripts/train.py"]
    K --> M["scripts/evaluate.py<br/>DP81 / DP93 / DP94 test sets"]
```

The threshold asymmetry is deliberate and worth reading closely: DP81 is clustered at **30% sequence identity** (`-c 0.3`) while DP93 is clustered at the stricter **25%** (`-c 0.25`). A lower identity threshold merges more sequences into the same cluster — pairs with as little as 25% identical residues land together in DP93 — meaning the DP93 partition is *more aggressive about treating distant homologs as one unit*.
Sources: [preprocess.sh](data/preprocess.sh#L39-L46), [preprocess.sh](data/preprocess.sh#L48-L53)

| Step | Command | Threshold | Primary artifact | Secondary artifact |
|---|---|---|---|---|
| DP81 clustering | `psi-cd-hit.pl -i raw/dp81_raw.fasta -o processed/dp81_clustered.fasta` | 30% identity | `dp81_clustered.fasta` (representatives) | `dp81_clustered.fasta.clstr` (membership) |
| DP93 clustering | `psi-cd-hit.pl -i raw/dp93_raw.fasta -o processed/dp93_clustered.fasta` | 25% identity | `dp93_clustered.fasta` (representatives) | `dp93_clustered.fasta.clstr` (membership) |

## Why Clustering Before Splitting

The design intent is verifiable in the artifacts the pipeline produces and consumes. Clustering at a fixed identity threshold guarantees that every pair of sequences sharing ≥30% (DP81) or ≥25% (DP93) identity is recorded in the same cluster of the `.clstr` file, and the commented-out split generator takes exactly these membership files as input (`--dp81_clstr`, `--dp93_clstr`). In other words, the partition boundary is designed to fall **between clusters, not between random individual sequences** — which is the mechanism that keeps close homologs from appearing simultaneously in training and evaluation data, the classic leakage failure mode in residue-level protein benchmarks. The representatives file exists for the same reason: it is the collapse of each cluster to a single canonical sequence, making cluster size and composition directly inspectable.
Sources: [preprocess.sh](data/preprocess.sh#L39-L53), [preprocess.sh](data/preprocess.sh#L55-L64)

> [!TIP]
> `scripts/generate_splits.py` is intentionally a stub — its invocation is commented out and the script ends with "Dataset splits have not been generated." The repository therefore treats the `data/processed/` splits shipped in the Drive bundle as ground truth; if you re-run `preprocess.sh` from scratch, clustering will succeed but you must supply the bundle's processed splits or implement the cluster-aware splitter yourself before training.

## How Splits Reach the Training Loop

At training time the benchmark's split manifests as an **ID-filtering contract**: `train.py` resolves split membership before the seed loop, and `IDREmbDataset` enforces it through the `include_ids` parameter, silently excluding any sequence not belonging to the current partition. The dataset class additionally acts as an integrity gate — sequences whose labels are missing for any of the four tasks, or whose label strings don't match the embedding length `L`, are dropped and logged (up to 30 examples shown), so a malformed benchmark file degrades loudly rather than silently corrupting metrics.
Sources: [train.py](scripts/train.py#L219-L236), [dataset.py](scripts/dataset.py#L55-L77), [dataset.py](scripts/dataset.py#L131-L140)

Which proteins land in validation is decided by a two-mode branch in `train.py`:

```mermaid
flowchart TD
    S["train.py start"] --> V{"--val_npz_path<br/>provided?"}
    V -- "yes: benchmark-defined" --> B["Use supplied val .npz<br/>plus all four val task TSVs"]
    V -- "no: derived split" --> R["split_ids over npz ids<br/>val_ratio 0.1, split_seed 42"]
    R --> T["train_ids / val_ids fixed once<br/>shared by every model seed"]
    B --> L["build_loader with include_ids"]
    T --> L
    L --> E["Checkpoint selection + early stopping<br/>on mean validation AUPR"]
    E --> TH["F1-max thresholds fixed on validation"]
    TH --> TE["Thresholds applied unchanged to test"]
```

In **benchmark-defined mode**, all four `--val_*_txt` files must accompany `--val_npz_path` (argparse errors otherwise), and `--npz_path` is consumed as a pure training set. In **derived-split mode** — the mode used by the README's canonical DP81 command over `train_val.npz` — `split_ids` shuffles the ID list with a `RandomState(split_seed)` and carves off `val_ratio` (10%) for validation, guaranteeing at least one validation sequence even for tiny inputs.
Sources: [train.py](scripts/train.py#L184-L199), [train.py](scripts/train.py#L219-L228), [dataset.py](scripts/dataset.py#L29-L36), [README.md](README.md#L93-L109)

| Parameter | Default | Where it acts | Effect |
|---|---|---|---|
| `val_ratio` | `0.1` | `configs/default_config.yaml` → `split_ids` | Fraction of `--npz_path` IDs assigned to validation in derived-split mode |
| `split_seed` | `42` | `configs/default_config.yaml` → `split_ids` | Shuffling seed for the derived train/val partition |
| `random_seeds` | 10 seeds | per-model-loop `set_seed` | Model/training stochasticity, independent of the partition |
| `--val_npz_path` (+ 4 TSVs) | `None` | CLI override | Switches to the benchmark's own validation proteins |

Sources: [default_config.yaml](configs/default_config.yaml#L1-L6)

## The Validation Set as the Benchmark's Fiduciary

The validation split carries disproportionate weight in this benchmark design: it is the *only* split that touches model selection twice. During training, checkpoint selection and early stopping watch the mean AUPR over the four tasks (patience 10); after the best checkpoint is reloaded, the per-task decision thresholds are computed as the F1-maximising values **on validation predictions** and frozen into the checkpoint. Test evaluation then applies these thresholds unchanged — no threshold tuning ever sees a test protein. This is why the protocol for baselines mirrors it: re-trained methods also derive thresholds from validation, and web-server baselines fall back to their default operating point when validation scores are unavailable.
Sources: [train.py](scripts/train.py#L107-L140), [README.md](README.md#L110-L116), [baseline_instructions.md](baseline/baseline_instructions.md#L32-L33)

## Keeping the Partition Fixed Across All Seeds

A subtle but consequential detail: the train/val partition is resolved **once, before the seed loop**. `split_seed` and `random_seeds` are deliberately decoupled — all ten model seeds train and validate on the byte-identical partition, and the per-seed `include_ids` filtering is recomputed from the same `train_ids`/`val_ids` lists each time. Consequently, the mean ± SD reported in `summary.json` isolates *model stochasticity* (weight initialization, shuffling order, dropout) as the only varying factor, not split variation. This is what makes the multi-seed protocol interpretable at all.
Sources: [train.py](scripts/train.py#L226-L237), [train.py](scripts/train.py#L152-L167), [default_config.yaml](configs/default_config.yaml#L1-L4)

> [!TIP]
> If you want to measure split sensitivity (not just seed sensitivity), you must change `split_seed` or `val_ratio` yourself and run the full 10-seed sweep per partition — the pipeline provides no built-in cross-validation over partitions. Report the two variance sources separately in that case.

For the full mechanics of how those ten seeds are orchestrated and aggregated, see [Multi-Seed Reproducibility Protocol](17-multi-seed-reproducibility-protocol); for how the fixed partition interacts with early stopping, see [Training Pipeline & Early Stopping](16-training-pipeline-and-early-stopping).

## Baseline Parity on the Same Splits

The benchmark's credibility rests on every compared method facing the identical data contract. `baseline/baseline_instructions.md` pins this explicitly: all baselines are evaluated on the **same DP81, DP93, and DP94 test sets**, with identical test proteins, label definitions, and metric computation via `scripts/evaluate.py`. The protocol then branches on tooling availability — methods with public training code are re-trained from scratch on the same training splits over the same ten seeds, while web-server-only methods are reported as single runs. Every output, regardless of origin, is converted into FlexBind's prediction pickle format (`tasks` / `proteins{id: {prob, label}}` / `thresholds`) so that a single metric and significance code path serves all methods.
Sources: [baseline_instructions.md](baseline/baseline_instructions.md#L1-L4), [baseline_instructions.md](baseline/baseline_instructions.md#L15-L33)

| Comparison tier | Handling | Threshold source |
|---|---|---|
| Re-trained baselines (public code) | Same training splits, same 10 seeds, mean ± SD | F1-max on validation, like FlexBind |
| Web-server baselines | Official predictors, single run | Method's default operating point |

The `run_baselines.sh` wrapper shows the resulting symmetry concretely: it compares a FlexBind prediction pickle (`checkpoints/DP81/seed42/test_predictions.pkl`) against a converted baseline pickle (e.g. `baseline/predictions/DP81/DisoFLAG.pkl`) through the same bootstrap entry point.
Sources: [run_baselines.sh](baseline/run_baselines.sh#L7-L14), [baseline_instructions.md](baseline/baseline_instructions.md#L34-L38)

For the statistical machinery behind that comparison, continue to [Paired Bootstrap Significance Test](20-paired-bootstrap-significance-test) and [Baseline Comparison Protocol](21-baseline-comparison-protocol).

## Reproducing the Benchmark Splits Locally

Running the clustering stage yourself requires four executables on `PATH` before anything else happens — `gdown`, `psi-cd-hit.pl`, `blastp`, and `makeblastdb` — and the script fails fast with a named error if any is missing, since `psi-cd-hit.pl` internally drives BLAST+ for its all-against-all alignments. The download step pulls the entire Drive folder recursively into `raw/` with `--continue` for resumability, then validates that `dp81_raw.fasta` and `dp93_raw.fasta` exist and are non-empty, dumping the directory listing on failure to ease filename debugging.
Sources: [preprocess.sh](data/preprocess.sh#L11-L19), [preprocess.sh](data/preprocess.sh#L21-L37)

The end-to-end contract to keep in mind:

| Artifact | Produced by | Consumed by |
|---|---|---|
| `raw/*_raw.fasta` | Google Drive bundle via `gdown` | `psi-cd-hit.pl` clustering |
| `processed/*_clustered.fasta` + `.clstr` | `psi-cd-hit.pl` at 30% / 25% | Cluster-aware split generation |
| `data/processed/<BENCH>/{train_val,test}.npz` + task TSVs | Shipped bundle (splitter stubbed) | `train.py`, `evaluate.py`, baseline conversion |
| `test_predictions.pkl` | `train.py` per seed | `evaluate.py`, `bootstrap_test.py` |

Where to go from here depends on your goal: to understand the tensor-level details the loaders feed into (padding masks, wavelet scales), read [Architecture Overview](5-architecture-overview); to reproduce a full experiment, follow [Training Pipeline & Early Stopping](16-training-pipeline-and-early-stopping); to interpret the numbers this benchmark produces, start with [Micro-Averaged Metrics](19-micro-averaged-metrics). All tunables referenced above are documented in [Configuration Reference](7-configuration-reference).