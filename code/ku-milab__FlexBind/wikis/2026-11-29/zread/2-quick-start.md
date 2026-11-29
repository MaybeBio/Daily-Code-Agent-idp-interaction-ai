

This page takes you from a fresh clone to your first FlexBind result in the fewest steps possible. FlexBind is a sequence-only deep learning framework that jointly predicts, for every residue of a protein sequence, four binary labels: intrinsically disordered regions (IDRs), protein-binding, RNA-binding, and DNA-binding residues. It needs neither 3D structure nor pre-annotated disorder — a plain FASTA file is a sufficient input, which makes it usable as a high-throughput computational filter on raw sequences [Source: README.md#L3-L10](/README.md#L3-L10).

Three paths exist through this page, and you should pick one before typing anything: **(A) inference only** — run a released checkpoint on your FASTA and get per-residue predictions (Steps 1–3); **(B) full pipeline** — embed your own data, train, and evaluate (Steps 1–5); **(C) benchmark reproduction** — download and preprocess the DP81/DP93 benchmark sets, covered in detail by [Benchmark Datasets and Preprocessing](19-benchmark-datasets-and-preprocessing). Everything here is command-level; architectural internals are deferred to [Architecture Overview](6-architecture-overview).

## Prerequisites at a Glance

Before starting, confirm your machine satisfies the requirements below. The critical point for beginners: **every script in this repository runs on CPU automatically** — `device = "cuda" if torch.cuda.is_available() else "cpu"` — so a GPU accelerates but is never hard-required [Source: scripts/train.py#L206](/scripts/train.py#L206), [Source: scripts/predict.py#L31](/scripts/predict.py#L31).

| Requirement | Detail | Notes |
|---|---|---|
| Linux + Conda | Miniconda/Anaconda | `environment.yaml` pins Python 3.10 and PyTorch 2.6.0+cu124 |
| Python deps | transformers 4.56.1, scikit-learn, matplotlib, tqdm, sentencepiece | installed automatically by `conda env create` |
| GPU (optional) | CUDA 12.x runtime | fused Mamba kernel needs CUDA; pure-PyTorch fallback is built in |
| `mamba-ssm` (optional) | `pip install mamba-ssm` after env creation | speed only — parameterisation is identical with/without it, so checkpoints are interchangeable |
| Network access | HuggingFace Hub / Google Drive | first prediction downloads ProtT5 from HF unless you pass the local weights file |

Sources: [environment.yaml](/environment.yaml#L1-L14), [environment.yaml](/environment.yaml#L156-L165), [README.md](/README.md#L59-L69)

## The Workflow at a Glance

The whole framework is a linear pipeline: a frozen ProtT5 encoder turns each sequence into per-residue embeddings (L×1024), a shared complex-wavelet representation is consumed by four independently parameterised task branches, and each branch emits per-residue probabilities. The ASCII diagram in the README summarises this; the Mermaid version below shows the same flow in dependency form [Source: README.md#L14-L42](/README.md#L14-L42).

```mermaid
flowchart TD
    S["Protein sequence (FASTA)"] --> P["ProtT5 encoder — frozen<br/>H ∈ ℝ^(L×1024)"]
    P --> C["Shared multi-scale complex representation<br/>complex Morlet CWT · 7 scales {1,3,4,5,8,16,32}<br/>→ learnable 1×1 conv (1024 → 128)"]
    C --> T["Task branches ×4 (IDR · protein · RNA · DNA)<br/>Residue-wise Scale Attention → Complex Axis Alignment<br/>→ dual-stream fusion → 3 × Mamba → MLP + Sigmoid"]
    T --> Y["Per-residue probabilities<br/>binarised with checkpoint-stored thresholds"]
```

Operationally, the quick-start path looks like this — note the early fork between "just predict" and "train your own":

```mermaid
flowchart TD
    A[Clone repository] --> B["conda env create -f environment.yaml"]
    B --> C["pip install mamba-ssm  (optional)"]
    C --> D["bash weights/download_weights.sh"]
    D --> E{Your goal?}
    E -->|Inference only| F["python scripts/predict.py<br/>--checkpoint ... --fasta ... --out ..."]
    E -->|Train on own data| G["python scripts/extract_embeddings.py<br/>--fasta ... --out ...npz"]
    G --> H[Write 4 label TSVs<br/>disorder / protein / rna / dna]
    H --> I["python scripts/train.py ..."]
    I --> J["python scripts/evaluate.py --checkpoint ..."]
    F --> K[Per-residue predictions, 4 tasks]
    J --> K
```

For orientation, the repository is small and every command you will run maps to exactly one entry point:

```
FlexBind/
├── README.md                      # overview + all command examples
├── environment.yaml               # conda environment (Step 1)
├── configs/default_config.yaml    # all hyperparameters + 10 seeds
├── weights/
│   ├── download_weights.sh        # ProtT5 base weights (Step 2)
│   └── README.md                  # + pretrained FlexBind checkpoints
├── data/preprocess.sh             # benchmark download & clustering (Path C)
├── models/
│   ├── flexbind.py                # full model
│   ├── layers.py                  # CWT, RWSA, CAA, Mamba blocks
│   └── losses.py                  # asymmetric focal + uncertainty weighting
└── scripts/
    ├── extract_embeddings.py      # FASTA → .npz (Step 4a)
    ├── train.py                   # training loop (Step 5)
    ├── evaluate.py                # metrics on a checkpoint (Step 6)
    ├── predict.py                 # FASTA → predictions.tsv (Step 3)
    ├── bootstrap_test.py          # paired protein-level significance test
    └── dataset.py                 # .npz/TSV loading + dynamic padding
```

Sources: [README.md](/README.md#L14-L42), [README.md](/README.md#L44-L56)

## Step 1 — Create the Environment

One command builds the pinned environment; the optional second command installs the fused CUDA selective-scan kernel that the README explicitly marks as recommended for speed only. Because the Mamba block parameterisation is identical in both settings, a checkpoint trained on a machine with `mamba-ssm` runs on a machine without it and vice versa [Source: README.md#L59-L69](/README.md#L59-L69).

```bash
conda env create -f environment.yaml
conda activate flexbind
# optional, recommended for speed (fused CUDA selective scan)
pip install mamba-ssm
```

At runtime you can verify which path is active: the training log prints `fused Mamba kernel: True/False`, which is `HAS_MAMBA_SSM and device == 'cuda'` — i.e. the fused kernel requires both the package and a GPU [Source: scripts/train.py#L30](/scripts/train.py#L30), [Source: scripts/train.py#L109-L110](/scripts/train.py#L109-L110). Full troubleshooting for this step belongs to [Environment Setup and Pretrained Weights](3-environment-setup-and-pretrained-weights).

## Step 2 — Fetch the Weights

Two distinct downloads happen here, and conflating them is the most common setup mistake. The bundled `weights/download_weights.sh` fetches only the **base ProtT5 encoder** (`prot_t5_xl_uniref50` from HuggingFace) into `weights/prott5_weights.bin` [Source: weights/download_weights.sh#L1-L9](/weights/download_weights.sh#L1-L9). The **pretrained FlexBind checkpoints** (`.pt` files) are distributed separately: the script embedded in `weights/README.md` pulls the entire Google Drive folder via `gdown`, and it is the checkpoint from that folder that `predict.py` and `train.py` reference as `--checkpoint` [Source: weights/README.md#L1-L16](/weights/README.md#L1-L16).

```bash
cd weights
bash download_weights.sh        # ProtT5 encoder weights
pip install gdown
gdown --folder https://drive.google.com/drive/folders/1_bvX7NDH632E4ju6NmUOi1DO_ZDu2odq -O ./
cd ..
```

> [!TIP]
> Two scripts, two purposes: `weights/download_weights.sh` = ProtT5 base encoder only; the `gdown` script in `weights/README.md` = pretrained FlexBind `.pt` checkpoints. You need both — ProtT5 for embedding extraction (`--state_dict weights/prott5_weights.bin`) and a FlexBind `.pt` for `--checkpoint`. Note also that without `--prott5_state_dict`, `predict.py` silently downloads ProtT5 from the HuggingFace Hub on first use.

## Step 3 — Your First Prediction (Fastest Result)

This is the shortest path from weights to a result: one command turns a FASTA file into per-residue probabilities for all four tasks. Internally, `predict.py` loads ProtT5 from the Hub (or `--prott5_state_dict`), embeds your sequences on the fly, loads the model and its decision thresholds from the checkpoint, and streams proteins through in batches of 8 [Source: scripts/predict.py#L1-L10](/scripts/predict.py#L1-L10), [Source: scripts/predict.py#L20-L45](/scripts/predict.py#L20-L45).

```bash
python scripts/predict.py \
    --checkpoint weights/DP81_seed42.pt \
    --fasta my_proteins.fasta \
    --out predictions.tsv
```

If you already hold precomputed ProtT5 embeddings, skip the encoder entirely by passing `--npz` instead of `--fasta` — the two flags are mutually exclusive and one of them is required [Source: scripts/predict.py#L21-L24](/scripts/predict.py#L21-L24). The output is a flat TSV with one row per residue:

| Column group | Columns | Meaning |
|---|---|---|
| Identity | `id`, `position`, `residue` | protein ID, **1-based** position, amino acid letter (`X` if the sequence is unavailable) |
| Probabilities | `p_disorder`, `p_protein`, `p_rna`, `p_dna` | sigmoid outputs in [0,1], 4 decimal places |
| Binary calls | `pred_disorder`, `pred_protein`, `pred_rna`, `pred_dna` | `1` if `p ≥ threshold`, using the F1-maximising validation thresholds stored in the checkpoint (fallback 0.5 if absent) |

Sources: [scripts/predict.py](/scripts/predict.py#L47-L58), [README.md](/README.md#L112-L116)

## Step 4 — Prepare Your Own Data

Training requires two artifacts whose formats are fixed by the loader in `scripts/dataset.py`: an embeddings archive and four label files — exactly one per task, no substitutes accepted (a missing task raises immediately) [Source: scripts/dataset.py#L16](/scripts/dataset.py#L16), [Source: scripts/dataset.py#L49-L52](/scripts/dataset.py#L49-L52).

| File | Format | Produced by |
|---|---|---|
| `X.npz` | keys `ids` (string array) and `per_residue` (object array of `(L, 1024)` float arrays); optional `dim`, `seqs` | `scripts/extract_embeddings.py` |
| `<split>_disorder.txt` … `<split>_dna.txt` | TSV, one line per protein: `<id>\t<0/1 string of length L>` | your annotation pipeline |

Generate the `.npz` from any FASTA — sequences are embedded at full length with no truncation or chunking, batched by residue budget rather than protein count [Source: scripts/extract_embeddings.py#L1-L8](/scripts/extract_embeddings.py#L1-L8), [Source: scripts/extract_embeddings.py#L64-L76](/scripts/extract_embeddings.py#L64-L76):

```bash
python scripts/extract_embeddings.py --fasta my_data.fasta --out data/processed/my_data.npz \
    --state_dict weights/prott5_weights.bin
```

> [!TIP]
> The loader silently drops proteins whose labels are missing or whose label-string length ≠ embedding length L, logging up to 30 dropped IDs. If your dataset shrinks unexpectedly between `.npz` and `Dataset ready (kept=N/total=M)`, check ID spelling and per-protein label lengths first — this validation is the single most common beginner failure mode.

Sources: [scripts/dataset.py](/scripts/dataset.py#L66-L75), [scripts/dataset.py](/scripts/dataset.py#L1-L9)

## Step 5 — Train Your First Model

Training takes one embeddings file, four training label files, four test label files, and optionally a benchmark-defined validation split. If `--val_npz_path` is omitted, the script carves out a fixed 10% random split from `--npz_path` (`val_ratio=0.1`, `split_seed=42`), identical across all seeds so seed-to-seed comparisons remain fair [Source: scripts/train.py#L219-L228](/scripts/train.py#L219-L228), [Source: configs/default_config.yaml#L1-L3](/configs/default_config.yaml#L1-L3).

```bash
python scripts/train.py --config configs/default_config.yaml --name my_first_run \
    --npz_path data/processed/my_data.npz \
    --disorder_txt data/processed/train_disorder.txt \
    --protein_txt  data/processed/train_protein.txt \
    --rna_txt      data/processed/train_rna.txt \
    --dna_txt      data/processed/train_dna.txt \
    --test_npz_path data/processed/test.npz \
    --test_disorder_txt data/processed/test_disorder.txt \
    --test_protein_txt  data/processed/test_protein.txt \
    --test_rna_txt      data/processed/test_rna.txt \
    --test_dna_txt      data/processed/test_dna.txt \
    --seeds 42
```

The key CLI knobs beyond the file paths are summarised here; every one overrides a value from `configs/default_config.yaml` and the effective configuration is written to `checkpoints/<name>/config_used.yaml` for reproducibility [Source: scripts/train.py#L173-L199](/scripts/train.py#L173-L199), [Source: scripts/train.py#L201-L211](/scripts/train.py#L201-L211):

| Flag | Required | Purpose | Default |
|---|---|---|---|
| `--config` | no | YAML with all hyperparameters and the seed list | `configs/default_config.yaml` |
| `--name` | no | experiment name → output directory `checkpoints/<name>/` | `run` |
| `--npz_path`, `--test_npz_path` | **yes** | train and test embedding archives | — |
| `--{disorder,protein,rna,dna}_txt` (+ `--test_*`) | **yes** | label TSVs per split | — |
| `--val_npz_path` + all four `--val_*_txt` | no | explicit validation split (all-or-nothing: an error is raised if any label file is missing) | random 10% split |
| `--seeds` | no | override the seed list | **all 10 seeds from config** |
| `--lr`, `--weight_decay`, `--batch_size`, `--max_epochs`, `--patience` | no | override `optim` section values | from config |
| `--plot` | no | save test PR curves per seed | off |

> [!TIP]
> Always pass `--seeds 42` on your first run: without it, the config's default seed list `[42, 1234, 2023, 2024, 777, 888, 999, 1111, 2222, 3333]` is used, meaning the command above trains **ten complete models sequentially** and only then prints the mean ± SD summary. The default exists for the paper's multi-seed protocol ([Multi-Seed Experiment Protocol](17-multi-seed-experiment-protocol)), not for iteration.

Sources: [configs/default_config.yaml](/configs/default_config.yaml#L1-L3), [scripts/train.py](/scripts/train.py#L1-L16), [README.md](/README.md#L107-L116)

Per seed, training uses AdamW (lr 1e-4, weight decay 0.01, batch 32), monitors the **mean AUPR over the four tasks** on validation, checkpoints the best epoch, and stops after `patience=10` non-improving epochs; afterwards it reloads the best checkpoint, computes F1-maximising thresholds on validation, and evaluates once on test [Source: scripts/train.py#L94-L143](/scripts/train.py#L94-L143), [Source: configs/default_config.yaml#L22-L28](/configs/default_config.yaml#L22-L28). Each seed writes `best.pt`, `results.json`, and `test_predictions.pkl` under `checkpoints/<name>/seed<k>/`, and the run concludes with a cross-seed `summary.json` [Source: README.md#L114-L116](/README.md#L114-L116), [Source: scripts/train.py#L230-L240](/scripts/train.py#L230-L240). The mechanics of the checkpoint itself are dissected in [Checkpoint Anatomy and Cross-Set Evaluation](21-checkpoint-anatomy-and-cross-set-evaluation).

## Step 6 — Evaluate and Iterate

To score an existing checkpoint on a different test set — the cross-set evaluation pattern used in the paper, e.g. testing the DP93 model on DP94 — run `scripts/evaluate.py` with the checkpoint and any labelled test set [Source: scripts/evaluate.py#L1-L13](/scripts/evaluate.py#L1-L13), [Source: README.md#L118-L127](/README.md#L118-L127):

```bash
python scripts/evaluate.py --checkpoint checkpoints/my_first_run/seed42/best.pt \
    --npz_path data/processed/other_test.npz \
    --disorder_txt ... --protein_txt ... --rna_txt ... --dna_txt ... \
    --out_dir results/other_test_seed42
```

Six metrics are reported per task — `AUPR, F1max, AUROC, Precision, Recall, MCC` — all micro-averaged over pooled residues; Precision/Recall/MCC use the validation-selected thresholds stored inside the checkpoint, never test-derived ones [Source: scripts/evaluate.py#L27](/scripts/evaluate.py#L27), [Source: scripts/evaluate.py#L1-L7](/scripts/evaluate.py#L1-L7). When comparing against a second method on the same proteins, `scripts/bootstrap_test.py` performs the paired protein-level resampling test (default 1000 iterations, `*` marks p < 0.05) — a protocol explained fully in [Paired Bootstrap Significance Testing](18-paired-bootstrap-significance-testing) [Source: README.md#L129-L136](/README.md#L129-L136).

## Command Cheat Sheet

| Goal | Command | Key output |
|---|---|---|
| Environment | `conda env create -f environment.yaml && conda activate flexbind` | `flexbind` env |
| ProtT5 weights | `cd weights && bash download_weights.sh` | `weights/prott5_weights.bin` |
| Predict from FASTA | `python scripts/predict.py --checkpoint <pt> --fasta <fa> --out <tsv>` | per-residue TSV, 4 tasks |
| Extract embeddings | `python scripts/extract_embeddings.py --fasta <fa> --out <npz> --state_dict weights/prott5_weights.bin` | `.npz` (`ids`, `per_residue`) |
| Train | `python scripts/train.py --config configs/default_config.yaml --name X --seeds 42 ...` | `checkpoints/X/seed42/{best.pt, results.json, test_predictions.pkl}` |
| Evaluate checkpoint | `python scripts/evaluate.py --checkpoint <pt> --npz_path <npz> --{4 labels} --out_dir <dir>` | metrics table |
| Significance test | `python scripts/bootstrap_test.py --pred_a <pkl> --pred_b <pkl> --n_iter 1000` | paired p-values |

Sources: [README.md](/README.md#L59-L143)

## Troubleshooting Quick Reference

| Symptom | Cause | Fix |
|---|---|---|
| Training unexpectedly 10× longer | default config trains all 10 seeds | add `--seeds 42` |
| `Dataset ready (kept=N/total=M)` with N < M | labels missing or length ≠ L for dropped proteins | regenerate label TSVs to match `.npz` IDs and lengths exactly |
| First prediction hangs at start | ProtT5 downloading from HuggingFace Hub | pass `--prott5_state_dict weights/prott5_weights.bin` |
| `--val_npz_path` rejected | one of the four `--val_*_txt` files missing | all four validation label files are mandatory together |
| No GPU speedup, fused kernel log says `False` | `mamba-ssm` not installed or no CUDA device | `pip install mamba-ssm` on a CUDA machine; results are unaffected either way |

Sources: [scripts/train.py](/scripts/train.py#L219-L228), [scripts/dataset.py](/scripts/dataset.py#L66-L75), [scripts/train.py](/scripts/train.py#L109-L110)

## Where to Go Next

The natural progression deepens each step you just executed. For setup problems and weight details, continue to [Environment Setup and Pretrained Weights](3-environment-setup-and-pretrained-weights); for the `.npz`/TSV contracts and embedding options in depth, see [Data Formats and Embedding Extraction](4-data-formats-and-embedding-extraction); for a guided walkthrough of the training command including data-split strategies, read [Training Your First Model](5-training-your-first-model). If your goal is benchmark reproduction rather than custom data, the download-and-cluster pipeline `data/preprocess.sh` (which requires `gdown`, `psi-cd-hit.pl`, `blastp`, `makeblastdb` in PATH) is covered by [Benchmark Datasets and Preprocessing](19-benchmark-datasets-and-preprocessing) [Source: data/preprocess.sh#L1-L65](/data/preprocess.sh#L1-L65).

For conceptual grounding behind the commands — why CWT scales `[1,3,4,5,8,16,32]`, how the four task branches differ, and what the asymmetric focal loss does — start at [Architecture Overview](6-architecture-overview) and follow its sub-pages. Every hyperparameter you saw above is documented one-by-one in [Configuration Reference](15-configuration-reference), and threshold logic is formalised in [Metrics and Threshold Selection](16-metrics-and-threshold-selection).
