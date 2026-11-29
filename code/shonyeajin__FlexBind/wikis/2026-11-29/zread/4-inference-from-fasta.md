

This page walks you through running FlexBind on raw protein sequences: given a standard FASTA file, the repository produces a per-residue prediction table that flags intrinsically disordered regions (IDRs) plus protein-, RNA-, and DNA-binding residues — no structural data, no MSA, and no pre-annotated IDRs required. Everything is orchestrated by a single script, `scripts/predict.py`, which internally chains FASTA parsing, ProtT5 embedding, and FlexBind model inference, and writes a tab-separated file with probabilities and binary calls for all four tasks.

Sources: [predict.py](scripts/predict.py#L1-L10), [README.md](README.md#L138-L143)

## What You Need Before You Start

Before your first inference run, prepare two things: the Python environment and the pretrained weights. The environment is created from the conda file (optionally with the fused-kernel `mamba-ssm` package for speed — the pure-PyTorch fallback produces identical parameterisation, so checkpoints work either way). Two weight types are involved: the frozen ProtT5-XL-U50 encoder (downloaded via `weights/download_weights.sh`, which saves it as `weights/prott5_weights.bin` with `wget -nc`, i.e. it never re-downloads an existing file) and the trained FlexBind checkpoint (`.pt`, e.g. `checkpoints/DP81/seed42/best.pt`). Note that the repository ships two weight-related files with different scopes: `weights/download_weights.sh` fetches only ProtT5 and assumes FlexBind checkpoints are already present, whereas the content of `weights/README.md` is an extended download script that additionally pulls the FlexBind pretrained checkpoints from a Google Drive folder using `gdown` and instructs you to place all `.pt` files in `weights/`.

| Asset | Purpose | How to obtain |
|---|---|---|
| Conda environment | All Python dependencies (torch, transformers, numpy…) | `conda env create -f environment.yaml && conda activate flexbind` |
| `mamba-ssm` (optional) | Fused CUDA selective scan for the Mamba blocks | `pip install mamba-ssm` |
| ProtT5-XL-U50 encoder | Frozen sequence encoder → 1024-dim per-residue embeddings | `cd weights && bash download_weights.sh && cd ..` |
| FlexBind checkpoint | Trained model + per-task decision thresholds | Trained locally by `train.py`, or downloaded per `weights/README.md` (Google Drive via `gdown`) |
| Your input | Protein sequences | A FASTA file, e.g. `my_proteins.fasta` |

Sources: [README.md](README.md#L59-L78), [download_weights.sh](weights/download_weights.sh#L4-L6), [weights/README.md](weights/README.md#L8-L15)

## The Inference Pipeline at a Glance

Understanding the data flow will make the command-line flags intuitive. `predict.py` reads your FASTA file, embeds every sequence with the frozen ProtT5 encoder (full length — sequences are never truncated or chunked), dynamically pads each batch of embeddings to the longest sequence with a boolean mask, runs the FlexBind model in a single `predict_proba` call, thresholds the four sigmoid probabilities using values stored inside the checkpoint, and writes one TSV row per residue.

```mermaid
flowchart TD
    A["proteins.fasta"] --> B["read_fasta<br/>ID = first token after '>'"]
    B --> C["ProtT5-XL-U50 encoder<br/>frozen · half precision on GPU<br/>U/Z/O/B → X"]
    C --> D["Per-residue embeddings<br/>L × 1024 per protein"]
    D --> E["Dynamic padding + boolean mask<br/>batch_size = 8"]
    F["FlexBind checkpoint<br/>load_flexbind → model + thresholds"] --> G
    E --> G["model.predict_proba<br/>sigmoid logits for 4 tasks"]
    G --> H["Threshold per task<br/>pred = 1 if p ≥ threshold"]
    H --> I["predictions.tsv<br/>id · position · residue<br/>4 probabilities · 4 binary calls"]
```

Sources: [predict.py](scripts/predict.py#L37-L66), [extract_embeddings.py](scripts/extract_embeddings.py#L54-L77), [README.md](README.md#L86-L88)

> [!TIP]
> The checkpoint is **self-describing**: `load_flexbind` restores both the model weights and the `model_config` hyperparameters from the `.pt` file itself, which is why you never pass the YAML config at inference time — a trained checkpoint can be reloaded even if you later edit `configs/default_config.yaml`.

Sources: [evaluate.py](scripts/evaluate.py#L190-L201), [README.md](README.md#L36-L47)

## Step 1 — Prepare a FASTA File

Any standard multi-record FASTA file works. The parser `read_fasta` treats the **first whitespace-delimited token** after each `>` header as the protein ID (this ID becomes the `id` column in the output), joins all subsequent sequence lines, and skips blank lines. Sequences are embedded at full length with no truncation. You do not need to clean exotic residue letters yourself: during embedding, lowercase letters are uppercased and the non-standard codes `U`, `Z`, `O`, and `B` are automatically substituted with `X`.

Sources: [extract_embeddings.py](scripts/extract_embeddings.py#L19-L34), [extract_embeddings.py](scripts/extract_embeddings.py#L62), [README.md](README.md#L86-L88)

## Step 2 — Run the Prediction Command

With the environment active, a ProtT5 encoder available (downloaded, or auto-fetched from the Hugging Face hub), and a trained checkpoint on disk, inference is a single command:

```bash
python scripts/predict.py --checkpoint checkpoints/DP81/seed42/best.pt \
    --fasta my_proteins.fasta --out predictions.tsv
```

The script auto-selects `cuda` when a GPU is visible and falls back to `cpu` otherwise; on GPU the ProtT5 encoder runs in half precision for speed and memory efficiency. `--checkpoint` and `--out` are always required, and you must supply exactly one of `--fasta` or `--npz` (they are declared as a mutually exclusive group). If you downloaded ProtT5 weights locally with `download_weights.sh`, you can avoid any hub access at inference time by pointing `--prott5_state_dict weights/prott5_weights.bin` at the local file. When the run finishes, the script prints a one-line confirmation: `Wrote predictions for <N> proteins to predictions.tsv`.

Sources: [predict.py](scripts/predict.py#L24-L35), [predict.py](scripts/predict.py#L37-L44), [predict.py](scripts/predict.py#L75), [README.md](README.md#L138-L143)

## Step 3 — Read predictions.tsv

The output is a plain TSV with a header row and **one row per residue** (positions are **1-based**, so they align directly with your FASTA sequence). It contains eight numeric columns: four probabilities from `model.predict_proba` (sigmoid of each task branch's logits) and four binary predictions obtained by comparing each probability against the task's decision threshold stored in the checkpoint. Those thresholds are the F1-maximising values selected on the validation set during training, so the binary columns require no tuning on your side. The task order is fixed as `["disorder", "protein", "rna", "dna"]`; if a checkpoint predates threshold storage, `predict.py` silently falls back to `0.5` for every task.

| Column | Meaning |
|---|---|
| `id` | Protein ID — first token of the FASTA header |
| `position` | Residue position, **1-based** |
| `residue` | Amino-acid letter from your FASTA (`X` if missing) |
| `p_disorder` / `p_protein` / `p_rna` / `p_dna` | Sigmoid probability for each task (4 decimal places) |
| `pred_disorder` / `pred_protein` / `pred_rna` / `pred_dna` | Binary call: `1` if probability ≥ checkpoint threshold, else `0` |

For example, the header line written by the script is `id  position  residue  p_disorder  p_protein  p_rna  p_dna  pred_disorder  pred_protein  pred_rna  pred_dna`, and each subsequent line carries one residue of one protein. Because each protein keeps its ID on every row, downstream tools can simply group rows by `id` to recover per-protein annotation tracks (e.g. contiguous runs of `pred_disorder = 1` form the predicted IDRs).

Sources: [predict.py](scripts/predict.py#L52-L74), [predict.py](scripts/predict.py#L66), [dataset.py](scripts/dataset.py#L17), [evaluate.py](scripts/evaluate.py#L130-L132)

> [!TIP]
> Binary predictions are **not** cut at a fixed 0.5: each task uses the threshold that maximised F1 on the validation split, stored inside the checkpoint by the training script. This is why the `pred_*` columns of a well-trained checkpoint can disagree with a naive `p ≥ 0.5` rule — always threshold with the checkpoint's values (or increase them) if you need stricter calls.

Sources: [predict.py](scripts/predict.py#L52-L53), [evaluate.py](scripts/evaluate.py#L42-L49)

## CLI Parameter Reference

All inference behaviour is controlled by six command-line flags; no YAML configuration is read at inference time.

| Flag | Default | Required | Description |
|---|---|---|---|
| `--checkpoint` | — | Yes | Path to a FlexBind `.pt` written by `train.py` (or a bare `state_dict`) |
| `--fasta` | — | One of `--fasta`/`--npz` | Input FASTA file (mutually exclusive with `--npz`) |
| `--npz` | — | One of `--fasta`/`--npz` | Precomputed ProtT5 embeddings (`.npz` with `ids`, `per_residue`) |
| `--out` | — | Yes | Output TSV path (overwrites) |
| `--batch_size` | `8` | No | Proteins per model forward pass (embeddings are padded per batch) |
| `--prott5_state_dict` | `None` | No | Local ProtT5 weights (e.g. `weights/prott5_weights.bin`) to skip the hub download |

Sources: [predict.py](scripts/predict.py#L25-L33), [evaluate.py](scripts/evaluate.py#L190-L197)

## Optional Shortcut — Reuse Precomputed Embeddings

If you plan to run inference on the same proteins repeatedly (e.g. sweeping checkpoints), you can pay the ProtT5 cost once and reuse the embeddings forever. First materialise a `.npz` file with `scripts/extract_embeddings.py`; then feed it to `predict.py` via `--npz` instead of `--fasta`, which loads the `ids` and `per_residue` object array directly and skips loading ProtT5 entirely. If the `.npz` also stores the `seqs` key (as `extract_embeddings.py` always does), the `residue` column is still populated correctly. Both paths produce byte-identical TSV schema.

| | `--fasta` path | `--npz` path |
|---|---|---|
| ProtT5 loaded at inference | Yes (main memory cost) | No |
| Requires HF hub / local ProtT5 weights | Yes | No |
| Best for | One-off predictions | Repeated runs, many checkpoints |
| Preparation step | None | `python scripts/extract_embeddings.py --fasta seqs.fasta --out X.npz` |

```bash
# One-time: precompute embeddings (optionally from the local ProtT5 weights)
python scripts/extract_embeddings.py --fasta my_proteins.fasta --out data/processed/my_set.npz \
    --state_dict weights/prott5_weights.bin

# Then: fast, repeatable inference from the cached embeddings
python scripts/predict.py --checkpoint checkpoints/DP81/seed42/best.pt \
    --npz data/processed/my_set.npz --out predictions.tsv
```

Sources: [predict.py](scripts/predict.py#L45-L50), [extract_embeddings.py](scripts/extract_embeddings.py#L80-L101), [README.md](README.md#L80-L84)

## Troubleshooting

Beginners most often hit the following issues; each has a direct remedy within the existing CLI.

| Symptom | Likely cause | Fix |
|---|---|---|
| Out-of-memory (CUDA) or very slow embedding | Long sequences; ProtT5 is a large encoder | Lower `--batch_size` (model batching) and re-run; embeddings are sorted longest-first and batched by a 4000-residue budget internally |
| Hugging Face download fails / offline machine | ProtT5 fetched from the hub at start-up | Pre-fetch once, then pass `--prott5_state_dict weights/prott5_weights.bin` |
| All `pred_*` columns follow a plain 0.5 rule | Checkpoint has no stored thresholds | Expected fallback (`0.5`); re-train or evaluate to regenerate a checkpoint containing thresholds |
| `residue` column shows `X` | Sequence not stored alongside embeddings (npz without `seqs`) | Regenerate the `.npz` with `extract_embeddings.py`, which always saves `seqs` |
| Non-standard letters (`U`, `Z`, `O`, `B`) in your FASTA | Rare amino-acid codes unsupported by ProtT5 | Nothing to do — they are automatically uppercased and mapped to `X` during embedding |
| Checkpoint from a differently configured model fails to load | Bare `state_dict` without stored `model_config` | Re-export a full checkpoint via `train.py`, or pass a matching config explicitly to `load_flexbind` |

Sources: [predict.py](scripts/predict.py#L31-L33), [predict.py](scripts/predict.py#L40), [predict.py](scripts/predict.py#L52-L53), [extract_embeddings.py](scripts/extract_embeddings.py#L62-L67), [extract_embeddings.py](scripts/extract_embeddings.py#L99-L100), [evaluate.py](scripts/evaluate.py#L190-L197)

## Where to Go Next

To understand the files your FASTA is converted into and how to generate training-ready datasets from the same format, continue with [Data Format & Preparation](3-data-format-and-preparation). For a ground-level "install → run" recap that complements this page, see [Quick Start](2-quick-start). If you want to know what happens between the 1024-dim ProtT5 embeddings and the four per-residue probability heads — wavelet scales, attention, Mamba blocks — read [Architecture Overview](5-architecture-overview), and for the exact meaning of every model hyperparameter restored from the checkpoint, consult [Configuration Reference](7-configuration-reference).
