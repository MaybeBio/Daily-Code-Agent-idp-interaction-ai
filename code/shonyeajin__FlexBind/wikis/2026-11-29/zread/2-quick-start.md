

This page takes you from a fresh clone of the FlexBind repository to your first residue-level predictions. FlexBind is a sequence-only deep learning framework that jointly predicts intrinsically disordered regions (IDRs) plus protein-, RNA-, and DNA-binding residues directly from a raw protein sequence — no 3D structure and no pre-annotated disorder labels are required, which is exactly what makes it usable as a high-throughput computational filter.
Sources: [README.md](README.md#L1-L10)

The Quick Start covers four stages: creating the Conda environment, downloading pretrained weights, running inference from a FASTA file (the fastest path), and optionally training your own model from ProtT5 embeddings. Deeper topics — data format details, benchmark reproduction, and architecture internals — are delegated to their dedicated pages listed in the navigation catalog.
Sources: [README.md](README.md#L50-L56)

## What You Will Build

The Quick Start offers two paths that share the same first two setup steps. The **Inference path** (Path A) loads a pretrained checkpoint and annotates your sequences in one command. The **Training path** (Path B) preprocesses your own data into ProtT5 embeddings and label files, then trains FlexBind with automatic early stopping, multi-seed repetition, and threshold calibration.
Sources: [README.md](README.md#L90-L116), [predict.py](scripts/predict.py#L6-L10)

The following flowchart (boxes = steps, diamonds = decisions, arrows = the order you execute them) summarizes the full journey. Everything above the diamond is mandatory; below it you pick exactly one branch depending on your goal: Sources: [README.md](README.md#L59-L78)

```mermaid
flowchart TD
    S1["Step 1 — conda env create -f environment.yaml<br/>conda activate flexbind"] --> S2["Step 2 — bash weights/download_weights.sh<br/>(ProtT5 encoder + FlexBind checkpoints)"]
    S2 --> P{"Your goal?"}
    P -->|"Use the pretrained model"| A["Step 3 — python scripts/predict.py<br/>--checkpoint ... --fasta proteins.fasta --out predictions.tsv"]
    A --> O1["predictions.tsv<br/>per-residue probabilities ×4 tasks + binary calls"]
    P -->|"Train on your own data"| B["Step 4a — python scripts/extract_embeddings.py<br/>FASTA → .npz ProtT5 embeddings"]
    B --> C["Step 4b — python scripts/train.py<br/>--config configs/default_config.yaml ..."]
    C --> D["Step 5 — python scripts/evaluate.py<br/>AUPR / F1max / AUROC / MCC"]
    D --> O2["checkpoints/&lt;name&gt;/summary.json<br/>mean ± SD over seeds"]
```

## Architecture at a Glance

Before running the commands, it helps to know what the pipeline does with your input — this makes each step's purpose obvious. The diagram below (top-to-bottom data flow) shows the verified architecture from the repository's README: a frozen ProtT5 encoder produces one 1024-dimensional vector per residue; a shared multi-scale complex representation (Complex Morlet wavelet transform over 7 scales) feeds four independently parameterized task branches; each branch combines residue-wise scale attention, complex axis alignment, and three Mamba state-space blocks before an MLP + Sigmoid head emits a probability per residue.
Sources: [README.md](README.md#L14-L31)

```mermaid
flowchart TD
    SEQ["Protein sequence<br/>(full length, no truncation)"] --> T5["ProtT5 encoder — frozen<br/>H ∈ R^(B×L×1024)"]
    T5 --> CWT["Shared multi-scale complex representation<br/>Complex Morlet CWT, 7 scales {1,3,4,5,8,16,32}, kernel 5<br/>→ Re/Im streams → 1×1 conv 1024→128"]
    CWT --> BR["One branch per task:<br/>RWSA → CAA → dual-stream fusion → 3× Mamba"]
    BR --> H1["IDR head"]
    BR --> H2["Protein-binding head"]
    BR --> H3["RNA-binding head"]
    BR --> H4["DNA-binding head"]
    H1 --> OUT["Per-residue probability<br/>(MLP + Sigmoid)"]
    H2 --> OUT
    H3 --> OUT
    H4 --> OUT
```

Training uses a task-specific **asymmetric focal loss** (γ⁺ = 0; γ⁻ = 2 for disorder/protein and 3 for RNA/DNA) combined with uncertainty-based task weighting, but as a Quick Start user you never configure this manually — it is already fixed in the default config.
Sources: [README.md](README.md#L33-L34), [configs/default_config.yaml](configs/default_config.yaml#L21-L24)

The repository is deliberately flat — every command you will run targets one of these locations: Sources: [README.md](README.md#L36-L46)

```
FlexBind/
├── README.md                     # overview + component map
├── environment.yaml              # Conda environment (Python 3.10, PyTorch 2.6 + CUDA)
├── configs/
│   └── default_config.yaml       # ALL hyperparameters + 10 random seeds
├── data/
│   └── preprocess.sh             # benchmark download + sequence clustering
├── models/                       # FlexBind model definition
│   ├── flexbind.py               # full model
│   ├── layers.py                 # CWT, RWSA, CAA, Mamba, task branches
│   └── losses.py                 # asymmetric focal loss + uncertainty weighting
├── scripts/                      # every CLI entry point
│   ├── extract_embeddings.py     # FASTA → ProtT5 .npz
│   ├── train.py                  # training (early stopping, seeds, thresholds)
│   ├── evaluate.py               # checkpoint evaluation + metrics
│   ├── predict.py                # inference from FASTA
│   ├── bootstrap_test.py         # paired bootstrap significance test
│   └── dataset.py                # data loading, task list
└── weights/
    ├── download_weights.sh       # ProtT5 encoder download
    └── README.md                 # + FlexBind checkpoint download (Google Drive)
```

## Step 1 — Install the Environment

FlexBind ships its full dependency stack as a Conda environment, so a beginner only needs Conda (or Miniconda) and a CUDA-capable GPU for good throughput. Create and activate the environment with two commands; the environment pins Python 3.10 and PyTorch 2.6.0 with CUDA 12.4 support.
Sources: [README.md](README.md#L59-L66), [environment.yaml](environment.yaml#L105-L106)

```bash
conda env create -f environment.yaml
conda activate flexbind
```

After activation, optionally install `mamba-ssm` for a fused CUDA selective-scan kernel. This is a pure speed optimization: FlexBind contains a pure-PyTorch fallback, and the Mamba block parameterization is **identical** with and without the package, so any checkpoint can be loaded in either setting. If the install fails (it requires NVCC), you can safely skip it.
Sources: [README.md](README.md#L64-L69), [environment.yaml](environment.yaml#L161-L163)

```bash
pip install mamba-ssm   # optional — recommended for speed only
```

The key packages you are getting, all version-locked in the environment file: Sources: [environment.yaml](environment.yaml#L132-L163)

| Package | Version | Role |
|---|---|---|
| python | 3.10.18 | Runtime |
| torch | 2.6.0+cu124 | Deep learning backend (CUDA 12.4) |
| transformers | 4.56.1 | Loads the ProtT5 encoder (`T5EncoderModel`) |
| huggingface-hub | 0.34.4 | Downloads ProtT5 from the Hugging Face Hub |
| sentencepiece / tokenizers | 0.2.1 / 0.22.0 | ProtT5 tokenization |
| numpy / scikit-learn | 2.0.1 / 1.7.1 | Embeddings, metrics (AUPR, AUROC, MCC) |
| mamba-ssm *(optional)* | 2.2.4 | Fused Mamba selective-scan kernel (speed) |

## Step 2 — Download the Weights

FlexBind needs two weight assets, and only the first is handled by the bundled script. Run the download script from the repository root to fetch the **ProtT5-XL-U50 encoder** (`prot_t5_xl_uniref50`) from its official Hugging Face repository into `weights/prott5_weights.bin` — this is the frozen feature extractor used by both inference and embedding extraction. The `-nc` flag makes repeated runs skip an already-downloaded file.
Sources: [README.md](README.md#L71-L78), [weights/download_weights.sh](weights/download_weights.sh#L4-L8)

```bash
cd weights
bash download_weights.sh
cd ..
```

> [!TIP]
> The pretrained **FlexBind checkpoints** themselves come from a separate Google Drive folder, and this step is documented in `weights/README.md`, not in `download_weights.sh`. If `scripts/predict.py` later reports a missing checkpoint file, run the `gdown` command from that README (`pip install gdown`, then `gdown --folder <drive-url> -O ./`) to fetch the released `.pt` files into `weights/`. Sources: [weights/README.md](weights/README.md#L8-L15)

Together, the two assets are easy to keep apart:

| Asset | File / location | Needed for |
|---|---|---|
| ProtT5-XL-U50 encoder | `weights/prott5_weights.bin` | Embedding sequences (inference + training prep) |
| FlexBind trained checkpoints | `weights/*.pt` (Google Drive) | `--checkpoint` argument of `predict.py` / `evaluate.py` |

## Step 3 — Predict from a FASTA File (Fastest Path)

This is the shortest route from raw sequences to results and requires no training data at all. Give `predict.py` a checkpoint, a FASTA file, and an output path; the script automatically detects whether CUDA is available and falls back to CPU otherwise. It embeds your sequences with ProtT5 in half precision on GPU, runs the model in batches of 8 (configurable via `--batch_size`), and writes one line per residue.
Sources: [README.md](README.md#L138-L143), [predict.py](scripts/predict.py#L24-L44)

```bash
python scripts/predict.py --checkpoint weights/flexbind_best.pt \
    --fasta my_proteins.fasta --out predictions.tsv
```

Two input formats are accepted through a mutually exclusive argument group: `--fasta` for raw sequences (embeddings are computed on the fly) or `--npz` for precomputed ProtT5 embeddings in the repository's `.npz` format. An optional `--prott5_state_dict` lets you point at the locally downloaded `prott5_weights.bin` instead of re-downloading from the Hub.
Sources: [predict.py](scripts/predict.py#L26-L33), [extract_embeddings.py](scripts/extract_embeddings.py#L1-L9)

The output TSV contains exactly 11 columns: the protein ID, the 1-based residue position, the amino acid, four probabilities, and four binary predictions. If a sequence record is missing from the FASTA (e.g., when reading from an `.npz` without stored sequences), the residue column is filled with `X`.
Sources: [predict.py](scripts/predict.py#L8-L9), [predict.py](scripts/predict.py#L55-L74)

| Column group | Columns | Meaning |
|---|---|---|
| Identification | `id`, `position`, `residue` | Protein ID, 1-based residue index, amino acid letter |
| Probabilities | `p_disorder`, `p_protein`, `p_rna`, `p_dna` | Sigmoid probability for each of the four tasks |
| Binary calls | `pred_disorder`, `pred_protein`, `pred_rna`, `pred_dna` | 0/1 label per task |

> [!TIP]
> The binary predictions are **not** a naive `probability > 0.5` rule. Each checkpoint stores the per-task decision thresholds that maximized F1 on the validation set during training, and `predict.py` reuses them unchanged; 0.5 is only a fallback if no thresholds are found. This is why you should always use the released checkpoint as-is rather than rebuilding the model by hand. Sources: [predict.py](scripts/predict.py#L52-L53), [evaluate.py](scripts/evaluate.py#L190-L200)

## Step 4 — Train Your Own Model

Training requires your sequences to be converted into the repository's two-file format first. **Embeddings** live in one `.npz` archive with an `ids` key and a `per_residue` object array of `(L, 1024)` ProtT5 vectors per protein; **labels** are one TSV per task where each line is `<id>\t<0/1 string of length L>`. Sequences are always used at full length — no truncation or chunking — and mini-batches are dynamically padded with the padded positions masked in the loss and attention.
Sources: [README.md](README.md#L80-L88), [dataset.py](scripts/dataset.py#L1-L8)

Produce the embedding file from any FASTA with the extraction script; it embeds full-length sequences, replaces non-standard residues (U/Z/O/B) with `X`, sorts by length for efficient batching, and freezes the encoder so no gradients flow into ProtT5.
Sources: [extract_embeddings.py](scripts/extract_embeddings.py#L54-L77), [extract_embeddings.py](scripts/extract_embeddings.py#L37-L51)

```bash
python scripts/extract_embeddings.py --fasta my_proteins.fasta \
    --out data/processed/my_set.npz \
    --state_dict weights/prott5_weights.bin
```

Then launch training with the default configuration. The command below follows the README's example: you supply one training `.npz` plus four train label files and the same set for the test split. Validation data is optional — if `--val_npz_path` and the four `--val_*_txt` files are omitted, a fixed random 10% split of the training `.npz` (deterministic, `split_seed=42`) is used instead, identical across all model seeds.
Sources: [README.md](README.md#L90-L109), [train.py](scripts/train.py#L219-L228)

```bash
python scripts/train.py --config configs/default_config.yaml --name MyRun \
    --npz_path data/processed/my_set/train_val.npz \
    --disorder_txt data/processed/my_set/train_disorder.txt \
    --protein_txt  data/processed/my_set/train_protein.txt \
    --rna_txt      data/processed/my_set/train_rna.txt \
    --dna_txt      data/processed/my_set/train_dna.txt \
    --test_npz_path data/processed/my_set/test.npz \
    --test_disorder_txt data/processed/my_set/test_disorder.txt \
    --test_protein_txt  data/processed/my_set/test_protein.txt \
    --test_rna_txt      data/processed/my_set/test_rna.txt \
    --test_dna_txt      data/processed/my_set/test_dna.txt \
    --seeds 42
```

The defaults you inherit from the config file are sensible for a first experiment — note especially that **all 10 configured seeds run by default**, which is why the example passes `--seeds 42` for a quick single-run test. Every setting below can be overridden on the command line (`--lr`, `--weight_decay`, `--batch_size`, `--max_epochs`, `--patience`, `--seeds`).
Sources: [configs/default_config.yaml](configs/default_config.yaml#L1-L32), [train.py](scripts/train.py#L192-L204)

| Setting | Default value | Meaning |
|---|---|---|
| `random_seeds` | [42, 1234, 2023, …] (10 seeds) | Independent training repetitions → mean ± SD |
| `val_ratio` / `split_seed` | 0.1 / 42 | Random validation split when no explicit val set is given |
| optimizer | AdamW, lr 1e-4, wd 0.01 | Uncertainty weights excluded from weight decay |
| `batch_size` | 32 | Dynamic padding to longest sequence in batch |
| early stopping | patience 10 on val mean AUPR | Checkpoint selection averaged over the four tasks |
| thresholds | F1-maximizing, from validation | Stored in `best.pt`, applied unchanged at test time |

Each seed writes into its own directory, and after all seeds finish a `summary.json` with mean ± SD test metrics appears at the run root — this is the artifact you compare across experiments.
Sources: [train.py](scripts/train.py#L239-L240), [README.md](README.md#L114-L116)

| Output file | Contents |
|---|---|
| `checkpoints/<name>/seed<k>/best.pt` | Best model state + model config + calibrated thresholds |
| `checkpoints/<name>/seed<k>/results.json` | Test metrics for that seed |
| `checkpoints/<name>/seed<k>/test_predictions.pkl` | Per-protein probabilities/labels for significance tests |
| `checkpoints/<name>/summary.json` | Mean ± SD test metrics over all seeds |

## Step 5 — Evaluate a Checkpoint on a New Test Set

To score a trained checkpoint on any labeled dataset (the README demonstrates DP94 with the DP93 model), use `evaluate.py` — the same command pattern as training, minus optimization. It reports six micro-averaged metrics: AUPR, F1max, AUROC, Precision, Recall, and MCC, with residues pooled over all test proteins.
Sources: [README.md](README.md#L118-L127), [evaluate.py](scripts/evaluate.py#L1-L12), [evaluate.py](scripts/evaluate.py#L31-L32)

```bash
python scripts/evaluate.py --checkpoint checkpoints/MyRun/seed42/best.pt \
    --npz_path data/processed/my_set/test.npz \
    --disorder_txt ... --protein_txt ... --rna_txt ... --dna_txt ... \
    --out_dir results/my_set_seed42
```

When you later need to prove that FlexBind beats another method (not just that it scores well), the repository includes a protein-level paired bootstrap test that resamples proteins with replacement and marks p < 0.05 differences. That workflow is documented on its own page and is out of scope here.
Sources: [README.md](README.md#L129-L136)

One caveat for benchmark reproduction: `data/preprocess.sh` automates downloading the raw benchmark FASTAs from Google Drive and clustering them with psi-cd-hit (30% identity for DP81, 25% for DP93), but it hard-requires `gdown`, `psi-cd-hit.pl`, `blastp`, and `makeblastdb` in your PATH, and its final train/val/test split-generation step is still commented out. Use it as reference material rather than expecting a one-shot benchmark setup.
Sources: [data/preprocess.sh](data/preprocess.sh#L12-L19), [data/preprocess.sh](data/preprocess.sh#L57-L64)

## Troubleshooting

These are the failure modes a beginner is most likely to hit, with the verified fix for each: Sources: [README.md](README.md#L59-L78), [predict.py](scripts/predict.py#L52-L53), [weights/README.md](weights/README.md#L8-L15)

| Symptom | Cause | Fix |
|---|---|---|
| `predict.py` cannot find the checkpoint | FlexBind `.pt` files not downloaded | Run the `gdown` Google Drive step from `weights/README.md` |
| First epoch is slow / low GPU utilization | `mamba-ssm` not installed | `pip install mamba-ssm`; results are identical without it (pure-PyTorch fallback) |
| Everything runs on CPU | No CUDA-visible GPU | Check `nvidia-smi` and the cu124 PyTorch install; code auto-falls back to CPU |
| ProtT5 re-downloads from the Hub every run | Local weights not linked | Pass `--state_dict weights/prott5_weights.bin` (extraction) or `--prott5_state_dict` (prediction) |
| `preprocess.sh` exits with "tool not found" | Missing `psi-cd-hit.pl` / BLAST+ / `gdown` | Install CD-HIT (with BLAST+) and `pip install gdown`, then re-run |
| Binary predictions look "wrong" vs. probabilities | Expecting a 0.5 cutoff | Checkpoints carry validation-calibrated F1-max thresholds; they are applied automatically |

## Where to Go Next

Having completed a first prediction or training run, the natural next pages deepen each stage you just touched. For a deeper understanding of what the model does to your sequences, continue to [Architecture Overview](5-architecture-overview); to go beyond the defaults you just used, see [Configuration Reference](7-configuration-reference).
Sources: [README.md](README.md#L36-L46)

If you plan to train on custom data, the practical next stops are [Data Format & Preparation](3-data-format-and-preparation) for the `.npz`/TSV conventions and split strategies, and [Inference from FASTA](4-inference-from-fasta) for end-to-end details of the `predict.py` workflow you just ran.
Sources: [dataset.py](scripts/dataset.py#L1-L8), [predict.py](scripts/predict.py#L1-L10)