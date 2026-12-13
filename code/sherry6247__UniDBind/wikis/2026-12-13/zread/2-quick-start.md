

This page takes you from a fresh clone of the **UniDBind** repository to a trained model checkpoint and a finished test-set evaluation report in five verifiable steps. UniDBind is a sequence-based method for the unified prediction of DNA-binding proteins across both structured proteins and intrinsically disordered proteins (IDPs), so the quick-start workflow combines environment setup, dataset preparation, multi-view feature precomputation, training, and evaluation — nothing deeper. All architectural internals, dataset semantics, and preprocessing mathematics are intentionally deferred to later catalog pages and linked at the end.

Sources: [README.md](README.md#L10-L16)

## What You Will Build: The Five-Step Pipeline

Before reading the diagram, two terms are worth pinning down: **ESM-2** is a pretrained protein language model (`facebook/esm2_t33_650M_UR50D`) that yields a 1280-dimensional vector per residue, and a **PSSM** is a position-specific scoring matrix capturing evolutionary conservation, one 20-value row per residue. UniDBind fuses five such per-residue feature views and outputs both a per-residue and a per-protein DNA-binding probability. The quick start therefore consists of building an environment, producing those feature files once, and then training and evaluating against them:

```mermaid
flowchart TD
    A["conda env create -f environment.yml<br/>(env name: dbrpred)"] --> B["Convert RTF splits to plain text<br/>and lay out data_root"]
    B --> C["Precompute ESM-2 embeddings<br/>(L, 1280 .npy per protein)"]
    B --> D["Precompute PSSM / BLOSUM62<br/>(L, 20 matrix per protein)"]
    B --> E["Precompute SS + SASA from PDB<br/>(mkdssp, optional)"]
    C --> F["bash scripts/run_train.sh"]
    D --> F
    E --> F
    F --> G["out_dir/<br/>best.pt · last.pt · train_summary.json"]
    G --> H["bash scripts/run_evalute_hybrid.sh"]
    H --> I["metrics_test.json<br/>+ per-protein predictions/"]
```

Every arrow above maps to exactly one documented entry point in the repository: one Conda lockfile, two preprocessing scripts (plus an optional third), and two shell scripts under `scripts/`. The repository itself is small and flat — datasets, preprocessing, the model package (`mv_dbrpred/`), and the runner scripts:

```text
UniDBind/
├── README.md                  # project overview
├── environment.yml            # conda lockfile (env: dbrpred)
├── datasets/                  # RTF splits for two annotation tracks
├── preprocess_folder/         # ESM-2 / PSSM / SS-SASA precomputation
├── mv_dbrpred/                # data, model, train, evaluate, metrics
└── scripts/                   # run_train.sh, run_evalute_hybrid.sh
```

Sources: [README.md](README.md#L12-L16), [preprocess_folder/readme.md](preprocess_folder/readme.md#L13-L21), [environment.yml](environment.yml#L1-L2)

## Prerequisites

The environment is fully pinned by a lockfile, so a Conda installation is the only hard requirement; a CUDA GPU is strongly recommended but the code degrades gracefully to CPU:

| Requirement | Detail |
| --- | --- |
| Conda (Anaconda/Miniconda) | Used to build the pinned `dbrpred` environment from `environment.yml` |
| Python 3.12 + PyTorch 2.6.0 (cu124) | Locked in the YAML, including the full NVIDIA CUDA 12.4 pip stack |
| NVIDIA GPU (recommended) | Training and evaluation auto-select `cuda` when available, `cpu` otherwise |
| `mkdssp` (optional) | Only needed if you precompute secondary-structure/SASA features from PDB files |
| Disk space for features | One `(L, 1280)` float32 `.npy` per protein for ESM-2 dominates the footprint |

Sources: [environment.yml](environment.yml#L1-L132), [mv_dbrpred/train.py](mv_dbrpred/train.py#L109-L111), [preprocess_folder/readme.md](preprocess_folder/readme.md#L63-L64)

## Step 1 — Build the Conda Environment

The full dependency stack — Python 3.12.13, PyTorch `2.6.0+cu124`, scikit-learn, NumPy 1.26.4, and the NVIDIA CUDA libraries — is listed in the YAML configuration file and created in a single command. The environment is named `dbrpred`, so activate it by that name:

```bash
conda env create -f environment.yml
conda activate dbrpred
```

There is nothing else to install at this stage: every script in the repository assumes it runs inside this environment. Note that if no CUDA device is present, both `train.py` and `evaluate_hybrid.py` automatically fall back to `torch.device("cpu")`, so a GPU-less smoke test is possible albeit slow.

Sources: [README.md](README.md#L18-L24), [environment.yml](environment.yml#L1-L132), [mv_dbrpred/train.py](mv_dbrpred/train.py#L109-L111)

## Step 2 — Convert and Lay Out the Datasets

The bundled splits under `datasets/` are **RTF documents, not plain text** — this is the first trap for beginners. Export each split as plain text, preserving the three-line records (a `>` header with the protein ID, the amino acid sequence, and a label string with one digit per residue) and keeping each sequence and label string on a single line. The label convention is identical in spirit across the two annotation tracks: label `1` is the positive DNA-binding class in both, `0` and `2+` are negatives; full semantics belong to [Dataset Format And Annotation Tracks](4-dataset-format-and-annotation-tracks).

Sources: [README.md](README.md#L37-L40), [README.md](README.md#L26-L35), [datasets/readme.txt](datasets/readme.txt#L1-L12)

Arrange the converted files in the exact directory layout below, because the training and evaluation code locates the splits by these literal paths:

```text
<data_root>/
├── Structure_annotated proteins/
│   └── sturcture_annotated_{train,validation,test}.txt
└── Disorder_annotatred proteins/
    └── disorder_annotated_{train,validation,test}.txt
```

> [!TIP]
> Reproduce the spellings **exactly as printed** — including the uppercase folder names, the spaces, and the typos `sturcture_annotated_...` and `Disorder_annotatred proteins/`. The loader resolves these paths literally, so "correcting" the spelling silently breaks file discovery.

This `<data_root>` path is the single value you will pass as `--data_root` to every downstream command.

Sources: [README.md](README.md#L37-L56), [datasets/readme.txt](datasets/readme.txt#L1-L12)

## Step 3 — Precompute the Multi-View Features

UniDBind consumes five per-residue views. Two of them are computed **on the fly** at load time (physicochemical descriptors and, when files are absent, fallback encodings), while three benefit from one-time precomputation into cache directories:

| Feature | Preparation | Consumed by flag | Output |
| --- | --- | --- | --- |
| ESM-2 embeddings | `precompute_esm2_embeddings.py` (650M model, layer 33) | `--esm2_root` | `esm2_cache/{structure,disorder}/{split}/<ID>.npy`, shape `(L, 1280)` |
| Evolutionary scores (PSSM/BLOSUM62) | `gen_pssm.py` (`--mode blosum` fallback or `--mode psiblast`) | `--pssm_root` | Per-protein `.pssm` files, read as `(L, 20)` |
| Secondary structure + SASA | `precompute_ss_sasa_from_pdb.py` with `mkdssp` (optional) | `--ss_root`, `--sasa_root` | Per-residue annotation files |
| Physicochemical descriptors | Computed automatically at load time — no command needed | — | `(L, 7)` array per residue |

The three concrete commands, using environment variables for your own paths:

```bash
# 1) ESM-2 residue embeddings (GPU recommended; --skip_existing resumes)
python preprocess_folder/precompute_esm2_embeddings.py \
  --backend transformers --hf_model "$HF_ESM2_MODEL" \
  --data_root "$DATA_ROOT" --out_dir preprocess_folder/esm2_cache \
  --device cuda --skip_existing

# 2) PSSM / BLOSUM62 evolutionary features
python preprocess_folder/gen_pssm.py \
  --dataset_root "$DATA_ROOT" --out_root preprocess_folder/Evo_features \
  --mode blosum

# 3) (Optional) SS + SASA from PDB structures
python preprocess_folder/precompute_ss_sasa_from_pdb.py  # requires mkdssp
```

One behavior worth knowing before you run step 1: the reference ESM-2 script passes **entire sequences** through the model in one forward pass with no chunking or sliding-window logic, and the loader later aligns cached arrays back to the original sequence length by trimming or zero-padding rows — so very long proteins are supported but memory-hungry. Full extraction mechanics are covered in [ESM-2 Embedding Extraction](6-esm-2-embedding-extraction) and [PSSM And Evolutionary Features](7-pssm-and-evolutionary-features).

Sources: [README.md](README.md#L49-L54), [preprocess_folder/readme.md](preprocess_folder/readme.md#L10-L30), [preprocess_folder/readme.md](preprocess_folder/readme.md#L38-L53), [preprocess_folder/readme.md](preprocess_folder/readme.md#L55-L61)

## Step 4 — Train the Model

Training is wrapped in a single script that calls `python -m mv_dbrpred.train`. Open `scripts/run_train.sh` and replace every `/YOUR_PATH/` placeholder — there is one each for the repo root, `--data_root`, `--esm2_root`, `--pssm_root`, `--ss_root`, `--sasa_root`, and `--out_dir` — then run:

```bash
bash scripts/run_train.sh
```

The script ships with the reference configuration. Internally, every flag maps to a standard `argparse` option in `train.py`, so you can also call the module directly with custom values:

| Flag | Script value | Meaning |
| --- | --- | --- |
| `--data_root` | your path | Root of the plain-text dataset laid out in Step 2 |
| `--esm2_root` / `--pssm_root` / `--ss_root` / `--sasa_root` | your paths | Feature caches from Step 3 (missing ones fall back to `data_root`) |
| `--out_dir` | your path | Where checkpoints and the summary are written |
| `--epochs` | 50 | Maximum epochs (code default is 100) |
| `--batch_size` | 4 | Proteins per batch |
| `--lr` | 2e-4 | AdamW learning rate with cosine annealing schedule |
| `--hidden_dim` | 256 | Hidden width of the multi-view MoE model |
| `--topk` | 0 | Experts used per token in MoE routing (0 = all) |
| `--patience` | 15 | Early-stopping patience in epochs |
| `--seed` | 42 | Reproducibility seed |

During training, each epoch ends with a validation pass, and the **model-selection score is the average of protein-level AUROC and residue-level AUROC** on the validation split. Whenever that score improves, a checkpoint is saved; training stops early after `patience` non-improving epochs. The optimizer uses AdamW, a `CosineAnnealingLR` schedule, and mixed-precision (`GradScaler`) on CUDA.

Sources: [README.md](README.md#L58-L68), [scripts/run_train.sh](scripts/run_train.sh#L1-L18), [mv_dbrpred/train.py](mv_dbrpred/train.py#L59-L104), [mv_dbrpred/train.py](mv_dbrpred/train.py#L164-L171), [mv_dbrpred/train.py](mv_dbrpred/train.py#L207-L215), [mv_dbrpred/train.py](mv_dbrpred/train.py#L224-L248)

At the end of the run, `--out_dir` contains three artifacts you will use next:

| Artifact | Content |
| --- | --- |
| `best.pt` | Best-validation checkpoint: model + optimizer state, `val_score`, full validation result, and **all training args** |
| `last.pt` | Checkpoint from the final completed epoch |
| `train_summary.json` | Best validation score plus the full argument dictionary — your record of how the model was trained |

Sources: [mv_dbrpred/train.py](mv_dbrpred/train.py#L224-L248), [mv_dbrpred/train.py](mv_dbrpred/train.py#L250-L257)

## Step 5 — Evaluate on the Test Split

Evaluation runs the trained checkpoint over the test split and prints a metrics table stratified by annotation track. One detail before you type anything: the README shows `bash scripts/run_evaluate_hybrid.sh`, but the file actually shipped in the repository is spelled `run_evalute_hybrid.sh` (missing an "a"), so use the command below exactly:

```bash
bash scripts/run_evalute_hybrid.sh
```

The script invokes `python -m mv_dbrpred.evaluate_hybrid --checkpoint <best.pt> --data_root ... --pssm_root ... --split test --out_dir ... --num_experts 14 --batch_size 4`. Keep two consistency rules in mind when editing the placeholders. First, the model is rebuilt from the CLI `--num_experts` and related dimension flags, and the checkpoint weights are then loaded with `strict=False` — so these values must match the training run recorded in `train_summary.json`/checkpoint args, or weights will load incomparably. Second, the loader restores `hidden_dim` from the checkpoint args automatically, which is why it is not passed here.

> [!TIP]
> **The PSSM path must match training exactly.** The evaluation script's own header warns: if `--pssm_root` differs from the training location, PSSM files are not found, features silently become zeros, and you get confidently wrong metrics. Cross-check `train_summary.json → args.pssm_root` before evaluating.

Optionally add `--auto_thr_on_val` to tune the protein and residue decision thresholds on the validation split by maximizing MCC before scoring the test split; without it, both thresholds default to 0.5. The console output is a table with columns **AUROC, AUPRC, BACC, MCC, ACC, Precision, F1, Sn, Sp** for Overall (protein and residue levels) plus per-track stratified rows. All numbers are persisted alongside per-protein predictions:

| Output | Content |
| --- | --- |
| `metrics_test.json` | Full metric dictionary incl. thresholds, overall, and stratified results |
| `predictions/{structure,disorder}/test/<pid>_residue_prob.npy` | Per-residue probability arrays |
| `predictions/{structure,disorder}/test/<pid>_residue_true.npy` | Per-residue ground-truth labels |
| `predictions/.../protein_probs.csv`, `residue_probs.csv` | Flat CSV exports keyed by protein ID |
| `predictions_test_export.json` | Manifest of what was exported |

Sources: [README.md](README.md#L70-L76), [scripts/run_evalute_hybrid.sh](scripts/run_evalute_hybrid.sh#L1-L20), [mv_dbrpred/evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L212-L233), [mv_dbrpred/evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L237-L276), [mv_dbrpred/evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L278-L311), [mv_dbrpred/evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L313-L327)

## Troubleshooting

The five-step pipeline has a small number of failure modes, nearly all of them path- or naming-related. Diagnose from this table before changing any code:

| Symptom | Likely cause | Fix |
| --- | --- | --- |
| `No such file or directory: scripts/run_evaluate_hybrid.sh` | README filename vs. actual file mismatch | Use `scripts/run_evalute_hybrid.sh` (actual spelling) |
| Evaluation metrics look plausible but are wrong / zeroed | `--pssm_root` differs from the training PSSM location | Match `train_summary.json → args.pssm_root` |
| Dataset files not found during training | Folder/file spelling "corrected" (e.g., `structure_annotated proteins/`) | Restore the exact literal spellings, typos included |
| Labels look garbled or misaligned | Splits still in RTF format or records wrapped across lines | Re-export as plain text; one header, one sequence, one label line each |
| Checkpoint loads "successfully" but results are off | `--num_experts` or feature dims differ from training | Copy values from checkpoint args; loading is `strict=False` |
| Training runs on CPU unexpectedly | No CUDA device visible | Set `export CUDA_VISIBLE_DEVICES=<id>` before launching (the script's first line as written is an unexported local variable) |
| Crash or OOM on very long proteins | ESM-2 forward pass runs full sequences without chunking | Reduce `--batch_size`; see long-sequence notes on the ESM-2 page |

Sources: [scripts/run_evalute_hybrid.sh](scripts/run_evalute_hybrid.sh#L8-L10), [mv_dbrpred/evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L237-L275), [README.md](README.md#L37-L40), [preprocess_folder/readme.md](preprocess_folder/readme.md#L10-L30), [scripts/run_train.sh](scripts/run_train.sh#L1-L2)

## Suggested Reading Path

You have now completed the full loop. The natural next steps, in dependency order:

1. **[Environment Setup With Conda](3-environment-setup-with-conda)** — deeper control over the `dbrpred` environment, GPU drivers, and mirror channels.
2. **[Dataset Format And Annotation Tracks](4-dataset-format-and-annotation-tracks)** — full label semantics, DisProt/BioLiP provenance, and why label `1` alone defines the positive class.
3. **[Architecture Overview](5-architecture-overview)** — how the five feature views you precomputed flow into the gated fusion and MoE model you just trained.
4. **[ESM-2 Embedding Extraction](6-esm-2-embedding-extraction)** and **[PSSM And Evolutionary Features](7-pssm-and-evolutionary-features)** — internals of the two preprocessing commands from Step 3.
5. **[Training Loop And Optimization](17-training-loop-and-optimization)** and **[Residue And Protein Metrics](18-residue-and-protein-metrics)** — what the epoch logs and the evaluation table actually compute.
6. **[Configuration And Scripts Reference](21-configuration-and-scripts-reference)** — a complete flag-by-flag reference beyond the quick-start subset above.
