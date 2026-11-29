

This guide walks you through acquiring every runtime asset LLPS_Predict needs: the four project-trained model checkpoints, the large foundation model weights that power sequence and structure embeddings, and the processed datasets used for training, testing, and applied analyses. By the end of this page you will know exactly which files land where on disk, which downloads are automatic versus manual, and how to verify your setup is complete before running your first prediction.

Sources: [README.md](/README.md#L19-L32), [download_ckpts.sh](/checkpoints/download_ckpts.sh#L1-L51)

## The Asset Acquisition Model at a Glance

LLPS_Predict splits its required assets into **three tiers with different acquisition strategies**. Understanding this split is the key mental model for the whole page: only one tier requires you to run a download command yourself. The other two are either already inside the repository or fetched lazily the first time you run a script.

```mermaid
flowchart TB
    subgraph Tier1["Tier 1 - Trained checkpoints (manual, one command)"]
        A1["checkpoints/download_ckpts.sh"] -->|"wget / curl"| A2["HuggingFace: mingjiezhao0508/LLPS_Predict"]
        A2 --> A3["checkpoints/trained_models/*.pth<br/>4 project checkpoints"]
    end
    subgraph Tier2["Tier 2 - Foundation models (lazy auto-cache)"]
        B1["First online model run"] --> B2["ESMC / ESM3 saved as .pth<br/>in checkpoints/foundation_models/"]
        B1 --> B3["ESM2 / SaProt cached in<br/>HuggingFace local cache"]
    end
    subgraph Tier3["Tier 3 - Datasets (bundled + optional full download)"]
        C1["data/ CSVs shipped in repo"]
        C2["Full dataset via Google Drive"]
    end
    A3 --> D["Ready to run predictions"]
    B2 --> D
    B3 --> D
    C1 --> D
```

The design intent is to keep the repository clone lightweight while making offline reuse possible: the `checkpoints/` directory starts as a single shell script, and it becomes your local model warehouse after setup.

Sources: [README.md](/README.md#L41-L55), [embed_seq.py](/src/models/embed_seq.py#L14-L16)

## Step 1: Download the Four Trained Model Checkpoints

After cloning the repository and installing dependencies, run the download script from anywhere — it resolves its own location:

```bash
./checkpoints/download_ckpts.sh
```

The script is deliberately **path-independent**: it computes its absolute path via `realpath`, changes into its own directory, and creates the two target folders `foundation_models` and `trained_models` if they do not already exist. It then detects whether `wget` or `curl` is available (preferring `wget`, falling back to `curl -L -O`) and aborts with a clear message if neither is installed.

Sources: [download_ckpts.sh](/checkpoints/download_ckpts.sh#L3-L33)

The script downloads **exactly four checkpoints** from the HuggingFace repository `mingjiezhao0508/LLPS_Predict`, corresponding to the two-step ensemble design of LLPS_Predict — first separating LLPS from non-LLPS proteins, then classifying drivers and partners:

| Checkpoint file | Role | Pipeline step |
|---|---|---|
| `ensemble_baseline_h4_l1.pth` | Predicts protein-level LLPS propensity (LLPS vs non-LLPS) | Step 1 |
| `ensemble_driver_baseline_h4_l1.pth` | Predicts homotypic LLPS drivers | Step 2 |
| `ensemble_partner_baseline_h4_l1.pth` | Predicts LLPS partners | Step 2 |
| `ensemble_critical_region_h4_l1.pth` | Residue-level LLPS profiling / critical region identification | Residue analysis |

Sources: [download_ckpts.sh](/checkpoints/download_ckpts.sh#L35-L48), [README.md](/README.md#L26-L30)

A detail worth internalizing as a beginner: the filenames the script produces are **not arbitrary** — they are the exact values that experiment configuration files expect. For example, the ensemble test config sets `checkpoint_path: checkpoints/trained_models/ensemble_baseline_h4_l1.pth`. If you rename or relocate the downloaded files, every `train`/`test` script will fail to find its weights, so keep the directory structure exactly as the script creates it.

> [!TIP]
> The script creates **both** `foundation_models` and `trained_models`, but only fills `trained_models`. An empty `foundation_models/` folder after running the script is normal — it gets populated automatically later (see next section).

Sources: [test_config.yml](/src/experiments/ensemble/test_config.yml#L47-L50), [download_ckpts.sh](/checkpoints/download_ckpts.sh#L10-L23)

## Step 2: Foundation Models — Automatic, Lazy Caching

You do **not** download foundation models (ESM2, SaProt, ESMC, ESM3) manually. The embedding wrapper module defines a module-level constant `CHECKPOINT_DIR = 'checkpoints/foundation_models/'` and implements a caching rule: when a model is loaded in online mode, it is also saved to that directory for future offline use.

Sources: [embed_seq.py](/src/models/embed_seq.py#L14-L16)

The caching mechanism differs by model family, and this is the most important nuance on this page. For **ESMC and ESM3**, the wrapper calls `from_pretrained` online and then explicitly `torch.save`s the full model into `checkpoints/foundation_models/<name>.pth`. For **ESM2 and SaProt**, the wrapper instead uses HuggingFace's `AutoTokenizer`/`AutoModel` with a `local_files_only` flag — so those models are cached in the standard HuggingFace cache rather than the project folder.

| Model family | Online load | Where it gets cached | Offline load (`local_files_only=True`) |
|---|---|---|---|
| `esmc_300m`, `esmc_600m`, `esm3_sm` | `ESMC/ESM3.from_pretrained` | `checkpoints/foundation_models/*.pth` | `torch.load` from the project folder |
| `esm2_8m` … `esm2_650m` | `AutoModel.from_pretrained` (facebook/* hub IDs) | HuggingFace cache | HF cache with `local_files_only=True` |
| `saprot_35m`, `saprot_650m` | `AutoModel.from_pretrained` (westlake-repl/* hub IDs) | HuggingFace cache | HF cache with `local_files_only=True` |

Sources: [embed_seq.py](/src/models/embed_seq.py#L31-L36), [embed_seq.py](/src/models/embed_seq.py#L209-L210), [embed_seq.py](/src/models/embed_seq.py#L286-L316)

This behavior is controlled by a single configuration flag you will see in every experiment config: `sqn_embed_load_local`. Set to `False` (or absent), scripts download from the hub and require internet; set to `True`, scripts load purely from local caches. The factory function `get_sqn_embed_model` translates your chosen model name (e.g., `esm2_650m`) into either the local `.pth` path or the online hub identifier.

> [!TIP]
> Recommended workflow: run your **first** experiment with `sqn_embed_load_local: False` while connected to the internet — this populates all caches automatically. Afterwards, flip the flag to `True` so subsequent runs work fully offline. Note that `esm2_650m` (2.5 GB-class) and `saprot_650m` are the default ensemble config choices, so budget several GB of disk and RAM for the caches.

Sources: [test_config.yml](/src/experiments/ensemble/test_config.yml#L15-L31), [embed_seq.py](/src/models/embed_seq.py#L272-L331)

## Step 3: Datasets — Bundled CSVs Plus the Full Google Drive Set

The repository ships a processed subset of datasets under `data/`, organized into eight subdirectories that mirror the paper's experiments:

| Directory | Contents |
|---|---|
| `training/`, `validation/`, `test/` | Train/val/test splits for the two classification tasks (`llps_vs_non_llps`, `driver_vs_partner`) |
| `llps_driving_region/` | Residue-level LLPS driving region data |
| `clinvar/` | ClinVar human variant mutations |
| `denovo_db/` | de novo mutations (SSC and non-SSC) |
| `human_proteome/` | Full human proteome for scanning |
| `cellular_localization/` | Cellular localization annotations |

Sources: [README.md](/README.md#L57-L69)

For the core tutorial workflow, the bundled CSVs are sufficient — for instance, the ensemble test config points directly at the bundled file `data/test/llps_vs_non_llps_test.csv`. If you want the **complete** datasets (full-size applied-analysis inputs), the README links to a Google Drive folder; simply download the contents and place them into the matching `data/` subdirectories.

Each CSV follows a consistent column schema that the dataset loaders read by column name:

| Column | Meaning | Used by |
|---|---|---|
| `Sequence` | Plain amino acid sequence | Sequence-only models (ESM2 family) |
| `SaProtSeq` | Sequence tokens intertwined with lowercase 3Di structure tokens | Structure-aware models (SaProt) |
| `Label` | Ground-truth classification target | All training/testing loops |

Sources: [test_config.yml](/src/experiments/ensemble/test_config.yml#L7-L10), [dataset.py](/src/loaders/dataset.py#L11-L35), [README.md](/README.md#L57-L58)

## Runtime Network Dependencies (No Download Required)

Two components touch the network at *runtime* rather than at setup time, and knowing about them prevents confusing hangs later. First, **SaProt 3Di sequences** are generated by calling the Foldseek web API (`https://3di.foldseek.com/predict/`); sequences longer than 1200 residues are automatically split into windows with a 0.5-second pause between requests. This means `get_saprotseq` needs internet access whenever structure tokens must be computed from a raw sequence.

Sources: [saprotseq.py](/src/utils/saprotseq.py#L10-L26)

Second, the **FINCHES force-field interaction maps** come from the `Mpipi_frontend` class, which is installed as a pip dependency (pinned to the idptools/finches GitHub repository in `requirements.txt`) — the force-field model ships with the package, so there is nothing extra to download, but the initial `pip install -r requirements.txt` must succeed for this path to work.

Sources: [force_field.py](/src/utils/force_field.py#L4-L20), [requirements.txt](/requirements.txt#L1-L11)

## Verification Checklist and Troubleshooting

Before running any script, confirm your setup against this checklist. Every item maps to a concrete file you can inspect on disk:

| Check | Expected state | If it fails |
|---|---|---|
| `checkpoints/trained_models/` | Contains 4 `.pth` files | Re-run `./checkpoints/download_ckpts.sh` |
| `wget` or `curl` installed | Script exits with a clear error if neither exists | Install one via your package manager |
| `checkpoints/foundation_models/` | Empty after script; fills after first online model run | Ensure first run uses `sqn_embed_load_local: False` |
| `data/test/llps_vs_non_llps_test.csv` | Present with `Sequence`, `SaProtSeq`, `Label` columns | Clone depth or Drive download incomplete |
| HuggingFace cache (for ESM2/SaProt) | Populated after first online run | Check disk space; clear stale cache |

Sources: [download_ckpts.sh](/checkpoints/download_ckpts.sh#L25-L33), [test_config.yml](/src/experiments/ensemble/test_config.yml#L7-L10)

The most common beginner failure mode is a **path mismatch**: scripts resolve `checkpoint_path` and `data_path` relative to the project root (the experiment shell scripts handle this by walking up four directory levels to find the repo root before invoking `python -m src.scripts...`). Always execute pipeline scripts from within the repository, and never rename checkpoint files.

Sources: [test.sh](/src/experiments/ensemble/test.sh#L10-L17), [test.sh](/src/experiments/ensemble/test.sh#L32-L36)

## Where to Go Next

With checkpoints downloaded, caches understood, and datasets in place, you are ready to run real predictions. The natural next steps follow the catalog progression:

- [Tutorial Notebook Use Cases](4-tutorial-notebook-use-cases) — apply the downloaded checkpoints end-to-end: protein-level scores, residue-level critical regions, and mutagenesis analysis.
- [Architecture Overview](5-architecture-overview) — understand how the four checkpoints you downloaded map onto the two-step ensemble design.
- [Protein Language Model Embedding Wrappers](6-protein-language-model-embedding-wrappers) — a deep dive into the `embed_seq.py` caching mechanism summarized in Step 2.
- [Dataset Loaders and Pair Inputs](15-dataset-loaders-and-pair-inputs) — how the CSV schema from Step 3 becomes PyTorch tensors.
