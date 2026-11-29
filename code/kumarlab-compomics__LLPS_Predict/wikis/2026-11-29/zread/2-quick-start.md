

This page gets you from a clean machine to your first LLPS (liquid–liquid phase separation) propensity prediction in three steps: installing the environment, downloading pretrained checkpoints, and running inference through the high-level library in `src/lib`. LLPS_Predict uses a two-step cascade — the first model distinguishes LLPS proteins from non-LLPS proteins, and second-step models classify predicted LLPS proteins as homotypic **drivers** or **partners**. Everything on this page is verified against the repository's README and the official tutorial notebook; no prior knowledge of the codebase is assumed.

## Prerequisites

Before starting, confirm your environment meets three requirements. First, a **GPU machine** is recommended for inference, since every model loads a frozen 650M-parameter protein language model backbone as its encoder. Second, **Python 3** with `pip` must be available. Third, an **active Internet connection** is required at runtime — the input preparation step queries the Foldseek 3Di prediction API to convert your amino acid sequence into a structure-aware sequence, and the first model load downloads SaProt backbone weights from Hugging Face. If you only intend to browse the shipped datasets and notebook without running models, connectivity can be deferred, but all three analysis types described below require it.

Sources: [README.md](README.md#L6-L8), [src/utils/saprotseq.py](src/utils/saprotseq.py#L12-L27), [src/notebooks/tutorial.ipynb](src/notebooks/tutorial.ipynb#L2-L15)

## Step 1: Install the Environment

Create an isolated virtual environment, clone the repository, and install the pinned dependencies. The README recommends a standard `venv` workflow followed by a single `pip install` from `requirements.txt`:

```bash
python -m venv llpslib
source llpslib/bin/activate

git clone https://github.com/mingjie0508/LLPS_Predict.git
cd LLPS_Predict
pip install -r requirements.txt
```

The dependency file is small but carries two entries worth understanding at a beginner level. The `torch` and `torchvision` lines are pinned to the CUDA 12.6 wheel index, so the install pulls GPU-enabled builds automatically. The `finches` line installs directly from the IDPtools GitHub repository rather than PyPI, which is why the first install can take noticeably longer than a typical requirements file.

| Package | Role in this project |
|---|---|
| `torch`, `torchvision` (cu126 index) | Core deep-learning runtime, GPU builds |
| `transformers` | Loads the SaProt (ESM-based) backbone used by every ensemble model |
| `esm` | Protein language model utilities for the ESM-2 branch |
| `finches` (GitHub) | Force-field interaction maps used by the structure branch |
| `httpx`, `requests` (transitive) | Calls to the Foldseek 3Di API during input preparation |
| `pandas`, `numpy`, `scikit-learn`, `PyYAML`, `tqdm` | Data handling, metrics, config parsing, progress bars |

Sources: [README.md](README.md#L9-L20), [requirements.txt](requirements.txt#L1-L11)

## Step 2: Download Model Checkpoints

Run the bundled download script from the repository root. It is idempotent — it creates the target folders if missing — and it downloads the four ensemble checkpoints (~159 MB each) from the project's Hugging Face repository into `checkpoints/trained_models/`:

```bash
./checkpoints/download_ckpts.sh
```

The script also creates a sibling `checkpoints/foundation_models/` directory. You do not populate this manually; it is where the shared SaProt backbone weights get cached the first time you instantiate a model (see the `local_files_only` flag in Step 3). Each checkpoint corresponds to one stage of the two-step prediction cascade plus one residue-level profiling model:

| Checkpoint file | `get_llps_model` name | What it predicts |
|---|---|---|
| `ensemble_baseline_h4_l1.pth` | `ensemble` | Protein-level LLPS propensity (first step) |
| `ensemble_driver_baseline_h4_l1.pth` | `ensemble_driver` | Homotypic LLPS driver propensity (second step) |
| `ensemble_partner_baseline_h4_l1.pth` | `ensemble_partner` | LLPS partner propensity (second step) |
| `ensemble_critical_region_h4_l1.pth` | `ensemble_critical_region` | Per-residue LLPS profile for critical-region identification |

The full datasets (training, validation, and the applied-analysis corpora) are **not** included in this script; they are distributed separately and are only needed for retraining or evaluation, not for inference. That material is covered in [Checkpoints and Dataset Download Guide](3-checkpoints-and-dataset-download-guide).

Sources: [README.md](README.md#L22-L36), [checkpoints/download_ckpts.sh](checkpoints/download_ckpts.sh#L1-L51)

## Step 3: Your First LLPS Prediction

The quickest path to a score is six lines of Python, executed from the repository root (so that `src` is importable). This mirrors the first analysis section of the official tutorial notebook exactly:

```python
import torch
from src.lib.llps_model import get_llps_model   # model factory
from src.lib.llps_score import get_llps_score   # scoring function
from src.utils.saprotseq import get_saprotseq   # input preparation

device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

sequence = 'GFNQTQSSAPWMGPNYGVQPPQGQNGSMLPNQPSGYRVAG'          # your protein
saprotseq = get_saprotseq(sequence)                            # requires Internet

model = get_llps_model('ensemble', local_files_only=False)
model = model.to(device)

score = get_llps_score(model, sequence, saprotseq)
print("Predicted LLPS propensity:", score)   # -> 0.9342 for this sequence
```

Three behaviors here matter for first-time users. The `local_files_only=False` flag on the **first** run lets the factory fetch and cache the `westlake-repl/SaProt_650M_AF2` backbone into `checkpoints/foundation_models/`; on every subsequent run you can flip it to `True` to work fully offline (except for `get_saprotseq`, which always needs the network). The factory returns the model already in `eval()` mode with the task checkpoint applied, so no manual `model.eval()` call is needed. And `get_llps_score` handles the singleton-vs-batch plumbing internally — you pass raw Python strings, and it returns a plain `float` in [0, 1] after a sigmoid.

> [!TIP]
> Expect a warning like *"Some weights of EsmModel were not initialized from the model checkpoint at westlake-repl/SaProt_650M_AF2 … You should probably TRAIN this model"* on every model load. This is **benign**: the SaProt backbone's contact head and position embeddings are intentionally unused, and the task checkpoint is applied afterward with `strict=False`. Do not try to "fix" this warning.

To complete the two-step cascade, load the second-step models the same way and score the same inputs — the tutorial shows the example protein scoring **0.9342** (LLPS-positive), then **0.5024** as a driver and **0.4499** as a partner:

```python
model_driver  = get_llps_model('ensemble_driver',  local_files_only=False)
model_partner = get_llps_model('ensemble_partner', local_files_only=False)

score_driver  = get_llps_score(model_driver,  sequence, saprotseq)
score_partner = get_llps_score(model_partner, sequence, saprotseq)
```

Sources: [src/notebooks/tutorial.ipynb](src/notebooks/tutorial.ipynb#L370-L418), [src/notebooks/tutorial.ipynb](src/notebooks/tutorial.ipynb#L428-L568), [src/lib/llps_model.py](src/lib/llps_model.py#L99-L106), [src/lib/llps_score.py](src/lib/llps_score.py#L7-L17)

## The Two-Part Input: Sequence and SaProt Sequence

Every user-facing function takes **two string arguments**, and understanding why is the single most important conceptual step for a new user. The first argument is the ordinary amino acid sequence. The second is its SaProt counterpart: a structure-aware sequence in which each residue is encoded as an amino-acid letter paired with a lowercase **3Di** structural-state letter (for example, `MEDEMPKTLY…` becomes `MdEpDpEpMqPfKqTk…`). The pairing is produced by calling the Foldseek 3Di prediction API through `get_saprotseq`.

Two runtime details follow from this design. Long sequences are handled transparently — inputs longer than 1200 residues are split into 1000-residue windows, predicted separately, and re-stitched, with a 0.5-second pause between API calls to respect the service. And because each call is a live HTTP request, batch analyses on many proteins benefit from caching the returned `saprotseq` strings rather than recomputing them. The structure-aware encoder itself is documented in [SaProt Structure-Aware 3Di Sequences](7-saprot-structure-aware-3di-sequences); for Quick Start purposes, treat `get_saprotseq(sequence)` as a required preprocessing call.

```python
sequence  = 'MEDEMPKTLYVGNLSRDVTEALILQLFSQIGPCKNCKMIMDTAGN…'
saprotseq = 'MdEpDpEpMqPfKqTkLkYkVkGfNqLdSdRlDpVdTdEqAvLvIvL…'
```

Sources: [src/utils/saprotseq.py](src/utils/saprotseq.py#L12-L27), [src/notebooks/tutorial.ipynb](src/notebooks/tutorial.ipynb#L388-L418)

## The Three User-Facing Analyses

Everything a user needs lives in four functions across four modules under `src/lib/`, and all follow the identical call pattern — `function(model, sequence, saprotseq)`. The tutorial notebook demonstrates each one end-to-end with expected output shapes, so you can validate your installation against the recorded results.

| Function | Module | Use model name | Input | Output | Tutorial result |
|---|---|---|---|---|---|
| `get_llps_score` | `src/lib/llps_score.py` | `ensemble` / `ensemble_driver` / `ensemble_partner` | 2 strings | `float` in [0, 1] | 0.9342 / 0.5024 / 0.4499 |
| `get_batch_llps_score` | `src/lib/llps_score.py` | any | lists of strings | numpy array of scores | batch demo in module `__main__` |
| `get_critical_region` | `src/lib/critical_region.py` | `ensemble_critical_region` | 2 strings | list of `L` per-residue scores | length 40 for a 40-residue input |
| `get_mutagenesis` | `src/lib/mutagenesis.py` | `ensemble` | 2 strings | numpy array of shape `(L, 20)` | (40, 20) heatmap |

Two constraints are enforced at the API boundary and are worth knowing before you experiment. The residue-level functions explicitly reject non-ensemble models — `get_critical_region` and `get_mutagenesis` raise `NotImplementedError` unless the passed model is an `EnsembleClassifier`, so the "wrong checkpoint" failure mode surfaces as a clear exception rather than a silent wrong result. And the per-residue outputs are interpreted directly: the tutorial binarizes critical-region scores at a **0.5 threshold** to mark critical regions before plotting with matplotlib, while the mutagenesis heatmap's second axis spans the 20 standard amino acids, giving a Δ-LLPS score for every possible single-substitution.

```python
# Critical regions: per-residue profile + 0.5 threshold
model = get_llps_model('ensemble_critical_region', local_files_only=True)
scores = get_critical_region(model, sequence, saprotseq)
scores_binary = [1 if s > 0.5 else 0 for s in scores]

# Mutagenesis: (L, 20) saturation scan
model = get_llps_model('ensemble', local_files_only=True)
heatmap = np.array(get_mutagenesis(model, sequence, saprotseq))   # shape (L, 20)
```

Sources: [src/lib/llps_score.py](src/lib/llps_score.py#L1-L51), [src/lib/critical_region.py](src/lib/critical_region.py#L1-L32), [src/lib/mutagenesis.py](src/lib/mutagenesis.py#L1-L35), [src/notebooks/tutorial.ipynb](src/notebooks/tutorial.ipynb#L578-L687), [src/notebooks/tutorial.ipynb](src/notebooks/tutorial.ipynb#L719-L810)

## End-to-End Workflow

The complete Quick Start path, from clean machine to three analysis types, is captured in the following flow. Note the single decision point — choosing an analysis — after which the call pattern is uniform:

```mermaid
flowchart TD
    A["Create virtual environment<br/>python -m venv llpslib"] --> B["git clone + pip install -r requirements.txt"]
    B --> C["./checkpoints/download_ckpts.sh<br/>4 ensemble .pth files -> trained_models/"]
    C --> D["Start from amino acid sequence (str)"]
    D --> E["get_saprotseq(sequence)<br/>Foldseek 3Di API — needs Internet"]
    E --> F["get_llps_model(name, local_files_only)<br/>first run False, later True"]
    F --> G{Which analysis?}
    G -->|"Protein-level"| H["get_llps_score → float [0,1]"]
    G -->|"Residue-level"| I["get_critical_region → L scores<br/>threshold 0.5 → critical regions"]
    G -->|"Saturation scan"| J["get_mutagenesis → (L, 20) heatmap"]
```

> [!TIP]
> Where do the other model names go? The factory in `src/lib/llps_model.py` knows nine model names (including single-modality `esm2`, `saprot`, and interaction-map variants), but the download script only fetches the four ensemble checkpoints. As a beginner, restrict yourself to the four names in the table above; the remaining architectures belong to the research pipeline covered in the Deep Dive pages.

Sources: [README.md](README.md#L1-L49), [src/lib/llps_model.py](src/lib/llps_model.py#L10-L97), [checkpoints/download_ckpts.sh](checkpoints/download_ckpts.sh#L17-L51)

## Troubleshooting

These are the four failure modes beginners hit most often, with their verified causes in the code:

| Symptom | Cause | Fix |
|---|---|---|
| `NotImplementedError: Model … is not implemented` from `get_llps_model` | Model name not in `MODEL_CLS_DICT` | Use one of the nine registered names; for Quick Start, one of the four ensemble names |
| `NotImplementedError: Only support ensemble model…` from `get_critical_region`/`get_mutagenesis` | Passed a non-`EnsembleClassifier` model | Load `ensemble_critical_region` (regions) or `ensemble` (mutagenesis) |
| Download fails inside `download_ckpts.sh` | Neither `wget` nor `curl` on PATH | Install either; the script checks for `wget` first, then `curl` |
| Requests to `3di.foldseek.com` time out | `get_saprotseq` is a live API call with a 0.5 s per-window delay | Retry later; for long proteins, note the 1000-residue windowing multiplies call count |
| "Newly initialized weights" Hugging Face warning | SaProt contact head/position embeddings absent by design | Ignore — task weights load via `strict=False` |

Sources: [src/lib/llps_model.py](src/lib/llps_model.py#L99-L106), [src/lib/critical_region.py](src/lib/critical_region.py#L5-L8), [src/lib/mutagenesis.py](src/lib/mutagenesis.py#L5-L8), [checkpoints/download_ckpts.sh](checkpoints/download_ckpts.sh#L29-L35), [src/utils/saprotseq.py](src/utils/saprotseq.py#L12-L27)

## Where to Go Next

With a working installation and a first score in hand, the catalog offers three natural continuations. If you want a guided, cell-by-cell tour of all three analyses — including the plotting code for critical regions and heatmaps — read [Tutorial Notebook Use Cases](4-tutorial-notebook-use-cases), which expands on the same `tutorial.ipynb` used as the source of truth here. If the checkpoint and dataset logistics raised questions (for example, the separate Google Drive dataset bundle, or the `foundation_models` cache), the [Checkpoints and Dataset Download Guide](3-checkpoints-and-dataset-download-guide) covers acquisition and placement in full. Finally, when you are ready to understand *why* the input is a `(sequence, saprotseq)` pair and how the ensemble fuses the two modalities, proceed to the Deep Dive starting with [Architecture Overview](5-architecture-overview), followed by the encoder pages [Protein Language Model Embedding Wrappers](6-protein-language-model-embedding-wrappers) and [SaProt Structure-Aware 3Di Sequences](7-saprot-structure-aware-3di-sequences).
