

This page walks you through building the exact runtime environment UniDBind needs, using the single `environment.yml` file at the repository root. By the end you will have a working conda environment named `dbrpred` containing Python 3.12, PyTorch with CUDA 12.4 support, and the full scientific computing stack — verified and ready for training, evaluation, and preprocessing tasks described on later pages.

## What environment.yml Defines

The file is a complete, reproducible snapshot of the author's working environment — it carries the signature of `conda env export` output: exact package builds, a pinned dependency list, and a trailing `prefix:` line pointing to the author's home directory. This strictness is a feature: every package version you install will match the versions the model was developed and validated against, which eliminates "works on my machine" discrepancies when reproducing results.
Sources: [environment.yml](environment.yml#L1-L131), [README.md](README.md#L19-L25)

The environment is organized in layers. Conda resolves packages from a list of channels (conda-forge first, followed by Tsinghua TUNA mirrors), installs the Python runtime and core scientific packages, and then hands the `pip:` section to pip for packages that live outside conda channels — most importantly the CUDA-enabled PyTorch build and its NVIDIA runtime libraries. A few tools you will need later for preprocessing are *deliberately absent* from this file because they are system-level executables or large model weights, covered in a dedicated section below.

```mermaid
flowchart TB
    subgraph CONDA["conda environment: dbrpred"]
        direction TB
        subgraph CH["Channels (resolution order)"]
            C1["conda-forge"]
            C2["Tsinghua TUNA mirrors: pytorch, bioconda, main, r, msys2"]
        end
        subgraph CORE["conda-managed packages"]
            K1["CPython 3.12.13"]
            K2["numpy 1.26.4 · scipy 1.17.1 · scikit-learn 1.8.0"]
            K3["OpenBLAS + threadpoolctl"]
            K4["Jupyter / ipykernel tooling"]
        end
        subgraph PIP["pip-managed section"]
            T1["torch 2.6.0+cu124"]
            T2["NVIDIA CUDA 12.4 runtime · cuDNN 9.1 · NCCL 2.21"]
            T3["triton 3.2.0"]
            T4["matplotlib · pandas · umap-learn · numba · tqdm"]
        end
    end
    subgraph EXT["NOT in environment.yml — needed later"]
        E1["mkdssp (DSSP executable)"]
        E2["PSI-BLAST executable + database"]
        E3["Hugging Face ESM-2 model snapshot"]
    end
    EXT -. optional, preprocessing only .- CONDA
```

The table below groups the pinned dependencies by role so you can see at a glance what each layer contributes. Note that version pins are exact (including build strings for conda packages) — do not "upgrade" these packages casually, as later versions may change behavior the model relies on.
Sources: [environment.yml](environment.yml#L15-L130)

| Role | Package | Pinned version | Managed by | Used for |
| --- | --- | --- | --- | --- |
| Deep learning runtime | torch | 2.6.0+cu124 | pip | Training and inference of the multi-view model |
| GPU compute stack | nvidia-cublas/cudnn/nccl/... + triton | CUDA 12.4 family, triton 3.2.0 | pip | CUDA kernels, cuDNN, distributed primitives |
| Scientific computing | numpy, scipy, scikit-learn | 1.26.4 / 1.17.1 / 1.8.0 | conda | Tensor math, metrics, probabilistic calculations |
| Data handling | pandas, pyarrow | 3.0.1 / 23.0.1 | pip | Tabular result processing |
| Dimensionality reduction / analysis | umap-learn, pynndescent, numba | 0.5.12 / 0.6.0 / 0.65.1 | pip | Embedding analysis and visualization |
| Plotting | matplotlib, contourpy, pillow | 3.10.8 / 1.3.3 / 12.1.1 | pip | Metrics curves and figures |
| Progress and ergonomics | tqdm, ipykernel/jupyter stack | 4.67.3 / 7.2.0+ | pip & conda | Progress bars, interactive notebooks |

## Prerequisites

Before running any commands, confirm three things. **First**, you need a conda distribution — Miniconda is sufficient and lighter than full Anaconda; check with `conda --version`. **Second**, plan disk space: the pip section pulls the entire NVIDIA CUDA 12.4 runtime (cuBLAS, cuDNN, NCCL, cuFFT, cuSOLVER, and more), so the installed environment will occupy roughly 8–10 GB; ensure your conda location has headroom. **Third**, for GPU training you need an NVIDIA GPU whose driver supports CUDA 12.4 (driver version 550 or newer, checkable with `nvidia-smi`). CPU-only experimentation is possible by adjusting the torch install, but the reference preprocessing workflow runs ESM-2 extraction with `--device cuda`, so a GPU is strongly recommended.
Sources: [environment.yml](environment.yml#L108-L129), [preprocess_folder/readme.md](preprocess_folder/readme.md#L23-L28)

## Creating The Environment Step By Step

The official creation command is documented in the repository README and is a single line — conda reads the YAML and resolves the entire dependency tree automatically. The flow below shows the complete path from a fresh machine to a verified environment, including the two decision points where beginners most often need to loop back to the troubleshooting section.
Sources: [README.md](README.md#L19-L25)

```mermaid
flowchart TD
    A["Install Miniconda / Anaconda"] --> B["Clone the UniDBind repository"]
    B --> C["conda env create -f environment.yml"]
    C --> D{"Solve + install<br>completed without errors?"}
    D -- No --> T1["Troubleshooting table below"]
    T1 --> C
    D -- Yes --> E["conda activate dbrpred"]
    E --> F["Run verification snippet"]
    F --> G{"torch.cuda.is_available() == True?"}
    G -- No --> H["Check NVIDIA driver<br>CUDA 12.4 needs driver 550+"]
    H --> F
    G -- Yes --> I["Environment ready"]
```

Run the following commands from the repository root. The environment name comes from line 1 of the YAML, so activation always uses `dbrpred` regardless of where the file lives:

```bash
# 1. Create the environment (takes 10–30 minutes depending on network)
conda env create -f environment.yml

# 2. Activate it
conda activate dbrpred

# 3. Confirm the environment exists and where it lives
conda env list
```

> [!TIP]
> The `prefix:` line at the bottom of `environment.yml` points to the author's machine (`/home/liusicen/anaconda3/envs/dbrpred`). Conda rewrites this automatically on creation — never edit it manually, and ignore any warning mentioning it.

Sources: [environment.yml](environment.yml#L1), [environment.yml](environment.yml#L131), [README.md](README.md#L23-L25)

## Verifying The Installation

Verification should check three independent layers: the Python interpreter version, the scientific stack imports, and — critically — GPU visibility from PyTorch. A green `torch.cuda.is_available()` is the single most important check, because every downstream workflow (training scripts, CUDA-device ESM-2 extraction) assumes it. If this returns `False` while `torch.version.cuda` prints `12.4`, the packages are fine and the problem is at the driver level, not in conda.
Sources: [environment.yml](environment.yml#L73), [environment.yml](environment.yml#L108-L129), [scripts/run_train.sh](scripts/run_train.sh#L1)

```bash
conda activate dbrpred

# Layer 1: Python interpreter (expect 3.12.13)
python -c "import sys; print(sys.version)"

# Layer 2: scientific stack (expect numpy 1.26.4, scipy 1.17.1, sklearn 1.8.0)
python -c "import numpy, scipy, sklearn; print(numpy.__version__, scipy.__version__, sklearn.__version__)"

# Layer 3: GPU access (expect 2.6.0+cu124 / 12.4 / True)
python -c "import torch; print(torch.__version__, torch.version.cuda, torch.cuda.is_available())"
```

## Troubleshooting Common Issues

The table below maps the failure symptoms a first-time builder is most likely to encounter to their root causes and fixes, ordered by how early they appear in the creation process. The two most frequent are mirror-channel timeouts (the YAML references Tsinghua University mirrors, which can be slow or unreachable outside East Asia) and pip failing on the `+cu124` version tag.
Sources: [environment.yml](environment.yml#L2-L14), [environment.yml](environment.yml#L127)

| Symptom | Likely cause | Fix |
| --- | --- | --- |
| `pip` error: "No matching distribution found for torch==2.6.0+cu124" | The `+cu124` local-version wheel is published on PyTorch's own index, not on PyPI | Pre-install from the official index, then re-run `conda env create`: `pip install torch==2.6.0 --index-url https://download.pytorch.org/whl/cu124` — or temporarily change the YAML line to `torch==2.6.0` (CPU/CUDA auto-detection then depends on the wheel chosen) |
| Solver hangs or "CondaHTTPError" / timeouts on mirror URLs | Tsinghua TUNA mirror channels unreachable from your network | Keep only `conda-forge` and `defaults` in the `channels:` block (lines 2–14), then retry |
| Conda reports package conflicts during solve | A pre-existing base environment or a newer conda interfering with strict pins | Run `conda update -n base conda`, or create in a clean prefix: `conda env create -f environment.yml -p ./unidbind_env` |
| Verification passes but `torch.cuda.is_available()` is `False` | NVIDIA driver older than CUDA 12.4 support, or no driver installed | Upgrade the driver to 550+ (check `nvidia-smi`), then re-run the verification snippet |
| `disk space exceeded` mid-install | The CUDA runtime stack needs ~8–10 GB | Free space with `conda clean --all`, or point conda's package cache to a larger volume via `CONDA_PKGS_DIRS` |
| Warnings about `/home/liusicen/...` paths | The baked-in `prefix:` from the author's machine | Safe to ignore — conda rewrites the prefix on creation |

> [!TIP]
> Do not "helpfully" upgrade numpy or scikit-learn inside `dbrpred` — the YAML pins exact builds because UniDBind's metric computations and dataloaders were validated against these versions. If you need newer libraries for other projects, create a *separate* environment rather than mutating this one.

Sources: [environment.yml](environment.yml#L2-L14), [environment.yml](environment.yml#L127)

## Dependencies Not Covered By The YAML File

Three tools needed on later pages are intentionally outside `environment.yml` because they are executables or large external assets rather than pip/conda packages, and knowing about them now prevents surprises during preprocessing. The ESM-2 embedding extractor defaults to a Hugging Face `transformers` backend loading the `facebook/esm2_t33_650M_UR50D` snapshot via a local `--hf_model` path — the 650M-parameter weights are downloaded separately, not installed by conda. The PSSM generator accepts an external PSI-BLAST executable and search database via `--psiblast` and `--db` flags (with a built-in BLOSUM62 fallback requiring nothing extra). The structure-feature script requires `mkdssp` to be available on your system PATH. None of these are required to activate the environment or explore the repository — only to run the corresponding preprocessing steps.
Sources: [preprocess_folder/readme.md](preprocess_folder/readme.md#L17-L19), [preprocess_folder/readme.md](preprocess_folder/readme.md#L42-L43), [preprocess_folder/readme.md](preprocess_folder/readme.md#L63)

| Missing item | Needed for | How it is provided | Detail page |
| --- | --- | --- | --- |
| Hugging Face ESM-2 snapshot (`esm2_t33_650M_UR50D`) | Residue embedding extraction | Downloaded model weights, loaded via `--hf_model` | [ESM-2 Embedding Extraction](6-esm-2-embedding-extraction) |
| PSI-BLAST executable + indexed database | Evolutionary PSSM generation | System binary passed via `--psiblast` / `--db`; BLOSUM62 fallback needs nothing | [PSSM And Evolutionary Features](7-pssm-and-evolutionary-features) |
| `mkdssp` | Secondary structure & SASA from PDB files | System PATH executable | [Structure Features From DSSP](9-structure-features-from-dssp) |

Sources: [preprocess_folder/readme.md](preprocess_folder/readme.md#L17-L28), [preprocess_folder/readme.md](preprocess_folder/readme.md#L42-L43), [preprocess_folder/readme.md](preprocess_folder/readme.md#L63)

## Where To Go Next

With the `dbrpred` environment verified, the natural reading order follows the catalog. Proceed to [Dataset Format And Annotation Tracks](4-dataset-format-and-annotation-tracks) to understand the three-line FASTA-like records you will feed into the pipeline, then continue to the preprocessing deep dives — [ESM-2 Embedding Extraction](6-esm-2-embedding-extraction) and [PSSM And Evolutionary Features](7-pssm-and-evolutionary-features) — which are the first places the external tools from the table above come into play. When you are ready to actually launch jobs, [Configuration And Scripts Reference](21-configuration-and-scripts-reference) explains the `scripts/run_train.sh` and `scripts/run_evalute_hybrid.sh` entry points, including the path placeholders you must fill in.
Sources: [README.md](README.md#L59-L77)