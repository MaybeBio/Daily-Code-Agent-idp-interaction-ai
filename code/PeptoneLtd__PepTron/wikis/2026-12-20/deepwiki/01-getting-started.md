# Getting Started

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Dockerfile](Dockerfile)
- [README.md](README.md)

</details>



This page provides an overview of the initial setup process and basic workflows for using PepTron. It is designed to orient new users to the system and guide them through their first steps, whether running inference on pre-trained models or training custom models.

For detailed installation instructions, see [Installation and Environment Setup](#2.1). For a minimal working example to immediately generate protein structures, see [Quick Start: Running Inference](#2.2).

---

## Prerequisites

Before beginning, ensure you have:

| Requirement | Description |
|------------|-------------|
| **NVIDIA GPU** | CUDA-capable GPU with sufficient memory (recommended: 24GB+ VRAM) |
| **Docker** | Docker Engine with NVIDIA Container Toolkit for GPU support |
| **Git** | For cloning the repository |
| **Disk Space** | Minimum 50GB for container and checkpoints; more for training datasets |

---

## Setup Workflow Overview

The following diagram illustrates the complete setup process from repository clone to ready-to-use system:

```mermaid
graph TD
    Clone["Clone Repository<br/>git clone"]
    Build["Build Docker Image<br/>docker build -t peptron:latest ."]
    Container["Run Container<br/>docker run --gpus all"]
    Download["Download Checkpoint<br/>from Zenodo"]
    Ready["System Ready"]
    
    Clone --> Build
    Build --> Container
    Container --> Download
    Download --> Ready
    
    InferPath["Inference Path"]
    TrainPath["Training Path"]
    
    Ready --> InferPath
    Ready --> TrainPath
    
    InferPath --> PrepCSV["Prepare sequences.csv"]
    PrepCSV --> RunInfer["run_peptron_infer.sh"]
    
    TrainPath --> DownloadData["Download PDB/IDRome-o"]
    DownloadData --> PrepData["dataprep/ scripts"]
    PrepData --> ConfigTrain["Edit config.py"]
    ConfigTrain --> RunTrain["run_peptron_train.sh"]
```

**Sources:** [README.md:14-26](), [README.md:35-73](), [README.md:75-173]()

---

## Container Architecture

PepTron operates within a containerized environment built on NVIDIA BioNeMo Framework 2.3. The following diagram maps the container components to their source code entities:

```mermaid
graph TB
    subgraph "Dockerfile Build Process"
        Base["nvcr.io/nvidia/clara/<br/>bionemo-framework:2.3"]
        OpenFold["OpenFold Repository<br/>nv_upstream_trt_cuequivariance"]
        Triton["triton==3.3.0"]
        CuEq["cuequivariance_torch==0.6.1<br/>cuequivariance-ops-torch-cu12==0.6.1"]
        SciLibs["biopython==1.85<br/>mdtraj==1.11.0<br/>modelcif==1.5"]
    end
    
    subgraph "Runtime Environment"
        PythonPath["PYTHONPATH=/openfold2"]
        WorkDir["WORKDIR /openfold2"]
        Resources["openfold/resources/<br/>stereo_chemical_props.txt"]
    end
    
    subgraph "PepTron Entry Points"
        TrainScript["peptron/train.py"]
        InferScript["peptron/infer.py"]
        Config["peptron/model/config.py"]
        DataPrep["dataprep/* modules"]
    end
    
    Base --> OpenFold
    Base --> Triton
    Base --> CuEq
    Base --> SciLibs
    
    OpenFold --> PythonPath
    OpenFold --> WorkDir
    OpenFold --> Resources
    
    PythonPath --> TrainScript
    PythonPath --> InferScript
    PythonPath --> Config
    PythonPath --> DataPrep
```

**Sources:** [Dockerfile:1-45]()

---

## Pre-trained Model Checkpoints

Two checkpoint variants are available from [Zenodo](https://zenodo.org/records/17306061):

| Checkpoint | Training Data | Use Case |
|-----------|---------------|----------|
| **PepTron** | PDB + IDRome-o (mixed) | Recommended for all predictions; handles full proteome including disordered regions |
| **PepTron-base** | PDB only (structured) | Pre-training checkpoint; use for structured-only inference or as initialization for custom fine-tuning |

After downloading, extract the `.tar.gz` file. The resulting `peptron-checkpoint/` directory is the checkpoint path used in configuration files.

For detailed information on checkpoint lineage and use cases, see [Model Checkpoints](#3.2).

**Sources:** [README.md:28-33](), [README.md:57-61]()

---

## Basic Workflows

PepTron supports two primary workflows: **inference** (generating structure ensembles) and **training** (creating custom models). The following diagram shows the execution paths and key files for each workflow:

```mermaid
graph LR
    subgraph "Inference Workflow"
        CSVFile["sequences.csv<br/>(name, seqres columns)"]
        InferConfig["peptron/infer.py<br/>EXEC_CONFIG"]
        InferShell["run_peptron_infer.sh<br/>CKPT_PATH, RESULTS_PATH, CSV_FILE"]
        InferRun["python -m peptron.infer"]
        Output["results_path/<br/>ensembles/, physical_ensembles/"]
    end
    
    subgraph "Training Workflow"
        Datasets["PDB + IDRome-o datasets<br/>(pdb_mmcif/, IDRome_DB-*)"]
        DataPrepScripts["dataprep/unpack_mmcif.py<br/>dataprep/prep_idrome.py<br/>dataprep/cluster_chains.py"]
        TrainConfig["peptron/train.py<br/>EXEC_CONFIG<br/>peptron/model/config.py"]
        TrainShell["run_peptron_train.sh"]
        TrainRun["python -m peptron.train"]
        Checkpoint["experiment_dir/checkpoints/"]
    end
    
    CSVFile --> InferShell
    InferConfig --> InferShell
    InferShell --> InferRun
    InferRun --> Output
    
    Datasets --> DataPrepScripts
    DataPrepScripts --> TrainConfig
    TrainConfig --> TrainShell
    TrainShell --> TrainRun
    TrainRun --> Checkpoint
```

**Sources:** [README.md:35-73](), [README.md:75-173]()

---

## Configuration System

PepTron uses a centralized configuration system in `peptron/model/config.py`. Both training and inference workflows select a configuration profile using the `config_flags.DEFINE_config_file()` mechanism:

```python
# In peptron/infer.py
EXEC_CONFIG = config_flags.DEFINE_config_file(
    'config', 
    'peptron/model/config.py:peptron_o_inference_cueq'
)

# In peptron/train.py
EXEC_CONFIG = config_flags.DEFINE_config_file(
    'config',
    'peptron/model/config.py:peptron_o_mixed'
)
```

The configuration file contains named profiles (e.g., `peptron_o_inference_cueq`, `peptron_o_mixed`) that define all parameters for their respective workflows.

For complete documentation of configuration parameters, see [Configuration System](#3.1).

**Sources:** [README.md:41-46](), [README.md:110-113]()

---

## Shell Script Orchestration

PepTron provides convenience shell scripts for common operations:

| Script | Purpose | Key Environment Variables |
|--------|---------|---------------------------|
| `run_peptron_infer.sh` | Execute inference pipeline | `CKPT_PATH`, `RESULTS_PATH`, `CSV_FILE` |
| `run_peptron_train.sh` | Single-node training | Configuration via `config.py` |
| `run_peptron_distributed_train.sh` | Multi-node distributed training | Configuration via `config.py` |

These scripts handle the invocation of the Python modules with appropriate flags and environment setup.

**Sources:** [README.md:65-73](), [README.md:166-173]()

---

## Key Parameters for First-Time Users

When starting with PepTron, the most important parameters to understand are:

### Inference Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `samples` | 10 | Number of conformations per ensemble |
| `steps` | 10 | Diffusion denoising steps |
| `max_batch_size` | 1 | Structures generated in parallel; increase for faster inference if GPU memory allows |
| `num_gpus` | 1 | Number of GPUs to use; must be ≤ number of sequences in CSV |

**Note:** Longer sequences require smaller `max_batch_size` to avoid OOM errors. Start with `max_batch_size=1` and increase based on GPU memory.

### Training Parameters

| Parameter | Description |
|-----------|-------------|
| `experiment_dir` | Directory for checkpoints and logs |
| `train_data_dir_pdb` | Path to PDB NPZ files |
| `train_data_dir_idp` | Path to IDRome-o NPZ files |
| `train_chains_pdb` | CSV index for PDB chains |
| `train_chains_idp` | CSV index for IDRome-o chains |
| `dataset_prob_pdb` | Probability of sampling PDB (default: 0.3) |
| `dataset_prob_idp` | Probability of sampling IDRome-o (default: 0.7) |

**Sources:** [README.md:175-199]()

---

## Next Steps

After completing the setup, proceed to:

1. **For Inference Users:** Follow [Quick Start: Running Inference](#2.2) to generate your first protein ensemble, then see [Inference](#6) for comprehensive documentation.

2. **For Training Users:** Review [Data Preparation Pipeline](#4) to understand dataset requirements, then see [Training](#5) for full training documentation.

3. **For Configuration:** Study [Configuration System](#3.1) to understand all available parameters and their effects.

4. **For Troubleshooting:** Consult [Troubleshooting](#8) if you encounter issues during setup or execution.

---

## Common Initial Issues

The following table lists frequent issues encountered during initial setup:

| Issue | Solution |
|-------|----------|
| Container fails to access GPU | Verify NVIDIA Container Toolkit installation: `docker run --rm --gpus all nvidia/cuda:11.0-base nvidia-smi` |
| `cuequivariance` import errors | Ignore torchdynamo warnings; errors indicate missing CUDA toolkit in host environment |
| Checkpoint path not found | Ensure checkpoint is extracted and path points to directory containing checkpoint files, not the `.tar.gz` |
| OOM during inference | Reduce `max_batch_size` to 1; for very long sequences (>1000 residues), consider single-GPU inference |

For comprehensive troubleshooting, see [Troubleshooting](#8).

**Sources:** [README.md:211-224]()

---