# Overview

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [assets/peptron.gif](assets/peptron.gif)

</details>



## Purpose and Scope

This page provides a high-level introduction to PepTron, its architecture, and core components. It explains what PepTron is, how its major subsystems interact, and the two operational modes (training and inference). For detailed setup instructions, see [Installation and Environment Setup](#2.1). For immediate hands-on usage, see [Quick Start: Running Inference](#2.2).

**Sources:** [README.md:1-13]()

---

## What is PepTron?

PepTron is a sequence-to-ensemble generative model designed to predict protein structure ensembles across the full spectrum of protein disorder. Unlike single-structure prediction models, PepTron generates multiple conformations that represent the structural heterogeneity of proteins, making it particularly suited for:

- **Intrinsically Disordered Proteins (IDPs)**: Proteins lacking stable tertiary structure
- **Multi-domain Proteins**: Proteins with both structured and disordered regions
- **Flexible Proteins**: Proteins exhibiting conformational dynamics

The system implements a diffusion-based generative model that accepts protein sequences as input and produces conformational ensembles as output. The model is trained on a mixture of structured proteins from the Protein Data Bank (PDB) and disordered protein ensembles from IDRome-o.

**Sources:** [README.md:7-10](), [README.md:227-234]()

---

## System Architecture Overview

### High-Level Component Structure

```mermaid
graph TB
    subgraph Input["Input Layer"]
        CSV["sequences.csv<br/>(name, seqres)"]
        MSA["MSA Data<br/>(.a3m format)"]
    end
    
    subgraph Core["PepTron Core System"]
        ConfigPy["peptron/model/config.py<br/>Configuration Management"]
        TrainPy["peptron/train.py<br/>Training Pipeline"]
        InferPy["peptron/infer.py<br/>Inference Pipeline"]
    end
    
    subgraph DataPrep["Data Preparation (dataprep/)"]
        UnpackMMCIF["unpack_mmcif.py<br/>PDB mmCIF → NPZ"]
        PrepIDRome["prep_idrome.py<br/>IDRome-o → NPZ"]
        ClusterChains["cluster_chains.py<br/>Sequence Clustering"]
        AddMSA["add_msa_*_info.py<br/>MSA Indexing"]
    end
    
    subgraph Checkpoints["Model Checkpoints"]
        PepTronBase["PepTron-base<br/>(Structured Only)"]
        PepTron["PepTron<br/>(Full Proteome)"]
    end
    
    subgraph Environment["Execution Environment"]
        Dockerfile["Dockerfile<br/>NVIDIA BioNeMo 2.3"]
        RunScripts["run_peptron_*.sh<br/>Orchestration Scripts"]
    end
    
    subgraph Output["Output Layer"]
        Ensembles["ensembles/<br/>Raw PDB Files"]
        Physical["physical_ensembles/<br/>Filtered PDB Files"]
    end
    
    CSV --> InferPy
    MSA --> DataPrep
    
    DataPrep --> TrainPy
    ConfigPy --> TrainPy
    ConfigPy --> InferPy
    
    TrainPy --> PepTronBase
    PepTronBase --> PepTron
    
    PepTron --> InferPy
    
    InferPy --> Ensembles
    Ensembles --> Physical
    
    Dockerfile --> TrainPy
    Dockerfile --> InferPy
    RunScripts --> TrainPy
    RunScripts --> InferPy
```

**Diagram: PepTron System Architecture with Code Entities**

The system is organized around two primary execution modes (`peptron/train.py` and `peptron/infer.py`), both controlled by a centralized configuration system (`peptron/model/config.py`). Data preparation scripts in the `dataprep/` directory transform raw biological data into training-ready formats. The entire system runs within a Docker container defined by the `Dockerfile`.

**Sources:** [README.md:14-26](), [README.md:36-73](), [README.md:75-173]()

---

## Core Components

### Configuration System

The `peptron/model/config.py` file serves as the single source of truth for all system parameters. It defines configuration dictionaries for different operational modes:

| Configuration | Purpose | Referenced By |
|--------------|---------|---------------|
| `peptron_o_inference_cueq` | Inference with cuEquivariance backend | `peptron/infer.py:45` |
| `peptron_o_mixed` | Training on mixed PDB/IDRome-o data | `peptron/train.py:112` |

The configuration system uses the `config_flags.DEFINE_config_file()` pattern to load parameters at runtime.

**Sources:** [README.md:41-46](), [README.md:108-113]()

### Model Checkpoints

PepTron provides two checkpoint variants, each serving distinct use cases:

| Checkpoint | Training Data | Use Case | Zenodo Location |
|-----------|--------------|----------|-----------------|
| `PepTron-base` | PDB only (structured) | Structure-focused applications, transfer learning base | `zenodo.org/records/17306061` |
| `PepTron` | PDB + IDRome-o (mixed) | General-purpose ensemble prediction across disorder spectrum | `zenodo.org/records/17306061` |

The relationship between checkpoints follows a two-stage training lineage: `PepTron-base` is first trained on structured proteins, then fine-tuned with disordered protein data to produce `PepTron`.

**Sources:** [README.md:28-34](), [README.md:57-62]()

### Execution Environment

The system requires a specific environment stack:

```mermaid
graph TB
    subgraph BaseImage["Base: NVIDIA BioNeMo 2.3"]
        CUDA["CUDA 12 + GPU Drivers"]
        Python["Python 3.8+"]
    end
    
    subgraph Dependencies["Core Dependencies"]
        OpenFold["OpenFold<br/>(nv_upstream_trt_cuequivariance)"]
        Triton["triton==3.3.0"]
        CuEq["cuequivariance==0.6.1"]
    end
    
    subgraph Runtime["Runtime Container"]
        DockerContainer["docker run --gpus all"]
        ShellScripts["run_peptron_train.sh<br/>run_peptron_infer.sh<br/>run_peptron_distributed_train.sh"]
    end
    
    BaseImage --> Dependencies
    Dependencies --> Runtime
    
    ShellScripts -.executes.-> TrainPy["peptron/train.py"]
    ShellScripts -.executes.-> InferPy["peptron/infer.py"]
```

**Diagram: Environment and Execution Stack**

The `Dockerfile` builds on NVIDIA BioNeMo 2.3 and installs precise dependency versions. Shell scripts (`run_peptron_*.sh`) orchestrate execution within the container environment with GPU access.

**Sources:** [README.md:14-26](), [README.md:216-217]()

---

## System Modes

### Training Mode

Training mode (`peptron/train.py`) implements a multi-dataset training pipeline:

```mermaid
graph LR
    subgraph TrainingInputs["Training Data Sources"]
        PDBTrain["splits/pdb_chains_msa.csv<br/>+ NPZ + MSA"]
        IDPTrain["splits/IDRome_DB-train-msa.csv<br/>+ NPZ + MSA"]
        PDBVal["splits/cameo2022_msa.csv<br/>+ NPZ + MSA"]
    end
    
    subgraph TrainingConfig["config.py:peptron_o_mixed"]
        DatasetProb["dataset_prob_pdb: 0.3<br/>dataset_prob_idp: 0.7"]
        Freezing["encoder_frozen: True<br/>structure_frozen: False"]
        Steps["n_steps_train: 2500<br/>micro_batch_size: 8"]
    end
    
    subgraph TrainingProcess["Training Execution"]
        TrainScript["peptron/train.py"]
        NeMo["NVIDIA NeMo<br/>Distributed Training"]
    end
    
    subgraph TrainingOutput["Training Artifacts"]
        CheckpointDir["experiment_dir/checkpoints/"]
        WandB["Weights & Biases Logs"]
    end
    
    PDBTrain --> TrainScript
    IDPTrain --> TrainScript
    PDBVal --> TrainScript
    
    DatasetProb --> TrainScript
    Freezing --> TrainScript
    Steps --> TrainScript
    
    TrainScript --> NeMo
    NeMo --> CheckpointDir
    NeMo --> WandB
```

**Diagram: Training Mode Data Flow**

Key characteristics:
- **Data Mixing**: 30% PDB (structured) / 70% IDRome-o (disordered) via `dataset_prob_pdb` and `dataset_prob_idp` parameters
- **Transfer Learning**: Encoder frozen (`encoder_frozen: True`) while structure head trains (`structure_frozen: False`)
- **Temporal Validation**: Uses `train_clusters` with `train_cutoff: "2020-05-01"` to prevent data leakage

**Sources:** [README.md:75-173](), [README.md:154-162]()

### Inference Mode

Inference mode (`peptron/infer.py`) generates protein ensembles through a three-stage pipeline:

```mermaid
graph LR
    subgraph Stage1["Stage 1: Model Inference"]
        CSVInput["CSV_FILE<br/>(sequences.csv)"]
        CKPTPath["CKPT_PATH<br/>(peptron-checkpoint/)"]
        InferScript["peptron/infer.py"]
        ConfigInfer["config.py:peptron_o_inference_cueq<br/>samples: 10<br/>steps: 10<br/>max_batch_size: 1"]
    end
    
    subgraph Stage2["Stage 2: Structure Conversion"]
        PTToStruct["peptron.pt_to_structure<br/>PyTorch → PDB"]
        Ensembles["RESULTS_PATH/ensembles/"]
    end
    
    subgraph Stage3["Stage 3: Physics Filtering"]
        Filter["filter_unphysical_traj"]
        Physical["RESULTS_PATH/physical_ensembles/"]
    end
    
    CSVInput --> InferScript
    CKPTPath --> InferScript
    ConfigInfer --> InferScript
    
    InferScript --> PTToStruct
    PTToStruct --> Ensembles
    Ensembles --> Filter
    Filter --> Physical
```

**Diagram: Inference Mode Pipeline Stages**

Key parameters:
- `samples`: Number of conformations per ensemble (default: 10)
- `steps`: Diffusion denoising steps (default: 10)
- `max_batch_size`: Parallel structure generation (default: 1, GPU memory dependent)
- `num_gpus`: GPU allocation for inference (default: 1)

**Sources:** [README.md:36-73](), [README.md:175-190]()

---

## Data Preparation Pipeline

The `dataprep/` directory contains scripts that transform raw biological data into training-ready formats:

| Script | Input | Output | Purpose |
|--------|-------|--------|---------|
| `unpack_mmcif.py` | PDB mmCIF files | NPZ + `pdb_mmcif.csv` | Structure preprocessing |
| `prep_idrome.py` | IDRome-o trajectories | NPZ + split CSVs | Ensemble preprocessing |
| `cluster_chains.py` | `pdb_mmcif.csv` | `pdb_clusters` (40% similarity) | Train/val splitting |
| `add_msa_train_info.py` | OpenProteinSet | `pdb_mmcif_msa.csv` | MSA indexing for training |
| `add_msa_val_info.py` | Generated MSAs | `cameo2022_msa.csv` | MSA indexing for validation |

The pipeline must be executed before training. For detailed instructions, see [Data Preparation Pipeline](#4).

**Sources:** [README.md:77-107]()

---

## Technology Stack

### Key Dependencies

| Component | Version/Source | Purpose |
|-----------|---------------|---------|
| NVIDIA BioNeMo | 2.3 | Base framework for biological AI |
| cuequivariance | 0.6.1 | Equivariant neural network operations |
| OpenFold | `nv_upstream_trt_cuequivariance` branch | Protein structure modeling components |
| triton | 3.3.0 | GPU kernel optimization |
| PyTorch | (via BioNeMo) | Deep learning backend |
| NeMo | (via BioNeMo) | Distributed training framework |

### ESM2 Integration

PepTron integrates ESM2 components for sequence processing. These are located in the `esm2/` directory and provide:

- `esm2/model.py`: ESM2 model architecture components
- `esm2/data.py`: Data loading utilities
- `esm2/tokenizer.py`: Sequence tokenization

For details on ESM2 integration, see [ESM2 Module](#7).

**Sources:** [README.md:216-217]()

---

## Input/Output Specifications

### Input Format

Inference accepts CSV files with two required columns:

```csv
name,seqres
protein1,MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQA
protein2,MSHHWGYGKHNGPEHWHKDFPIAKGERQSPVDID
```

**Sources:** [README.md:50-55]()

### Output Format

The inference pipeline produces two output directories:

1. **`results_path/ensembles/`**: Raw ensemble predictions (PDB format)
   - Contains all generated conformations
   - File naming: `{protein_name}_{ensemble_id}.pdb`

2. **`results_path/physical_ensembles/`**: Filtered ensembles (PDB format)
   - Contains only physically valid conformations
   - Same naming convention as raw ensembles

For detailed output interpretation, see [Output Format and Interpretation](#6.3).

**Sources:** [README.md:64-73]()

---

## Quick Reference: Key File Locations

| Component | File Path | Description |
|-----------|-----------|-------------|
| Training Script | `peptron/train.py` | Main training entry point |
| Inference Script | `peptron/infer.py` | Main inference entry point |
| Configuration | `peptron/model/config.py` | All system parameters |
| Docker Definition | `Dockerfile` | Container build specification |
| Training Orchestration | `run_peptron_train.sh` | Single-node training script |
| Distributed Training | `run_peptron_distributed_train.sh` | Multi-node training script |
| Inference Orchestration | `run_peptron_infer.sh` | Inference execution script |
| PDB Processing | `dataprep/unpack_mmcif.py` | PDB data preparation |
| IDRome-o Processing | `dataprep/prep_idrome.py` | Disorder data preparation |
| Chain Clustering | `dataprep/cluster_chains.py` | Sequence similarity clustering |
| Training Split | `splits/pdb_chains_msa.csv` | PDB training chains |
| Validation Split | `splits/cameo2022_msa.csv` | PDB validation chains |
| IDRome-o Training | `splits/IDRome_DB-train-msa.csv` | IDP training chains |
| IDRome-o Validation | `splits/IDRome_DB-val-msa.csv` | IDP validation chains |

**Sources:** [README.md:1-263]()

---