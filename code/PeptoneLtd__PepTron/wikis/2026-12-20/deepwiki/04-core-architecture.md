# Core Architecture

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)

</details>



## Purpose and Scope

This document provides a comprehensive overview of PepTron's core architecture, design decisions, and system organization. It explains how the major components—training, inference, configuration, and models—interact to form a complete protein ensemble generation system.

For specific details on:
- Configuration parameters and settings, see [Configuration System](#3.1)
- Model checkpoints and lineage, see [Model Checkpoints](#3.2)
- Data preparation workflows, see [Data Preparation Pipeline](#4)
- Training execution details, see [Training](#5)
- Inference execution details, see [Inference](#6)

---

## System Overview

PepTron is architected as a dual-mode system supporting both training and inference workflows. The system operates within a containerized environment built on NVIDIA BioNeMo Framework 2.3, leveraging GPU acceleration for both model training and ensemble generation.

The architecture follows a modular design with clear separation of concerns:

**Core Modes**
```mermaid
graph LR
    subgraph "Entry Points"
        TrainPy["peptron/train.py"]
        InferPy["peptron/infer.py"]
    end
    
    subgraph "Configuration Layer"
        ConfigPy["peptron/model/config.py"]
    end
    
    subgraph "Execution"
        TrainShell["run_peptron_train.sh"]
        InferShell["run_peptron_infer.sh"]
    end
    
    subgraph "Runtime Environment"
        DockerContainer["Docker Container<br/>NVIDIA BioNeMo 2.3"]
    end
    
    ConfigPy --> TrainPy
    ConfigPy --> InferPy
    
    TrainShell --> TrainPy
    InferShell --> InferPy
    
    TrainPy --> DockerContainer
    InferPy --> DockerContainer
```

**Sources:** [README.md:1-263](), [peptron/train.py](), [peptron/infer.py]()

---

## System Components

### Component Hierarchy

The codebase is organized into distinct functional layers, each responsible for specific aspects of the system:

| Component | Location | Primary Responsibility |
|-----------|----------|------------------------|
| **Entry Points** | `peptron/train.py`, `peptron/infer.py` | Main execution entry for training and inference modes |
| **Configuration** | `peptron/model/config.py` | Centralized parameter management for all system modes |
| **Model Definition** | `peptron/model/` | Neural network architecture and model components |
| **Data Pipeline** | `dataprep/` | Data preprocessing and preparation scripts |
| **ESM2 Integration** | `peptron/modules/esm2/` | Sequence processing and tokenization utilities |
| **Orchestration** | `run_peptron_*.sh` | Shell scripts for execution management |
| **Environment** | `Dockerfile` | Container definition and dependency specification |

**Sources:** [README.md:14-26]()

---

### Module Structure

The following diagram maps the primary Python modules to their roles in the system architecture:

```mermaid
graph TB
    subgraph "peptron Package"
        TrainModule["peptron.train<br/>Training orchestration"]
        InferModule["peptron.infer<br/>Inference orchestration"]
        PTToStructure["peptron.pt_to_structure<br/>Tensor to PDB conversion"]
        
        subgraph "peptron.model"
            ConfigModule["config.py<br/>Configuration definitions"]
            ModelModules["Model architecture<br/>components"]
        end
        
        subgraph "peptron.modules.esm2"
            ESM2Config["config.py<br/>ESM2 configuration"]
            ESM2Data["data.py<br/>Data loading"]
            ESM2Model["model.py<br/>ESM2 model"]
            ESM2Tokenizer["tokenizer.py<br/>Sequence tokenization"]
        end
    end
    
    subgraph "dataprep Package"
        UnpackMMCIF["unpack_mmcif.py<br/>PDB processing"]
        PrepIDRome["prep_idrome.py<br/>IDRome processing"]
        ClusterChains["cluster_chains.py<br/>Sequence clustering"]
        AddMSA["add_msa_*_info.py<br/>MSA indexing"]
    end
    
    ConfigModule --> TrainModule
    ConfigModule --> InferModule
    
    ESM2Data --> TrainModule
    ESM2Tokenizer --> TrainModule
    ESM2Tokenizer --> InferModule
    
    InferModule --> PTToStructure
    
    UnpackMMCIF -.->|Prepares data for| TrainModule
    PrepIDRome -.->|Prepares data for| TrainModule
    ClusterChains -.->|Provides splits for| TrainModule
```

**Sources:** [peptron/train.py](), [peptron/infer.py](), [peptron/pt_to_structure.py](), [dataprep/unpack_mmcif.py](), [dataprep/prep_idrome.py]()

---

## Core Workflows

### Training Pipeline Architecture

The training workflow orchestrates data loading, model training, and checkpoint management through a hierarchical pipeline:

```mermaid
graph TD
    subgraph "Configuration Stage"
        TrainPy["peptron/train.py<br/>EXEC_CONFIG definition"]
        ConfigPy["peptron/model/config.py<br/>peptron_o_mixed"]
    end
    
    subgraph "Data Sources"
        PDBChains["splits/pdb_chains_msa.csv"]
        IDRomeChains["splits/IDRome_DB-train-msa.csv"]
        ValChains["splits/cameo2022_msa.csv"]
        Clusters["pdb_clusters<br/>40% similarity"]
    end
    
    subgraph "Data Loading"
        DataMixing["Dataset Probability Mixer<br/>30% PDB / 70% IDRome"]
        NPZLoader["NPZ File Loader"]
        MSALoader["MSA File Loader"]
    end
    
    subgraph "Model Training"
        NeMoTrainer["NeMo Trainer<br/>Distributed training"]
        ModelFreezing["Freezing Strategy<br/>encoder_frozen: True<br/>structure_frozen: False"]
    end
    
    subgraph "Output"
        ExperimentDir["experiment_dir/<br/>Checkpoints & logs"]
        WandB["Weights & Biases<br/>Experiment tracking"]
    end
    
    TrainPy --> ConfigPy
    ConfigPy --> DataMixing
    
    PDBChains --> DataMixing
    IDRomeChains --> DataMixing
    ValChains --> NeMoTrainer
    Clusters --> DataMixing
    
    DataMixing --> NPZLoader
    DataMixing --> MSALoader
    
    NPZLoader --> NeMoTrainer
    MSALoader --> NeMoTrainer
    ConfigPy --> ModelFreezing
    
    ModelFreezing --> NeMoTrainer
    
    NeMoTrainer --> ExperimentDir
    NeMoTrainer --> WandB
```

**Key Implementation Details:**

| Component | Configuration Parameter | Code Location |
|-----------|------------------------|---------------|
| Entry point | `EXEC_CONFIG` | [peptron/train.py:45-46]() |
| Data mixing | `dataset_prob_pdb`, `dataset_prob_idp` | [peptron/model/config.py:154-155]() |
| Model freezing | `encoder_frozen`, `structure_frozen` | [peptron/model/config.py:159-160]() |
| Training steps | `n_steps_train` | [peptron/model/config.py:123]() |
| Checkpointing | `experiment_dir`, `steps_to_save_ckpt` | [peptron/model/config.py:121,134]() |

**Sources:** [README.md:75-173](), [peptron/train.py](), [peptron/model/config.py:120-162]()

---

### Inference Pipeline Architecture

The inference workflow implements a three-stage pipeline for generating and post-processing protein structure ensembles:

```mermaid
graph LR
    subgraph "Stage 1: Configuration"
        InferPy["peptron/infer.py"]
        InferConfig["config.py<br/>peptron_o_inference_cueq"]
        CSVInput["sequences.csv<br/>name,seqres"]
        Checkpoint["PepTron checkpoint<br/>from Zenodo"]
    end
    
    subgraph "Stage 2: Model Inference"
        DiffusionModel["Diffusion Model<br/>samples: 10<br/>steps: 10"]
        TensorOutput["PyTorch Tensors<br/>Raw coordinates"]
    end
    
    subgraph "Stage 3: Structure Conversion"
        PTToStruct["peptron.pt_to_structure<br/>Parallel processing"]
        EnsemblePDB["results_path/ensembles/<br/>PDB files"]
    end
    
    subgraph "Stage 4: Post-Processing"
        FilterUnphysical["filter_unphysical_traj<br/>Physics validation"]
        PhysicalPDB["results_path/physical_ensembles/<br/>Filtered PDB files"]
    end
    
    InferPy --> InferConfig
    CSVInput --> DiffusionModel
    Checkpoint --> DiffusionModel
    InferConfig --> DiffusionModel
    
    DiffusionModel --> TensorOutput
    TensorOutput --> PTToStruct
    PTToStruct --> EnsemblePDB
    EnsemblePDB --> FilterUnphysical
    FilterUnphysical --> PhysicalPDB
```

**Key Implementation Details:**

| Stage | Configuration Parameter | Default Value | Purpose |
|-------|------------------------|---------------|---------|
| Model inference | `samples` | 10 | Number of ensemble conformations |
| Model inference | `steps` | 10 | Diffusion denoising steps |
| Model inference | `max_batch_size` | 1 | Parallel structure generation |
| Model inference | `num_gpus` | 1 | GPU allocation |
| Post-processing | `filter_unphysical_traj` | Optional | Remove invalid structures |

**Sources:** [README.md:37-73](), [README.md:177-190](), [peptron/infer.py:43-46](), [run_peptron_infer.sh]()

---

## Runtime Environment

### Containerization Strategy

PepTron operates exclusively within a Docker container to ensure reproducible execution across different hardware and software environments. The container encapsulates all dependencies, including the NVIDIA BioNeMo framework and GPU drivers.

```mermaid
graph TB
    subgraph "Base Layer"
        BioNeMo["NVIDIA BioNeMo 2.3<br/>nvcr.io/nvidia/clara/bionemo-framework"]
        CUDA["CUDA 12 + GPU Drivers"]
    end
    
    subgraph "Dependency Layer"
        OpenFold["OpenFold<br/>nv_upstream_trt_cuequivariance"]
        Triton["Triton 3.3.0<br/>GPU kernel optimization"]
        CuEq["cuequivariance-torch 0.6.1<br/>Equivariant operations"]
        Scientific["Biopython, MDTraj, ModelCIF"]
        ML["PyTorch, NeMo, Lightning"]
    end
    
    subgraph "Application Layer"
        PepTronCode["PepTron Source Code<br/>/workspace/peptron"]
        Scripts["Shell Scripts<br/>run_peptron_*.sh"]
    end
    
    subgraph "Runtime"
        Container["Docker Container<br/>--gpus all"]
        GPU["GPU Resources<br/>NVIDIA GPUs"]
    end
    
    BioNeMo --> OpenFold
    CUDA --> BioNeMo
    
    OpenFold --> PepTronCode
    Triton --> PepTronCode
    CuEq --> PepTronCode
    Scientific --> PepTronCode
    ML --> PepTronCode
    
    PepTronCode --> Container
    Scripts --> Container
    GPU --> Container
```

**Container Build Process:**

The [Dockerfile:1-50]() defines the multi-stage build:

1. **Base image:** NVIDIA BioNeMo Framework 2.3 (`nvcr.io/nvidia/clara/bionemo-framework:2.3`)
2. **OpenFold installation:** Custom fork with TensorRT and cuequivariance integration
3. **Dependency installation:** Triton 3.3.0, cuequivariance-torch 0.6.1, scientific libraries
4. **Source code mounting:** `/workspace/peptron` directory

**Execution Commands:**

```bash
# Build container
docker build -t peptron:latest .

# Run with GPU access
docker run --gpus all -it --rm peptron:latest
```

**Sources:** [README.md:14-26](), [Dockerfile]()

---

## Key Design Decisions

### 1. Centralized Configuration Management

All training and inference parameters are centralized in [peptron/model/config.py](), with specific configuration profiles accessed by name:

- `peptron_o_mixed`: Training configuration for mixed PDB + IDRome-o data
- `peptron_o_inference_cueq`: Inference configuration with cuequivariance backend

This design allows:
- Version-controlled parameter tracking
- Reproducible experiment configuration
- Easy switching between training and inference modes
- Consistent parameter naming across workflows

**Sources:** [README.md:108-113](), [README.md:175-199](), [peptron/model/config.py]()

---

### 2. Two-Stage Training Methodology

PepTron implements a curriculum learning approach with distinct training stages:

| Stage | Checkpoint | Training Data | Purpose |
|-------|-----------|---------------|---------|
| Pre-training | `PepTron-base` | PDB (structured proteins) | Learn folded protein structure prediction |
| Fine-tuning | `PepTron` | 30% PDB + 70% IDRome-o | Extend to disordered proteins and full proteome |

The fine-tuning stage employs transfer learning with selective freezing:
- `encoder_frozen: True` - ESM2-based sequence encoder remains fixed
- `structure_frozen: False` - Structure prediction head is trainable

This strategy enables the model to leverage pre-trained structural knowledge while adapting to disordered protein ensembles.

**Sources:** [README.md:28-34](), [README.md:159-161]()

---

### 3. Multi-Dataset Probabilistic Mixing

Training data is sampled from multiple sources using configurable probabilities:

```python
"dataset_prob_pdb": 0.3,  # 30% PDB structured proteins
"dataset_prob_idp": 0.7,  # 70% IDRome-o disordered proteins
```

This probabilistic mixing ensures:
- Balanced representation of protein disorder spectrum
- Controlled exposure to structured vs. disordered conformations
- Flexibility to adjust training distribution based on application needs

The mixing strategy is implemented at the dataset level, with temporal clustering used for train/validation splitting to prevent data leakage ([README.md:156-157]()).

**Sources:** [README.md:154-157]()

---

### 4. Modular Data Preparation Pipeline

Data preparation is deliberately separated from training and inference workflows. The [dataprep/]() package contains standalone scripts for:

- PDB mmCIF file processing ([dataprep/unpack_mmcif.py]())
- IDRome-o trajectory preprocessing ([dataprep/prep_idrome.py]())
- Sequence clustering ([dataprep/cluster_chains.py]())
- MSA generation and indexing ([dataprep/add_msa_*_info.py]())

This modular design allows:
- Data preparation as a one-time preprocessing step
- Independent updates to data sources without code changes
- Parallel processing for large-scale datasets
- Reusable data artifacts across multiple training runs

**Sources:** [README.md:77-106]()

---

### 5. GPU Memory Management Strategy

The system implements multiple strategies for managing GPU memory constraints:

**Training:**
- `micro_batch_size`: Per-GPU batch size (default: 8)
- `accumulate_grad_batches`: Gradient accumulation for effective larger batches
- `crop_size`: Sequence length cropping for memory efficiency
- `tensor_model_parallel_size`: Model parallelism across GPUs

**Inference:**
- `max_batch_size`: Parallel ensemble generation (default: 1, adjustable based on sequence length)
- `num_gpus`: Explicit GPU allocation (must be ≤ number of sequences)

The default conservative settings (`micro_batch_size=1`, `max_batch_size=1`) prevent out-of-memory errors, with documentation encouraging users to increase based on their hardware capabilities.

**Sources:** [README.md:186-190](), [README.md:212-215](), [peptron/model/config.py:130-133]()

---

### 6. Docker-First Deployment

The system requires Docker execution rather than supporting native installation. This design decision ensures:

- **Reproducibility:** Identical execution environment across development, training, and inference
- **Dependency isolation:** Complex NVIDIA BioNeMo and OpenFold dependencies are pre-configured
- **GPU compatibility:** Automatic CUDA and driver compatibility through NVIDIA base images
- **Version control:** Container tags lock specific dependency versions

The [Dockerfile]() uses NVIDIA's official BioNeMo 2.3 image as the base, providing pre-optimized GPU libraries and frameworks.

**Sources:** [README.md:14-26](), [Dockerfile]()

---

## Component Interactions

### Training Execution Flow

The following sequence diagram illustrates the interaction between components during a training run:

```mermaid
sequenceDiagram
    participant Shell as run_peptron_train.sh
    participant Train as peptron.train
    participant Config as config.py
    participant DataLoader as Data Loading
    participant NeMo as NeMo Trainer
    participant WandB as Weights & Biases
    participant Disk as Checkpoint Storage
    
    Shell->>Train: Execute with config flag
    Train->>Config: Load peptron_o_mixed
    Config-->>Train: Return configuration dict
    
    Train->>DataLoader: Initialize datasets
    DataLoader->>DataLoader: Load pdb_chains_msa.csv
    DataLoader->>DataLoader: Load IDRome_DB-train-msa.csv
    DataLoader->>DataLoader: Apply dataset_prob mixing
    DataLoader-->>Train: Dataset iterators
    
    Train->>NeMo: Initialize trainer
    Train->>NeMo: Start training loop
    
    loop Every training step
        NeMo->>DataLoader: Request batch
        DataLoader-->>NeMo: Mixed batch data
        NeMo->>NeMo: Forward pass
        NeMo->>NeMo: Backward pass
        NeMo->>WandB: Log metrics
    end
    
    loop Every val_check_interval
        NeMo->>DataLoader: Request validation batch
        DataLoader-->>NeMo: Validation data
        NeMo->>NeMo: Validation forward pass
        NeMo->>WandB: Log validation metrics
    end
    
    loop Every steps_to_save_ckpt
        NeMo->>Disk: Save checkpoint
    end
    
    NeMo-->>Train: Training complete
    Train-->>Shell: Exit
```

**Sources:** [README.md:165-173](), [peptron/train.py](), [run_peptron_train.sh]()

---

### Inference Execution Flow

The following sequence diagram shows the interaction between components during inference:

```mermaid
sequenceDiagram
    participant Shell as run_peptron_infer.sh
    participant Infer as peptron.infer
    participant Config as config.py
    participant Model as Diffusion Model
    participant Convert as pt_to_structure
    participant Filter as filter_unphysical_traj
    participant Disk as File System
    
    Shell->>Infer: Execute with paths
    Infer->>Config: Load peptron_o_inference_cueq
    Config-->>Infer: Return inference config
    
    Infer->>Disk: Read sequences.csv
    Disk-->>Infer: Sequence data
    
    Infer->>Model: Load PepTron checkpoint
    Model-->>Infer: Model ready
    
    loop For each sequence
        Infer->>Model: Generate ensemble
        Model->>Model: Diffusion sampling (steps iterations)
        Model-->>Infer: PyTorch tensors (samples count)
    end
    
    Infer->>Convert: Convert tensors to PDB
    Convert->>Convert: Parallel processing
    Convert->>Disk: Write ensembles/*.pdb
    Convert-->>Infer: Conversion complete
    
    Infer->>Filter: Apply physics filter (optional)
    Filter->>Disk: Read ensembles/*.pdb
    Filter->>Filter: Validate structures
    Filter->>Disk: Write physical_ensembles/*.pdb
    Filter-->>Infer: Filtering complete
    
    Infer-->>Shell: Exit
```

**Sources:** [README.md:37-73](), [peptron/infer.py](), [run_peptron_infer.sh]()

---

## Summary

PepTron's architecture achieves flexibility and reproducibility through:

1. **Dual-mode design** with separate training and inference entry points
2. **Centralized configuration** enabling version-controlled experiment management
3. **Modular data preparation** decoupled from model execution
4. **Containerized runtime** ensuring consistent execution environments
5. **Transfer learning strategy** with curriculum-based checkpoint progression
6. **Multi-dataset mixing** for comprehensive proteome coverage
7. **GPU memory optimization** with configurable parallelism and batching

The system leverages NVIDIA BioNeMo and NeMo frameworks for distributed training, while maintaining a clear separation between data preparation ([Data Preparation Pipeline](#4)), model training ([Training](#5)), and inference ([Inference](#6)) workflows.

**Sources:** [README.md:1-263]()

---