# Installation and Environment Setup

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.gitignore](.gitignore)
- [Dockerfile](Dockerfile)
- [README.md](README.md)

</details>



This page provides detailed instructions for setting up the PepTron development and execution environment. The installation process is containerized using Docker to ensure reproducibility and proper configuration of all dependencies. For information about running inference after installation, see [Quick Start: Running Inference](#2.2). For training configuration, see [Training Configuration](#5.1).

## Purpose and Scope

This document covers:
- Hardware and software prerequisites
- Docker container build process
- Base environment components (NVIDIA BioNeMo Framework)
- Critical dependencies and version requirements
- Container execution and GPU access
- Installation verification procedures

This page does **not** cover data preparation (see [Data Preparation Pipeline](#4)), model checkpoints (see [Model Checkpoints](#3.2)), or execution of training or inference workflows.

## Prerequisites

### Hardware Requirements

| Component | Requirement | Notes |
|-----------|-------------|-------|
| **GPU** | NVIDIA GPU with CUDA capability | Required for training and inference |
| **GPU Memory** | ≥16 GB recommended | Minimum depends on sequence length and batch size |
| **CUDA Version** | CUDA 12.x compatible | Provided by base container |
| **Disk Space** | ≥50 GB | For container, dependencies, and workspace |

### Software Requirements

| Component | Version | Purpose |
|-----------|---------|---------|
| **Docker** | ≥20.10 | Container runtime |
| **NVIDIA Container Toolkit** | Latest | GPU access in containers |
| **Git** | Any recent version | Repository cloning |
| **Git LFS** | Latest | Large file support |

**Sources:** [README.md:14-26](), [Dockerfile:1-45]()

## Environment Architecture

```mermaid
graph TB
    subgraph Hardware["Hardware Layer"]
        GPU["NVIDIA GPU<br/>(CUDA 12.x)"]
        CPU["CPU & Memory"]
        Storage["Disk Storage"]
    end
    
    subgraph Docker["Docker Container Layer"]
        BaseImage["nvcr.io/nvidia/clara/<br/>bionemo-framework:2.3"]
        ContainerRuntime["Docker Runtime<br/>--gpus all"]
    end
    
    subgraph Base["BioNeMo Base Environment"]
        PyTorch["PyTorch"]
        NeMo["NVIDIA NeMo"]
        Lightning["PyTorch Lightning"]
        CUDALibs["CUDA Libraries"]
    end
    
    subgraph OpenFold["OpenFold Integration"]
        OFRepo["OpenFold Repository<br/>nv_upstream_trt_cuequivariance"]
        OFCode["/openfold2/<br/>PYTHONPATH"]
    end
    
    subgraph CoreDeps["Core Dependencies"]
        Triton["triton==3.3.0<br/>GPU Kernels"]
        CuEq["cuequivariance_torch==0.6.1<br/>cuequivariance-ops-torch-cu12==0.6.1"]
        UV["uv<br/>Package Manager"]
    end
    
    subgraph SciDeps["Scientific Libraries"]
        BioPython["biopython==1.85"]
        MDTraj["mdtraj==1.11.0"]
        ModelCIF["modelcif==1.5"]
        MLCollections["ml_collections==1.1.0"]
        BioNeMoMoco["bionemo-moco==0.0.2.2"]
    end
    
    subgraph PepTron["PepTron Application"]
        TrainModule["peptron/train.py"]
        InferModule["peptron/infer.py"]
        ConfigModule["peptron/model/config.py"]
    end
    
    GPU --> ContainerRuntime
    CPU --> ContainerRuntime
    Storage --> ContainerRuntime
    
    ContainerRuntime --> BaseImage
    BaseImage --> Base
    Base --> OpenFold
    OpenFold --> OFRepo
    OFRepo --> OFCode
    
    Base --> CoreDeps
    CoreDeps --> SciDeps
    
    OFCode --> PepTron
    SciDeps --> PepTron
    CoreDeps --> PepTron
```

**Diagram: Environment Layer Architecture** - Shows the hierarchical structure from hardware through Docker to the application layer, illustrating dependencies between components.

**Sources:** [Dockerfile:1-45](), [README.md:14-26]()

## Docker Container Build Process

### Overview

PepTron uses a multi-stage Docker build process that extends the NVIDIA BioNeMo Framework 2.3 base image with specialized dependencies for protein structure prediction.

```mermaid
graph TD
    Start["Start Build Process"]
    
    BaseImage["Pull Base Image<br/>bionemo-framework:2.3"]
    
    SysPackages["Install System Packages<br/>build-essential, ninja-build<br/>git, git-lfs, wget, openssh-client"]
    
    CloneOF["Clone OpenFold<br/>git clone -b nv_upstream_trt_cuequivariance<br/>github.com/borisfom/openfold.git"]
    
    SetPythonPath["Set Environment<br/>PYTHONPATH=/openfold2"]
    
    InstallUV["Install uv<br/>pip install uv"]
    
    UninstallTriton["Uninstall Existing Triton<br/>pip uninstall -y triton pynvml"]
    
    InstallTriton["Install Triton 3.3.0<br/>pip install triton==3.3.0<br/>pip install nvidia-ml-py"]
    
    InstallCuEq["Install cuEquivariance<br/>cuequivariance_torch==0.6.1<br/>cuequivariance-ops-torch-cu12==0.6.1"]
    
    InstallOF["Install OpenFold Dependencies<br/>uv pip install -e ."]
    
    InstallSci["Install Scientific Libraries<br/>biopython, mdtraj, modelcif<br/>ml_collections, bionemo-moco"]
    
    CreateInit["Create __init__.py<br/>touch /openfold2/openfold/__init__.py"]
    
    DownloadStereo["Download stereo_chemical_props.txt<br/>from OpenStructure repository"]
    
    Verify["Verify Installation<br/>python -c 'import openfold'"]
    
    Complete["Build Complete<br/>CMD /bin/bash"]
    
    Start --> BaseImage
    BaseImage --> SysPackages
    SysPackages --> CloneOF
    CloneOF --> SetPythonPath
    SetPythonPath --> InstallUV
    InstallUV --> UninstallTriton
    UninstallTriton --> InstallTriton
    InstallTriton --> InstallCuEq
    InstallCuEq --> InstallOF
    InstallOF --> InstallSci
    InstallSci --> CreateInit
    CreateInit --> DownloadStereo
    DownloadStereo --> Verify
    Verify --> Complete
```

**Diagram: Docker Build Process Flow** - Sequential steps executed during `docker build`, showing critical dependencies and their installation order.

**Sources:** [Dockerfile:1-45]()

### Step-by-Step Build Instructions

#### 1. Clone the Repository

```bash
git clone https://github.com/PeptoneLtd/peptron.git
cd peptron
```

The repository contains the `Dockerfile` and all application code required for building the container.

**Sources:** [README.md:17-19]()

#### 2. Build the Docker Container

```bash
docker build -t peptron:latest .
```

This command:
- Uses the `Dockerfile` in the current directory
- Tags the resulting image as `peptron:latest`
- Executes all build stages sequentially (see diagram above)

**Build Time:** The initial build typically takes 15-30 minutes depending on network speed and system performance. Subsequent builds use Docker's layer caching for faster execution.

**Sources:** [README.md:22]()

#### 3. Run the Container

```bash
docker run --gpus all -it --rm peptron:latest
```

**Command Breakdown:**

| Flag | Purpose |
|------|---------|
| `--gpus all` | Exposes all NVIDIA GPUs to the container |
| `-it` | Interactive terminal with TTY allocation |
| `--rm` | Automatically removes container on exit |
| `peptron:latest` | Image name and tag to run |

The container starts with a bash shell at `/openfold2` working directory.

**Sources:** [README.md:25]()

#### 4. Run with Volume Mounts (Recommended for Production)

```bash
docker run --gpus all -it --rm \
  -v /path/to/data:/data \
  -v /path/to/checkpoints:/checkpoints \
  -v /path/to/results:/results \
  peptron:latest
```

Volume mounts allow:
- Access to local datasets without copying into container
- Persistent storage of checkpoints and results
- Easier data management and workflow integration

**Sources:** [README.md:24-26]()

## Critical Dependencies

### Base Framework: NVIDIA BioNeMo 2.3

The foundation of the PepTron environment is the BioNeMo Framework, which provides:

| Component | Description |
|-----------|-------------|
| **PyTorch** | Deep learning framework with GPU acceleration |
| **NVIDIA NeMo** | Framework for conversational AI, adapted for protein models |
| **PyTorch Lightning** | High-level training orchestration |
| **CUDA Toolkit** | GPU computing platform and APIs |
| **cuDNN** | GPU-accelerated deep neural network library |

**Base Image:** `nvcr.io/nvidia/clara/bionemo-framework:2.3`

**Sources:** [Dockerfile:2]()

### OpenFold Integration

PepTron integrates a specialized fork of OpenFold with TensorRT and cuequivariance support.

| Attribute | Value |
|-----------|-------|
| **Repository** | `github.com/borisfom/openfold.git` |
| **Branch** | `nv_upstream_trt_cuequivariance` |
| **Installation Path** | `/openfold2` |
| **PYTHONPATH** | `/openfold2` |

The OpenFold integration provides protein structure modeling primitives and is installed in editable mode (`-e .`) for development flexibility.

**Sources:** [Dockerfile:16-20](), [Dockerfile:35]()

### GPU Acceleration Libraries

#### Triton

**Version:** `3.3.0`

Triton is a language and compiler for writing highly efficient custom deep-learning primitives. Version 3.3.0 is explicitly required due to compatibility constraints with cuequivariance.

**Installation:** [Dockerfile:25-27]()

**Note:** Pre-existing Triton installations are explicitly removed before installing the required version to prevent version conflicts.

**Sources:** [Dockerfile:25-27]()

#### cuEquivariance

**Versions:**
- `cuequivariance_torch==0.6.1`
- `cuequivariance-ops-torch-cu12==0.6.1`

cuEquivariance provides GPU-accelerated equivariant neural network operations, essential for PepTron's SE(3)-equivariant architecture. The `ops` package contains CUDA 12-compiled operations.

**Dependency:** Requires `nvidia-ml-py` (replacement for deprecated `pynvml`) for GPU monitoring.

**Sources:** [Dockerfile:29-31]()

### Scientific Python Libraries

| Library | Version | Purpose |
|---------|---------|---------|
| **biopython** | 1.85 | Biological sequence and structure I/O |
| **mdtraj** | 1.11.0 | Molecular dynamics trajectory analysis |
| **modelcif** | 1.5 | mmCIF file format support |
| **ml_collections** | 1.1.0 | Configuration management utilities |
| **bionemo-moco** | 0.0.2.2 | BioNeMo model configuration objects |

**Installation Method:** Installed via `uv pip install` for faster dependency resolution.

**Sources:** [Dockerfile:36]()

### System-Level Dependencies

System packages installed via `apt-get`:

| Package | Purpose |
|---------|---------|
| `build-essential` | C/C++ compilation tools (gcc, g++, make) |
| `ninja-build` | Fast build system for C++ projects |
| `git` | Version control system |
| `git-lfs` | Large file storage extension for Git |
| `wget` | File download utility |
| `openssh-client` | SSH client for remote operations |

**Sources:** [Dockerfile:6-14]()

## Python Path Configuration

```mermaid
graph LR
    subgraph PythonPaths["PYTHONPATH Components"]
        OpenFold["/openfold2"]
        OpenFoldPackage["/openfold2/openfold"]
        System["System site-packages"]
    end
    
    subgraph ImportResolution["Import Resolution Order"]
        Import1["import openfold"]
        Import2["import peptron"]
        Import3["import bionemo"]
    end
    
    OpenFold --> Import1
    OpenFoldPackage --> Import1
    OpenFold --> Import2
    System --> Import3
    
    Import1 -.->|"resolves to"| OpenFoldMod["/openfold2/openfold/__init__.py"]
    Import2 -.->|"resolves to"| PepTronMod["/openfold2/peptron/"]
    Import3 -.->|"resolves to"| BioNeMoMod["site-packages/bionemo/"]
```

**Diagram: Python Import Path Resolution** - Shows how PYTHONPATH is configured to prioritize OpenFold and PepTron modules.

Key Configuration:
- Environment variable `PYTHONPATH` is set to `/openfold2` in [Dockerfile:18]()
- Working directory is set to `/openfold2` in [Dockerfile:20]()
- Empty `__init__.py` created at `/openfold2/openfold/__init__.py` in [Dockerfile:37]()

**Sources:** [Dockerfile:18](), [Dockerfile:20](), [Dockerfile:37]()

## Resource Files

PepTron requires the `stereo_chemical_props.txt` file for structural validation:

**Source:** OpenStructure repository (Swiss Institute of Bioinformatics)  
**Destination:** `/openfold2/openfold/resources/stereo_chemical_props.txt`  
**Download URL:** `https://git.scicore.unibas.ch/schwede/openstructure/-/raw/7102c63615b64735c4941278d92b554ec94415f8/modules/mol/alg/src/stereo_chemical_props.txt`

This file is automatically downloaded during the Docker build process.

**Sources:** [Dockerfile:39-40]()

## Installation Verification

### Verify Python Environment

After entering the container, verify the installation:

```bash
# Check Python path configuration
python -c "import sys; print(sys.path)"

# Verify OpenFold import
python -c "import openfold; print(openfold.__file__)"

# Verify PepTron modules
python -c "import peptron"

# Verify cuequivariance
python -c "import cuequivariance_torch"

# Check GPU availability
python -c "import torch; print(f'GPUs: {torch.cuda.device_count()}')"
```

**Expected Output:**
- Python path should include `/openfold2`
- OpenFold should resolve to `/openfold2/openfold/__init__.py`
- No import errors for peptron or cuequivariance_torch
- GPU count should match host system GPUs

**Sources:** [Dockerfile:42-43]()

### Verify GPU Access

```bash
nvidia-smi
```

This command should display GPU information, driver version, and CUDA version. If this fails, verify that:
1. NVIDIA drivers are installed on the host system
2. NVIDIA Container Toolkit is installed
3. `--gpus all` flag was used when starting the container

### Directory Structure Check

```bash
ls -la /openfold2/
```

**Expected Directories:**
- `openfold/` - OpenFold package
- `peptron/` - PepTron application code
- `dataprep/` - Data preparation scripts
- `splits/` - Dataset split definitions
- `scripts/` - Utility scripts

**Sources:** [Dockerfile:20](), [README.md:17-19]()

## Troubleshooting

### Common Installation Issues

#### Issue: Docker Build Fails at Git Clone Step

**Symptoms:** Error message about Git LFS or repository access

**Solution:**
```bash
# Ensure Git LFS is installed on the host
git lfs install

# If behind a proxy, configure Git
git config --global http.proxy http://proxy.example.com:8080
```

**Sources:** [Dockerfile:16-17]()

#### Issue: cuEquivariance Import Errors

**Symptoms:** `ImportError: cannot import name 'cuequivariance_torch'` or TorchDynamo warnings

**Solution:** These errors typically resolve after a container restart. TorchDynamo warnings can be safely ignored as they don't affect functionality.

**Note:** The README explicitly mentions discarding TorchDynamo warnings at [README.md:216]().

**Sources:** [README.md:216](), [Dockerfile:29-31]()

#### Issue: CUDA Out of Memory During Build

**Symptoms:** Docker build process crashes with memory allocation errors

**Solution:**
```bash
# Increase Docker memory allocation in Docker Desktop settings
# Or add --memory flag
docker build --memory=16g -t peptron:latest .
```

#### Issue: Container Cannot Access GPU

**Symptoms:** `torch.cuda.device_count()` returns 0

**Solution:**
```bash
# Verify NVIDIA Container Toolkit installation
nvidia-ctk --version

# Check Docker daemon configuration
cat /etc/docker/daemon.json
# Should contain:
# {
#   "runtimes": {
#     "nvidia": {
#       "path": "nvidia-container-runtime",
#       "runtimeArgs": []
#     }
#   }
# }

# Restart Docker daemon
sudo systemctl restart docker
```

**Sources:** [README.md:25]()

#### Issue: Missing stereo_chemical_props.txt

**Symptoms:** Error about missing resource file during structure validation

**Solution:** The file should be automatically downloaded during build. If missing, manually download:
```bash
cd /openfold2/openfold/resources/
wget https://git.scicore.unibas.ch/schwede/openstructure/-/raw/7102c63615b64735c4941278d92b554ec94415f8/modules/mol/alg/src/stereo_chemical_props.txt
```

**Sources:** [Dockerfile:39-40]()

### Build Optimization Tips

**Layer Caching:** Docker caches build layers. To maximize cache efficiency:
- Make code changes after dependency installation
- Avoid modifying early Dockerfile lines unless necessary

**Parallel Builds:** The `ninja-build` package enables parallel compilation of C++ extensions, significantly reducing build time.

**Space Management:** After successful build, clean up Docker build cache:
```bash
docker builder prune
```

**Sources:** [Dockerfile:9]()

## Next Steps

After successful installation:

1. **Download Pre-trained Checkpoints:** See [Model Checkpoints](#3.2) for checkpoint information
2. **Run Quick Start Inference:** Follow [Quick Start: Running Inference](#2.2) to generate your first protein structures
3. **Prepare Training Data:** If training from scratch, proceed to [Data Preparation Pipeline](#4)
4. **Configure Inference/Training:** Review [Configuration System](#3.1) for parameter customization

**Sources:** [README.md:28-34](), [README.md:35-73]()

---