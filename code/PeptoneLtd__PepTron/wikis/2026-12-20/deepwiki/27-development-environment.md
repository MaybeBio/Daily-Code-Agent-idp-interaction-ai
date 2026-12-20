# Development Environment

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.gitignore](.gitignore)
- [CONTRIBUTING.md](CONTRIBUTING.md)
- [Dockerfile](Dockerfile)

</details>



## Purpose and Scope

This page documents how to set up a development environment for contributing to PepTron. It covers the Docker-based containerized environment, all required dependencies, development tools, and the process of building and running the development container.

For general installation and usage instructions, see [Installation and Environment Setup](#2.1). For the contribution process (branching, testing, pull requests), see [Contribution Guidelines](#9.2).

---

## Overview

PepTron development uses a containerized environment built on NVIDIA BioNeMo Framework 2.3. This approach ensures:

- **Reproducibility**: All developers work with identical dependencies and configurations
- **GPU Support**: Pre-configured CUDA 12 and GPU drivers
- **Dependency Management**: Complex dependencies (OpenFold, Triton, cuequivariance) are pre-built
- **Isolation**: Development work does not interfere with host system packages

The entire development environment is defined in a single Dockerfile that orchestrates multiple installation stages.

**Sources**: [Dockerfile:1-45](), [CONTRIBUTING.md:18-24]()

---

## Docker-Based Environment Architecture

### Base Image and Layers

```mermaid
graph TB
    BaseImage["nvcr.io/nvidia/clara/bionemo-framework:2.3"]
    SystemPackages["System Packages<br/>build-essential, ninja-build, git, git-lfs, wget, openssh-client"]
    OpenFoldRepo["OpenFold Repository<br/>Branch: nv_upstream_trt_cuequivariance"]
    PythonDeps["Python Dependencies<br/>Triton 3.3.0, cuequivariance 0.6.1, OpenFold packages"]
    Resources["Additional Resources<br/>stereo_chemical_props.txt"]
    
    BaseImage --> SystemPackages
    SystemPackages --> OpenFoldRepo
    OpenFoldRepo --> PythonDeps
    PythonDeps --> Resources
    
    BaseImage -.->|"Provides"| CUDA["CUDA 12 + GPU Drivers"]
    BaseImage -.->|"Provides"| PyTorch["PyTorch + NeMo"]
    BaseImage -.->|"Provides"| Python38["Python 3.8+ Environment"]
```

**Sources**: [Dockerfile:1-45]()

---

### Dockerfile Build Stages

The development environment is constructed through a sequential build process:

| Stage | Lines | Purpose | Key Operations |
|-------|-------|---------|----------------|
| **Base Setup** | [Dockerfile:1-4]() | Import BioNeMo framework, switch to root | `FROM`, `USER root` |
| **System Dependencies** | [Dockerfile:5-14]() | Install build tools and utilities | `apt-get install build-essential ninja-build git git-lfs wget openssh-client` |
| **OpenFold Clone** | [Dockerfile:15-20]() | Clone specific OpenFold branch, set PYTHONPATH | `git clone -b nv_upstream_trt_cuequivariance` |
| **UV Installer** | [Dockerfile:21-22]() | Install fast Python package manager | `pip install uv` |
| **Triton Replacement** | [Dockerfile:23-28]() | Uninstall old Triton, install 3.3.0 | `pip uninstall -y triton && pip install triton==3.3.0` |
| **cuequivariance** | [Dockerfile:29-31]() | Install equivariant neural network library | `pip install cuequivariance_torch==0.6.1` |
| **Python Packages** | [Dockerfile:32-36]() | Install all Python dependencies | `uv pip install` with multiple packages |
| **Resources** | [Dockerfile:38-40]() | Download stereo chemical properties file | `wget stereo_chemical_props.txt` |
| **Verification** | [Dockerfile:41-43]() | Verify imports work correctly | `python -c "import openfold"` |

**Sources**: [Dockerfile:1-45]()

---

## Core Dependencies

### System-Level Packages

```mermaid
graph LR
    subgraph "Build Tools"
        BuildEssential["build-essential<br/>gcc, g++, make"]
        Ninja["ninja-build<br/>Fast build system"]
    end
    
    subgraph "Version Control"
        Git["git<br/>Source control"]
        GitLFS["git-lfs<br/>Large file storage"]
    end
    
    subgraph "Utilities"
        Wget["wget<br/>File downloads"]
        SSH["openssh-client<br/>SSH operations"]
    end
    
    BuildEssential --> Compilation["C/C++ Extension<br/>Compilation"]
    Ninja --> Compilation
    Git --> OpenFoldClone["OpenFold Repository<br/>Clone Operations"]
    GitLFS --> OpenFoldClone
    Wget --> Resources["Resource Downloads"]
```

**Sources**: [Dockerfile:6-13]()

---

### OpenFold Integration

PepTron depends on a specific fork and branch of OpenFold:

- **Repository**: `https://github.com/borisfom/openfold.git`
- **Branch**: `nv_upstream_trt_cuequivariance`
- **Clone Location**: `/openfold2`
- **PYTHONPATH**: Set to `/openfold2` [Dockerfile:18]()

This branch includes:
- TensorRT integration for inference optimization
- cuequivariance support for equivariant operations
- NVIDIA-specific optimizations

**Installation Steps**:
1. Initialize Git LFS [Dockerfile:16]()
2. Clone single branch [Dockerfile:17]()
3. Set PYTHONPATH environment variable [Dockerfile:18]()
4. Install OpenFold in editable mode [Dockerfile:35]()
5. Create `__init__.py` marker file [Dockerfile:37]()

**Sources**: [Dockerfile:15-37]()

---

### Python Dependencies

#### Critical Version Constraints

```mermaid
graph TB
    subgraph "Package Manager"
        UV["uv<br/>Fast pip alternative"]
    end
    
    subgraph "GPU Kernels"
        Triton["triton==3.3.0<br/>GPU optimization"]
        NVML["nvidia-ml-py<br/>GPU monitoring"]
    end
    
    subgraph "Equivariant Operations"
        CuEqTorch["cuequivariance_torch==0.6.1<br/>PyTorch integration"]
        CuEqOps["cuequivariance-ops-torch-cu12==0.6.1<br/>CUDA 12 ops"]
    end
    
    subgraph "Scientific Libraries"
        BioPython["biopython==1.85<br/>Biological structures"]
        MDTraj["mdtraj==1.11.0<br/>Trajectory analysis"]
        ModelCIF["modelcif==1.5<br/>mmCIF format"]
        MLCollections["ml_collections==1.1.0<br/>Config management"]
        BioNeMoMoCo["bionemo-moco==0.0.2.2<br/>NeMo integration"]
    end
    
    UV --> Triton
    UV --> NVML
    UV --> CuEqTorch
    UV --> CuEqOps
    UV --> BioPython
    UV --> MDTraj
    UV --> ModelCIF
    UV --> MLCollections
    UV --> BioNeMoMoCo
```

#### Installation Sequence

The order of installation is critical due to dependency conflicts:

1. **Uninstall conflicts**: Remove old `triton` and `pynvml` [Dockerfile:25-26]()
2. **Install Triton 3.3.0**: Required version for CUDA kernel compatibility [Dockerfile:27]()
3. **Install nvidia-ml-py**: Modern replacement for deprecated pynvml [Dockerfile:28]()
4. **Install cuequivariance**: Core library for equivariant operations [Dockerfile:30-31]()
5. **Install base packages**: pip, wheel, setuptools [Dockerfile:33-34]()
6. **Install OpenFold**: Editable install with `--no-build-isolation` [Dockerfile:35]()
7. **Install scientific packages**: Biopython, MDTraj, ModelCIF, etc. [Dockerfile:36]()

**Sources**: [Dockerfile:21-36]()

---

### Additional Resources

The development environment downloads external resource files:

| Resource | Source | Destination | Purpose |
|----------|--------|-------------|---------|
| `stereo_chemical_props.txt` | OpenStructure GitLab | `/openfold2/openfold/resources/` | Stereochemical validation parameters |

**Download Command**:
```bash
wget https://git.scicore.unibas.ch/schwede/openstructure/-/raw/7102c63615b64735c4941278d92b554ec94415f8/modules/mol/alg/src/stereo_chemical_props.txt
```

**Sources**: [Dockerfile:39-40]()

---

## Development Tools and Configuration

### Version Control Exclusions

The `.gitignore` file defines what development artifacts are excluded from version control:

```mermaid
graph TB
    subgraph "Python Artifacts"
        PyCache["__pycache__/<br/>*.pyc, *.pyo"]
        Eggs["*.egg-info/<br/>dist/, build/"]
    end
    
    subgraph "Development Directories"
        Workdir["workdir/<br/>Experiment outputs"]
        Logs["logs/, wandb/<br/>Training logs"]
        VSCode[".vscode/<br/>Editor config"]
    end
    
    subgraph "Test Artifacts"
        Coverage[".coverage, .pytest_cache/<br/>Test outputs"]
        Hypothesis[".hypothesis/<br/>Property tests"]
    end
    
    subgraph "Environment Files"
        Venv[".venv/, venv/, ENV/<br/>Virtual environments"]
        ENV[".env<br/>Environment variables"]
    end
    
    subgraph "Project Outputs"
        JSON["*.json<br/>Result files"]
        PNG["*.png<br/>Visualizations"]
        Checkpoints["*.pt<br/>Model checkpoints"]
    end
```

**Key Exclusions**:
- **Experiment outputs**: `workdir/`, `logs/`, `wandb/` [.gitignore:166-169]()
- **IDE configurations**: `.vscode/`, `.idea/` [.gitignore:179,162]()
- **Data files**: `*.json`, `*.png` [.gitignore:180-181]()
- **Environment files**: `.env`, `venv/`, `ENV/` [.gitignore:125-131]()
- **Python artifacts**: `__pycache__/`, `*.egg-info/` [.gitignore:1-27]()

**Sources**: [.gitignore:1-183]()

---

## Building the Development Container

### Build Command

```bash
docker build -t peptron:latest .
```

This command:
- Reads the `Dockerfile` in the current directory
- Executes all build stages sequentially
- Tags the resulting image as `peptron:latest`
- Caches intermediate layers for faster rebuilds

**Build Time**: Initial build takes approximately 15-30 minutes depending on network speed and hardware.

**Sources**: [CONTRIBUTING.md:22]()

---

### Running the Development Container

#### Basic Interactive Shell

```bash
docker run --gpus all -it --rm -v $(pwd):/workspace peptron:latest
```

**Parameter Breakdown**:
- `--gpus all`: Expose all GPU devices to the container
- `-it`: Interactive terminal with TTY
- `--rm`: Remove container on exit (keeps images, removes container instance)
- `-v $(pwd):/workspace`: Mount current directory to `/workspace` in container
- `peptron:latest`: Image name and tag

**Sources**: [CONTRIBUTING.md:23]()

---

#### Advanced Run Options

For development workflows, you may need additional options:

| Option | Purpose | Example |
|--------|---------|---------|
| `--name peptron-dev` | Named container for reattachment | `docker run --name peptron-dev ...` |
| `-p 8888:8888` | Port forwarding for Jupyter/TensorBoard | `docker run -p 8888:8888 ...` |
| `--shm-size=8g` | Shared memory for multi-process data loading | `docker run --shm-size=8g ...` |
| `-e WANDB_API_KEY=...` | Environment variables | `docker run -e WANDB_API_KEY=xyz ...` |
| `--ipc=host` | Shared IPC namespace for PyTorch multiprocessing | `docker run --ipc=host ...` |

**Complete Development Command**:
```bash
docker run --gpus all -it --rm \
  --name peptron-dev \
  --shm-size=8g \
  --ipc=host \
  -v $(pwd):/workspace \
  -e WANDB_API_KEY=$WANDB_API_KEY \
  peptron:latest
```

**Sources**: [CONTRIBUTING.md:23]()

---

## Verifying the Installation

The Dockerfile includes verification steps that run during build:

### Verification Commands

```bash
# Verify Python path configuration
python -c "import sys; print(sys.path)"

# Verify OpenFold import
python -c "import openfold; print(openfold.__file__)"
```

**Expected Output**:
- `sys.path` should include `/openfold2`
- `openfold.__file__` should point to `/openfold2/openfold/__init__.py`

**Sources**: [Dockerfile:42-43]()

---

### Manual Verification After Container Start

Once inside the container, verify all components:

```bash
# Check GPU availability
nvidia-smi

# Verify cuequivariance installation
python -c "import cuequivariance_torch; print(cuequivariance_torch.__version__)"

# Verify Triton version
python -c "import triton; print(triton.__version__)"

# Verify scientific libraries
python -c "import Bio, mdtraj, modelcif; print('All imports successful')"

# Check NeMo availability
python -c "from nemo.collections import llm; print('NeMo LLM collections available')"
```

**Sources**: [Dockerfile:42-43]()

---

## Development Workflow

### Typical Development Cycle

```mermaid
graph TD
    Start["Start Development"]
    Build["Build Docker Image<br/>docker build -t peptron:latest ."]
    Run["Run Container<br/>docker run --gpus all -it --rm -v $(pwd):/workspace peptron:latest"]
    Edit["Edit Code<br/>Changes reflected in /workspace"]
    Test["Run Tests<br/>pytest or manual testing"]
    Debug["Debug Issues<br/>Python debugger, logs"]
    Commit["Commit Changes<br/>git commit"]
    
    Start --> Build
    Build --> Run
    Run --> Edit
    Edit --> Test
    Test -->|Tests Pass| Commit
    Test -->|Tests Fail| Debug
    Debug --> Edit
    Commit -->|More Changes| Edit
    Commit -->|Done| Push["Push to Fork<br/>git push origin branch-name"]
```

**Sources**: [CONTRIBUTING.md:1-72]()

---

### Working Directory Structure

Inside the container, your development workspace is organized as:

```
/workspace/                    # Mounted from host $(pwd)
├── peptron/                   # Main Python package
├── dataprep/                  # Data preparation scripts
├── Dockerfile                 # Container definition
├── README.md                  # Documentation
├── .gitignore                 # Version control exclusions
└── (other project files)

/openfold2/                    # OpenFold installation (read-only)
└── openfold/                  # OpenFold package
```

**Key Points**:
- Edit files in `/workspace` - changes persist on host
- OpenFold lives in `/openfold2` - typically not modified
- Experiment outputs go to `workdir/` (gitignored)

**Sources**: [Dockerfile:19-20](), [.gitignore:166]()

---

## Troubleshooting Development Setup

### Common Build Issues

| Issue | Cause | Solution |
|-------|-------|----------|
| **Git LFS timeout** | Large files fail to download | Run `git lfs install` before build, or use cached layer |
| **Triton version conflict** | Old triton cached | Add `--no-cache` flag to docker build |
| **OpenFold import fails** | Missing `__init__.py` | Verified by [Dockerfile:37]() |
| **Out of disk space** | Docker images accumulate | Run `docker system prune -a` |
| **CUDA version mismatch** | Wrong base image | Ensure using BioNeMo Framework 2.3 |

**Sources**: [Dockerfile:16-43]()

---

### Runtime Issues

| Issue | Cause | Solution |
|-------|-------|----------|
| **GPU not visible** | Missing `--gpus all` | Add flag to docker run command |
| **Out of shared memory** | Default 64MB too small | Add `--shm-size=8g` flag |
| **Port already in use** | Previous container running | Stop old container or change port mapping |
| **Permission denied on /workspace** | Host directory permissions | Check host directory ownership |
| **Module not found** | PYTHONPATH not set | Verify PYTHONPATH includes `/openfold2` |

**Sources**: [CONTRIBUTING.md:23](), [Dockerfile:18]()

---

## Next Steps

After setting up your development environment:

1. **Review contribution process**: See [Contribution Guidelines](#9.2) for branching strategy and pull request workflow
2. **Understand the codebase**: Start with [Overview](#1) and [Core Architecture](#3)
3. **Run existing tests**: Validate your environment works correctly
4. **Start contributing**: Fix bugs, add features, or improve documentation

**Sources**: [CONTRIBUTING.md:1-72]()

---