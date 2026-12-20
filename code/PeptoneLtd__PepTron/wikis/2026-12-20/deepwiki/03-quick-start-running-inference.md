# Quick Start: Running Inference

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [run_peptron_infer.sh](run_peptron_infer.sh)

</details>



This page provides a minimal example to get users generating protein structure ensembles immediately using PepTron's inference pipeline. It covers the essential steps from preparing input sequences to obtaining predicted structure ensembles.

For detailed installation instructions, see [Installation and Environment Setup](#2.1). For comprehensive inference configuration options and advanced usage, see [Inference](#6).

---

## Purpose and Scope

This quick start guide walks through the end-to-end process of running inference with PepTron in approximately 5-10 minutes. It covers:

- Preparing a CSV input file with protein sequences
- Downloading and configuring a pre-trained checkpoint
- Executing the inference pipeline
- Understanding the generated output files

This guide uses default parameters optimized for general use. For parameter tuning, distributed inference, or batch processing strategies, refer to [Inference Configuration](#6.1).

---

## Prerequisites

Before running inference, ensure you have:

| Requirement | Reference |
|-------------|-----------|
| Docker container built and running | [Installation and Environment Setup](#2.1) |
| GPU-enabled environment | `docker run --gpus all` flag |
| Pre-trained checkpoint downloaded | Available at [Zenodo](https://zenodo.org/records/17306061) |

**Sources:** [README.md:14-26]()

---

## Quick Start Workflow

```mermaid
graph TD
    Start["Start"] --> PrepCSV["Prepare sequences.csv"]
    PrepCSV --> DownloadCKPT["Download PepTron checkpoint<br/>from Zenodo"]
    DownloadCKPT --> SetPaths["Set environment variables:<br/>CKPT_PATH, RESULTS_PATH, CSV_FILE"]
    SetPaths --> RunScript["Execute run_peptron_infer.sh"]
    RunScript --> Stage1["Stage 1: Model Inference<br/>peptron.infer"]
    Stage1 --> Stage2["Stage 2: Structure Conversion<br/>peptron.pt_to_structure"]
    Stage2 --> Stage3["Stage 3: Physical Filtering<br/>filter_unphysical_traj"]
    Stage3 --> Output["Output: Ensemble PDB files"]
    
    style Start fill:#f9f9f9
    style Output fill:#f9f9f9
```

**Workflow Description:** The inference process follows a linear pipeline with three distinct stages. Users prepare input, configure paths, and execute a single script that orchestrates all stages automatically.

**Sources:** [README.md:35-73](), [run_peptron_infer.sh:1-40]()

---

## Step 1: Prepare Input CSV

Create a CSV file containing protein sequences in the following format:

```csv
name,seqres
protein1,MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQA
protein2,MSHHWGYGKHNGPEHWHKDFPIAKGERQSPVDID
```

### CSV Format Specification

| Column | Description | Requirements |
|--------|-------------|--------------|
| `name` | Unique identifier for the protein | Alphanumeric, no spaces recommended |
| `seqres` | Amino acid sequence | Standard single-letter amino acid codes |

**Important Constraints:**
- The `num_gpus` parameter must be ≤ the number of sequences in the CSV file
- Each sequence will be processed independently
- Sequence length affects memory requirements (see [Inference Configuration](#6.1))

**Sources:** [README.md:48-55]()

---

## Step 2: Download and Prepare Checkpoint

### Obtaining the Checkpoint

1. Download `PepTron.tar.gz` from [Zenodo](https://zenodo.org/records/17306061)
2. Extract the archive:
   ```bash
   tar -xzf PepTron.tar.gz
   ```
3. The extracted `peptron-checkpoint` directory contains the model weights

### Checkpoint Selection

| Checkpoint | Use Case | Reference |
|------------|----------|-----------|
| `PepTron` | **Recommended**: Full proteome including disordered regions | [Model Checkpoints](#3.2) |
| `PepTron-base` | Structured proteins only (PDB pre-trained) | [Model Checkpoints](#3.2) |

For this quick start, use the `PepTron` checkpoint for best general performance.

**Sources:** [README.md:28-34](), [README.md:57-62]()

---

## Step 3: Configure Execution Paths

Edit the environment variables in `run_peptron_infer.sh`:

```bash
CKPT_PATH="/path/to/the/peptron-checkpoint"
RESULTS_PATH="/path/to/results"
CSV_FILE="/path/to/sequences.csv"
```

### Path Configuration Reference

```mermaid
graph LR
    CSV["CSV_FILE<br/>sequences.csv"] --> InferModule["peptron.infer"]
    CKPT["CKPT_PATH<br/>peptron-checkpoint/"] --> InferModule
    InferModule --> Results["RESULTS_PATH/<br/>Raw outputs (.pt files)"]
    Results --> PTConvert["peptron.pt_to_structure"]
    PTConvert --> Ensembles["RESULTS_PATH/ensembles/<br/>PDB trajectories"]
    Ensembles --> Filter["filter_unphysical_traj"]
    Filter --> Physical["RESULTS_PATH/physical_ensembles/<br/>Filtered PDB trajectories"]
```

**Diagram Description:** This diagram maps the file paths referenced in the execution script to the code modules that consume and produce them, showing the data flow through the inference pipeline.

**Sources:** [run_peptron_infer.sh:12-14](), [run_peptron_infer.sh:16-39]()

---

## Step 4: Execute Inference Pipeline

Run the inference script:

```bash
sh run_peptron_infer.sh
```

This script executes three sequential stages automatically.

### Inference Pipeline Stages

```mermaid
graph TD
    subgraph "Stage 1: Model Inference"
        InferPy["python -m peptron.infer"]
        InferConfig["Configuration:<br/>--config.inference.num_gpus 1<br/>--config.inference.samples 10<br/>--config.inference.steps 10"]
        InferPy --> RawOut["Raw PyTorch tensors<br/>(*.pt files)"]
    end
    
    subgraph "Stage 2: Structure Conversion"
        PTToStruct["python -m peptron.pt_to_structure"]
        PTParams["-i RESULTS_PATH<br/>-o RESULTS_PATH/ensembles<br/>-p num_parallel_processes"]
        RawOut --> PTToStruct
        PTToStruct --> PDBOut["PDB ensemble trajectories<br/>(*.pdb files)"]
    end
    
    subgraph "Stage 3: Physical Filtering"
        FilterLoop["Loop over ensembles/*.pdb"]
        FilterPy["python -m peptron.utils.filter_unphysical_traj<br/>--trajectory trajectory.pdb<br/>--outfile filtered.pdb"]
        PDBOut --> FilterLoop
        FilterLoop --> FilterPy
        FilterPy --> FinalOut["Physically valid ensembles<br/>physical_ensembles/*_filtered.pdb"]
    end
```

**Diagram Description:** The three-stage pipeline transforms raw model outputs into validated protein structure ensembles. Each stage is implemented as a separate Python module with specific input/output requirements.

**Sources:** [run_peptron_infer.sh:16-39]()

---

## Stage Details

### Stage 1: Model Inference (`peptron.infer`)

Executes the diffusion model to generate ensemble conformations.

**Key Parameters:**

| Parameter | Default | Description |
|-----------|---------|-------------|
| `num_gpus` | 1 | Number of GPUs to use for parallel inference |
| `max_batch_size` | 1 | Structures generated in parallel per ensemble |
| `samples` | 10 | Number of conformations per ensemble |
| `steps` | 10 | Diffusion denoising steps |
| `num_workers` | 8 | Data loading workers |

**Configuration Reference:** The default configuration is specified at [peptron/infer.py:44-45]() using:
```python
EXEC_CONFIG = config_flags.DEFINE_config_file(
    'config', 'peptron/model/config.py:peptron_o_inference_cueq'
)
```

**Output:** PyTorch tensor files (`.pt`) in `RESULTS_PATH/`

**Sources:** [run_peptron_infer.sh:16-25](), [README.md:42-46]()

---

### Stage 2: Structure Conversion (`peptron.pt_to_structure`)

Converts PyTorch tensors to standard PDB format using parallel processing.

**Execution:**
```bash
python -m peptron.pt_to_structure \
    -i "$RESULTS_PATH" \
    -o "$RESULTS_PATH/ensembles" \
    -p $(($(nproc) / 2))
```

**Parameters:**
- `-i`: Input directory containing `.pt` files
- `-o`: Output directory for PDB trajectories
- `-p`: Number of parallel processes (default: half of available CPUs)

**Output:** Multi-model PDB files in `RESULTS_PATH/ensembles/`, where each file contains all ensemble conformations for a single protein.

**Sources:** [run_peptron_infer.sh:27-29]()

---

### Stage 3: Physical Filtering (`filter_unphysical_traj`)

Removes conformations that violate physical constraints (e.g., bond lengths, steric clashes).

**Execution:**
```bash
for trajectory_file in "$RESULTS_PATH/ensembles/"*.pdb; do
    base_name=$(basename "$trajectory_file" .pdb)
    output_file="$RESULTS_PATH/physical_ensembles/${base_name}_filtered.pdb"
    python -m peptron.utils.filter_unphysical_traj \
        --trajectory "$trajectory_file" \
        --outfile "$output_file"
done
```

**Output:** Filtered PDB files in `RESULTS_PATH/physical_ensembles/`

**Optional:** This stage can be skipped by commenting out lines [run_peptron_infer.sh:32-39]() if unfiltered ensembles are preferred.

**Sources:** [run_peptron_infer.sh:31-39]()

---

## Output Structure

After successful execution, the results directory contains:

```
RESULTS_PATH/
├── *.pt                              # Raw PyTorch tensors (Stage 1)
├── ensembles/
│   ├── protein1.pdb                  # Full ensemble (Stage 2)
│   └── protein2.pdb
└── physical_ensembles/
    ├── protein1_filtered.pdb         # Filtered ensemble (Stage 3)
    └── protein2_filtered.pdb
```

### PDB File Format

Each PDB file is a multi-model trajectory where:
- Each `MODEL` record represents one ensemble conformation
- The number of models equals the `samples` parameter (default: 10)
- All models share the same sequence but differ in 3D coordinates

**Example Structure:**
```
MODEL        1
ATOM      1  N   MET A   1      ...
ATOM      2  CA  MET A   1      ...
...
ENDMDL
MODEL        2
ATOM      1  N   MET A   1      ...
...
ENDMDL
```

**Sources:** [run_peptron_infer.sh:27-39]()

---

## Environment Variables Reference

The inference script sets critical environment variables for stability:

| Variable | Value | Purpose |
|----------|-------|---------|
| `NCCL_TIMEOUT` | 3600 | Prevents timeout in distributed operations |
| `TORCH_NCCL_ENABLE_MONITORING` | 0 | Disables NCCL monitoring overhead |
| `TORCHDYNAMO_SUPPRESS_ERRORS` | 1 | Suppresses compilation warnings |
| `CUDA_LAUNCH_BLOCKING` | 1 | Enables synchronous CUDA operations for debugging |
| `PYTHONPATH` | `.` | Ensures module imports resolve correctly |

**Sources:** [run_peptron_infer.sh:3-7]()

---

## Parameter Guidelines

### Memory Management

The key parameters affecting GPU memory usage are:

| Parameter | Memory Impact | Recommendation |
|-----------|---------------|----------------|
| `max_batch_size` | HIGH | Start with 1, increase based on available memory |
| Sequence length | HIGH | Longer sequences require smaller `max_batch_size` |
| `samples` | MEDIUM | Affects total runtime, not peak memory |
| `num_gpus` | INVERSE | More GPUs = less memory per GPU |

**Memory Equation:**
```
Peak Memory ∝ sequence_length² × max_batch_size
```

**Safe Starting Configuration:**
- `max_batch_size=1` for sequences > 400 residues
- `max_batch_size=2-4` for sequences 100-400 residues
- Monitor GPU memory and adjust accordingly

**Sources:** [README.md:186-190]()

---

### GPU Parallelization

**Constraint:** `num_gpus` ≤ number of sequences in CSV file

**Optimization:**
```
optimal_max_batch_size = k × num_gpus
where k is a positive integer and k ≤ num_sequences
```

**Example Configurations:**

| Scenario | num_gpus | max_batch_size | Explanation |
|----------|----------|----------------|-------------|
| 5 proteins, 2 GPUs | 2 | 2 | Each GPU processes some proteins |
| 10 proteins, 4 GPUs | 4 | 4 | Balanced distribution |
| 3 proteins, 8 GPUs | 3 | 1 | Limited by input sequences |

**Sources:** [run_peptron_infer.sh:9-10](), [README.md:186]()

---

## Verification and Next Steps

### Verify Successful Execution

Check that output files were generated:
```bash
ls $RESULTS_PATH/physical_ensembles/
```

Expected output: One `*_filtered.pdb` file per input sequence.

### Quality Assessment

For comprehensive evaluation of generated ensembles:
- Use [PeptoneBench](https://github.com/PeptoneLtd/PeptoneBench) for comparison against experimental observables
- See [README.md:202-209]() for evaluation workflow

### Advanced Usage

For production workloads, explore:
- [Inference Configuration](#6.1): Tuning parameters for specific use cases
- [Inference Pipeline Stages](#6.2): Understanding each stage in detail
- [Output Format and Interpretation](#6.3): Analyzing ensemble properties
- [Model Checkpoints](#3.2): Choosing between PepTron and PepTron-base

**Sources:** [README.md:202-224]()

---

## Common Issues

| Issue | Cause | Solution | Reference |
|-------|-------|----------|-----------|
| CUDA Out of Memory | `max_batch_size` too high | Set `max_batch_size=1` | [README.md:215]() |
| No output files | Incorrect paths | Verify `CKPT_PATH`, `RESULTS_PATH`, `CSV_FILE` | [run_peptron_infer.sh:12-14]() |
| Import errors | `PYTHONPATH` not set | Ensure `PYTHONPATH=.` in script | [run_peptron_infer.sh:7]() |
| Fewer conformations than expected | Physical filtering removed some | Check `ensembles/` for unfiltered output | [run_peptron_infer.sh:31-39]() |

For detailed troubleshooting, see [Troubleshooting](#8).

**Sources:** [README.md:211-219](), [run_peptron_infer.sh:1-40]()

---