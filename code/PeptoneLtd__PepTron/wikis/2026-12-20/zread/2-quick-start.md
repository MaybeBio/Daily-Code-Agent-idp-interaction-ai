

Get PepTron running in minutes — from Docker setup to generating your first protein structure ensemble. This guide walks you through the three essential workflows: **installation**, **inference** (generate ensembles from sequences), and **training** (fine-tune on your own data).

![PepTron Demo](https://github.com/PeptoneLtd/PepTron/blob/main/assets/peptron.gif?raw=true)

Sources: [README.md](/README.md#L1-L12)

## Prerequisites

PepTron requires NVIDIA GPUs and depends on the BioNeMo framework. Ensure your environment meets these requirements before proceeding:

| Requirement | Specification |
|---|---|
| **GPU** | NVIDIA GPU with CUDA 12 support |
| **Docker** | NVIDIA Container Toolkit installed |
| **Disk** | ~50 GB for Docker image + checkpoint storage |

Sources: [Dockerfile](/Dockerfile#L1-L40)

## Step 1 — Install PepTron

PepTron ships as a Docker container built on NVIDIA's BioNeMo framework image. Clone the repository and build the container:

```bash
# Clone the repository
git clone https://github.com/PeptoneLtd/peptron.git
cd peptron

# Build Docker container
docker build -t peptron:latest .

# Run container with GPU access
docker run --gpus all -it --rm peptron:latest
```

The Dockerfile builds from `nvcr.io/nvidia/clara/bionemo-framework:2.7.1`, installs cuEquivariance (`0.8.0`), and compiles a custom OpenFold branch with TRT cuEquivariance support. The build also downloads stereo chemical properties required by the structure module.

Sources: [Dockerfile](/Dockerfile#L1-L40), [README.md](/README.md#L17-L29)

## Step 2 — Download a Pre-trained Checkpoint

Pre-trained checkpoints are hosted on Zenodo. Download and extract before running inference:

```bash
# Download from Zenodo
wget https://zenodo.org/records/17306061/files/PepTron.tar.gz

# Extract — this creates the peptron-checkpoint directory
tar -xzf PepTron.tar.gz
```

Two checkpoints are available:

| Checkpoint | Description | Use Case |
|---|---|---|
| **PepTron** | Best performance across the whole proteome | Production inference |
| **PepTron-base** | Pre-trained on PDB only | Starting point for fine-tuning |

Sources: [README.md](/README.md#L32-L37)

## Step 3 — Prepare Your Input Sequences

PepTron accepts protein sequences via a **CSV file** with two columns: `name` and `seqres`. Create your input file:

```csv
name,seqres
protein1,MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQA
protein2,MSHHWGYGKHNGPEHWHKDFPIAKGERQSPVDID
```

The `name` column is used as the output directory identifier. The `seqres` column contains the amino acid sequence in single-letter code. There is no hard limit on the number of sequences or their lengths, though longer sequences consume more GPU memory.

Sources: [README.md](/README.md#L52-L58)

## Step 4 — Run Inference

The inference pipeline follows a clear sequence — from CSV input through flow-matching sampling to compressed trajectory output:

```mermaid
flowchart LR
    A["📄 sequences.csv"] --> B["🔍 ESM2 Encoder"]
    B --> C["🔄 Flow Matching Sampler"]
    C --> D["🧬 PDB Structures"]
    D --> E["⚙️ Compress & Filter"]
    E --> F["📦 topology.pdb + trajectory.xtc"]
```

### Using the Convenience Script

The `run_peptron_infer.sh` script handles both sampling and post-processing. Pass your paths via command-line options:

```bash
sh run_peptron_infer.sh \
  --input /path/to/sequences.csv \
  --checkpoint /path/to/peptron-checkpoint \
  --results /path/to/results \
  --filter-unphysical
```

### What Happens Under the Hood

The script executes two phases. **Phase 1** invokes `peptron.infer` with the `peptron_o_inference` config preset, which disables templates, sets recycling iterations to zero, and runs the continuous flow matching sampler. **Phase 2** iterates over each protein result directory and runs `petron.compress_ensemble` to convert individual PDB files into a compact `topology.pdb` + `trajectory.xtc` pair, filtering out unphysical frames (broken backbone geometry, steric clashes) in the process.

Sources: [run_peptron_infer.sh](/run_peptron_infer.sh#L1-L82), [peptron/infer.py](/peptron/infer.py#L58-L63), [peptron/compress_ensemble.py](/peptron/compress_ensemble.py#L12-L51)

### Inference Parameters

Key parameters control ensemble size, sampling quality, and GPU utilization. Override them via the convenience script or by editing `peptron/model/config.py`:

| Parameter | Default | Description |
|---|---|---|
| `samples` | 10 | Number of ensemble conformations to generate |
| `steps` | 10 | Number of flow-matching denoising steps |
| `max_batch_size` | 1 | Structures generated in parallel per ensemble |
| `num_gpus` | 1 | GPUs to use (must be ≤ number of input sequences) |
| `tmax` | 1.0 | Sampling schedule endpoint (1.0 = full, <1.0 = truncated) |

> [!TIP]
> **Memory management**: `max_batch_size=1` is the safe default to avoid OOM. Increase it only if your GPU memory and sequence lengths permit — the product of `max_batch_size × sequence_length` determines peak VRAM. For long disordered sequences, keep it at 1.

> [!TIP]
> **cuEquivariance fallback**: If generated structures fail the physical acceptance test, deactivate cuEquivariance by setting `use_cuequivariance=False` in `config.py`. This falls back to standard attention and multiplicative update implementations.

Sources: [peptron/model/config.py](/peptron/model/config.py#L822-L847), [run_peptron_infer.sh](/run_peptron_infer.sh#L64-L77), [README.md](/README.md#L183-L195)

### Output Structure

After inference completes, your results directory contains one subfolder per input protein:

```
results/
├── protein1/
│   ├── topology.pdb          # Reference structure
│   └── trajectory.xtc        # Ensemble conformations (filtered)
├── protein2/
│   ├── topology.pdb
│   └── trajectory.xtc
└── params.json               # Full inference configuration dump
```

Each `trajectory.xtc` holds the physically valid conformations. The `params.json` records the complete configuration used for reproducibility.

Sources: [peptron/compress_ensemble.py](/peptron/compress_ensemble.py#L12-L50), [peptron/infer.py](/peptron/infer.py#L310-L312)

## Step 5 — Training (Optional)

Training PepTron requires both PDB and IDRome-o datasets. This is an advanced workflow — see the dedicated deep-dive pages for full details. Here is the high-level procedure:

```mermaid
flowchart TD
    A["1. Download & Preprocess Datasets"] --> B["2. Generate MSAs"]
    B --> C["3. Configure Training Parameters"]
    C --> D["4. Launch Training"]
    D --> E["5. Monitor via Weights & Biases"]
```

### Dataset Preparation (Summary)

| Dataset | Steps | Key Commands |
|---|---|---|
| **PDB** | Download mmCIFs → extract → generate MSAs → unpack to NPZ → cluster | `dataprep.unpack_mmcif`, `dataprep.cluster_chains` |
| **IDRome-o** | Download from Zenodo → preprocess trajectories → generate MSAs | `dataprep.prep_idrome` |

Sources: [README.md](/README.md#L82-L109)

### Configure Training

Edit the `training` section in `peptron/model/config.py`. The `peptron_o_mixed` preset configures the mixed PDB+IDRome strategy with `dataset_prob_pdb=0.3` and `dataset_prob_idp=0.7`:

```python
# In peptron/model/config.py — training section
"training": {
    "experiment_dir": "/path/to/experiment",
    "experiment_name": "my-peptron-run",
    "n_steps_train": 2500,
    "micro_batch_size": 8,
    "devices": 8,
    "precision": "bf16-mixed",
    "dataset_prob_pdb": 0.3,
    "dataset_prob_idp": 0.7,
    # ... data paths ...
}
```

Sources: [peptron/model/config.py](/peptron/model/config.py#L770-L818), [README.md](/README.md#L111-L166)

### Launch Training

```bash
# Single node, 8 GPUs
sh run_peptron_train.sh

# Multi-node distributed training (edit PYTHONPATH first)
sh run_peptron_distributed_train.sh
```

The single-node script sets `TORCHDYNAMO_SUPPRESS_ERRORS=1` and `CUDA_LAUNCH_BLOCKING=1` for stability, then runs `python -m peptron.train`. The distributed variant uses `torchrun --nproc_per_node=8`.

Sources: [run_peptron_train.sh](/run_peptron_train.sh#L1-L5), [run_peptron_distributed_train.sh](/run_peptron_distributed_train.sh#L1-L8), [peptron/train.py](/peptron/train.py#L51-L53)

## Troubleshooting

| Issue | Cause | Solution |
|---|---|---|
| **CUDA Out of Memory** | `max_batch_size` too large for sequence length | Set `max_batch_size=1`; reduce `micro_batch_size` |
| **cuEquivariance Import Error** | `cuequivariance-torch` not installed | Ignore torchdynamo warnings; or set `use_cuequivariance=False` |
| **Checkpoint Loading Error** | Path mismatch or config incompatibility | Verify checkpoint path matches model config preset |
| **Unphysical Trajectories** | cuEquivariance numerical precision issues | Set `use_cuequivariance=False` in `config.py` |
| **Training Convergence Issues** | Data path or CSV format errors | Verify all paths in `training` section; check CSV has `name,seqres` columns |

Sources: [README.md](/README.md#L216-L229), [peptron/utils/filter_unphysical_traj.py](/peptron/utils/filter_unphysical_traj.py#L82-L106)

## Where to Go Next

Now that you can generate ensembles, explore the architecture and advanced features:

1. **[Pre-trained Models](3-pre-trained-models)** — Detailed checkpoint specifications and expected performance benchmarks
2. **[Architecture Overview](4-architecture-overview)** — How ESM2, FoldingTrunk, and flow matching connect
3. **[Continuous Flow Matching](5-continuous-flow-matching)** — The generative engine behind ensemble sampling
4. **[Inference and Ensemble Generation](15-inference-and-ensemble-generation)** — Advanced inference configurations and multi-GPU strategies
5. **[Configuration Reference](16-configuration-reference)** — Complete parameter documentation for all config sections