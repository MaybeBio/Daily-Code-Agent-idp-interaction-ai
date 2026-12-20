# Configuration System

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)

</details>



## Purpose and Scope

This document describes PepTron's centralized configuration system, which manages all parameters for both training and inference workflows through a single `config.py` file. The configuration system uses Python's ML Collections library with config flags to define multiple configuration variants that can be selected at runtime.

For information about specific training parameters and their effects, see [Training Configuration](#5.1). For inference-specific parameter tuning, see [Inference Configuration](#6.1).

**Sources:** [README.md:1-263]()

---

## Configuration System Architecture

PepTron implements a hierarchical, variant-based configuration system where all parameters are centralized in a single file but organized into multiple named configurations for different use cases.

### Configuration File Structure

```mermaid
graph TD
    ConfigFile["peptron/model/config.py"]
    
    subgraph "Configuration Variants"
        PeptronOMixed["get_peptron_o_mixed()"]
        PeptronOInference["get_peptron_o_inference_cueq()"]
    end
    
    subgraph "Parameter Categories"
        Training["training: dict"]
        FlowMatching["flow_matching: dict"]
        Model["model_config: dict"]
        Data["data: dict"]
        Inference["inference: dict"]
    end
    
    subgraph "Runtime Loading"
        TrainScript["peptron/train.py"]
        InferScript["peptron/infer.py"]
        ConfigFlags["config_flags.DEFINE_config_file"]
    end
    
    ConfigFile --> PeptronOMixed
    ConfigFile --> PeptronOInference
    
    PeptronOMixed --> Training
    PeptronOMixed --> FlowMatching
    PeptronOMixed --> Model
    PeptronOMixed --> Data
    
    PeptronOInference --> Inference
    PeptronOInference --> Model
    PeptronOInference --> Data
    
    TrainScript --> ConfigFlags
    InferScript --> ConfigFlags
    ConfigFlags --> ConfigFile
```

**Sources:** [README.md:41-46](), [README.md:110-113]()

### Configuration Loading Mechanism

The configuration system is loaded using the `ml_collections.config_flags` module, which allows selection of specific configuration variants by name:

**Training Configuration Selection:**
```python
# In peptron/train.py
EXEC_CONFIG = config_flags.DEFINE_config_file(
    'config', 
    'peptron/model/config.py:peptron_o_mixed'
)
```

**Inference Configuration Selection:**
```python
# In peptron/infer.py
EXEC_CONFIG = config_flags.DEFINE_config_file(
    'config', 
    'peptron/model/config.py:peptron_o_inference_cueq'
)
```

The syntax `filename:function_name` specifies both the configuration file path and the getter function that returns the desired configuration variant.

**Sources:** [README.md:110-113](), [README.md:41-46]()

---

## Configuration Variants

PepTron provides two primary configuration variants, each optimized for different workflows:

### Configuration Variant Comparison

| Variant | Function Name | Primary Use Case | Key Characteristics |
|---------|--------------|------------------|---------------------|
| `peptron_o_mixed` | `get_peptron_o_mixed()` | Training with mixed PDB and IDRome-o datasets | Includes training parameters, data mixing ratios, freezing settings |
| `peptron_o_inference_cueq` | `get_peptron_o_inference_cueq()` | Inference/structure generation | Includes sampling parameters, GPU allocation, batch sizing |

**Sources:** [README.md:41-46](), [README.md:110-113]()

---

## Training Configuration Parameters

The training configuration (`peptron_o_mixed`) contains all parameters necessary for model training, organized into logical sections.

### Training Configuration Structure

```mermaid
graph LR
    subgraph "training dictionary"
        ExpConfig["Experiment Configuration"]
        CompConfig["Compute Configuration"]
        DataPaths["Data Paths"]
        DataMixing["Data Mixing Strategy"]
        ModelFreezing["Model Freezing"]
    end
    
    ExpConfig --> experiment_dir
    ExpConfig --> wandb_project
    ExpConfig --> experiment_name
    
    CompConfig --> num_nodes
    CompConfig --> devices
    CompConfig --> micro_batch_size
    CompConfig --> precision
    
    DataPaths --> train_data_dir_pdb
    DataPaths --> train_data_dir_idp
    DataPaths --> train_msa_dir_pdb
    DataPaths --> train_msa_dir_idp
    
    DataMixing --> dataset_prob_pdb["dataset_prob_pdb: 0.3"]
    DataMixing --> dataset_prob_idp["dataset_prob_idp: 0.7"]
    
    ModelFreezing --> encoder_frozen["encoder_frozen: True"]
    ModelFreezing --> structure_frozen["structure_frozen: False"]
```

### Core Training Parameters

| Parameter | Type | Purpose | Default/Example |
|-----------|------|---------|-----------------|
| `experiment_dir` | string | Directory for saving checkpoints and logs | `/path/to/experiment/dir` |
| `wandb_project` | string | Weights & Biases project name | `peptron-stable` |
| `experiment_name` | string | Name for the training run | `your-experiment-name` |
| `n_steps_train` | int | Total number of training steps | `2500` |
| `warmup_steps_percentage` | float | Percentage of steps for learning rate warmup | `0.10` |
| `train_epoch_len` | int | Number of batches per training epoch | `80000` |
| `val_epoch_len` | int | Number of batches per validation epoch | `5` |

**Sources:** [README.md:119-162]()

### Compute Configuration Parameters

| Parameter | Type | Purpose | Default/Example |
|-----------|------|---------|-----------------|
| `num_nodes` | int | Number of compute nodes for distributed training | `1` |
| `devices` | int | Number of GPUs per node | `8` |
| `micro_batch_size` | int | Batch size per GPU | `8` |
| `tensor_model_parallel_size` | int | Tensor parallelism degree | `1` |
| `pipeline_model_parallel_size` | int | Pipeline parallelism degree | `1` |
| `accumulate_grad_batches` | int | Gradient accumulation steps | `1` |
| `precision` | string | Training precision mode | `bf16-mixed` |

**Sources:** [README.md:119-162]()

### Data Path Configuration

The training configuration requires separate paths for PDB and IDRome-o datasets:

| Parameter | Purpose |
|-----------|---------|
| `train_data_dir_pdb` | Directory containing PDB NPZ files |
| `val_data_dir_pdb` | Directory containing PDB validation NPZ files |
| `train_msa_dir_pdb` | Directory containing PDB MSA files |
| `val_msa_dir_pdb` | Directory containing validation MSA files (e.g., CAMEO2022) |
| `train_chains_pdb` | CSV file listing PDB training chains |
| `valid_chains_pdb` | CSV file listing PDB validation chains |
| `train_data_dir_idp` | Directory containing IDRome-o NPZ files |
| `train_msa_dir_idp` | Directory containing IDRome-o MSA files |
| `train_chains_idp` | CSV file listing IDRome-o training chains |
| `mmcif_dir` | Directory containing raw mmCIF files |
| `train_clusters` | Path to sequence clustering file |

**Sources:** [README.md:140-157]()

### Data Mixing Strategy Parameters

```mermaid
graph TD
    DataMixing["Data Mixing Strategy"]
    
    DataMixing --> PDB["dataset_prob_pdb: 0.3<br/>30% structured proteins"]
    DataMixing --> IDP["dataset_prob_idp: 0.7<br/>70% disordered proteins"]
    DataMixing --> Cutoff["train_cutoff: 2020-05-01<br/>Temporal split date"]
    DataMixing --> Clusters["train_clusters<br/>Sequence similarity clusters"]
```

| Parameter | Type | Purpose | Default |
|-----------|------|---------|---------|
| `dataset_prob_pdb` | float | Probability of sampling from PDB dataset | `0.3` |
| `dataset_prob_idp` | float | Probability of sampling from IDRome-o dataset | `0.7` |
| `train_cutoff` | string | Temporal cutoff date for train/val split | `2020-05-01` |
| `train_clusters` | string | Path to sequence clustering file for avoiding leakage | `/path/to/pdb_clusters` |

For detailed information on the data mixing strategy rationale, see [Data Mixing Strategy](#5.2).

**Sources:** [README.md:154-157]()

### Model Freezing Parameters

```mermaid
graph LR
    Freezing["Model Freezing Configuration"]
    
    Freezing --> EncoderFrozen["encoder_frozen: True<br/>ESM2 encoder weights frozen"]
    Freezing --> StructureFrozen["structure_frozen: False<br/>Structure head trainable"]
    Freezing --> PretrainedPath["pretrained_structure_head_path<br/>Optional initialization"]
```

| Parameter | Type | Purpose | Default |
|-----------|------|---------|---------|
| `encoder_frozen` | bool | Whether to freeze the encoder during training | `True` |
| `structure_frozen` | bool | Whether to freeze the structure head during training | `False` |
| `pretrained_structure_head_path` | string | Optional path to pretrained structure head weights | `""` |

The typical configuration freezes the encoder (ESM2) while training the structure head, enabling efficient fine-tuning on new datasets.

**Sources:** [README.md:159-161]()

### Checkpoint Management Parameters

| Parameter | Type | Purpose | Default |
|-----------|------|---------|---------|
| `steps_to_save_ckpt` | int | Frequency of checkpoint saving (in steps) | `100` |
| `val_check_interval` | int | Frequency of validation runs (in steps) | `100` |
| `limit_val_batches` | int | Number of validation batches to run | `3` |
| `initial_nemo_ckpt_path` | string | Path to initial checkpoint for resuming/fine-tuning | `/path/to/checkpoint` |

**Sources:** [README.md:134-138]()

---

## Inference Configuration Parameters

The inference configuration (`peptron_o_inference_cueq`) contains parameters specific to ensemble generation and structure sampling.

### Inference Parameter Structure

```mermaid
graph TD
    InferenceConfig["peptron_o_inference_cueq"]
    
    subgraph "Sampling Parameters"
        Samples["samples: 10<br/>Ensemble size"]
        Steps["steps: 10<br/>Diffusion steps"]
    end
    
    subgraph "GPU Configuration"
        NumGPUs["num_gpus: 1<br/>GPU allocation"]
        MaxBatch["max_batch_size: 1<br/>Parallel structures"]
    end
    
    subgraph "Input/Output"
        CSVFile["csv_file<br/>Input sequences"]
        ResultsPath["results_path<br/>Output directory"]
        CkptPath["ckpt_path<br/>Model checkpoint"]
    end
    
    InferenceConfig --> Sampling Parameters
    InferenceConfig --> GPU Configuration
    InferenceConfig --> Input/Output
```

### Key Inference Parameters

| Parameter | Type | Purpose | Default | Notes |
|-----------|------|---------|---------|-------|
| `samples` | int | Number of ensemble conformations to generate | `10` | Total ensemble size per protein |
| `steps` | int | Number of diffusion denoising steps | `10` | More steps = higher quality, slower |
| `max_batch_size` | int | Number of structures generated in parallel | `1` | Increase for faster generation if GPU memory allows |
| `num_gpus` | int | Number of GPUs to use during inference | `1` | Must be ≤ number of sequences in CSV file |

**Sources:** [README.md:177-191]()

### Memory Management Considerations

The relationship between `max_batch_size` and GPU memory:

| Sequence Length | Recommended `max_batch_size` | GPU Memory |
|-----------------|------------------------------|------------|
| < 200 residues | 4-8 | 40GB (A100) |
| 200-400 residues | 2-4 | 40GB (A100) |
| 400-800 residues | 1-2 | 40GB (A100) |
| > 800 residues | 1 | 40GB (A100) |

**Important:** The default `max_batch_size=1` is a conservative setting to avoid out-of-memory errors. Users are encouraged to increase this parameter based on their GPU memory and maximum sequence length for faster ensemble generation.

**Sources:** [README.md:188-190]()

### GPU Allocation Constraint

The `num_gpus` parameter has a constraint: it must be less than or equal to the number of sequences in the input CSV file. This is because PepTron distributes sequences across GPUs, with each GPU processing at least one complete sequence.

**Sources:** [README.md:186]()

---

## Flow Matching Configuration

The flow matching configuration controls the diffusion process during training:

| Parameter | Type | Purpose | Typical Value |
|-----------|------|---------|---------------|
| `noise_prob` | float | Probability of adding noise during training | Configuration-dependent |
| `self_cond_prob` | float | Self-conditioning probability | Configuration-dependent |

**Sources:** [README.md:196-198]()

---

## Configuration Best Practices

### Training Configuration Guidelines

1. **Start with Conservative Settings:**
   - Keep `micro_batch_size=1` initially to avoid memory issues
   - Use default parallelism settings (`tensor_model_parallel_size=1`, `pipeline_model_parallel_size=1`)
   - Monitor GPU utilization and increase batch size if memory allows

2. **Data Path Verification:**
   - Ensure all data paths exist before starting training
   - Verify CSV files contain valid entries with correct column names
   - Check that MSA directories contain files in expected `.a3m` format

3. **Checkpoint Management:**
   - Set `experiment_dir` to a location with sufficient disk space
   - Use descriptive `experiment_name` values for easy identification
   - Consider checkpoint frequency vs. disk space trade-offs with `steps_to_save_ckpt`

**Sources:** [README.md:211-225]()

### Inference Configuration Guidelines

1. **Memory Optimization:**
   - Start with `max_batch_size=1` for unknown sequence lengths
   - Gradually increase `max_batch_size` based on GPU memory availability
   - Monitor GPU memory usage during initial runs

2. **Quality vs. Speed Trade-offs:**
   - Increase `steps` for higher quality at the cost of speed
   - Increase `samples` for larger ensembles
   - Balance `max_batch_size` and `samples` based on total generation time requirements

3. **Multi-GPU Considerations:**
   - Set `num_gpus` to match available hardware
   - Ensure input CSV has at least `num_gpus` sequences
   - Distribute long sequences across multiple GPUs for better load balancing

**Sources:** [README.md:177-191]()

---

## Configuration File Location and Modification

The centralized configuration file is located at `peptron/model/config.py`. This file contains all configuration getter functions that return `ml_collections.ConfigDict` objects.

### Modifying Configurations

To modify configurations:

1. **Edit Configuration Values:** Directly modify parameter values in the getter function (e.g., `get_peptron_o_mixed()`)
2. **Create New Variants:** Define new getter functions following the existing pattern
3. **Select Variant at Runtime:** Update the `DEFINE_config_file` call in `train.py` or `infer.py` to reference your variant

```python
# Example: Creating a custom training configuration
def get_custom_training_config():
    config = get_peptron_o_mixed()  # Start from base config
    config.training.n_steps_train = 5000  # Modify specific parameters
    config.training.micro_batch_size = 16
    return config
```

**Sources:** [README.md:110-113](), [README.md:41-46]()

---

## Troubleshooting Configuration Issues

### Common Configuration Errors

| Issue | Cause | Solution |
|-------|-------|----------|
| Checkpoint Loading Error | Incompatible `initial_nemo_ckpt_path` | Verify checkpoint compatibility with model configuration |
| Training Convergence Issues | Incorrect data paths or CSV formats | Check all paths exist and CSV files have correct structure |
| CUDA Out of Memory | `micro_batch_size` or `max_batch_size` too large | Reduce batch sizes; start with `micro_batch_size=1` |
| Import errors during training | Missing dependencies or incorrect environment | Verify Docker environment setup per [Installation](#2.1) |

**Sources:** [README.md:211-224]()

---

## Configuration System Dependencies

The configuration system integrates with several PepTron components:

```mermaid
graph TB
    Config["peptron/model/config.py"]
    
    Config --> TrainPipeline["peptron/train.py<br/>Training Pipeline"]
    Config --> InferPipeline["peptron/infer.py<br/>Inference Pipeline"]
    
    TrainPipeline --> DataLoaders["Data Loaders<br/>PDB + IDRome-o"]
    TrainPipeline --> NeMoTrainer["NeMo Trainer<br/>Distributed Training"]
    TrainPipeline --> WandB["Weights & Biases<br/>Experiment Tracking"]
    
    InferPipeline --> DiffusionModel["Diffusion Model<br/>Structure Generation"]
    InferPipeline --> OutputWriter["Output Writer<br/>PDB Ensembles"]
```

The configuration system serves as the single source of truth for all pipeline parameters, ensuring consistency across training runs and reproducibility of inference results.

**Sources:** [README.md:1-263]()

---