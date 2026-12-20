# Training Configuration

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)

</details>



## Purpose and Scope

This page provides comprehensive documentation of all training configuration parameters defined in `peptron/model/config.py`. These parameters control the training process, including learning schedules, distributed training setup, data paths, and model freezing strategies.

For information about the data mixing strategy and dataset probabilities, see [Data Mixing Strategy](#5.2). For guidance on executing distributed training with these configurations, see [Distributed Training Setup](#5.3). For a broader overview of the configuration system architecture, see [Configuration System](#3.1).

---

## Configuration File Structure

The training configuration is centrally managed in [peptron/model/config.py]() and loaded by [peptron/train.py]() using the Abseil flags library. The configuration system uses named config functions that return dictionaries of parameters.

### Configuration Loading Mechanism

```mermaid
graph LR
    ConfigFile["peptron/model/config.py"]
    ConfigFunc["peptron_o_mixed()"]
    TrainScript["peptron/train.py"]
    FlagsDef["config_flags.DEFINE_config_file()"]
    TrainingExec["Training Execution"]
    
    ConfigFile --> ConfigFunc
    ConfigFunc --> FlagsDef
    FlagsDef --> TrainScript
    TrainScript --> TrainingExec
    
    TrainScript -->|"--config flag"| ConfigFunc
```

**Sources:** [README.md:108-113](), [README.md:41-46]()

The training script specifies which configuration to use:

```python
EXEC_CONFIG = config_flags.DEFINE_config_file('config', 'peptron/model/config.py:peptron_o_mixed')
```

This syntax loads the `peptron_o_mixed()` function from the config file, which is the recommended configuration for training on mixed structured and disordered protein data.

**Sources:** [README.md:110-113]()

---

## Training Schedule Parameters

These parameters control the training duration, learning rate warmup, and validation frequency.

| Parameter | Type | Description | Typical Value |
|-----------|------|-------------|---------------|
| `n_steps_train` | int | Total number of training steps | 2500 |
| `warmup_steps_percentage` | float | Percentage of steps for learning rate warmup | 0.10 (10%) |
| `train_epoch_len` | int | Number of batches per training epoch | 80000 |
| `val_epoch_len` | int | Number of batches per validation epoch | 5 |
| `val_check_interval` | int | Training steps between validation runs | 100 |
| `limit_val_batches` | int | Maximum validation batches to run | 3 |
| `steps_to_save_ckpt` | int | Training steps between checkpoint saves | 100 |

**Sources:** [README.md:118-137]()

### Training Schedule Flow

```mermaid
graph TD
    Start["Training Start"]
    Warmup["Warmup Phase<br/>n_steps_train × warmup_steps_percentage"]
    Training["Main Training<br/>train_epoch_len batches/epoch"]
    ValCheck["Validation Check<br/>every val_check_interval steps"]
    SaveCkpt["Save Checkpoint<br/>every steps_to_save_ckpt"]
    End["Training Complete<br/>n_steps_train reached"]
    
    Start --> Warmup
    Warmup --> Training
    Training --> ValCheck
    ValCheck -->|"limit_val_batches"| Training
    Training --> SaveCkpt
    SaveCkpt --> Training
    Training --> End
```

**Sources:** [README.md:123-137]()

The warmup phase gradually increases the learning rate from zero to the configured maximum, preventing early training instability. Validation checks occur periodically during training but are limited to a small number of batches (`limit_val_batches`) to avoid excessive validation overhead.

---

## Distributed Training Parameters

PepTron leverages NVIDIA NeMo for distributed training across multiple GPUs and nodes. These parameters configure parallelism strategies.

| Parameter | Type | Description | Default Value |
|-----------|------|-------------|---------------|
| `num_nodes` | int | Number of compute nodes for distributed training | 1 |
| `devices` | int | Number of GPUs per node | 8 |
| `micro_batch_size` | int | Batch size per GPU | 8 |
| `tensor_model_parallel_size` | int | Tensor parallelism degree (splits model layers) | 1 |
| `pipeline_model_parallel_size` | int | Pipeline parallelism degree (splits model depth) | 1 |
| `accumulate_grad_batches` | int | Number of gradient accumulation steps | 1 |
| `precision` | str | Training precision mode | "bf16-mixed" |

**Sources:** [README.md:126-137]()

### Parallelism Strategy

```mermaid
graph TB
    subgraph "Distributed Training Configuration"
        NumNodes["num_nodes<br/>Horizontal scaling"]
        Devices["devices<br/>GPUs per node"]
        MicroBatch["micro_batch_size<br/>Per-GPU batch"]
        
        TensorParallel["tensor_model_parallel_size<br/>Layer-wise split"]
        PipelineParallel["pipeline_model_parallel_size<br/>Depth-wise split"]
        GradAccum["accumulate_grad_batches<br/>Virtual batch increase"]
    end
    
    subgraph "Effective Computation"
        TotalGPUs["Total GPUs = num_nodes × devices"]
        EffectiveBatch["Effective Batch Size = micro_batch_size × accumulate_grad_batches × (Total GPUs / parallelism)"]
    end
    
    NumNodes --> TotalGPUs
    Devices --> TotalGPUs
    MicroBatch --> EffectiveBatch
    GradAccum --> EffectiveBatch
    TotalGPUs --> EffectiveBatch
    TensorParallel -.->|"reduces effective GPUs"| EffectiveBatch
    PipelineParallel -.->|"reduces effective GPUs"| EffectiveBatch
```

**Sources:** [README.md:129-135]()

The effective batch size determines the actual number of samples processed before a weight update. With default settings (`tensor_model_parallel_size=1`, `pipeline_model_parallel_size=1`, `accumulate_grad_batches=1`), the effective batch size is simply `micro_batch_size × num_nodes × devices`. Model parallelism reduces the effective number of GPUs available for data parallelism.

**Memory Considerations:** The `micro_batch_size` must be kept small enough to fit model activations, gradients, and optimizer states in GPU memory. For PepTron training, `micro_batch_size=8` is typically safe, though this may need adjustment based on `crop_size` and available GPU memory.

---

## Data Configuration

These parameters specify the locations of training and validation datasets, along with temporal splitting criteria.

### Dataset Path Parameters

| Parameter | Type | Description |
|-----------|------|-------------|
| `train_data_dir_pdb` | str | Directory containing PDB NPZ files for training |
| `val_data_dir_pdb` | str | Directory containing PDB NPZ files for validation |
| `train_msa_dir_pdb` | str | Directory containing MSA files for PDB training data |
| `val_msa_dir_pdb` | str | Directory containing MSA files for PDB validation data |
| `train_data_dir_idp` | str | Directory containing IDRome-o NPZ files for training |
| `train_msa_dir_idp` | str | Directory containing MSA files for IDRome-o training data |
| `mmcif_dir` | str | Directory containing original mmCIF files (optional reference) |

**Sources:** [README.md:140-153]()

### Chain Index Files

| Parameter | Type | Description |
|-----------|------|-------------|
| `train_chains_pdb` | str | CSV file listing PDB training chains | 
| `valid_chains_pdb` | str | CSV file listing PDB validation chains |
| `train_chains_idp` | str | CSV file listing IDRome-o training chains |

Default values:
- `train_chains_pdb`: `"splits/pdb_chains_msa.csv"`
- `valid_chains_pdb`: `"splits/cameo2022_msa.csv"`
- `train_chains_idp`: `"splits/IDRome_DB-train-msa.csv"`

**Sources:** [README.md:147-151]()

### Dataset Mixing and Temporal Splitting

| Parameter | Type | Description | Default Value |
|-----------|------|-------------|---------------|
| `dataset_prob_pdb` | float | Probability of sampling from PDB dataset | 0.3 (30%) |
| `dataset_prob_idp` | float | Probability of sampling from IDRome-o dataset | 0.7 (70%) |
| `train_clusters` | str | Path to sequence cluster file for train/val split | - |
| `train_cutoff` | str | Temporal cutoff date (YYYY-MM-DD) for train/val split | "2020-05-01" |

**Sources:** [README.md:154-157]()

### Data Flow Architecture

```mermaid
graph TB
    subgraph "PDB Data Pipeline"
        PDBChains["train_chains_pdb<br/>splits/pdb_chains_msa.csv"]
        PDBData["train_data_dir_pdb<br/>NPZ files"]
        PDBMSA["train_msa_dir_pdb<br/>MSA files"]
        PDBProb["dataset_prob_pdb = 0.3"]
    end
    
    subgraph "IDRome-o Data Pipeline"
        IDPChains["train_chains_idp<br/>splits/IDRome_DB-train-msa.csv"]
        IDPData["train_data_dir_idp<br/>NPZ files"]
        IDPMSA["train_msa_dir_idp<br/>MSA files"]
        IDPProb["dataset_prob_idp = 0.7"]
    end
    
    subgraph "Temporal Filtering"
        Clusters["train_clusters<br/>pdb_clusters file"]
        Cutoff["train_cutoff<br/>2020-05-01"]
    end
    
    subgraph "Training Data Loader"
        Sampler["Probabilistic Dataset Sampler"]
        Batch["Training Batches"]
    end
    
    PDBChains --> Sampler
    PDBData --> Sampler
    PDBMSA --> Sampler
    PDBProb --> Sampler
    
    IDPChains --> Sampler
    IDPData --> Sampler
    IDPMSA --> Sampler
    IDPProb --> Sampler
    
    Clusters --> Sampler
    Cutoff --> Sampler
    
    Sampler --> Batch
```

**Sources:** [README.md:140-157]()

The `train_clusters` file contains sequence similarity clustering information at 40% identity, used to ensure that training and validation sets do not contain similar sequences. The `train_cutoff` date ensures temporal separation: structures deposited before this date are eligible for training, while newer structures (like those in `cameo2022_msa.csv`) are reserved for validation.

---

## Model Freezing and Transfer Learning

PepTron supports transfer learning by selectively freezing components of the pre-trained model during fine-tuning.

| Parameter | Type | Description | Default Value |
|-----------|------|-------------|---------------|
| `encoder_frozen` | bool | Freeze the sequence encoder during training | True |
| `structure_frozen` | bool | Freeze the structure prediction head during training | False |
| `initial_nemo_ckpt_path` | str | Path to initial checkpoint for transfer learning | "" |
| `pretrained_structure_head_path` | str | Path to pre-trained structure head weights | "" |

**Sources:** [README.md:159-162]()

### Transfer Learning Configuration

```mermaid
graph LR
    subgraph "PepTron-base Checkpoint"
        BaseEncoder["Encoder<br/>Trained on PDB"]
        BaseStructure["Structure Head<br/>Trained on PDB"]
    end
    
    subgraph "Fine-tuning Configuration"
        EncoderFrozen["encoder_frozen = True"]
        StructureFrozen["structure_frozen = False"]
        InitPath["initial_nemo_ckpt_path"]
    end
    
    subgraph "PepTron Checkpoint"
        FinalEncoder["Encoder<br/>(frozen, unchanged)"]
        FinalStructure["Structure Head<br/>(trained on PDB + IDRome-o)"]
    end
    
    BaseEncoder -->|"loaded via initial_nemo_ckpt_path"| EncoderFrozen
    BaseStructure -->|"loaded via initial_nemo_ckpt_path"| StructureFrozen
    
    EncoderFrozen --> FinalEncoder
    StructureFrozen --> FinalStructure
```

**Sources:** [README.md:159-162](), [README.md:28-33]()

The typical training workflow for PepTron follows this strategy:

1. **PepTron-base Training**: Train the full model (encoder + structure head) on PDB data
2. **PepTron Fine-tuning**: Load PepTron-base checkpoint via `initial_nemo_ckpt_path`, set `encoder_frozen=True` and `structure_frozen=False`, then train on mixed PDB and IDRome-o data

This approach allows the structure head to adapt to disordered protein ensembles while preserving the encoder's learned sequence representations from structured proteins.

---

## Experiment Tracking Parameters

PepTron integrates with Weights & Biases (WandB) for experiment tracking and uses local directories for checkpoint storage.

| Parameter | Type | Description |
|-----------|------|-------------|
| `experiment_dir` | str | Root directory for storing checkpoints and logs |
| `wandb_project` | str | WandB project name for experiment tracking |
| `experiment_name` | str | Name for the specific training run |

**Sources:** [README.md:121-123]()

Checkpoints are saved to `{experiment_dir}/checkpoints/` at intervals specified by `steps_to_save_ckpt`. Training logs, validation metrics, and configuration snapshots are also stored under `experiment_dir`.

---

## Advanced Flow Matching Parameters

Beyond the main training configuration, PepTron uses flow matching parameters that control the diffusion process during training.

| Parameter | Path | Description | Notes |
|-----------|------|-------------|-------|
| `noise_prob` | `flow_matching.noise_prob` | Probability of adding noise during training | Controls stochasticity |
| `self_cond_prob` | `flow_matching.self_cond_prob` | Self-conditioning probability | Improves sample quality |
| `crop_size` | `crop_size` | Maximum sequence length for input cropping | Memory management |

**Sources:** [README.md:196-198]()

The `crop_size` parameter is particularly important for memory management. Longer sequences require proportionally more memory for attention computations and structure predictions. If encountering CUDA out-of-memory errors, reducing `crop_size` can help, though it requires processing longer sequences in multiple crops.

---

## Configuration File Location Reference

```mermaid
graph TD
    RepoRoot["Repository Root"]
    PeptronDir["peptron/"]
    ModelDir["peptron/model/"]
    ConfigPy["peptron/model/config.py"]
    TrainPy["peptron/train.py"]
    
    RepoRoot --> PeptronDir
    PeptronDir --> ModelDir
    PeptronDir --> TrainPy
    ModelDir --> ConfigPy
    
    TrainPy -.->|"imports config from"| ConfigPy
    
    subgraph "Config Functions"
        ConfigPy --> PeptronOInference["peptron_o_inference_cueq()"]
        ConfigPy --> PeptronOMixed["peptron_o_mixed()"]
    end
    
    TrainPy -.->|"uses"| PeptronOMixed
```

**Sources:** [README.md:108-113](), [README.md:41-46]()

---

## Typical Configuration Workflow

When setting up a new training run:

1. **Clone and modify configuration**: Copy `peptron/model/config.py` or edit the `peptron_o_mixed()` function directly
2. **Set data paths**: Update all `*_data_dir_*` and `*_msa_dir_*` parameters to point to your preprocessed datasets
3. **Configure experiment tracking**: Set `experiment_dir`, `wandb_project`, and `experiment_name`
4. **Adjust training schedule**: Modify `n_steps_train`, `micro_batch_size`, and checkpoint intervals based on your resources
5. **Set up transfer learning** (optional): Specify `initial_nemo_ckpt_path` and configure freezing parameters
6. **Configure distributed training**: Set `num_nodes` and `devices` based on your compute cluster
7. **Run training**: Execute via [run_peptron_train.sh]() or [run_peptron_distributed_train.sh]()

**Sources:** [README.md:108-173]()

---

## Configuration Parameter Summary Table

| Category | Key Parameters | Related Page |
|----------|---------------|--------------|
| Training Schedule | `n_steps_train`, `warmup_steps_percentage`, `val_check_interval` | This page |
| Distributed Training | `num_nodes`, `devices`, `micro_batch_size`, `precision` | [Distributed Training Setup](#5.3) |
| Data Paths | `train_data_dir_pdb`, `train_data_dir_idp`, `*_msa_dir_*` | [Data Mixing Strategy](#5.2) |
| Dataset Mixing | `dataset_prob_pdb`, `dataset_prob_idp` | [Data Mixing Strategy](#5.2) |
| Model Freezing | `encoder_frozen`, `structure_frozen`, `initial_nemo_ckpt_path` | [Model Checkpoints](#3.2) |
| Experiment Tracking | `experiment_dir`, `wandb_project`, `experiment_name` | This page |
| Flow Matching | `flow_matching.noise_prob`, `crop_size` | This page |

**Sources:** [README.md:118-163](), [README.md:196-198]()

---