# Distributed Training Setup

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)

</details>



## Purpose and Scope

This document explains how to configure and execute distributed training for PepTron models across single-node and multi-node GPU environments. It covers parallelism strategies, hardware configuration, and the orchestration scripts that launch training jobs.

For details on training configuration parameters, see [Training Configuration](#5.1). For information about data preparation requirements before training, see [Data Preparation Pipeline](#4).

**Sources:** [README.md:75-173]()

---

## Training Execution Overview

PepTron leverages NVIDIA NeMo's distributed training framework to scale training across multiple GPUs and nodes. The training system supports three execution modes controlled through configuration parameters and shell scripts:

```mermaid
graph TB
    subgraph "Execution Entry Points"
        TrainScript["peptron/train.py<br/>Main Training Module"]
        SingleScript["run_peptron_train.sh<br/>Single-Node Script"]
        DistScript["run_peptron_distributed_train.sh<br/>Multi-Node Script"]
    end
    
    subgraph "Configuration Layer"
        ConfigFile["peptron/model/config.py<br/>peptron_o_mixed"]
        TrainParams["Training Parameters<br/>num_nodes, devices,<br/>parallelism settings"]
    end
    
    subgraph "NeMo Framework"
        NeMoTrainer["NeMo Trainer<br/>Distributed Orchestration"]
        ParallelStrategies["Parallelism Strategies<br/>TP, PP, DP"]
        Lightning["PyTorch Lightning<br/>Training Loop"]
    end
    
    subgraph "Hardware Resources"
        SingleNode["Single Node<br/>1-8 GPUs"]
        MultiNode["Multi-Node Cluster<br/>Multiple Nodes"]
    end
    
    SingleScript --> TrainScript
    DistScript --> TrainScript
    TrainScript --> ConfigFile
    ConfigFile --> TrainParams
    TrainParams --> NeMoTrainer
    NeMoTrainer --> ParallelStrategies
    ParallelStrategies --> Lightning
    
    SingleScript --> SingleNode
    DistScript --> MultiNode
    
    Lightning --> SingleNode
    Lightning --> MultiNode
```

**Sources:** [README.md:167-173](), [README.md:110-113]()

---

## Single-Node Training

Single-node training executes on a single machine with multiple GPUs. This is the default configuration and suitable for most training scenarios.

### Execution Script

The `run_peptron_train.sh` script orchestrates single-node training:

```bash
sh run_peptron_train.sh
```

This script launches the training process with configuration specified in [peptron/train.py:EXEC_CONFIG](), which defaults to `peptron_o_mixed` configuration.

### Configuration Parameters

Key parameters for single-node training in [peptron/model/config.py]():

| Parameter | Default | Description |
|-----------|---------|-------------|
| `num_nodes` | 1 | Number of compute nodes (single-node = 1) |
| `devices` | 8 | Number of GPUs per node |
| `micro_batch_size` | 8 | Batch size per GPU before gradient accumulation |
| `accumulate_grad_batches` | 1 | Number of batches to accumulate gradients |
| `precision` | "bf16-mixed" | Training precision (bfloat16 mixed precision) |

**Sources:** [README.md:167-169](), [README.md:119-139]()

---

## Multi-Node Distributed Training

Multi-node training distributes computation across multiple machines, each with multiple GPUs. This enables training on larger datasets or with larger batch sizes.

### Execution Script

The `run_peptron_distributed_train.sh` script orchestrates multi-node training:

```bash
sh run_peptron_distributed_train.sh
```

### Configuration Requirements

To enable multi-node training, modify the configuration:

```python
"training": {
    "num_nodes": 4,           # Number of compute nodes
    "devices": 8,              # GPUs per node (total: 32 GPUs)
    # ... other parameters
}
```

### Node Communication

Multi-node training requires:
- Network connectivity between all nodes
- Shared filesystem access for checkpoint storage
- Consistent environment setup across all nodes (handled by Docker)
- NeMo's automatic node discovery and synchronization

**Sources:** [README.md:171-173]()

---

## Parallelism Strategies

PepTron supports three parallelism strategies that can be combined to optimize training throughput and memory usage:

```mermaid
graph LR
    subgraph "Data Parallelism"
        DP["Different data batches<br/>on each GPU<br/>All-reduce gradients"]
    end
    
    subgraph "Tensor Model Parallelism"
        TP["Model layers split<br/>across GPUs<br/>Communication per layer"]
    end
    
    subgraph "Pipeline Model Parallelism"
        PP["Model stages on<br/>different GPUs<br/>Sequential processing"]
    end
    
    subgraph "Gradient Accumulation"
        GA["Multiple forward/backward<br/>before optimizer step<br/>Effective batch size scaling"]
    end
    
    DP --> GlobalBatchSize["Global Batch Size"]
    TP --> GlobalBatchSize
    PP --> GlobalBatchSize
    GA --> GlobalBatchSize
```

### Data Parallelism (DP)

**Default mode** when `tensor_model_parallel_size=1` and `pipeline_model_parallel_size=1`. Each GPU processes different data batches with identical model copies. Gradients are synchronized across GPUs after each backward pass.

**Configuration:**
- Automatically enabled when parallelism sizes = 1
- Effective batch size = `micro_batch_size × devices × num_nodes × accumulate_grad_batches`

### Tensor Model Parallelism (TP)

Splits individual model layers across multiple GPUs. Each GPU holds a portion of the model's weights for each layer.

**Configuration:**
```python
"tensor_model_parallel_size": 1  # Default: no tensor parallelism
```

**Use case:** When model layers don't fit in single GPU memory. Increases communication overhead.

### Pipeline Model Parallelism (PP)

Splits the model into sequential stages, with each stage on a different GPU. Microbatches flow through the pipeline sequentially.

**Configuration:**
```python
"pipeline_model_parallel_size": 1  # Default: no pipeline parallelism
```

**Use case:** Very deep models that don't fit in memory. Introduces pipeline bubbles.

### Gradient Accumulation

Accumulates gradients over multiple forward/backward passes before updating weights, effectively increasing batch size without increasing memory.

**Configuration:**
```python
"accumulate_grad_batches": 1  # Number of batches to accumulate
```

**Effective global batch size calculation:**
```
global_batch_size = micro_batch_size × devices × num_nodes × accumulate_grad_batches
                                     ÷ tensor_model_parallel_size
                                     ÷ pipeline_model_parallel_size
```

**Sources:** [README.md:128-133]()

---

## Hardware Configuration

### GPU Allocation

The `devices` parameter controls GPU allocation per node:

```python
"devices": 8  # Use 8 GPUs per node
```

PepTron requires the Docker container to be launched with GPU access:
```bash
docker run --gpus all -it --rm peptron:latest
```

### Memory Management

Training memory usage depends on:

| Factor | Impact | Configuration |
|--------|--------|---------------|
| Sequence length | Linear memory growth | `crop_size` in config |
| Batch size | Linear memory growth | `micro_batch_size` |
| Precision | 2× memory savings | `precision="bf16-mixed"` |
| Model parallelism | Divides model memory | `tensor_model_parallel_size` |
| Gradient accumulation | No memory increase | `accumulate_grad_batches` |

**Default safe configuration:**
```python
"micro_batch_size": 8,
"precision": "bf16-mixed",
"crop_size": 768,
```

### Troubleshooting Memory Issues

If encountering CUDA Out of Memory errors:

1. **Reduce `micro_batch_size`**: Start with 1 and increase
2. **Enable gradient accumulation**: Increase `accumulate_grad_batches` to maintain effective batch size
3. **Enable tensor parallelism**: Set `tensor_model_parallel_size=2` or higher
4. **Reduce crop size**: Decrease `crop_size` for shorter sequences

**Sources:** [README.md:215]()

---

## Training Script Architecture

```mermaid
graph TB
    subgraph "Shell Script Layer"
        RunScript["run_peptron_train.sh<br/>or<br/>run_peptron_distributed_train.sh"]
    end
    
    subgraph "Python Entry Point"
        TrainPy["peptron/train.py"]
        ConfigLoad["Load config.py:peptron_o_mixed"]
        ArgsParser["Parse command-line arguments"]
    end
    
    subgraph "NeMo Integration"
        NeMoSetup["NeMo Trainer initialization"]
        DDPSetup["DDP/Multi-node setup"]
        CheckpointLoad["Load initial_nemo_ckpt_path"]
    end
    
    subgraph "Training Loop"
        DataLoaders["PDB + IDRome data loaders<br/>Mixing: 30% PDB / 70% IDP"]
        TrainingStep["Forward → Loss → Backward"]
        GradSync["Gradient synchronization"]
        OptimizerStep["Optimizer update"]
        Checkpoint["Checkpoint saving<br/>steps_to_save_ckpt"]
    end
    
    subgraph "Monitoring"
        WandB["Weights & Biases logging<br/>wandb_project"]
        Validation["Validation loop<br/>val_check_interval"]
    end
    
    RunScript --> TrainPy
    TrainPy --> ConfigLoad
    TrainPy --> ArgsParser
    ConfigLoad --> NeMoSetup
    ArgsParser --> NeMoSetup
    
    NeMoSetup --> DDPSetup
    NeMoSetup --> CheckpointLoad
    
    CheckpointLoad --> DataLoaders
    DataLoaders --> TrainingStep
    TrainingStep --> GradSync
    GradSync --> OptimizerStep
    OptimizerStep --> Checkpoint
    
    TrainingStep --> WandB
    TrainingStep --> Validation
```

**Sources:** [README.md:110-113](), [README.md:167-173]()

---

## Example Configurations

### Configuration 1: Single Node, 8 GPUs (Default)

Suitable for most training scenarios, including the full PepTron training pipeline.

```python
"training": {
    "num_nodes": 1,
    "devices": 8,
    "tensor_model_parallel_size": 1,
    "pipeline_model_parallel_size": 1,
    "accumulate_grad_batches": 1,
    "micro_batch_size": 8,
    "precision": "bf16-mixed",
}
```

**Effective batch size:** 8 × 8 × 1 = 64 samples per optimization step

### Configuration 2: Multi-Node, 32 GPUs

For faster training or larger batch sizes across 4 nodes:

```python
"training": {
    "num_nodes": 4,
    "devices": 8,
    "tensor_model_parallel_size": 1,
    "pipeline_model_parallel_size": 1,
    "accumulate_grad_batches": 1,
    "micro_batch_size": 8,
    "precision": "bf16-mixed",
}
```

**Effective batch size:** 8 × 8 × 4 = 256 samples per optimization step

### Configuration 3: Memory-Constrained Setup

For training on GPUs with limited memory (e.g., 16GB):

```python
"training": {
    "num_nodes": 1,
    "devices": 4,
    "tensor_model_parallel_size": 1,
    "pipeline_model_parallel_size": 1,
    "accumulate_grad_batches": 4,  # Maintain effective batch size
    "micro_batch_size": 1,          # Minimal per-GPU batch
    "precision": "bf16-mixed",
    "crop_size": 512,               # Shorter sequences
}
```

**Effective batch size:** 1 × 4 × 1 × 4 = 16 samples per optimization step

### Configuration 4: Tensor Parallelism for Large Models

When model layers don't fit in single GPU memory:

```python
"training": {
    "num_nodes": 1,
    "devices": 8,
    "tensor_model_parallel_size": 2,  # Split layers across 2 GPUs
    "pipeline_model_parallel_size": 1,
    "accumulate_grad_batches": 1,
    "micro_batch_size": 8,
    "precision": "bf16-mixed",
}
```

**Effective batch size:** 8 × 8 ÷ 2 = 32 samples per optimization step (4 data parallel groups)

**Sources:** [README.md:119-162]()

---

## Checkpoint Management in Distributed Training

### Checkpoint Saving

Checkpoints are saved to `experiment_dir` at intervals specified by `steps_to_save_ckpt`:

```python
"training": {
    "experiment_dir": "/path/to/experiment",
    "steps_to_save_ckpt": 100,  # Save every 100 steps
}
```

**Directory structure:**
```
experiment_dir/
├── checkpoints/
│   ├── step_100.ckpt
│   ├── step_200.ckpt
│   └── ...
└── logs/
```

### Loading Initial Checkpoints

To resume training or fine-tune from a checkpoint:

```python
"training": {
    "initial_nemo_ckpt_path": "/path/to/peptron-checkpoint",
}
```

**Use cases:**
- **Resume training:** Continue from last checkpoint after interruption
- **Fine-tuning:** Start from PepTron-base to train PepTron (see [Model Checkpoints](#3.2))
- **Transfer learning:** Adapt to custom datasets

### Distributed Checkpoint Considerations

In multi-node training:
- Only **rank 0** (master node) saves checkpoints
- All nodes must have access to shared filesystem
- Checkpoint loading automatically distributes weights across nodes/GPUs
- NeMo handles weight sharding for model parallel configurations

**Sources:** [README.md:134-138]()

---

## Monitoring and Validation

### Weights & Biases Integration

Training metrics are logged to Weights & Biases:

```python
"training": {
    "wandb_project": "peptron-stable",
    "experiment_name": "your-experiment-name",
}
```

**Logged metrics:**
- Training loss per step
- Learning rate schedule
- Validation metrics at `val_check_interval`
- GPU memory usage
- Throughput (samples/second)

### Validation Schedule

Validation runs periodically during training:

```python
"training": {
    "val_check_interval": 100,     # Run validation every 100 steps
    "limit_val_batches": 3,         # Number of validation batches
    "val_epoch_len": 5,             # Validation samples per epoch
}
```

**Validation datasets:**
- **PDB validation:** CAMEO 2022 test set ([splits/cameo2022_msa.csv]())
- **IDRome validation:** IDRome-o validation split ([splits/IDRome_DB-val-msa.csv]())

**Sources:** [README.md:125-136]()

---

## Common Issues and Solutions

### Issue: Training Doesn't Start

**Symptoms:** Script hangs or fails to initialize

**Solutions:**
1. Verify all data paths exist and are accessible
2. Check that `train_chains_pdb` and `train_chains_idp` CSV files are valid
3. Ensure MSA directories contain .a3m files
4. Verify checkpoint path if using `initial_nemo_ckpt_path`

### Issue: Out of Memory Errors

**Symptoms:** `CUDA out of memory` error during training

**Solutions:**
1. Reduce `micro_batch_size` to 1
2. Increase `accumulate_grad_batches` to maintain effective batch size
3. Enable `tensor_model_parallel_size=2` or higher
4. Reduce `crop_size` parameter

See [README.md:215]() for general memory troubleshooting.

### Issue: Multi-Node Training Not Synchronizing

**Symptoms:** Training starts on only one node, or nodes can't communicate

**Solutions:**
1. Verify network connectivity between nodes
2. Ensure all nodes have access to shared filesystem for `experiment_dir`
3. Check that Docker containers on all nodes can communicate
4. Verify consistent NeMo version across all nodes

### Issue: Checkpoint Loading Failures

**Symptoms:** `Checkpoint loading error` when resuming training

**Solutions:**
1. Verify checkpoint path matches directory structure
2. Ensure model configuration matches checkpoint (don't change parallelism settings)
3. Check that checkpoint was saved completely (not interrupted)

See [README.md:217]() for checkpoint troubleshooting.

**Sources:** [README.md:211-224]()

---

## Performance Optimization

### Throughput Optimization

To maximize training throughput:

| Strategy | Configuration | Trade-off |
|----------|---------------|-----------|
| Larger batch size | Increase `micro_batch_size` | More memory, may affect convergence |
| Gradient accumulation | Increase `accumulate_grad_batches` | Delays optimizer updates |
| More GPUs | Increase `devices` or `num_nodes` | Linear scaling (data parallel) |
| Mixed precision | Use `"bf16-mixed"` | Minimal accuracy impact, 2× faster |

### Convergence Optimization

To maintain training stability:

| Parameter | Recommended Value | Reason |
|-----------|------------------|---------|
| `warmup_steps_percentage` | 0.10 | Gradual learning rate warmup |
| `micro_batch_size` | 8 | Stable gradient estimates |
| `accumulate_grad_batches` | ≥1 | Effective batch size for convergence |
| `precision` | "bf16-mixed" | Balance speed and numerical stability |

### Data Loading Optimization

The data mixing strategy affects training dynamics:

```python
"training": {
    "dataset_prob_pdb": 0.3,   # 30% structured proteins
    "dataset_prob_idp": 0.7,   # 70% disordered proteins
}
```

This ratio is optimized for the full proteome model. See [Data Mixing Strategy](#5.2) for details.

**Sources:** [README.md:119-162]()

---