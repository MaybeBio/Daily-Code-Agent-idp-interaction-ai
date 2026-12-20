# Model Checkpoints

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)

</details>



## Purpose and Scope

This document describes the pre-trained model checkpoints available for PepTron, their training lineage, format, and appropriate use cases. It covers the two primary checkpoint variants (`PepTron-base` and `PepTron`), how they are created, and how to use them for inference or transfer learning.

For information about configuring training to produce new checkpoints, see [Training Configuration](#5.1). For details on loading checkpoints during inference, see [Inference Pipeline Stages](#6.2).

## Checkpoint Variants

PepTron provides two pre-trained checkpoint variants, each trained for different purposes and optimal for different use cases:

| Checkpoint Name | Training Data | Primary Use Case | Availability |
|----------------|---------------|------------------|--------------|
| `PepTron-base` | PDB (structured proteins only) | Structured protein prediction, transfer learning base | Zenodo |
| `PepTron` | PDB + IDRome-o (structured + disordered) | Full proteome prediction (recommended) | Zenodo |

Both checkpoints are available for download from [Zenodo record 17306061](https://zenodo.org/records/17306061).

**Sources:** [README.md:28-33]()

## Checkpoint Training Lineage

The two checkpoint variants follow a sequential training strategy where `PepTron-base` serves as the foundation for the final `PepTron` model:

```mermaid
graph TB
    subgraph Stage1["Stage 1: Pre-training"]
        PDBData["PDB Dataset<br/>(Structured Proteins)<br/>splits/pdb_chains_msa.csv"]
        PreTrain["Training Process<br/>peptron/train.py<br/>config: peptron_o_mixed"]
        BaseCheckpoint["PepTron-base Checkpoint<br/>experiment_dir/checkpoints/<br/>Structured protein expertise"]
    end
    
    subgraph Stage2["Stage 2: Fine-tuning"]
        MixedData["Mixed Dataset<br/>30% PDB + 70% IDRome-o<br/>dataset_prob_pdb: 0.3<br/>dataset_prob_idp: 0.7"]
        FineTune["Fine-tuning Process<br/>encoder_frozen: True<br/>structure_frozen: False<br/>initial_nemo_ckpt_path"]
        FinalCheckpoint["PepTron Checkpoint<br/>experiment_dir/checkpoints/<br/>Full proteome capability"]
    end
    
    PDBData --> PreTrain
    PreTrain --> BaseCheckpoint
    BaseCheckpoint --> FineTune
    MixedData --> FineTune
    FineTune --> FinalCheckpoint
    
    style BaseCheckpoint fill:#f9f9f9
    style FinalCheckpoint fill:#f9f9f9
```

### Stage 1: PepTron-base Creation

The first stage trains exclusively on structured proteins from the PDB dataset. This establishes the model's understanding of folded protein conformations and domain structures.

**Training Configuration:**
- **Data Source:** PDB mmCIF files processed into NPZ format
- **Training Split:** Temporal split with cutoff `2020-05-01` (parameter `train_cutoff`)
- **Validation:** CAMEO 2022 targets (`splits/cameo2022_msa.csv`)
- **Clustering:** 40% sequence similarity clusters (`pdb_clusters`) to prevent data leakage

**Sources:** [README.md:77-94](), [README.md:154-158]()

### Stage 2: PepTron Creation

The second stage fine-tunes `PepTron-base` on a mixture of structured and disordered proteins to create the final `PepTron` checkpoint.

**Training Configuration:**
- **Data Mix:** 30% PDB (`dataset_prob_pdb: 0.3`) + 70% IDRome-o (`dataset_prob_idp: 0.7`)
- **Transfer Learning:** Encoder frozen (`encoder_frozen: True`), structure module trainable (`structure_frozen: False`)
- **Initial Checkpoint:** Loaded via `initial_nemo_ckpt_path` parameter pointing to `PepTron-base`
- **IDP Data:** IDRome-o ensemble trajectories (`splits/IDRome_DB-train-msa.csv`, `splits/IDRome_DB-val-msa.csv`)

**Sources:** [README.md:96-106](), [README.md:138-162]()

## Checkpoint File Structure

### Download and Extraction

Checkpoints are distributed as compressed tar archives (`.tar.gz`) from Zenodo. After extraction, the checkpoint directory structure follows the NeMo framework format:

```
peptron-checkpoint/
├── model_config.yaml          # Model architecture configuration
├── model_weights.ckpt         # PyTorch state dict with trained parameters
├── optimizer_states.ckpt      # Optimizer state (for resuming training)
├── scheduler_states.ckpt      # Learning rate scheduler state
└── trainer_state.yaml         # Training metadata and step count
```

**Extraction Example:**
```bash
# From README.md:59-61
tar -xzf PepTron.tar.gz
# Results in: peptron-checkpoint/
```

**Sources:** [README.md:57-61]()

### Configuration Integration

Checkpoints are loaded via the `initial_nemo_ckpt_path` parameter in the training configuration:

[peptron/model/config.py:138]()
```python
"initial_nemo_ckpt_path": "/path/to/initial/checkpoint",
```

The checkpoint path is also required for inference operations, specified via environment variables in the inference script:

[README.md:68]()
```bash
export CKPT_PATH="/path/to/the/peptron-checkpoint"
```

**Sources:** [README.md:68](), [README.md:138]()

## Usage Scenarios

### Scenario 1: Full Proteome Inference (Recommended)

**Checkpoint:** `PepTron`

Use this checkpoint for generating structure ensembles of any protein sequence, including those with disordered regions, multi-domain architectures, or intrinsically disordered proteins (IDPs).

**Configuration:**
```python
# peptron/infer.py
EXEC_CONFIG = config_flags.DEFINE_config_file(
    'config', 
    'peptron/model/config.py:peptron_o_inference_cueq'
)
```

**Recommended For:**
- General-purpose protein structure prediction
- Multi-domain proteins
- Proteins with disordered regions
- Therapeutic targets

**Sources:** [README.md:32-33](), [README.md:37-73]()

### Scenario 2: Structured Protein Inference

**Checkpoint:** `PepTron-base`

Use this checkpoint when working exclusively with structured, folded proteins where disorder is not expected or relevant.

**Recommended For:**
- Globular protein domains
- Enzyme active site modeling
- Protein engineering of structured scaffolds

**Sources:** [README.md:33-34]()

### Scenario 3: Transfer Learning

**Checkpoint:** Either `PepTron-base` or `PepTron`

Both checkpoints can serve as initialization for custom fine-tuning on specialized datasets or experimental conditions.

```mermaid
graph LR
    subgraph Initialization["Checkpoint Initialization"]
        BaseOption["PepTron-base<br/>(Structured bias)"]
        FullOption["PepTron<br/>(Full proteome bias)"]
    end
    
    subgraph Transfer["Transfer Learning Process"]
        CustomData["Custom Dataset<br/>User-specific NPZ files<br/>Custom CSV splits"]
        FreezeConfig["Freezing Strategy<br/>encoder_frozen<br/>structure_frozen"]
        TrainProcess["peptron/train.py<br/>initial_nemo_ckpt_path"]
    end
    
    subgraph Output["Custom Checkpoint"]
        CustomCKPT["Specialized Model<br/>experiment_dir/checkpoints/"]
    end
    
    BaseOption --> TrainProcess
    FullOption --> TrainProcess
    CustomData --> TrainProcess
    FreezeConfig --> TrainProcess
    TrainProcess --> CustomCKPT
    
    style CustomCKPT fill:#f9f9f9
```

**Freezing Parameters:**

| Parameter | Purpose | Typical Value for Transfer Learning |
|-----------|---------|-------------------------------------|
| `encoder_frozen` | Freeze ESM2-based sequence encoder | `True` (retain sequence understanding) |
| `structure_frozen` | Freeze structure prediction head | `False` (adapt to new data) |
| `pretrained_structure_head_path` | Optional separate structure head initialization | `""` (empty if using full checkpoint) |

**Transfer Learning Configuration:**
[peptron/model/config.py:159-162]()
```python
"encoder_frozen": True,
"structure_frozen": False,
"pretrained_structure_head_path": "",
```

**Sources:** [README.md:138](), [README.md:159-162]()

## Checkpoint Management During Training

### Checkpoint Saving Strategy

Training checkpoints are automatically saved according to the configuration parameters:

| Parameter | Description | Default Value |
|-----------|-------------|---------------|
| `experiment_dir` | Root directory for all training outputs | `/path/to/your/experiment/dir` |
| `steps_to_save_ckpt` | Save checkpoint every N training steps | `100` |
| `val_check_interval` | Validate and potentially save every N steps | `100` |

Checkpoints are saved to: `{experiment_dir}/checkpoints/`

**Configuration Location:** [peptron/model/config.py:121-136]()

**Sources:** [README.md:121-136]()

### Checkpoint Loading for Resumption

To resume training from a saved checkpoint, specify the checkpoint directory path:

```python
"initial_nemo_ckpt_path": "/path/to/experiment_dir/checkpoints/step_500"
```

The training process will restore:
- Model weights
- Optimizer state
- Learning rate scheduler state
- Training step counter
- Random number generator states (for reproducibility)

**Sources:** [README.md:138]()

## Checkpoint-Related Configuration Parameters

### Inference Configuration

The inference configuration (`peptron_o_inference_cueq`) requires checkpoint specification via command-line or environment variables:

```bash
# run_peptron_infer.sh pattern
export CKPT_PATH="/path/to/the/peptron-checkpoint"
sh run_peptron_infer.sh
```

**Key Inference Parameters:**
- `samples`: Number of ensemble members to generate per sequence
- `steps`: Number of diffusion denoising steps
- `max_batch_size`: Parallel structure generation batch size
- `num_gpus`: GPU allocation for inference

**Sources:** [README.md:66-73](), [README.md:177-190]()

### Training Configuration

The training configuration (`peptron_o_mixed`) includes checkpoint-related parameters:

[peptron/model/config.py:110-113]()
```python
EXEC_CONFIG = config_flags.DEFINE_config_file(
    'config', 
    'peptron/model/config.py:peptron_o_mixed'
)
```

**Sources:** [README.md:110-113]()

## Checkpoint Compatibility and Versioning

### Model Architecture Compatibility

Checkpoints are tied to specific model architectures defined in the configuration. Key compatibility requirements:

- **ESM2 Encoder Configuration:** Must match the sequence encoder architecture
- **Structure Module Configuration:** Must match the structure prediction head
- **Diffusion Parameters:** Flow matching configuration must be consistent

**Troubleshooting Checkpoint Loading:**

From [README.md:217]():
> **Checkpoint Loading Error**: Verify checkpoint path and model configuration compatibility

If you encounter checkpoint loading errors:
1. Verify the checkpoint path exists and is accessible
2. Ensure the configuration (`peptron_o_inference_cueq` or `peptron_o_mixed`) matches the checkpoint's training configuration
3. Check that the model architecture parameters (encoder size, structure module size) match

**Sources:** [README.md:217]()

## Checkpoint Distribution and Access

```mermaid
graph TB
    subgraph Storage["Checkpoint Storage"]
        Zenodo["Zenodo Repository<br/>DOI: 10.5281/zenodo.17306061<br/>PepTron.tar.gz<br/>PepTron-base.tar.gz"]
    end
    
    subgraph Download["Download Process"]
        Manual["Manual Download<br/>Web browser"]
        Script["Scripted Download<br/>wget/curl"]
    end
    
    subgraph Local["Local Usage"]
        Extract["Extraction<br/>tar -xzf"]
        InferPath["Inference Path<br/>CKPT_PATH env var"]
        TrainPath["Training Path<br/>initial_nemo_ckpt_path"]
    end
    
    Zenodo --> Manual
    Zenodo --> Script
    Manual --> Extract
    Script --> Extract
    Extract --> InferPath
    Extract --> TrainPath
    
    style Zenodo fill:#f9f9f9
```

**Access Information:**
- **Repository:** [https://zenodo.org/records/17306061](https://zenodo.org/records/17306061)
- **DOI:** 10.5281/zenodo.17306061
- **License:** Apache License 2.0 (same as source code)

**File Sizes:**
- `PepTron.tar.gz`: Large (~GB scale)
- `PepTron-base.tar.gz`: Large (~GB scale)

**Sources:** [README.md:3-4](), [README.md:30-33](), [README.md:57-61]()

---