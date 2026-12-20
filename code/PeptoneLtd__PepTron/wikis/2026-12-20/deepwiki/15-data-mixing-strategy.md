# Data Mixing Strategy

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)

</details>



## Purpose and Scope

This document describes the data mixing strategy used during PepTron training, which combines structured protein data from the PDB with disordered protein ensemble data from IDRome-o. The strategy employs probabilistic sampling to balance these heterogeneous datasets and uses cluster-based temporal splitting to ensure proper validation.

For overall training configuration parameters, see [Training Configuration](#5.1). For details on data preparation pipelines that produce the datasets used here, see [Data Preparation Pipeline](#4).

---

## Overview

PepTron's data mixing strategy addresses the challenge of training a single model to handle both highly structured proteins and intrinsically disordered proteins (IDPs). The strategy combines two complementary datasets with a fixed sampling probability:

- **30% PDB data**: Structured protein conformations from the Protein Data Bank
- **70% IDRome-o data**: Ensemble conformations of intrinsically disordered proteins

This asymmetric mixing ratio reflects the training objective of fine-tuning a structure-focused base model (PepTron-base) to also handle disordered regions, creating the full-proteome PepTron model.

**Sources:** [README.md:154-156]()

---

## Dataset Composition

### Two-Dataset Training Architecture

```mermaid
graph LR
    subgraph "PDB Dataset (30%)"
        PDBChains["pdb_mmcif_msa.csv<br/>Train Chains"]
        PDBData["PDB NPZ Directory<br/>Structured Conformations"]
        PDBMSA["PDB MSA Directory<br/>.a3m files"]
    end
    
    subgraph "IDRome-o Dataset (70%)"
        IDPChains["IDRome_DB-train-msa.csv<br/>Train Chains"]
        IDPData["IDRome NPZ Directory<br/>Ensemble Conformations"]
        IDPMSA["IDRome MSA Directory<br/>.a3m files"]
    end
    
    subgraph "Configuration Parameters"
        ProbPDB["dataset_prob_pdb: 0.3"]
        ProbIDP["dataset_prob_idp: 0.7"]
    end
    
    subgraph "Training Pipeline"
        Sampler["Probabilistic Sampler"]
        TrainLoop["Training Loop<br/>peptron/train.py"]
    end
    
    PDBChains --> Sampler
    PDBData --> Sampler
    PDBMSA --> Sampler
    
    IDPChains --> Sampler
    IDPData --> Sampler
    IDPMSA --> Sampler
    
    ProbPDB --> Sampler
    ProbIDP --> Sampler
    
    Sampler --> TrainLoop
```

**Sources:** [README.md:141-156]()

### Dataset Properties

| Dataset | Source | Content Type | Sampling Probability | Chain File | Data Directory | MSA Directory |
|---------|--------|--------------|---------------------|------------|----------------|---------------|
| PDB | Protein Data Bank | Single structured conformations | 0.3 (30%) | `splits/pdb_mmcif_msa.csv` | `train_data_dir_pdb` | `train_msa_dir_pdb` |
| IDRome-o | IDP-o predictions | Ensemble trajectories | 0.7 (70%) | `splits/IDRome_DB-train-msa.csv` | `train_data_dir_idp` | `train_msa_dir_idp` |

**Sources:** [README.md:147-156]()

---

## Probabilistic Sampling Mechanism

### Configuration Parameters

The mixing strategy is controlled by two configuration parameters in `peptron/model/config.py`:

```python
"dataset_prob_pdb": 0.3,
"dataset_prob_idp": 0.7,
```

These probabilities determine the likelihood of sampling from each dataset during each training iteration. The values must sum to 1.0.

**Sources:** [README.md:154-155]()

### Sampling Flow During Training

```mermaid
graph TD
    Start["Training Iteration Begins"]
    Random["Generate Random Number<br/>uniform(0, 1)"]
    Decision{"Random < 0.3?"}
    
    SamplePDB["Sample from PDB Dataset<br/>pdb_mmcif_msa.csv"]
    LoadPDB["Load NPZ + MSA<br/>train_data_dir_pdb<br/>train_msa_dir_pdb"]
    
    SampleIDP["Sample from IDRome-o Dataset<br/>IDRome_DB-train-msa.csv"]
    LoadIDP["Load NPZ + MSA<br/>train_data_dir_idp<br/>train_msa_dir_idp"]
    
    Process["Process Batch<br/>Forward Pass + Loss"]
    
    Start --> Random
    Random --> Decision
    Decision -->|Yes| SamplePDB
    Decision -->|No| SampleIDP
    
    SamplePDB --> LoadPDB
    SampleIDP --> LoadIDP
    
    LoadPDB --> Process
    LoadIDP --> Process
```

**Sources:** [README.md:141-156]()

### Rationale for 30/70 Split

The asymmetric 30/70 ratio serves multiple purposes:

1. **Transfer Learning Focus**: PepTron training starts from PepTron-base (pre-trained on PDB). The higher IDP sampling probability (70%) emphasizes learning disordered protein behavior while maintaining structured protein capabilities.

2. **Dataset Size Balance**: IDRome-o contains ensemble trajectories with multiple conformations per protein, while PDB contains single conformations. The 70% sampling partially compensates for the difference in effective data volume per protein.

3. **Target Distribution**: The ratio biases the model toward better performance on the full proteome, including intrinsically disordered regions which are underrepresented in single-structure datasets.

**Sources:** [README.md:32-33](), [README.md:154-156]()

---

## Cluster-Based Temporal Splitting

### Temporal Split Strategy

To prevent data leakage and ensure valid performance evaluation, PepTron uses temporal splitting for the PDB dataset:

```mermaid
graph TB
    subgraph "PDB Dataset Processing"
        AllPDB["All PDB Chains<br/>pdb_mmcif_msa.csv"]
        ClusterScript["cluster_chains.py<br/>40% sequence similarity"]
        Clusters["pdb_clusters<br/>Cluster File"]
    end
    
    subgraph "Temporal Split Parameters"
        Cutoff["train_cutoff: 2020-05-01"]
    end
    
    subgraph "Dataset Splits"
        TrainPDB["Training Set<br/>Released before 2020-05-01"]
        ValCAMEO["Validation Set<br/>cameo2022_msa.csv<br/>Released after cutoff"]
    end
    
    AllPDB --> ClusterScript
    ClusterScript --> Clusters
    Clusters --> TrainPDB
    Clusters --> ValCAMEO
    Cutoff --> TrainPDB
    Cutoff --> ValCAMEO
```

**Sources:** [README.md:93](), [README.md:156-157]()

### Clustering Configuration

| Parameter | Value | Purpose |
|-----------|-------|---------|
| `train_clusters` | `/path/to/pdb_clusters` | Path to pre-computed cluster file at 40% sequence similarity |
| `train_cutoff` | `"2020-05-01"` | Temporal split date for train/validation separation |
| Similarity threshold | 40% | MMseqs2 clustering threshold for sequence redundancy reduction |

The clustering ensures that proteins in the validation set (`cameo2022_msa.csv`) are not sequence-similar to any proteins in the training set, preventing the model from memorizing similar structures.

**Sources:** [README.md:93](), [README.md:156-157]()

### Validation Split Composition

```mermaid
graph LR
    subgraph "PDB Validation"
        ValPDB["cameo2022_msa.csv<br/>Post-2020 structures"]
        ValPDBData["val_data_dir_pdb<br/>NPZ files"]
        ValPDBMSA["val_msa_dir_pdb<br/>MSA files"]
    end
    
    subgraph "IDRome-o Validation"
        ValIDP["IDRome_DB-val-msa.csv<br/>Held-out sequences"]
        ValIDPData["Validation NPZ files"]
        ValIDPMSA["Validation MSA files"]
    end
    
    subgraph "Validation Process"
        ValLoop["Validation Checks<br/>val_check_interval: 100"]
        ValBatches["limit_val_batches: 3"]
    end
    
    ValPDB --> ValLoop
    ValPDBData --> ValLoop
    ValPDBMSA --> ValLoop
    
    ValIDP --> ValLoop
    ValIDPData --> ValLoop
    ValIDPMSA --> ValLoop
    
    ValLoop --> ValBatches
```

The validation pipeline evaluates the model on both PDB structures (using CAMEO 2022 targets) and IDRome-o validation splits, ensuring performance is assessed across both structured and disordered proteins.

**Sources:** [README.md:94](), [README.md:148]()

---

## Implementation Details

### Configuration Structure

The data mixing strategy is implemented through the training configuration in `peptron/model/config.py` under the `"training"` section:

```
training:
  # Dataset paths
  train_data_dir_pdb: /path/to/pdb_mmcif_npz_dir
  train_msa_dir_pdb: /path/to/pdb_msa_dir
  train_chains_pdb: splits/pdb_mmcif_msa.csv
  
  train_data_dir_idp: /path/to/IDRome_train_dir
  train_msa_dir_idp: /path/to/IDRome_train_msa_dir
  train_chains_idp: splits/IDRome_DB-train-msa.csv
  
  # Mixing probabilities
  dataset_prob_pdb: 0.3
  dataset_prob_idp: 0.7
  
  # Temporal split
  train_clusters: /path/to/pdb_clusters
  train_cutoff: "2020-05-01"
  
  # Validation
  val_data_dir_pdb: /path/to/pdb_mmcif_npz_dir
  val_msa_dir_pdb: /path/to/cameo2022_msa_dir
  valid_chains_pdb: splits/cameo2022_msa.csv
```

**Sources:** [README.md:119-162]()

### Training Epoch Configuration

The mixing strategy operates within the context of epoch and batch configuration:

| Parameter | Default Value | Impact on Mixing |
|-----------|---------------|------------------|
| `train_epoch_len` | 80000 | Total samples per epoch; distributed across datasets according to probabilities |
| `micro_batch_size` | 8 | Batch size for each forward pass |
| `accumulate_grad_batches` | 1 | Gradient accumulation steps |

With `train_epoch_len: 80000` and the 30/70 split, each epoch samples approximately:
- 24,000 PDB structures (30% × 80,000)
- 56,000 IDRome-o conformations (70% × 80,000)

**Sources:** [README.md:126](), [README.md:128](), [README.md:133]()

### Data Loading Pipeline

```mermaid
graph TD
    Config["config.py<br/>peptron_o_mixed"]
    
    subgraph "Dataset Samplers"
        PDBSampler["PDB Sampler<br/>prob=0.3"]
        IDPSampler["IDP Sampler<br/>prob=0.7"]
    end
    
    subgraph "Data Loaders"
        PDBCSV["CSV Reader<br/>pdb_mmcif_msa.csv"]
        IDPCSV["CSV Reader<br/>IDRome_DB-train-msa.csv"]
        
        PDBLoader["NPZ + MSA Loader<br/>PDB"]
        IDPLoader["NPZ + MSA Loader<br/>IDRome-o"]
    end
    
    subgraph "Batch Formation"
        Collate["Batch Collation<br/>Padding & Masking"]
        Batch["Training Batch<br/>micro_batch_size=8"]
    end
    
    Config --> PDBSampler
    Config --> IDPSampler
    
    PDBSampler --> PDBCSV
    IDPSampler --> IDPCSV
    
    PDBCSV --> PDBLoader
    IDPCSV --> IDPLoader
    
    PDBLoader --> Collate
    IDPLoader --> Collate
    
    Collate --> Batch
```

**Sources:** [README.md:141-156]()

---

## Transfer Learning Context

The data mixing strategy is designed specifically for the transfer learning phase where PepTron-base is fine-tuned to create PepTron:

### Model Freezing Configuration

```
encoder_frozen: True
structure_frozen: False
```

During mixed-dataset training:
- The **encoder** (sequence processing) remains frozen, preserving learned sequence representations from PDB pre-training
- The **structure head** (coordinate prediction) is trained on both datasets, learning to handle disorder while maintaining structured protein capabilities

**Sources:** [README.md:159-160]()

### Two-Stage Training Pipeline

```mermaid
graph LR
    subgraph "Stage 1: Pre-training"
        PDBOnly["PDB Only<br/>100% structured"]
        PreTrain["Train Full Model"]
        BaseCheckpoint["PepTron-base<br/>checkpoint"]
    end
    
    subgraph "Stage 2: Fine-tuning"
        MixedData["Mixed Dataset<br/>30% PDB + 70% IDP"]
        FineTune["Train Structure Head<br/>encoder_frozen: True"]
        FinalCheckpoint["PepTron<br/>checkpoint"]
    end
    
    PDBOnly --> PreTrain
    PreTrain --> BaseCheckpoint
    
    BaseCheckpoint --> FineTune
    MixedData --> FineTune
    FineTune --> FinalCheckpoint
```

The 30/70 mixing ratio in Stage 2 ensures the model learns disordered protein behavior (70% emphasis) while maintaining structured protein performance through continued exposure to PDB data (30% maintenance).

**Sources:** [README.md:32-33](), [README.md:159-160]()

---

## Summary

PepTron's data mixing strategy implements a probabilistic 30/70 split between PDB and IDRome-o datasets during fine-tuning. This strategy, combined with cluster-based temporal splitting and selective model freezing, enables training a single model that performs well across the full spectrum of protein disorder. The configuration is centralized in `peptron/model/config.py` under the `peptron_o_mixed` configuration and executed by `peptron/train.py`.

**Sources:** [README.md:76-163]()

---