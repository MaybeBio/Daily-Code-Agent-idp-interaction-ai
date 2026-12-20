

PepTron's data pipeline transforms raw protein structures—both folded PDB entries and disordered IDRome ensembles—into the tensor features consumed by the flow matching engine and ESM2 sequence encoder. The pipeline is organized as a three-stage architecture: **raw feature extraction** (`DataPipeline`), **feature processing and tensorization** (`FeaturePipeline`), and **input transformation and cropping** (`input_pipeline`). Each stage is decoupled and composable, enabling the mixed PDB-IDRome training strategy where disordered ensembles and crystallized structures flow through the same processing path with mode-specific augmentation.

Sources: [data_pipeline.py](/peptron/data/data_pipeline.py#L1-L131), [feature_pipeline.py](/peptron/data/feature_pipeline.py#L1-L131), [input_pipeline.py](/peptron/data/input_pipeline.py#L1-L322)

## Pipeline Architecture Overview

The end-to-end data flow proceeds from structure files on disk through NumPy feature dictionaries, into PyTorch tensors with positional encodings and masks, and finally through cropping and padding to fixed-size batches suitable for Megatron-distributed training.

```mermaid
flowchart TD
    subgraph Stage1["Stage 1: Raw Feature Extraction (DataPipeline)"]
        A1[".npz / .cif / .pdb files"] --> A2["make_mmcif_features / make_pdb_features"]
        A2 --> A3["make_sequence_features"]
        A3 --> A4["aatype, residue_index, all_atom_positions, all_atom_mask"]
        B1["MSA alignment dir (.a3m, .sto)"] --> B2["_parse_msa_data"]
        B2 --> B3["make_msa_features"]
        B3 --> B4["msa, deletion_matrix_int, num_alignments"]
    end

    subgraph Stage2["Stage 2: Feature Processing (FeaturePipeline)"]
        C1["NumPy FeatureDict"] --> C2["make_data_config → select feature names"]
        C2 --> C3["np_to_tensor_dict → TensorDict"]
        C3 --> C4["process_tensors_from_config"]
    end

    subgraph Stage3["Stage 3: Input Transformation (input_pipeline)"]
        D1["TensorDict"] --> D2["nonensembled_transform_fns"]
        D2 --> D3["MSA sampling & clustering"]
        D3 --> D4["random_crop_to_size / make_fixed_size"]
        D4 --> D5["Batch-ready TensorDict"]
    end

    A4 --> C1
    B4 --> C1
    C4 --> D1
```

The `DataPipeline` class serves as the orchestrator for Stage 1, assembling heterogeneous features into a unified `FeatureDict` (a `Mapping[str, np.ndarray]`). The `FeaturePipeline` class wraps Stage 2 and Stage 3, accepting the raw NumPy dictionary and emitting fully transformed PyTorch tensors. This separation ensures that raw features can be cached to disk (as `.npz` files) while the stochastic transforms in Stage 3 are applied fresh each epoch.

Sources: [data_pipeline.py](/peptron/data/data_pipeline.py#L409-L616), [feature_pipeline.py](/peptron/data/feature_pipeline.py#L115-L131)

## Stage 1: Raw Feature Extraction

### Sequence Features

Every protein entry begins with `make_sequence_features`, which constructs the residue-level representation from a raw amino acid string. The function produces six keys in the feature dictionary:

| Feature Key | Shape | Description |
|---|---|---|
| `aatype` | `[num_res, 21]` | One-hot encoding over 20 standard residues + X (unknown) |
| `between_segment_residues` | `[num_res]` | Zero-filled segment boundary indicator |
| `domain_name` | `[1]` (object) | Encoded PDB ID + chain identifier |
| `residue_index` | `[num_res]` | Integer residue position (0-indexed) |
| `seq_length` | `[num_res]` | Repeated total sequence length per residue |
| `sequence` | `[1]` (object) | Encoded raw sequence string |

The one-hot mapping uses `restype_order_with_x`, which maps all 20 standard amino acids plus an unknown token. This is the canonical representation consumed downstream by the `target_feat` and `msa_feat` transformations.

Sources: [data_pipeline.py](/peptron/data/data_pipeline.py#L30-L49)

### Structure Features (mmCIF and PDB Paths)

Two parallel extraction paths handle different structure sources. `make_mmcif_features` processes mmCIF objects parsed by OpenFold's `mmcif_parsing` module, extracting `all_atom_positions` (shape `[num_res, 37, 3]`) and `all_atom_mask` (shape `[num_res, 37]`) for the 37-atom representation, plus metadata fields `resolution` and `release_date`. The `is_distillation` flag is set to `0.0` for mmCIF entries (experimental structures).

`make_pdb_features` processes PDB-parsed `Protein` objects and introduces **confidence-based masking**: when `is_distillation=True`, residues with `b_factors` below `confidence_threshold` (default 50) have their atom masks zeroed out. This ensures that low-confidence distillation-set predictions do not contribute to supervised loss terms—a critical mechanism for self-distillation training data quality.

Sources: [data_pipeline.py](/peptron/data/data_pipeline.py#L52-L141)

### MSA Features

`make_msa_features` converts multiple sequence alignments into integer-encoded arrays. It deduplicates sequences across all provided MSAs, converts each residue to its `HHBLITS_AA_TO_ID` integer index, and produces three output keys:

| Feature Key | Shape | Description |
|---|---|---|
| `msa` | `[num_alignments, num_res]` | Integer-encoded MSA rows |
| `deletion_matrix_int` | `[num_alignments, num_res]` | Deletion counts per position |
| `num_alignments` | `[num_res]` | Total alignment depth per residue |

MSA data is parsed from `.a3m` files (via `parse_a3m`) and `.sto` Stockholm files (via `parse_stockholm`), both produced by the `AlignmentRunner`. If no MSA data is found, a **dummy MSA** containing only the query sequence is inserted as a fallback, ensuring the pipeline never fails on sequences without external alignments.

Sources: [data_pipeline.py](/peptron/data/data_pipeline.py#L143-L176), [data_pipeline.py](/peptron/data/data_pipeline.py#L522-L561)

### IDRome Ensemble Processing

A distinct preprocessing path handles intrinsically disordered protein ensembles from the IDRome database. The `prep_idrome.py` script loads molecular dynamics trajectories (`.xtc` files with `.pdb` topology) using MDTraj, iterates over frames, and stacks `all_atom_positions` across all conformations into a single array of shape `[num_frames, num_res, 37, 3]`. This stacked representation is saved as a compressed `.npz` file, preserving the full conformational ensemble for the flow matching training objective where the model learns to sample from the structural distribution.

Sources: [prep_idrome.py](/dataprep/prep_idrome.py#L148-L182)

## Stage 2: Feature Processing and Tensorization

### Configuration-Driven Feature Selection

`make_data_config` resolves which features to extract based on the mode (`train`, `eval`, `predict`) and configuration flags. The feature name list is assembled from three sources:

1. **Unsupervised features** (`cfg.common.unsupervised_features`): always included—sequence, MSA, and structural mask features
2. **Template features** (`cfg.common.template_features`): included only when `cfg.common.use_templates` is true
3. **Supervised features** (`cfg.supervised.supervised_features`): included only when `cfg[mode].supervised` is true—ground truth positions, frames, and torsion angles

If `mode_cfg.crop_size` is `None`, it is dynamically set to the actual sequence length, meaning no cropping occurs (used in prediction mode).

Sources: [feature_pipeline.py](/peptron/data/feature_pipeline.py#L51-L70)

### NumPy-to-Tensor Conversion

`np_to_tensor_dict` performs the bridge from NumPy to PyTorch, converting only the features named in the selection list and discarding all others. This filtering is essential for memory efficiency: raw feature dictionaries may contain large MSA arrays and template features that are unnecessary in certain modes. The `deletion_matrix_int` key is renamed to `deletion_matrix` and cast to `float32` at this stage, matching downstream expectations.

Sources: [feature_pipeline.py](/peptron/data/feature_pipeline.py#L30-L48)

### Clamped FAPE Control

After tensor processing, `np_example_to_features` injects the `use_clamped_fape` tensor—a binary control signal for the FAPE loss. During training, each sample randomly clamps FAPE with probability `cfg.supervised.clamp_prob`, producing a tensor of shape `[max_recycling_iters + 1]`. During evaluation, clamping is always disabled (all zeros). This stochastic clamping is a key regularization technique inherited from AlphaFold2.

Sources: [feature_pipeline.py](/peptron/data/feature_pipeline.py#L73-L112)

## Stage 3: Input Transformation Pipeline

The transformation pipeline applies a carefully ordered sequence of composable functions to the tensor dictionary. These functions are divided into **non-ensembled transforms** (applied once per sample) and are orchestrated by `nonensembled_transform_fns`.

### Transform Execution Order

The transforms execute in a strict sequence that respects data dependencies:

| Phase | Transforms | Purpose |
|---|---|---|
| **Cast & Correct** | `cast_to_64bit_ints`, `correct_msa_restypes`, `squeeze_features` | Type normalization and MSA residue correction |
| **Masking** | `randomly_replace_msa_with_unknown(0.0)`, `make_seq_mask`, `make_msa_mask` | Construct boolean masks for sequence and MSA |
| **Profiling** | `make_hhblits_profile` | Compute position-specific scoring matrix from MSA |
| **Template** | `fix_templates_aatype`, `make_template_mask`, `make_pseudo_beta("template_")` | Process template features (conditional) |
| **Supervised** | `make_atom14_positions`, `atom37_to_frames`, `atom37_to_torsion_angles`, `make_pseudo_beta`, `get_backbone_frames`, `get_chi_angles` | Ground truth structural features (conditional) |
| **MSA Sampling** | `sample_msa`, `make_masked_msa`, `nearest_neighbor_clusters`, `summarize_clusters` | MSA subsampling and cluster feature computation |
| **Cropping** | `crop_extra_msa`, `random_crop_to_size` | Spatial and MSA dimension reduction |
| **Padding** | `make_fixed_size` | Pad to fixed tensor dimensions for batching |

Sources: [input_pipeline.py](/peptron/data/input_pipeline.py#L146-L285)

### Random Cropping

`random_crop_to_size` performs stochastic spatial cropping along the residue dimension. Given a `crop_size` parameter, it selects a contiguous window of residues, applying the same crop to all feature tensors according to their shape schema. Template features are handled specially: when `subsample_templates` is enabled, templates are randomly permuted before cropping to approximate uniform template subsampling. The crop anchor is deterministic when `use_clamped_fape` is active (right-anchored), ensuring that clamped and unclamped versions of the same crop are aligned.

Sources: [input_pipeline.py](/peptron/data/input_pipeline.py#L25-L106)

### Fixed-Size Padding

`make_fixed_size` pads all tensors to uniform dimensions required for batched GPU computation. The padding is guided by a `shape_schema` that maps each feature key to a symbolic shape (using `NUM_RES`, `NUM_MSA_SEQ`, `NUM_EXTRA_SEQ`, `NUM_TEMPLATES` placeholders). Each dimension is padded to the configured maximum, with zero-fill as the default padding value. The `extra_cluster_assignment` key is explicitly excluded from padding to avoid unnecessary data transfer to the accelerator.

Sources: [input_pipeline.py](/peptron/data/input_pipeline.py#L110-L143)

## Dataset Classes and Sampling

### OpenFoldSingleDataset

The primary dataset class loads pre-processed `.npz` files from disk. Its `__getitem__` method performs a two-phase retrieval: (1) load structural features from the `.npz` file, with optional conformation subsampling for IDRome ensembles, and (2) load MSA features from the alignment directory via `DataPipeline._process_msa_feats`. The two feature dictionaries are merged before passing through the `FeaturePipeline`.

For IDRome data where `all_atom_positions` has shape `[num_confs, num_res, 37, 3]`, two subsampling strategies are available: `subsample_pos=True` randomly selects one conformation per access (stochastic augmentation), while `num_confs=N` deterministically indexes conformations, expanding the effective dataset size by the ensemble cardinality.

Sources: [data.py](/peptron/data/data.py#L42-L211)

### OpenFoldDataset (Stochastic Filtering)

`OpenFoldDataset` wraps multiple constituent datasets with AlphaFold2-style stochastic filtering. Two filter types are applied:

- **Deterministic filters** (`deterministic_train_filter`): hard rejection based on resolution > 9 Å or single-amino-acid proportion > 0.8
- **Stochastic filters** (`get_stochastic_train_filter_prob`): probabilistic acceptance inversely proportional to cluster size (deduplication) and sequence length (length-balanced sampling)

Each epoch, the dataset "rerolls" by sampling dataset indices according to the configured `probabilities` (e.g., PDB vs. distillation mix ratio), then applies both filter types to each candidate sample.

Sources: [data.py](/peptron/data/data.py#L214-L347)

### OpenFoldBatchCollator

The collator handles variable-length proteins within a batch by padding each tensor dimension to the maximum size observed across the batch. It uses a `dict_multimap` pattern to recursively apply `pad_and_stack` to every tensor leaf, with zero-fill padding and consistent-rank validation. This is critical because `crop_size` may equal the native sequence length in predict mode, producing differently-sized tensors that cannot be naively stacked.

Sources: [data.py](/peptron/data/data.py#L349-L397)

## Data Module and Distributed Integration

### ESMFoldDataModule

The `ESMFoldDataModule` extends `MegatronDataModule` from NVIDIA's NeMo/BioNeMo framework, integrating PepTron's data pipeline with Megatron's distributed data parallelism. It wraps datasets in `MultiEpochDatasetResampler` and `IdentityMultiEpochDatasetWrapper` for efficient multi-epoch iteration without re-shuffling overhead.

The `structure_data_step` function implements **pipeline-stage-aware key filtering**: only `input_ids` and metadata keys are routed to the first pipeline stage (ESM2 encoder), while the full set of structural features (atom positions, rigid groups, MSA features, flow matching inputs) is routed to the last pipeline stage. This minimizes inter-stage communication in pipeline-parallel training.

Sources: [datamodule.py](/peptron/data/datamodule.py#L38-L131), [datamodule.py](/peptron/data/datamodule.py#L133-L297)

### Feature Routing by Pipeline Stage

The data step categorizes features into three groups that align with Megatron's pipeline parallel stages:

| Stage | Features |
|---|---|
| **First stage** (ESM2 encoder) | `input_ids`, `name`, `resolution` |
| **Last stage** (structure head) | `aatype`, `residue_index`, `atom_mask`, `seq_length`, `seq_mask`, `bert_mask`, `target_feat`, atom14/atom37 masks and mappings, `use_clamped_fape` |
| **Last stage** (ground truth) | `all_atom_positions`, `all_atom_mask`, `atom14_gt_positions`, `atom14_alt_gt_positions`, rigid group frames, `backbone_rigid_tensor`, `chi_angles_sin_cos`, `ref_prot` |
| **Last stage** (CFM inputs) | `msa_mask`, `msa_row_mask`, `pseudo_beta`, `extra_msa`, `extra_has_deletion`, `extra_deletion_value`, `msa_feat` |

String-valued keys like `name` are converted to ASCII integer tensors via `str_to_ascii` before GPU transfer, as Megatron's communication primitives require numeric tensors.

Sources: [datamodule.py](/peptron/data/datamodule.py#L60-L130)

## Protein Representation

The `Protein` dataclass in `peptron/data/protein.py` provides the canonical in-memory representation used throughout inference and evaluation. It stores `atom_positions` (`[num_res, 37, 3]`), `aatype` (`[num_res]`), `atom_mask` (`[num_res, 37]`), `residue_index`, `b_factors`, and an optional `chain_index` for multi-chain predictions. Factory functions `from_pdb_string`, `from_mmcif_string`, and `from_dict` provide construction from various input formats, while `output_to_protein` converts model output dictionaries back into `Protein` instances for PDB serialization and metric computation.

Sources: [protein.py](/peptron/data/protein.py#L31-L112)

## Sequence Encoding Utilities

The `misc.py` module provides `encode_sequence` and `batch_encode_sequences` for multi-chain sequence encoding with chain linkers. When multiple chains are present (separated by `:` in the sequence string), a 25-residue glycine linker is inserted between chains, and `residue_index` is offset by 512 per chain to prevent index collisions. A `linker_mask` tensor flags genuine residues (1.0) versus linker residues (0.0), enabling loss masking on artificial linker positions. The `collate_dense_tensors` function handles variable-length batch padding, mirroring the collation logic in `OpenFoldBatchCollator`.

Sources: [misc.py](/peptron/data/misc.py#L10-L82)

> [!TIP]
> When working with IDRome ensemble data, note that `all_atom_positions` is stored as `[num_confs, num_res, 37, 3]` in the `.npz` files. The `subsample_pos=True` flag on `OpenFoldSingleDataset` randomly selects one conformation per `__getitem__` call, providing implicit data augmentation during training—each epoch sees a different random conformation from each ensemble.

> [!TIP]
> The `structure_data_step` function is the critical integration point between PepTron's OpenFold-style feature pipeline and Megatron's pipeline-parallel training. Features are explicitly partitioned by pipeline stage: only `input_ids` flows to stage 0 (ESM2), while all structural and CFM features flow to the last stage. When adding new feature keys, they must be registered in the appropriate `required_keys.update()` block or they will be silently dropped during distributed training.

## Suggested Reading

The data pipeline feeds directly into the training strategy and loss computation. For the mixed PDB-IDRome curriculum that governs how these two data sources are blended during training, see [Mixed PDB-IDRome Training Strategy](12-mixed-pdb-idrome-training-strategy). For how the processed features are consumed by the loss functions, particularly the flow matching loss on structural features, see [Loss Functions and Validation Metrics](13-loss-functions-and-validation-metrics). For the Megatron distributed infrastructure that executes pipeline-parallel training with the stage-aware feature routing described above, see [Megatron Distributed Training](14-megatron-distributed-training).