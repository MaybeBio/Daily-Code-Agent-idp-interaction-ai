# Glossary

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [PARITY.md](PARITY.md)
- [README.md](README.md)
- [converters/common.py](converters/common.py)
- [converters/esmfold2.py](converters/esmfold2.py)
- [dev/oracles/HOLES.md](dev/oracles/HOLES.md)
- [dev/oracles/conditioning_parity.py](dev/oracles/conditioning_parity.py)
- [dev/oracles/confidence_parity.py](dev/oracles/confidence_parity.py)
- [dev/oracles/esmfold2_msa_alphabet.py](dev/oracles/esmfold2_msa_alphabet.py)
- [dev/oracles/run_all_parity.sh](dev/oracles/run_all_parity.sh)
- [dev/oracles/template_parity.py](dev/oracles/template_parity.py)
- [dev/oracles/trunk_init_parity.py](dev/oracles/trunk_init_parity.py)
- [src/alphafold3/data/featurisation.py](src/alphafold3/data/featurisation.py)
- [src/alphafold3/model/atom_layout/atom_layout.py](src/alphafold3/model/atom_layout/atom_layout.py)
- [src/alphafold3/model/features.py](src/alphafold3/model/features.py)
- [src/alphafold3/model/model_config.py](src/alphafold3/model/model_config.py)
- [src/alphafold3/model/model_registry.py](src/alphafold3/model/model_registry.py)
- [src/alphafold3/model/network/evoformer.py](src/alphafold3/model/network/evoformer.py)
- [src/alphafold3/model/network/featurization.py](src/alphafold3/model/network/featurization.py)
- [src/alphafold3/model/pipeline/chiral_features.py](src/alphafold3/model/pipeline/chiral_features.py)
- [src/alphafold3/model/pipeline/model_features.py](src/alphafold3/model/pipeline/model_features.py)
- [src/alphafold3/model/pipeline/pipeline.py](src/alphafold3/model/pipeline/pipeline.py)
- [src/alphafold3/model/pipeline/structure_cleaning.py](src/alphafold3/model/pipeline/structure_cleaning.py)

</details>



## Purpose and Scope

This glossary defines codebase-specific terms, architectural abstractions, conversion conventions, and parity evaluation categories used across the `colabfold-jax` repository. It provides technical definitions accompanied by code pointers and data flow contexts for developers working with multi-vendor structure prediction models on the shared AlphaFold 3 graph or its sibling engines.

---

## Architectural & Model Components

### ModelSpec / AF2Spec
The declarative configuration structures that encapsulate per-model channel dimensions, head counts, layer depths, sampler schedules, and feature adaptations required when switching between the 19+ supported model families. Defined and instantiated in `src/alphafold3/model/model_registry.py` [src/alphafold3/model/model_registry.py:1-141]() and `src/alphafold3/model/model_config.py` [src/alphafold3/model/model_config.py:1-138]().

### Parcae
A linear recurrence mechanism (discretized diagonal State Space Model) used in ESMFold2 as an alternative to AlphaFold 3's nonlinear addition-based recycling (`z = z_init + z_recycle(...)`). It folds static SSM dynamics into plain arrays during weight conversion [converters/esmfold2.py:1-31](). Implemented in `converters/esmfold2.py` [converters/esmfold2.py:141-156]().

### PairMixer
A specialized trunk variant used in models like Mol-1 and BioEmu2 that splits or replaces standard triangle attention blocks with efficient mixing layers operating at wider pair channels (e.g., $c_z = 448$) without full $O(N^3)$ triangle attention cost across all layers [README.md:73-83]().

### EDM sampler
The Elucidating the Design Space of Diffusion-Based Generative Models (EDM) sampling framework adapted for AlphaFold 3's coordinate diffusion head. It manages noise schedules, scaling factors, and multi-step denoising trajectories. Referenced in `src/alphafold3/model/model_registry.py` [src/alphafold3/model/model_registry.py:11-21]() and implemented in network modules.

### AdaLN-zero
Adaptive Layer Normalization with zero-initialized gating parameters, used extensively in the diffusion transformer blocks and conditioning modules to modulate trunk representations based on noise level ($\sigma$) and single representations.

### tokamax
An external dependency and tokenisation utility integrated into the configuration and pipeline layers for high-performance sequence and token tokenisation. Referenced in `src/alphafold3/model/model_config.py` [src/alphafold3/model/model_config.py:26-27]().

### shim
Per-model compatibility adapters or transformation layers bridging architectural discrepancies between vendor implementations and the shared AlphaFold 3 graph framework (e.g., the language-model embedding shim for ESMFold2) [README.md:113-116]().

### pLDDT / PAE / pTM
Standard confidence metrics produced by the scoring heads:
- **pLDDT** (Predicted Local Distance Difference Test): Per-atom local confidence score.
- **PAE** (Predicted Aligned Error): Expected distance error between residue pairs under optimal alignment.
- **pTM** (Predicted TM-score): Estimated global topological similarity score.
Computed in confidence and distogram scoring heads [PARITY.md:36-43]().

Sources: `src/alphafold3/model/model_registry.py`, `converters/esmfold2.py`, `README.md`, `PARITY.md`, `src/alphafold3/model/model_config.py`

---

## Data Pipeline & Featurisation

### token
The fundamental atomic or residue grouping unit in the AlphaFold 3 graph. Residues are typically tokenised as one token per polymer residue and one token per ligand atom or fragment [src/alphafold3/model/features.py:181-196]().

### AtomLayout
A core dataclass structure representing flat atom layouts, coordinates, and metadata across chains, used to track all atomic positions that the model evaluates or predicts [src/alphafold3/model/features.py:181-206](). Defined in `src/alphafold3/model/atom_layout/atom_layout.py` [src/alphafold3/model/atom_layout/atom_layout.py:1-50]().

### GatherInfo
Indexing and gathering structures that map between flat atom layouts, token queries, and keys during atom cross-attention operations and spatial neighbourhood lookups [src/alphafold3/model/pipeline/model_features.py:27-61]().

### bucket
Pre-defined discrete sequence length increments (padding sizes) used by `WholePdbPipeline` to pad incoming tensors and prevent excessive XLA graph recompilations when processing variable-length biomolecular complexes [src/alphafold3/model/pipeline/pipeline.py:57-86]().

### crosslinks
Explicit covalent bond declarations and inter-chain linkage constraints parsed from input JSON dialects or mmCIF files, processed by inter-chain bond modules [src/alphafold3/model/pipeline/pipeline.py:30-36]().

Sources: `src/alphafold3/model/features.py`, `src/alphafold3/model/pipeline/pipeline.py`, `src/alphafold3/model/pipeline/model_features.py`

---

## Weight Conversion & Storage

### dialect
A configuration schema class (`Dialect`) in the conversion framework that specifies vendor-specific naming conventions, tensor fusion patterns (e.g., fused SwiGLU, bundled projections), and weight layout mappings [converters/common.py:1-40](), [converters/esmfold2.py:41-55]().

### blob convention
The standardized Haiku parameter dictionary structure (`params`) into which disparate vendor weight checkpoints (PyTorch `.pt`, PaddlePaddle `.pdparams`, etc.) are mapped during offline conversion.

### lowercache
Caching mechanism for storing and retrieving precomputed lower-level language model embeddings, template features, or processed MSAs to accelerate pipeline execution [README.md:113-116]().

Sources: `converters/common.py`, `converters/esmfold2.py`, `README.md`

---

## Parity Validation & Harnesses

### parity grade
Classification categories assigned by parity validation scripts (`dev/oracles/vendor_native_parity.py`) measuring correlation and maximum absolute deviation over reference inputs [PARITY.md:44-54]():
- **PARITY**: Correlation $\ge 0.99999$, $\max|d|/\text{rms} \le 10^{-3}$
- **CLOSE**: Correlation $\ge 0.9999$, $\max|d|/\text{rms} \le 10^{-2}$
- **LOOSE**: Correlation $\ge 0.999$, $\max|d|/\text{rms} \le 10^{-1}$
- **BAD**: Otherwise

### FLOOR
A threshold rule applied when numerical differences fall below the intrinsic floating-point resolution limits or structural resolution floor of a specific model cell or recurrence iteration [dev/oracles/HOLES.md:39-48]().

### tap
Subprocess interception or debugging hooks used within vendor upstream runners to capture intermediate native activations, feature dictionaries, and trajectory steps for parity verification [PARITY.md:21-35]().

Sources: `PARITY.md`, `dev/oracles/HOLES.md`, `dev/oracles/run_all_parity.sh`

---

## System Architecture to Code Mapping

The following diagrams illustrate how high-level architectural concepts map directly to concrete Python modules and classes across the codebase.

### Diagram 1: Natural Language Space to Code Entity Space (Model & Conversion)

```mermaid
graph TD
    subgraph NaturalLanguage["Natural Language Space"]
        A["EDM Diffusion Sampler"]
        B["Parcae SSM Recycling"]
        C["Model Registry Selection"]
        D["PairMixer Trunk"]
    end

    subgraph CodeEntity["Code Entity Space"]
        E["src/alphafold3/model/network/diffusion_transformer.py"]
        F["converters/esmfold2.py"]
        G["src/alphafold3/model/model_registry.py"]
        H["src/alphafold3/model/network/evoformer.py"]
    end

    A --> E
    B --> F
    C --> G
    D --> H
```
Sources: `src/alphafold3/model/model_registry.py`, `converters/esmfold2.py`, `src/alphafold3/model/network/evoformer.py`

### Diagram 2: Featurisation & Pipeline Architecture Mapping

```mermaid
graph TD
    subgraph PipelineConcepts["Pipeline Concepts"]
        I["Whole PDB Ingestion"]
        J["Tokenisation"]
        K["Bucket Padding"]
        L["Atom Layout & Gathers"]
    end

    subgraph PipelineCode["Code Implementation"]
        M["src/alphafold3/model/pipeline/pipeline.py:WholePdbPipeline"]
        N["src/alphafold3/model/features.py:tokenizer"]
        O["src/alphafold3/model/pipeline/pipeline.py:calculate_bucket_size"]
        P["src/alphafold3/model/atom_layout/atom_layout.py:AtomLayout"]
    end

    I --> M
    J --> N
    K --> O
    L --> P
```
Sources: `src/alphafold3/model/pipeline/pipeline.py`, `src/alphafold3/model/features.py`, `src/alphafold3/model/atom_layout/atom_layout.py`