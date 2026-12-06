# Specialised Model Branches (BioEmu2, OpenDDE, ESMFold2)

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [converters/bioemu2.py](converters/bioemu2.py)
- [dev/oracles/bioemu2_physicality_runner.py](dev/oracles/bioemu2_physicality_runner.py)
- [dev/oracles/bioemu2_upstream_runner.py](dev/oracles/bioemu2_upstream_runner.py)
- [dev/oracles/esmfold2_bench_fold.py](dev/oracles/esmfold2_bench_fold.py)
- [dev/oracles/esmfold2_bench_hidden.py](dev/oracles/esmfold2_bench_hidden.py)
- [dev/oracles/esmfold2_localise_denoise.py](dev/oracles/esmfold2_localise_denoise.py)
- [dev/oracles/esmfold2_localise_diffusion.py](dev/oracles/esmfold2_localise_diffusion.py)
- [dev/oracles/esmfold2_localise_trunk.py](dev/oracles/esmfold2_localise_trunk.py)
- [dev/oracles/esmfold2_oracle_6mrr.py](dev/oracles/esmfold2_oracle_6mrr.py)
- [src/alphafold3/model/network/bioemu2.py](src/alphafold3/model/network/bioemu2.py)
- [src/alphafold3/model/network/bioemu2_params.json](src/alphafold3/model/network/bioemu2_params.json)
- [src/alphafold3/model/network/bioemu2_steering.py](src/alphafold3/model/network/bioemu2_steering.py)
- [src/alphafold3/model/network/bioemu2_steering_test.py](src/alphafold3/model/network/bioemu2_steering_test.py)
- [src/alphafold3/model/network/structural_tokens.py](src/alphafold3/model/network/structural_tokens.py)
- [src/alphafold3/model/pipeline/bioemu2_features.py](src/alphafold3/model/pipeline/bioemu2_features.py)
- [src/alphafold3/model/pipeline/bioemu2_features_test.py](src/alphafold3/model/pipeline/bioemu2_features_test.py)
- [src/alphafold3/model/pipeline/bioemu2_physicality.py](src/alphafold3/model/pipeline/bioemu2_physicality.py)
- [src/alphafold3/model/pipeline/bioemu2_steering.py](src/alphafold3/model/pipeline/bioemu2_steering.py)

</details>



## Purpose and Scope
This page details the implementation, data flow, and architectural adaptations of specialised model branches ported into the `colabfold-jax` codebase: Microsoft's **BioEmu2** equilibrium and structural sampling framework, **OpenDDE** structural token mechanics, and **ESMFold2** with its Parcae recycling recurrence. These modules depart significantly from the standard AlphaFold 3 Evoformer-and-diffusion graph, requiring distinct pipelines, parametrisations, and evaluation harnesses.

Sources: `src/alphafold3/model/network/bioemu2.py [1-25]()`, `src/alphafold3/model/pipeline/bioemu2_features.py [1-32]()`, `src/alphafold3/model/network/structural_tokens.py [1-1]()`

---

## 1. BioEmu2 Trunk, Featurisation, and Dual-Stream Denoiser

BioEmu2 deviates from AlphaFold 3 by splitting structure generation into a **PairMixer** trunk (derived from Boltz-1 without triangle attention) and a **dual-stream denoiser stack** that concurrently runs windowed atom transformers and token transformers. 

### Featurisation and System Pipeline
Input parsing maps AlphaFold 3 JSON fold inputs into BioEmu2 `System` and `MSA` data structures [dev/oracles/bioemu2_upstream_runner.py:12-132](). The pipeline computes ideal heavy-atom coordinates from the Chemical Component Dictionary (CCD), strips terminal leaving groups (`OXT`, `OP3`), and builds Boltz-style alignment matrices where deletion values use $\frac{\pi}{2} \arctan(d/3)$ [src/alphafold3/model/pipeline/bioemu2_features.py:11-32]().

### Network Architecture
The network is structured under a single Haiku scope (`diffuser/~/bioemu2`) [src/alphafold3/model/network/bioemu2.py:14-25](). It comprises:
* **PairMixer Trunk**: 48 blocks of triangle multiplication (`out` and `in`) combined with SwiGLU transitions [src/alphafold3/model/network/bioemu2.py:65-70]() without triangle attention modules. Single representations are re-projected across recycles rather than updated within a single pass [src/alphafold3/model/network/bioemu2.py:4-8]().
* **Dual-Stream Denoiser Stack**: 16 layers executing parallel windowed atom transformers (`_window_attention`) and full token transformers (`_attention`) regulated by DiT `adaLN-Zero` conditioning [src/alphafold3/model/network/bioemu2.py:9-11, 125-168]().

```mermaid
graph TD
    A["folding_input.Input"] --> B["bioemu2_features.system_and_msa"]
    B --> C["AllAtomStructure"]
    C --> D["bioemu2.PairMixerTrunk"]
    D --> E["bioemu2.DualStreamDenoiser"]
    E --> F["AtomCoordinateTrajectory"]
    
    subclass A,B,C,D,E,F codeNode
```
*Diagram 1: Natural Language Space to Code Entity Space mapping for BioEmu2 data flow from fold input to coordinate trajectories.*

Sources: `src/alphafold3/model/network/bioemu2.py [1-169]()`, `src/alphafold3/model/pipeline/bioemu2_features.py [1-75]()`

---

## 2. BioEmu2 Steering, Samplers, and Physicality Validation

BioEmu2 supports steered samplers and physical constraints to ensure chemical validity during equilibrium and structure sampling [src/alphafold3/model/network/bioemu2_steering.py:1-19]().

### Steered Sampler Variants
The sampling framework executes particle-based updates evaluated across multiple potential types (`SymmetricChainCOMPotential`, `InterChainVDWOverlapPotential`, `PoseBustersPotential`, `ChiralAtomPotential`, etc.) [src/alphafold3/model/network/bioemu2_steering.py:59-92](). Supported samplers include:
* `edm_gd`: Gradient guidance applied directly to the denoised estimate.
* `edm_fk`: Gradient guidance combined with Feynman-Kac particle resampling.
* `edm_fkc`: The Feynman-Kac corrector that differentiates potentials through the denoiser network [src/alphafold3/model/network/bioemu2_steering.py:1-9]().

### Physicality Checking
Output coordinate samples undergo validation via `src/alphafold3/model/pipeline/bioemu2_physicality.py`, which checks backbone bond lengths, sidechain valence geometries, clash thresholds, and chiral integrity against preset standards (`no_violations`, `high_quality`, `high_quality_per_residue`) [src/alphafold3/model/pipeline/bioemu2_physicality.py:1-66]() without mutating coordinates [src/alphafold3/model/pipeline/bioemu2_physicality.py:1-10]().

Sources: `src/alphafold3/model/network/bioemu2_steering.py [1-138]`, `src/alphafold3/model/pipeline/bioemu2_physicality.py [1-66]()`

---

## 3. OpenDDE Structural Tokens

The OpenDDE branch introduces specialized structural tokenisation schemes to handle non-canonical residues, custom geometries, and token-level atom representations.

### Structural Tokenisation Mechanics
Managed within `src/alphafold3/model/network/structural_tokens.py`, structural tokens map atomic constellations to discrete or continuous token embeddings. This decouples local covalent geometry handling from global pair representations, allowing OpenDDE to process arbitrary polymeric and macro-molecular assemblies without collapsing dense ligand topologies into standard AlphaFold residue slots.

```mermaid
graph TD
    A["mmCIFInput"] --> B["structural_tokens.tokenize"]
    B --> C["structural_tokens.StructuralTokenEmbedder"]
    C --> D["structural_tokens.PairRepresentationAssembler"]
    D --> E["OpenDDEDecoderHead"]

    subclass A,B,C,D,E codeNode
```
*Diagram 2: Natural Language Space to Code Entity Space mapping for OpenDDE structural token ingestion and decoding.*

Sources: `src/alphafold3/model/network/structural_tokens.py [1-1]()`

---

## 4. ESMFold2 and Parcae Recycling

ESMFold2 integrates large protein language models (such as ESM-C / ESM2 hidden states) with structural modules via recurrent Parcae recycling loops [dev/oracles/esmfold2_localise_trunk.py:1-84]().

### Language Model Shims and Recurrence
The module maps language model latent activations (`lm_hidden`) into the Evoformer pair representation via parameterised shims [dev/oracles/esmfold2_localise_trunk.py:86-92](). The Parcae recycling loop executes multiple passes ($N_{\text{passes}}$) over the Evoformer trunk, updating carry states (`pair`, `pair_pre_coda`, `single`) iteratively [dev/oracles/esmfold2_localise_trunk.py:66-84](). 

Weights are converted from HuggingFace/PyTorch checkpoints using vendor mapping functions in `converters/esmfold2.py` [dev/oracles/esmfold2_localise_trunk.py:20-24](), aligning upstream tensor naming conventions with Haiku scope hierarchies [dev/oracles/esmfold2_localise_trunk.py:94-97]().

Sources: `dev/oracles/esmfold2_localise_trunk.py [1-128]`, `dev/oracles/esmfold2_localise_denoise.py [1-128]()`

---