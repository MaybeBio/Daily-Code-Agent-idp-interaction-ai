# Overview

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [PARITY.md](PARITY.md)
- [README.md](README.md)
- [dev/oracles/HOLES.md](dev/oracles/HOLES.md)
- [dev/oracles/run_all_parity.sh](dev/oracles/run_all_parity.sh)
- [dev/oracles/template_parity.py](dev/oracles/template_parity.py)
- [run_alphafold.py](run_alphafold.py)
- [src/alphafold3/model/model.py](src/alphafold3/model/model.py)
- [src/alphafold3/model/model_config.py](src/alphafold3/model/model_config.py)
- [src/alphafold3/model/model_registry.py](src/alphafold3/model/model_registry.py)
- [src/alphafold3/model/network/evoformer.py](src/alphafold3/model/network/evoformer.py)
- [src/alphafold3/model/pipeline/chiral_features.py](src/alphafold3/model/pipeline/chiral_features.py)
- [src/alphafold3/model/pipeline/model_features.py](src/alphafold3/model/pipeline/model_features.py)

</details>



`colabfold-jax` is a high-performance JAX implementation of the AlphaFold 3 (AF3) architecture and inference pipeline capable of executing 19+ diverse biomolecular structure prediction models [README.md:34-40](). Rather than maintaining separate codebases for each vendor variant, the repository consolidates structure prediction around a shared, highly optimized AF3 JAX graph combined with modular per-model configuration profiles, custom weight converters, and rigorous parity validation harnesses [README.md:34-51](), [PARITY.md:21-35]().

### System Architecture and Code Mapping

The following diagram links high-level prediction concepts and execution stages to their concrete code entities within the repository.

```mermaid
graph TD
    CLI["CLI Entry Point"] -->|invokes| RunScript["run_alphafold.py"]
    RunScript -->|loads config| Reg["model_registry.py"]
    Reg -->|selects profile| Conf["model_config.py"]
    RunScript -->|runs pipeline| Feat["model_features.py"]
    Feat -->|builds batch| Batch["feat_batch.py"]
    Batch -->|passes to graph| Model["model.py"]
    Model -->|executes trunk| Evo["evoformer.py"]
    Model -->|samples coords| Diff["diffusion_transformer.py"]
    Model -->|scores confidences| ConfHead["confidences.py"]
```
*Sources: [run_alphafold.py:20-30](), [src/alphafold3/model/model_registry.py:11-21](), [src/alphafold3/model/model_config.py:20-25](), [src/alphafold3/model/pipeline/model_features.py:6-18](), [src/alphafold3/model/model.py:20-25]() *

### Repository Structure & Execution Topology

The codebase separates feature ingestion, model graph definitions, vendor weight converters, and evaluation harnesses. Two primary execution engines reside under the hood: the primary AF3-style graph handling 17+ variants, and an independent AlphaFold 2 (AF2) engine residing in `src/alphafold3/af2` [README.md:36-48]().

```mermaid
graph TD
    Root["colabfold-jax Root"] --> Src["src/alphafold3/"]
    Root --> Dev["dev/oracles/"]
    Root --> Converters["converters/"]
    
    Src --> Common["common/"]
    Src --> Constants["constants/"]
    Src --> Data["data/"]
    Src --> Model["model/"]
    Src --> AF2["af2/"]
    
    Model --> Net["network/"]
    Model --> Comp["components/"]
    Model --> Pipe["pipeline/"]
    
    Dev --> Parity["vendor_native_parity.py"]
    Dev --> RunAll["run_all_parity.sh"]
```
*Sources: [README.md:34-51](), [src/alphafold3/model/model_registry.py:11-21](), [dev/oracles/run_all_parity.sh:1-15]() *

---

## 1.1. Installation and Setup

Setting up `colabfold-jax` involves configuring a Python virtual environment via `pip` or `uv`, provisioning required sequence databases (such as small BFD and Mgnify), and resolving external search binaries (like `jackhmmer` and `nhmmer`) [run_alphafold.py:146-200](). Pre-built Docker images and build automation scripts streamline deployment on accelerator-equipped hardware (GPU/TPU).

For detailed instructions on dependencies, environment setup, database fetching, and hardware performance tuning, see [Installation and Setup](#1.1).

*Sources: [run_alphafold.py:146-200]() *

## 1.2. Running a Prediction

Structure prediction execution is orchestrated centrally through `run_alphafold.py`, which parses JSON input files specifying chains, ligands, and covalent modifications [run_alphafold.py:20-118](). The CLI manages downstream data pipeline execution, MSA generation, feature conversion, and model inference [run_alphafold.py:135-144](). Output directories are populated with predicted mmCIF structures, numerical confidence metrics (pLDDT, PAE, PDE, pTM), and ranking scores.

For CLI flag references, JSON input structure dialects, and output directory schemas, see [Running a Prediction](#1.2).

*Sources: [run_alphafold.py:20-144]() *

## 1.3. Supported Models and Licensing

The package supports 19+ distinct models spanning multiple vendor families, including AlphaFold 3, Boltz-2, Protenix, Chai-1, ESMFold2, RoseTTAFold3, OpenFold3, OpenDDE, BioEmu2, and AlphaFold 2 [README.md:34-129](). Each variant is governed by specific weight sources, architecture overrides (such as channel widening and custom attention heads), and licensing terms ranging from MIT and Apache 2.0 to non-commercial research restrictions [README.md:34-129](), [src/alphafold3/model/model_registry.py:29-141]().

For a complete catalogue of supported models, weight acquisition channels, and license requirements, see [Supported Models and Licensing](#1.3).

*Sources: [README.md:34-129](), [src/alphafold3/model/model_registry.py:29-141]() *

---