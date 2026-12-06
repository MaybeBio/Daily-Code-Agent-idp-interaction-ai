# AlphaFold 2 Engine

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [src/alphafold3/af2/features.py](src/alphafold3/af2/features.py)
- [src/alphafold3/af2/features_test.py](src/alphafold3/af2/features_test.py)
- [src/alphafold3/af2/inference.py](src/alphafold3/af2/inference.py)
- [src/alphafold3/af2/output.py](src/alphafold3/af2/output.py)
- [src/alphafold3/af2/runner.py](src/alphafold3/af2/runner.py)

</details>



The AlphaFold 2 engine bundled in `src/alphafold3/af2/` provides a native integration of AlphaFold 2 models within the unified `run_alphafold.py` infrastructure. Rather than operating as a separate execution tree, the AF2 engine conforms to the standard `ModelRunner` interface [src/alphafold3/af2/inference.py:31-32](), consuming featurised batches directly from the AF3 data pipeline [src/alphafold3/af2/features.py:3-5]() and mapping predicted coordinates back to shared token layouts [src/alphafold3/af2/output.py:7-13]().

```mermaid
graph TD
    A["FoldInput"] --> B["featurisation.featurise_input"]
    B --> C["feat_batch.Batch"]
    C --> D["AF2ModelRunner"]
    D --> E["src/alphafold3/af2/inference.py"]
    E --> F["src/alphafold3/af2/runner.py"]
    F --> G["src/alphafold3/af2/model"]
    G --> H["src/alphafold3/af2/output.py"]
    H --> I["Structure & mmCIF"]
```
Sources: [src/alphafold3/af2/inference.py:1-160](), [src/alphafold3/af2/runner.py:1-43](), [src/alphafold3/af2/output.py:1-14]()

---

## AF2 Runner and Features

For details on feature construction, sequence handling, and output writing, see [AF2 Runner and Features](#7.1).

The runner layer bridges AlphaFold 3 batch structures to AlphaFold 2 input tensors. `AF2ModelRunner` wraps `AF2Runner` to provide standard methods like `forward()` and `model_params` [src/alphafold3/af2/inference.py:31-100](). It accepts soft sequences and design masks, making AF2 fully differentiable for sequence design workflows without duplicating objective logic [src/alphafold3/af2/inference.py:102-124]().

Feature conversion reads an existing AF3 batch via `af2_features.from_af3_batch()` [src/alphafold3/af2/inference.py:130-135](), validating that inputs conform to AF2's protein-only scope (rejecting nucleic acids, ligands, and modified residues) [src/alphafold3/af2/features.py:14-18](). Output coordinates predicted in standard `atom37` format are gathered into the batch's `token_atoms_layout`, allowing downstream confidence scoring and mmCIF serialization to operate identically across engines [src/alphafold3/af2/output.py:7-13]().

```mermaid
graph TD
    subgraph "CodeEntitySpace"
      J["Batch"] --> K["af2_features.from_af3_batch"]
      K --> L["AF2Runner.forward"]
      L --> M["af2_output.predicted_structure"]
    end
    subgraph "NaturalLanguageSpace"
      N["AF3 Featurised Batch"] --> O["Residue & MSA Mapping"]
      O --> P["AF2 Inference Pass"]
      P --> Q["Shared mmCIF / PDB Output"]
    end
    N -.-> J
    Q -.-> M
```
Sources: [src/alphafold3/af2/inference.py:31-160](), [src/alphafold3/af2/features.py:1-76](), [src/alphafold3/af2/output.py:23-112]()

---

## AF2 Model Internals and Parity

For details on underlying neural modules, geometry, parameter conversions, and template checking, see [AF2 Model Internals and Parity](#7.2).

The core network architecture of AlphaFold 2 is vendored under `alphafold3.af2.model` to eliminate external dependency version conflicts [src/alphafold3/af2/runner.py:18-22](). It uses MSA row and column attention alongside Invariant Point Attention (IPA) over backbone frames rather than an AF3-style diffusion sampler [src/alphafold3/af2/runner.py:24-30](). 

Parameters are loaded dynamically from DeepMind `.npz` checkpoints via `load_params()` [src/alphafold3/af2/runner.py:59-79]() and adjusted in memory via `fit_to_multimer_graph()` to normalize scalar projection biases [src/alphafold3/af2/runner.py:82-100](). Special configuration builders (`make_config()`) handle model types, recycling limits, and flash attention kernel dispatches [src/alphafold3/af2/runner.py:103-143]().

Sources: [src/alphafold3/af2/runner.py:1-155]()

---