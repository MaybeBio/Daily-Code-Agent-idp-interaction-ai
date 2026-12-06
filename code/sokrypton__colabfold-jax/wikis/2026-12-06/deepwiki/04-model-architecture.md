# Model Architecture

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [run_alphafold.py](run_alphafold.py)
- [src/alphafold3/model/model.py](src/alphafold3/model/model.py)
- [src/alphafold3/model/network/atom_cross_attention.py](src/alphafold3/model/network/atom_cross_attention.py)
- [src/alphafold3/model/network/confidence_head.py](src/alphafold3/model/network/confidence_head.py)
- [src/alphafold3/model/network/diffusion_head.py](src/alphafold3/model/network/diffusion_head.py)
- [src/alphafold3/model/network/diffusion_transformer.py](src/alphafold3/model/network/diffusion_transformer.py)
- [src/alphafold3/model/network/distogram_head.py](src/alphafold3/model/network/distogram_head.py)
- [src/alphafold3/model/network/modules.py](src/alphafold3/model/network/modules.py)
- [src/alphafold3/model/network/template_modules.py](src/alphafold3/model/network/template_modules.py)

</details>



The `colabfold-jax` codebase implements a shared AlphaFold 3 (AF3)-style JAX/Haiku graph architecture capable of executing over 19 structure prediction models and variants with strict vendor parity `[run_alphafold.py:68-78]()`. The model processes featurised biological inputs (`[src/alphafold3/model/model.py:87-103]()`) through token and pair embeddings, iterates over Evoformer/Pairformer trunk layers, integrates templates and diffusion conditioning, and generates spatial coordinates and confidence metrics via specialised output heads `[src/alphafold3/model/model.py:41-51]()`.

Title: "AF3 Shared Graph Architecture Overview"
```mermaid
graph TD
    A["Input Batch Featurisation"] --> B["Template Embedding src/alphafold3/model/network/template_modules.py"]
    A --> C["Evoformer Trunk src/alphafold3/model/network/evoformer.py"]
    B --> C
    C --> D["Diffusion Head src/alphafold3/model/network/diffusion_head.py"]
    C --> E["Confidence & Scoring Heads src/alphafold3/model/network/confidence_head.py"]
    D --> F["Atom Coordinates & InferenceResult src/alphafold3/model/model.py"]
    E --> F
```
Sources: `[run_alphafold.py:65-78](), [src/alphafold3/model/model.py:41-51](), [src/alphafold3/model/network/template_modules.py:167-185]()`

Title: "Code Entity Space Mapping for Model Components"
```mermaid
graph LR
    subgraph "Model Entrypoint"
        M["alphafold3.model.model"]
    end
    subgraph "Trunk & Pair Modules"
        E["alphafold3.model.network.evoformer"]
        P["alphafold3.model.network.modules"]
    end
    subgraph "Diffusion & Sampling"
        DH["alphafold3.model.network.diffusion_head"]
        DT["alphafold3.model.network.diffusion_transformer"]
        AC["alphafold3.model.network.atom_cross_attention"]
    end
    subgraph "Scoring & Confidence"
        CH["alphafold3.model.network.confidence_head"]
        DG["alphafold3.model.network.distogram_head"]
    end
    M --> E
    M --> P
    M --> DH
    M --> CH
    DH --> DT
    DH --> AC
    CH --> DG
```
Sources: `[src/alphafold3/model/model.py:41-51](), [src/alphafold3/model/network/diffusion_head.py:20-40](), [src/alphafold3/model/network/confidence_head.py:20-38]()`

---

## 2.1. Evoformer Trunk and Pair Modules

The Evoformer and Pairformer trunk modules process single representation (`s`) and pair representation (`z`) tensors through stacked residual blocks `[src/alphafold3/model/network/modules.py:104-120]`. These layers perform triangular updates (multiplication and attention starting/ending nodes), MSA column/row attention, relative positional encodings, and recycling wrappers to refine residue-residue interactions across iterations.

For full technical details, implementation specifics of triangle operations, and relative coordinate encodings, see [Evoformer Trunk and Pair Modules](#2.1).

Sources: `[src/alphafold3/model/network/modules.py:104-120](), [src/alphafold3/model/network/evoformer.py:20-50]()`

---

## 2.2. Diffusion Head and Sampling

The diffusion head constructs 3D atomic structures from noise using an EDM (Score-based Generative Modeling through Stochastic Differential Equations) sampler coupled with a diffusion transformer (`[src/alphafold3/model/network/diffusion_head.py:140-175]()`). It incorporates AdaLN-zero conditioning (`[src/alphafold3/model/network/diffusion_transformer.py:37-100]()`) and per-atom cross-attention encoders/decoders (`[src/alphafold3/model/network/atom_cross_attention.py:37-53]()`) to map token representations down to individual atom positions.

For details on noise schedules, EDM sampling trajectories, guidance hooks, and atom cross-attention mechanics, see [Diffusion Head and Sampling](#2.2).

Sources: `[src/alphafold3/model/network/diffusion_head.py:140-175](), [src/alphafold3/model/network/diffusion_transformer.py:37-100](), [src/alphafold3/model/network/atom_cross_attention.py:37-53]()`

---

## 2.3. Confidence, Distogram and Scoring Heads

Scoring and confidence heads evaluate predicted structures by outputting pLDDT (predicted Local Distance Difference Test), PAE (Predicted Aligned Error), PDE, pTM, and distogram logits (`[src/alphafold3/model/network/confidence_head.py:52-85]`, `[src/alphafold3/model/network/distogram_head.py:37-55]()`). These modules handle slab-based pair computations for large complexes, confidence re-embeddings, and post-processing steps such as chirality scoring and ranking metrics.

For details on confidence binning, head normalisation rules, and scoring pipelines, see [Confidence, Distogram and Scoring Heads](#2.3).

Sources: `[src/alphafold3/model/network/confidence_head.py:52-85](), [src/alphafold3/model/network/distogram_head.py:37-55]()`

---

## 2.4. Template Embedding

Template embedding modules ingest external structural templates (`[src/alphafold3/model/network/template_modules.py:167-185]()`), extract backbone rigid frames (`[src/alphafold3/model/network/template_modules.py:80-120]()`), compute distogram features (`[src/alphafold3/model/network/template_modules.py:50-78]()`), and pass them through dedicated pairformer template stacks to enrich the query pair representation.

For vendor template embedders, deduplication logic, and template policy selection, see [Template Embedding](#2.4).

Sources: `[src/alphafold3/model/network/template_modules.py:50-185]()`

---

## 2.5. Model Registry and Per-Variant Configuration

The architecture adapts dynamically to 19+ model variants using `model_registry`, `model_config`, and `GlobalConfig` structures. These components govern feature knobs, widening profiles, sampler constants, and model-specific architectural adaptations (such as distinct head norms or raw reference charges).

For details on `ModelSpec`/`AF2Spec` definitions and configuration overrides, see [Model Registry and Per-Variant Configuration](#2.5).

Sources: `[src/alphafold3/model/model_registry.py:1-50](), [src/alphafold3/model/model_config.py:1-40]()`

---

## 2.6. Specialised Model Branches (BioEmu2, OpenDDE, ESMFold2)

Specialised model branches introduce custom architectural modifications outside standard AF3. These include BioEmu2's equilibrium sampling and physical steering features, OpenDDE's structural token handling (`[src/alphafold3/model/model.py:41-51]()`), and ESMFold2's Parcae recycling and custom transformer blocks.

For comprehensive coverage of specialised branches and their specific forward passes, see [Specialised Model Branches (BioEmu2, OpenDDE, ESMFold2)](#2.6).

Sources: `[src/alphafold3/model/model.py:41-51](), [src/alphafold3/model/network/bioemu2.py:1-30]()`

---