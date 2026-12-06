# Supported Models and Licensing

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [converters/README.md](converters/README.md)
- [converters/esm_lm.py](converters/esm_lm.py)
- [converters/esm_lm_layout_test.py](converters/esm_lm_layout_test.py)
- [converters/pdb.py](converters/pdb.py)
- [docs/model_parameters.md](docs/model_parameters.md)
- [docs/ported_models.md](docs/ported_models.md)
- [legal/WEIGHTS_PROHIBITED_USE_POLICY-Bahasa-Indonesia.md](legal/WEIGHTS_PROHIBITED_USE_POLICY-Bahasa-Indonesia.md)
- [legal/WEIGHTS_PROHIBITED_USE_POLICY-Espanol-Latinoamerica.md](legal/WEIGHTS_PROHIBITED_USE_POLICY-Espanol-Latinoamerica.md)
- [legal/WEIGHTS_PROHIBITED_USE_POLICY-Francais-Canada.md](legal/WEIGHTS_PROHIBITED_USE_POLICY-Francais-Canada.md)
- [legal/WEIGHTS_PROHIBITED_USE_POLICY-Portugues-Brazil.md](legal/WEIGHTS_PROHIBITED_USE_POLICY-Portugues-Brazil.md)
- [legal/WEIGHTS_TERMS_OF_USE-Bahasa-Indonesia.md](legal/WEIGHTS_TERMS_OF_USE-Bahasa-Indonesia.md)
- [legal/WEIGHTS_TERMS_OF_USE-Espanol-Latinoamerica.md](legal/WEIGHTS_TERMS_OF_USE-Espanol-Latinoamerica.md)
- [legal/WEIGHTS_TERMS_OF_USE-Francais-Canada.md](legal/WEIGHTS_TERMS_OF_USE-Francais-Canada.md)
- [legal/WEIGHTS_TERMS_OF_USE-Portugues-Brazil.md](legal/WEIGHTS_TERMS_OF_USE-Portugues-Brazil.md)
- [src/alphafold3/model/model_config.py](src/alphafold3/model/model_config.py)
- [src/alphafold3/model/model_registry.py](src/alphafold3/model/model_registry.py)
- [src/alphafold3/model/network/evoformer.py](src/alphafold3/model/network/evoformer.py)
- [src/alphafold3/model/pipeline/chiral_features.py](src/alphafold3/model/pipeline/chiral_features.py)
- [src/alphafold3/model/pipeline/model_features.py](src/alphafold3/model/pipeline/model_features.py)

</details>



## Purpose and Scope

This document provides a comprehensive technical catalogue of the 19+ structure prediction models and variants supported by the `colabfold-jax` codebase. It details how diverse vendor architectures (AlphaFold 3, Boltz-2, Protenix, Chai-1, ESMFold2, RoseTTAFold3, OpenFold3, OpenDDE, BioEmu2, and AlphaFold 2) are unified under a single JAX/Haiku graph engine or specialized sibling execution paths. Additionally, it details weight conversion pathways, per-model registry configurations, featurization divergence rules, and the legal constraints governing weights and outputs.

Sources: [`src/alphafold3/model/model_config.py:31-101]()`, [`converters/README.md:31-57]()`

---

## 1. Catalogue of Ported Model Families

The codebase runs models across two primary execution targets: the shared AF3-family JAX graph (configured via `global_config.model`) and the isolated AlphaFold 2 engine (`src/alphafold3/af2`). 

The registry defines families by channel widths, attention heads, conformational sampling parameters, and input feature requirements.

| Model Family / Identifier | Upstream Origin | Core Architectural Divergence | Parameter Scope |
| :--- | :--- | :--- | :--- |
| `alphafold3` | Google DeepMind | Stock AF3 baseline graph | Standard (406M) |
| `openfold3` | AlQuraishi Lab | OpenFold3 preview-2 conventions | Standard / Custom |
| `openbind0` | OpenFold3 v0.5.0 | Forward convention updates | Extended |
| `protenix1` / `protenix2` | ByteDance Protenix | Non-standard channel widening & padding | Widened trunk |
| `intellifold2` | IntelligenAI | "Full-fat" uniform channel scaling ($c_z=512$) | Widened (406M+) |
| `opendde` | Aureka Research | Non-uniform attention heads, 96 distogram bins | Widened (480M) |
| `boltz2` | jwohlwend/boltz | 64-layer pairformer, token bond re-embedding | Widened (439M) |
| `mol1` | Molence Bio | Protenix-v2 fork with 8 leading PairMixer blocks | Custom |
| `rosettafold3` | RosettaCommons | Chiral feature integration, `kq_norm` | Widened (442M) |
| `chai1` | Chai Discovery | ESM2 3B conditioning, fused attention, circular keys | Widened (397M) |
| `esmfold2` family | Arc Institute / Biohub | ESM-C 6B/600M/300M tower, SSM parcae recycle | Specialized |
| `bioemu2` | Microsoft Research | PairMixer trunk, dual-stream denoiser | Separate Network |
| `helixfold3` | Baidu PaddleHelix | Biased triangle attention, sequence-index RoPE | Standard |
| `af2_ptm` / `af2_multimer` | Google DeepMind / AlphaFold 2 | MSA row/column attention, IPA backbone frames | Sibling Engine (`src/alphafold3/af2`) |

Sources: [`src/alphafold3/model/model_config.py:31-105]()`, [`docs/ported_models.md:21-30]()`

---

## 2. Weight Conversion and Offline Pipelines

The runtime served model path inside `src/alphafold3` is completely decoupled from PyTorch and external checkpoint downloads. Offline tooling under `converters/` translates published vendor PyTorch checkpoints into compressed Haiku parameter blobs (`<model>.bin.zst`).

### Diagram: Vendor Checkpoint Conversion Flow
```mermaid
graph TD
    A["RawVendorCheckpoint.pt"] -->| "converters/convert.py" | B["Dialect & Weight Mapping converters/<model>.py"]
    B -->| "converters/common.py" | C["Haiku Parameter Tensors"]
    C -->| "converters/quantise.py" | D["Compressed Blob <model>.bin.zst"]
    D -->| "weights.ensure_weights" | E["Runtime Execution Engine src/alphafold3/model/"]

    subD["Natural Language Space"]
    subC["Code Entity Space"]
    classDef space fill:none,stroke:none;
    class subD,subC space;
```
Sources: [`converters/README.md:1-12]()`, [`converters/convert.py:1-40]()`

---

## 3. Per-Model Config Divergences and Width Profiles

While most ported models share the foundational AF3 topology, individual families modify internal dimensionalities, bin counts, and attention heads. These configurations are enforced programmatically during graph construction via registry hooks in `src/alphafold3/model/model_registry.py`.

```python
# Example configuration shape overrides from model_registry.py
FULL_FAT_CHANNELS = (
    ('evoformer.pair_channel', 512),
    ('evoformer.msa_channel', 256),
    ('evoformer.template.num_channels', 256),
    ('heads.diffusion.conditioning.pair_channel', 512),
)
```

| Registry Hook / Setting | Target Model | Configuration Adjustments |
| :--- | :--- | :--- |
| `_widen_full_fat` | `intellifold2` | $c_z=512, c_m=256, c_t=256$, all GridSelfAttention heads set to 8 |
| `_widen_opendde` | `opendde` | $c_z=384, c_m=128$, non-uniform attention heads, 96 distogram bins |
| `BOLTZ2_SETTINGS` | `boltz2` | Pairformer layers increased to 64, confidence pairformer heads set to 8 |

Sources: [`src/alphafold3/model/model_registry.py:29-141]()`

---

## 4. Input Featurisation Conventions

Different model checkpoints were trained under specific featurization assumptions. Applying the wrong convention results in a silent degradation of prediction quality rather than a hard exception. These are adjusted post-featurization using `model_features.apply()`.

### Diagram: Featurisation Policy Dispatch
```mermaid
graph TD
    A["RawFeaturisedBatch"] --> B["model_features.apply()"]
    B -->| "policy: wrap" | C["_circular_key_window() Chai-1"]
    B -->| "policy: pad" | D["_padded_key_window() OpenDDE / Protenix"]
    B -->| "policy: slide_qblock" | E["_key_window(slide_qblock) IntelliFold-2"]
    B -->| "policy: slide" | F["_key_window(slide) Stock AF3"]

    subD["Natural Language Space"]
    subC["Code Entity Space"]
    classDef space fill:none,stroke:none;
    class subD,subC space;
```
Sources: [`src/alphafold3/model/pipeline/model_features.py:6-18]()`, [`src/alphafold3/model/pipeline/model_features.py:27-140]()`

---

## 5. Legal Terms, Weights, and Licensing

The codebase itself is licensed under open-source terms (such as Apache 2.0 or MIT for specific components), but the model weights distributed by Google DeepMind and external vendors carry strict legal restrictions.

* **AlphaFold 3 Base Weights**: Licensed under Creative Commons Attribution-NonCommercial-ShareAlike 4.0 (**CC BY-NC-SA 4.0**). Access requires direct request through official DeepMind channels.
* **Prohibited Uses**: As outlined in `WEIGHTS_PROHIBITED_USE_POLICY`, weights and results cannot be used:
  1. On behalf of commercial organizations or for commercial activities.
  2. To misinform, deceive, or conduct unverified clinical/medical decision-making.
  3. To train or distill competing biomolecular structure prediction machine learning models ("Derived Models").
* **Vendor-Specific Checkpoints**: Models such as HelixFold3, Chai-1, and Boltz-2 enforce their own respective academic or non-commercial licenses specified in their upstream repositories.

Sources: [`src/alphafold3/model/model_registry.py:1-10]()`, [`legal/WEIGHTS_PROHIBITED_USE_POLICY-Francais-Canada.md:1-97]()`

---