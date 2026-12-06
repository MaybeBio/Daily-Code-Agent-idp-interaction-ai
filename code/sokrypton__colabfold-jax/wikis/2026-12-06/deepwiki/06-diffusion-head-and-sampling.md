# Diffusion Head and Sampling

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [src/alphafold3/model/network/atom_cross_attention.py](src/alphafold3/model/network/atom_cross_attention.py)
- [src/alphafold3/model/network/confidence_head.py](src/alphafold3/model/network/confidence_head.py)
- [src/alphafold3/model/network/diffusion_head.py](src/alphafold3/model/network/diffusion_head.py)
- [src/alphafold3/model/network/diffusion_head_test.py](src/alphafold3/model/network/diffusion_head_test.py)
- [src/alphafold3/model/network/diffusion_transformer.py](src/alphafold3/model/network/diffusion_transformer.py)
- [src/alphafold3/model/network/distogram_head.py](src/alphafold3/model/network/distogram_head.py)
- [src/alphafold3/model/network/modules.py](src/alphafold3/model/network/modules.py)
- [src/alphafold3/model/network/template_modules.py](src/alphafold3/model/network/template_modules.py)

</details>



## Purpose and Scope
This section details the implementation of the structure generation pipeline in `colabfold-jax`. It covers the Elucidating the Design Space of Diffusion-Based Generative Models (EDM) sampler formulation, noise schedules, rigid body augmentations, the diffusion transformer backbone, Adaptive LayerNorm Zero (`AdaLN-Zero`) conditioning, and the atom cross-attention encoder/decoder structures that map token-level trunk representations down to atomic coordinates.

Sources: `src/alphafold3/model/network/diffusion_head.py:20-175()`, `src/alphafold3/model/network/diffusion_transformer.py:20-155()`, `src/alphafold3/model/network/atom_cross_attention.py:20-60()`

---

## 1. EDM Sampler and Noise Schedules

The diffusion head uses an EDM-based score-based generative framework. The standard data scaling factor is defined as `SIGMA_DATA = 16.0` [src/alphafold3/model/network/diffusion_head.py:41-42()]. The noise schedule is parameterised over timestep $t$ using configurable minimum and maximum noise levels and power schedule exponent $p$ [src/alphafold3/model/network/diffusion_head.py:142-146()].

```mermaid
graph TD
    A["SampleConfig"] -->| "edm_parameters" | B["noise_schedule"]
    B -->| "sigma_t" | C["random_augmentation"]
    C -->| "augmented_positions" | D["diffusion_head.py:make_denoising_body"]
    D -->| "trajectory_loop" | E["DENOISED_HOOK"]
    
    classDef default fill:#fff,stroke:#000,stroke-width:1px;
```
*Figure 1: EDM Sampler Data Flow connecting configuration entities to sampling steps and hooks.*

Sources: `src/alphafold3/model/network/diffusion_head.py:41-175()`

---

### Sampling Configuration and Augmentation

The sampling hyperparameters are bundled inside `SampleConfig`, which exposes parameters like `steps`, `gamma_0`, `gamma_min`, `noise_scale`, `step_scale`, `sigma_min`, `sigma_max`, and `rho` [src/alphafold3/model/network/diffusion_head.py:155-174()]. 

Rigid body transformations are applied via `random_augmentation`, which computes center-of-mass offsets using masked means, generates random rotation matrices through Gram-Schmidt orthogonalization of standard normal vectors (`random_rotation`), and translates positions before masking [src/alphafold3/model/network/diffusion_head.py:56-124()]. 

Parity testing and trajectory control are supported via `TRAJ_INJECT` (which overrides random stochastic draws to match vendor trajectories) and `DENOISED_HOOK` (which enables restraint-guided inference by intercepting denoised coordinate predictions inside the traced loop) [src/alphafold3/model/network/diffusion_head.py:67-85()].

Sources: `src/alphafold3/model/network/diffusion_head.py:56-175()`

---

## 2. Diffusion Transformer and AdaLN-Zero Conditioning

The diffusion transformer layers make heavy use of Adaptive LayerNorm (`adaptive_layernorm`) and Adaptive Zero Initialisation (`adaptive_zero_init`), adapted from Scalable Diffusion Models with Transformers (`DiT`) [src/alphafold3/model/network/diffusion_transformer.py:37-119()].

```mermaid
graph TD
    A["diffusion_transformer.py:adaptive_layernorm"] -->| "single_cond" | B["Linear scale & bias"]
    A -->| "activation_x" | C["LayerNorm / RMSNorm"]
    B -->| "gate_modulation" | D["Modulated Activation"]
    C -->| "normalized_x" | D
    D --> E["diffusion_transformer.py:adaptive_zero_init"]
    E -->| "zero_init_gate" | F["Final Transformer Output"]
    
    classDef default fill:#fff,stroke:#000,stroke-width:1px;
```
*Figure 2: Modulation flow inside the diffusion transformer conditional blocks.*

Sources: `src/alphafold3/model/network/diffusion_transformer.py:37-154()`

---

### Architectural Adaptations and Vendor Quirks

The `adaptive_layernorm` function inspects `global_config.model` to correctly handle vendor-specific variations [src/alphafold3/model/network/diffusion_transformer.py:37-63()]:
* **Chai-1**: Normalises activations with `eps=0.1` (instead of `1e-5`), omits condition layer-norm parameters, and utilizes an identity-centred scale formulation `(s + 1) * x` [src/alphafold3/model/network/diffusion_transformer.py:41-49()].
* **ESMFold2**: Applies affine-free RMSNorm on atom blocks, passes single conditioning through `SiLU`, and uses non-gated or identity-centred scaling factors [src/alphafold3/model/network/diffusion_transformer.py:61-78()].

Similarly, `adaptive_zero_init` governs output projections and gating mechanisms, supporting `project=False` paths where only gating modulation is applied to raw tensor heads [src/alphafold3/model/network/diffusion_transformer.py:99-119()].

Sources: `src/alphafold3/model/network/diffusion_transformer.py:37-154()`

---

## 3. Atom Cross-Attention Encoder and Decoder

The atom cross-attention module bridges token representations from the trunk down to the individual atomic coordinate space. The function `_per_atom_conditioning` constructs per-atom features by embedding reference positions, reference masks, element atomic numbers (one-hot encoded up to 128), atomic charges (with vendor-specific arcsinh transformations), and atom name character ASCII codes [src/alphafold3/model/network/atom_cross_attention.py:47-94()].

```mermaid
graph TD
    A["Batch.ref_structure"] -->| "positions, mask, element" | B["atom_cross_attention.py:_per_atom_conditioning"]
    B -->| "single_atom_rep" | C["AtomCrossAttEncoderConfig"]
    C -->| "per_atom_channels" | D["CrossAttTransformer"]
    D -->| "cross_attention" | E["Atom-Token Coordinate Updates"]
    
    classDef default fill:#fff,stroke:#000,stroke-width:1px;
```
*Figure 3: Data flow from reference structural batches to per-atom cross-attention blocks.*

Sources: `src/alphafold3/model/network/atom_cross_attention.py:37-142()`

---

### Specialised Conditioning Paths

Depending on the active model configuration, additional feature transformations are integrated into the atom encoder:
* **Boltz-2**: Appends a dense atom-feature bias parameter and builds continuous linear projections over concatenated feature vectors [src/alphafold3/model/network/atom_cross_attention.py:95-103()].
* **RoseTTAFold3**: Incorporates conformer embedding weighted averages (`mlff.ConformerEmbeddingWeightedAverage`) via registered biases [src/alphafold3/model/network/atom_cross_attention.py:104-114()].
* **ESMFold2**: Applies intermediate `LayerNorm` operations over pooled atom feature projections (`NORMED_ATOM_FEATURES`) [src/alphafold3/model/network/atom_cross_attention.py:115-124()].

Sources: `src/alphafold3/model/network/atom_cross_attention.py:76-124()`

---