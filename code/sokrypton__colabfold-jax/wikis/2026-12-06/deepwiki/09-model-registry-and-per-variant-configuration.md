# Model Registry and Per-Variant Configuration

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [src/alphafold3/model/model_config.py](src/alphafold3/model/model_config.py)
- [src/alphafold3/model/model_registry.py](src/alphafold3/model/model_registry.py)
- [src/alphafold3/model/model_registry_test.py](src/alphafold3/model/model_registry_test.py)
- [src/alphafold3/model/network/evoformer.py](src/alphafold3/model/network/evoformer.py)
- [src/alphafold3/model/pipeline/chiral_features.py](src/alphafold3/model/pipeline/chiral_features.py)
- [src/alphafold3/model/pipeline/model_features.py](src/alphafold3/model/pipeline/model_features.py)

</details>



This page details how `colabfold-jax` manages architectural and featurisation divergences across its 19+ supported model families. While all models share a common AlphaFold 3-style JAX graph backbone, individual model variants (such as IntelliFold-v2, OpenDDE, Boltz-2, Protenix, Chai-1, and RoseTTAFold3) introduce distinct channel widths, attention head configurations, key-window routing policies, diffusion sampler constants, and trained Fourier noise embeddings. The model registry (`src/alphafold3/model/model_registry.py`) and per-model feature adapters (`src/alphafold3/model/pipeline/model_features.py`) isolate these divergences from the core network graph.

---

## 1. ModelSpec, GlobalConfig, and Widening Profiles

The model registry maps family names defined in `src/alphafold3/model/model_config.py` to concrete configuration patches and runtime behaviors [src/alphafold3/model/model_config.py:33-83, src/alphafold3/model/model_registry_test.py:19-24]. Because each vendor family modified internal dimensions independently during training, the registry applies targeted patching functions to standard base configurations (`Model.Config()`).

### Uniform vs. Non-Uniform Widening Profiles

1. **IntelliFold-v2 (`full_fat`)**: Widens four core channels (`c_z`, `c_m`, `c_t`, and the diffusion-conditioning pair channel) and lifts all `GridSelfAttention` and `MSAAttention` head counts uniformly to `8` [src/alphafold3/model/model_registry.py:29-59]. The helper function `_widen_full_fat` traverses the Haiku module configuration tree to update these counts without maintaining manual path lists [src/alphafold3/model/model_registry.py:62-94].
2. **OpenDDE**: Employs non-uniform head counts and custom bin sizes (e.g., trunk triangle attention heads set to `12`, template heads to `2`, and distogram bins set to `96`) [src/alphafold3/model/model_registry.py:97-116]. The function `_widen_opendde` validates path existence before updating nodes to prevent silent mis-shaping [src/alphafold3/model/model_registry.py:119-132].
3. **Boltz-2 and Others**: Diverge primarily in pairformer layer depths (e.g., `num_layer=64`), diffusion noise schedule parameters, and specific forward conditioning flags rather than broad channel restructuring [src/alphafold3/model/model_registry.py:134-141].

```mermaid
graph TD
    A["model_config.MODELS"] -->|Selects| B["model_registry.get(name)"]
    B -->|Returns| C["ModelSpec"]
    C -->|Invokes| D{"Configuration Policy"}
    D -->|Stock AF3| E["Model.Config()"]
    D -->|_widen_full_fat| F["IntelliFold-v2 Settings"]
    D -->|_widen_opendde| G["OpenDDE Settings"]
    D -->|BoltzCustom| H["Boltz-2 / Protenix Settings"]
```
*Diagram 1: Natural Language Space to Code Entity Space mapping for model configuration resolution.*

**Sources:**
- `src/alphafold3/model/model_registry.py` [src/alphafold3/model/model_registry.py:1-141]
- `src/alphafold3/model/model_config.py` [src/alphafold3/model/model_config.py:33-83]

---

## 2. Per-Variant Feature Adaptation and Key Window Policies

To preserve upstream vendor parity, raw features processed by the data pipeline undergo variant-specific post-processing via `src/alphafold3/model/pipeline/model_features.py`. Rather than entangling upstream featurisation code with family-specific branches, these adjustments rewrite index gather arrays on finished batches [src/alphafold3/model/pipeline/model_features.py:6-18].

### Atom Cross-Attention Key Window Policies

The atom attention module constructs sliding query-key windows. Different model architectures implement distinct boundary handling policies when windows exceed valid atom counts [src/alphafold3/model/pipeline/model_features.py:27-61]:

* **`slide`**: AlphaFold 3's native method. Shifts out-of-range windows bodily back inside the real atom count so every block maintains a constant number of valid keys [src/alphafold3/model/pipeline/model_features.py:36-38].
* **`wrap`**: Chai-1's method. Applies modulo arithmetic (`% num_atoms`) over the padded atom count, allowing edge blocks to wrap into padding regions where keys are masked out [src/alphafold3/model/pipeline/model_features.py:39-42].
* **`pad`**: OpenDDE and Protenix method. Zero-pads key sequences and masks out-of-bound slots (`rearrange_qk_to_dense_trunk`), causing edge blocks to observe fewer real neighbours at altered key slots [src/alphafold3/model/pipeline/model_features.py:43-45].
* **`slide_qblock`**: IntelliFold-2 method. Slides against the real atom count rounded up to the nearest query block size rather than total padded dimensions [src/alphafold3/model/pipeline/model_features.py:46-55].

```mermaid
graph TD
    A["Batch Featurisation Output"] -->|Passes to| B["model_features.apply()"]
    B --> C{"Key Window Policy"}
    C -->|slide| D["_circular_key_window / AF3 Slide"]
    C -->|wrap| E["_circular_key_window (Chai-1)"]
    C -->|pad| F["_padded_key_window (OpenDDE/Protenix)"]
    C -->|slide_qblock| G["IntelliFold-2 Block Rounding"]
    D --> H["Rewritten Batch Indices"]
    E --> H
    F --> H
    G --> H
```
*Diagram 2: Code Entity Space data flow showing batch feature adaptation across window policies.*

**Sources:**
- `src/alphafold3/model/pipeline/model_features.py` [src/alphafold3/model/pipeline/model_features.py:1-140]

---

## 3. Chirality Features and Stereocentre Constraints

For models like RoseTTAFold3 that enforce chiral geometry during atom diffusion, static stereocentre features are constructed at featurisation time [src/alphafold3/model/pipeline/chiral_features.py:1-33]. 

* **Component Centres**: RDKit parses Chemical Component Dictionary (CCD) CIF files to identify tetrahedral stereocentres (`FindMolChiralCenters`) [src/alphafold3/model/pipeline/chiral_features.py:61-104].
* **Plane-Pair Enumeration**: For centres with 3 or 4 explicit heavy neighbours, the pipeline enumerates substituent plane splits [src/alphafold3/model/pipeline/chiral_features.py:139-154].
* **Signed Dihedral Angles**: Ideal tetrahedral angles ($\arcsin(1/\sqrt{3}) \approx 35.26^\circ$) are signed according to reference conformer dihedrals to distinguish L- and D-enantiomers [src/alphafold3/model/pipeline/chiral_features.py:41-58].

**Sources:**
- `src/alphafold3/model/pipeline/chiral_features.py` [src/alphafold3/model/pipeline/chiral_features.py:1-154]

---

## 4. Sampler Constants and Noise Embeddings

Beyond network shapes, the registry controls generative diffusion parameters and noise conditioning:

* **Trained Fourier Noise Embeddings**: While stock AlphaFold 3 relies on hardcoded Fourier noise embeddings, all ported variant families utilise trained Fourier embeddings loaded from converted weights [src/alphafold3/model/model_registry_test.py:69-80].
* **EDM Sampler Constants**: Alternative architectures (such as Boltz-2) define custom noise schedule schedules (`sigma_min`, evaluation steps, and schedule tail modes like `'append'`) which must match checkpoint training distributions to prevent annealing drift [src/alphafold3/model/model_registry_test.py:81-98].

**Sources:**
- `src/alphafold3/model/model_registry.py` [src/alphafold3/model/model_registry.py:11-21]
- `src/alphafold3/model/model_registry_test.py` [src/alphafold3/model/model_registry_test.py:69-98]

---