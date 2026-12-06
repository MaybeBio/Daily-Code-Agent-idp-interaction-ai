# AF2 Model Internals and Parity

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [dev/oracles/af2_native_parity.py](dev/oracles/af2_native_parity.py)
- [dev/oracles/af2_template_check.py](dev/oracles/af2_template_check.py)
- [src/alphafold3/af2/common/confidence.py](src/alphafold3/af2/common/confidence.py)
- [src/alphafold3/af2/convert.py](src/alphafold3/af2/convert.py)
- [src/alphafold3/af2/model/all_atom.py](src/alphafold3/af2/model/all_atom.py)
- [src/alphafold3/af2/model/config.py](src/alphafold3/af2/model/config.py)
- [src/alphafold3/af2/model/data.py](src/alphafold3/af2/model/data.py)
- [src/alphafold3/af2/model/folding.py](src/alphafold3/af2/model/folding.py)
- [src/alphafold3/af2/model/geometry/__init__.py](src/alphafold3/af2/model/geometry/__init__.py)
- [src/alphafold3/af2/model/geometry/rigid_matrix_vector.py](src/alphafold3/af2/model/geometry/rigid_matrix_vector.py)
- [src/alphafold3/af2/model/geometry/rotation_matrix.py](src/alphafold3/af2/model/geometry/rotation_matrix.py)
- [src/alphafold3/af2/model/geometry/test_utils.py](src/alphafold3/af2/model/geometry/test_utils.py)
- [src/alphafold3/af2/model/modules.py](src/alphafold3/af2/model/modules.py)

</details>



This page details the AlphaFold 2 (AF2) engine embedded within `colabfold-jax` (`src/alphafold3/af2/`), covering core model modules, geometric primitives, parameter conversion across monomer and multimer variants, and native parity validation harnesses.

---

## 1. Core Model Architecture and Modules

The AF2 engine inside `colabfold-jax` bundles Evoformer stacks, template pair stacks, transition layers, and the structure module (Invariant Point Attention). The implementation preserves DeepMind's original design while exposing a unified Haiku graph structure [src/alphafold3/af2/model/modules.py:1-2322](), [src/alphafold3/af2/model/folding.py:1-1044]().

### 1.1 Evoformer and Template Pair Modules
The trunk includes the `TemplatePairStack` [src/alphafold3/af2/model/modules.py:80-160]() which applies triangle attention (starting and ending nodes) and triangle multiplication (outgoing and incoming), followed by a `Transition` layer [src/alphafold3/af2/model/modules.py:162-214](). 

Key modules in `src/alphafold3/af2/model/modules.py`:
* `TemplatePairStack`: Processes single-template pair representations through alternating attention and multiplication blocks.
* `Transition`: Implements an intermediate expansion factor (`num_intermediate_factor`) with layer normalization and ReLU activation [src/alphafold3/af2/model/modules.py:162-214]().
* `dropout_wrapper`: Handles per-row or per-column shared dropout [src/alphafold3/af2/model/modules.py:48-78]().

Sources: `src/alphafold3/af2/model/modules.py:1-2323]()`

### 1.2 Structure Module and Invariant Point Attention (IPA)
The structure generation logic resides in `src/alphafold3/af2/model/folding.py` [src/alphafold3/af2/model/folding.py:1-1044](). It projects rotations via quaternions (`QuatRigid`) and local atom points via `PointProjection` [src/alphafold3/af2/model/folding.py:64-185]().
* `QuatRigid`: Supports full 7-parameter quaternion-plus-translation or 6-parameter 3-vector rotation representation [src/alphafold3/af2/model/folding.py:64-137]().
* `PointProjection`: Converts local representations into global coordinate frames using rigid transforms (`Rigid3Array`) [src/alphafold3/af2/model/folding.py:139-185]().

Sources: `src/alphafold3/af2/model/folding.py:1-1045]()`

### 1.3 Confidence and Scoring Heads
Confidence evaluation metrics are implemented in `src/alphafold3/af2/common/confidence.py`:
* `compute_plddt`: Calculates per-residue predicted LDDT from binned logits [src/alphafold3/af2/common/confidence.py:34-51]().
* `compute_predicted_aligned_error`: Computes expected aligned distance errors (PAE) [src/alphafold3/af2/common/confidence.py:88-111]().
* `predicted_tm_score`: Evaluates predicted TM-score (pTM) and interface pTM (ipTM) [src/alphafold3/af2/common/confidence.py:113-169]().

Sources: `src/alphafold3/af2/common/confidence.py:1-169]()`

---

## 2. Geometry Representation and Transformations

Geometric operations are implemented using a Struct-of-Arrays pattern (`StructOfArray`) [src/alphafold3/af2/model/geometry/rigid_matrix_vector.py:30-31]().

```mermaid
graph TD
    A["Vec3Array"] --> C["Rigid3Array"]
    B["Rot3Array"] --> C
    C --> D["apply_to_point"]
    C --> E["inverse"]
    C --> F["to_array"]

    sub-section: "Geometry Data Flow"
```
Sources: `src/alphafold3/af2/model/geometry/rigid_matrix_vector.py:1-107]()`, `src/alphafold3/af2/model/geometry/__init__.py:1-32]()`

Key classes in `src/alphafold3/af2/model/geometry/`:
* `Rigid3Array`: Represents elements of the Special Euclidean group $SE(3)$, combining `Rot3Array` and `Vec3Array` [src/alphafold3/af2/model/geometry/rigid_matrix_vector.py:30-36](). Supports composition (`__matmul__`), inversion, and point transformation.
* `Rot3Array`: 3x3 rotation matrix representations and quaternion conversions [src/alphafold3/af2/model/geometry/rotation_matrix.py]().
* `Vec3Array`: 3D vector coordinates [src/alphafold3/af2/model/geometry/vector.py]().

Sources: `src/alphafold3/af2/model/geometry/rigid_matrix_vector.py:1-107](), src/alphafold3/af2/model/geometry/__init__.py:1-32()`

---

## 3. Parameter Conversion Framework

To run both monomer and multimer checkpoints on a single unified multimer graph without modifying canonical DeepMind `.npz` files on disk, `colabfold-jax` implements an in-memory parameter conversion script (`src/alphafold3/af2/convert.py`) [src/alphafold3/af2/convert.py:1-154]().

```mermaid
graph TD
    A["MonomerCheckpoint .npz"] --> B["looks_monomer_shaped"]
    B --> C["convert_monomer_params"]
    C --> D["Reshape IPA Scalar/Point"]
    C --> E["Rename affine_update to quat_rigid/rigid"]
    C --> F["Pad Pair Activations (65 to 73)"]
    C --> G["Trim Preprocess 1D (22 to 21 rows)"]
    D --> H["Unified Multimer Graph"]
    E --> H
    F --> H
    G --> H

    sub-section: "Parameter Conversion Pipeline"
```
Sources: `src/alphafold3/af2/convert.py:1-155()`

### Key Conversion Mechanics
* **Idempotency via Shape Inspection**: `looks_monomer_shaped` checks `preprocess_1d` weight shape (22 for monomer, 21 for multimer) to avoid double-conversion [src/alphafold3/af2/convert.py:43-56]().
* **IPA Parameter Splitting**: Fused monomer projections for scalar and point attention are split and transposed into head-major multimer shapes [src/alphafold3/af2/convert.py:75-120]().
* **Pair Activation Padding**: Maps 65-channel monomer pair activations to 73 channels by zero-padding 8 chain-feature columns [src/alphafold3/af2/convert.py:126-135]().
* **Alphabet Reduction**: Drops the leading pad row (index 0) of target features to transition from monomer (22 rows) to multimer (21 rows) residue order [src/alphafold3/af2/convert.py:136-153]().

Sources: `src/alphafold3/af2/convert.py:1-155()`

---

## 4. Native Parity Validation and Oracles

To guarantee strict parity against DeepMind's original implementation (`~/af2_original`), `colabfold-jax` includes oracle verification scripts under `dev/oracles/` [dev/oracles/af2_native_parity.py:1-17]().

```mermaid
graph TD
    A["dev/oracles/af2_native_parity.py"] --> B["Load Original DeepMind AF2"]
    A --> C["Load colabfold-jax AF2 Model"]
    B --> D["Run Template Gate"]
    C --> D
    D --> E["Compare Correlations & Max Error"]
    E --> F["Pass if corr > 0.9999"]

    sub-section: "Native Parity Validation Flow"
```
Sources: `dev/oracles/af2_native_parity.py:1-167()`

* `dev/oracles/af2_native_parity.py`: Directly compares internal tensors (such as `template_gate` and `evoformer` iterations) between the original DeepMind codebase and vendored modules using loaded `.npz` parameters [dev/oracles/af2_native_parity.py:1-167](). It enforces strict numerical checks (`corr > 0.9999`) [dev/oracles/af2_native_parity.py:126-137]().
* `_jax_compat()`: Monkey-patches `jnp.clip` transiently to support legacy JAX keyword signatures present in DeepMind's 2021 codebase [dev/oracles/af2_native_parity.py:49-71]().

Sources: `dev/oracles/af2_native_parity.py:1-167()`

---

## 5. Template Handling and Self-Consistency Gates

Templates are verified through known-answer self-template tests (`dev/oracles/af2_template_check.py`) [dev/oracles/af2_template_check.py:1-96]() where a target is folded using its own native structure file (e.g., `5K9P.cif`) as a template [dev/oracles/af2_template_check.py:43-54]().

### Template Parity Checks
* **Feature Drop Protection**: Ensures template features are correctly threaded through `folding_input` and not zeroed out [dev/oracles/af2_template_check.py:8-10]() [dev/oracles/af2_template_check.py:55-68]().
* **Config Threading**: Confirms `use_templates` propagates correctly to enable template embedders and weights [dev/oracles/af2_template_check.py:11-12]() [dev/oracles/af2_template_check.py:62-65]().
* **Alphabet Correction**: Validates residue alphabet mapping (`template_aatype`) between HHblits/HHsearch ordering and internal restype conventions via `AF2_TEMPLATE_ALPHABET` [dev/oracles/af2_template_check.py:13-16]() [dev/oracles/af2_template_check.py:60-61]().

Sources: `dev/oracles/af2_template_check.py:1-97]()`

---