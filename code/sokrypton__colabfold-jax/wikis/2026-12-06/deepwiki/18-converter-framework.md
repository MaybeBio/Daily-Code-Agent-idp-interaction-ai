# Converter Framework

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [converters/__init__.py](converters/__init__.py)
- [converters/boltz2.py](converters/boltz2.py)
- [converters/chai1.py](converters/chai1.py)
- [converters/common.py](converters/common.py)
- [converters/esmfold2.py](converters/esmfold2.py)
- [converters/intellifold2.py](converters/intellifold2.py)
- [converters/opendde.py](converters/opendde.py)
- [converters/protenix2.py](converters/protenix2.py)
- [converters/rosettafold3.py](converters/rosettafold3.py)
- [converters/sources.py](converters/sources.py)
- [dev/oracles/conditioning_parity.py](dev/oracles/conditioning_parity.py)
- [dev/oracles/confidence_parity.py](dev/oracles/confidence_parity.py)
- [dev/oracles/esmfold2_msa_alphabet.py](dev/oracles/esmfold2_msa_alphabet.py)
- [dev/oracles/trunk_init_parity.py](dev/oracles/trunk_init_parity.py)
- [dev/oracles/trunk_parity.py](dev/oracles/trunk_parity.py)
- [src/alphafold3/model/feat_batch.py](src/alphafold3/model/feat_batch.py)
- [src/alphafold3/model/params.py](src/alphafold3/model/params.py)

</details>



## Purpose and Scope

The Converter Framework provides an offline weight translation pipeline that ingests PyTorch checkpoints from 14+ structure prediction vendor models (`OpenFold3`, `Boltz-2`, `Protenix`, `Chai-1`, `ESMFold2`, `RoseTTAFold3`, `OpenDDE`, etc.) and transforms them into standardized Google Haiku parameter blobs (`.bin.zst`). 

Crucially, conversion is an offline step. The runtime environment (`src/alphafold3/model/`) never imports PyTorch, never reads raw vendor checkpoints, and relies exclusively on the generated zstd-compressed binary parameter blobs [converters/sources.py:1-13](). The framework manages vendor-specific naming divergences, tensor fusions, structural reorderings, dimension derivation, and format versioning.

Sources: [converters/sources.py:1-13]()

---

## 1. The Dialect System and Common Primitives (`converters/common.py`)

Because diverse AF3-lineage repositories (`OpenFold3`, `IntelliFold-v2`, `OpenDDE`, `Protenix`) target the exact same vendored JAX/Haiku graph layout, the core mathematical transformations (tensor reshapes, layer-norm placements, attention projections) are identical [converters/common.py:1-12](). Variations are isolated using the `Dialect` dataclass, which maps upstream PyTorch leaf names and tensor fusion conventions to standardized names.

### Key Dialect Configurations
* **`tr_mode`**: Specifies transition fusions (e.g., `fused` or `swiglu`).
* **`tm_fused`**: Controls triangle multiplication projection bundling (e.g., `bundle` where gating and signal projections share a single linear layer) [converters/esmfold2.py:25-31]().
* **Leaf mappings**: Maps parameters such as LayerNorm weights (`tr_ln`), projections (`tr_a`, `tr_b`, `tr_out`), and attention components (`q_projection`, `v_projection`).

```mermaid
graph TD
    subcode["converters/common.py"]
    subclass["Dialect Class"]
    
    VendorCKPT["PyTorch Checkpoint"] -->| "Mapped via" | DialectCfg[Dialect Configuration]
    DialectCfg --> CommonPrims["Common Primitives (triangle_mul, transition)"]
    CommonPrims --> HaikuParams["Nested Haiku Parameter Tree"]
```
Sources: [converters/common.py:1-24](), [converters/esmfold2.py:25-55]()

---

## 2. Blob Conventions and Storage (`converters/common.py`, `src/alphafold3/model/params.py`)

Converted weights are serialized using a custom binary record format [converters/common.py:1-12]() handled by `src/alphafold3/model/params.py`. 

### Blob Convention Versioning
The framework defines `BLOB_CONVENTION` to protect against interpreting stale or misaligned weight semantics [converters/common.py:29-47]():
* **`BLOB_CONVENTION = 4`**: Enforces specific alignment rules, such as ESMFold2's restype/profile alphabet permutation and 451-wide input dimensions [converters/common.py:35-47]().

### Writing Parameters (`write_params_blob`)
The function `write_params_blob` serializes a nested `{scope: {name: array}}` dictionary into a zstandard-compressed stream [converters/common.py:50-86]():
1. Prepends a 64-byte `__meta__/__identifier__` record storing the model name [converters/common.py:55-69]().
2. Appends a `__meta__/__convention__` integer record specifying the active `BLOB_CONVENTION` version [converters/common.py:70-82]().
3. Iterates through scope- and name-sorted parameter records, invoking `encode_record` to preserve custom dtypes and endianness [converters/common.py:83-85](), [src/alphafold3/model/params.py:45-60]().

### The Dead Sibling Guard (`_check_no_dead_sibling`)
To prevent silent precision failures caused by Haiku's automatic `_1` suffix appending (where a module instantiates twice and one parameter set is accidentally zeroed), `_check_no_dead_sibling` inspects parameter trees at write time [converters/common.py:89-138](). It raises a `ValueError` if one sibling of an `X` / `X_1` pair is completely zeroed while the other is populated [converters/common.py:124-138]().

```mermaid
graph TD
    subfile1["converters/common.py"]
    subfile2["src/alphafold3/model/params.py"]
    
    NestedDict["Nested Parameter Dict {scope: {name: array}}"] --> CheckDead["_check_no_dead_sibling()"]
    CheckDead -->| "Passes Validation" | Compress["ZstdCompressor (level=10)"]
    Compress --> MetaRecord["Encode __meta__ / __convention__"]
    MetaRecord --> RecordStream["encode_record() Stream"]
    RecordStream --> OutputBlob["<model>.bin.zst"]
```
Sources: [converters/common.py:25-138](), [src/alphafold3/model/params.py:41-88]()

---

## 3. Sources Registry (`converters/sources.py`)

The `SOURCES` dictionary maps each supported model identifier to its upstream download source [converters/sources.py:1-13](). 

* **Hugging Face Repos (`repo`)**: Used for models distributing code and config files alongside weights (e.g., `biohub/ESMFold2`, `Synthyra/ESMFold2-600`) [converters/sources.py:16-36]().
* **Direct URLs (`url` / `file`)**: Used for single-file PyTorch checkpoints (e.g., OpenFold3, Boltz-2, Protenix-v2) [converters/sources.py:50-96]().
* **Local Files (`local`)**: Pinned local paths for restricted or custom-compiled weight files [converters/sources.py:45-49]().
* **Multi-File Archives (`files`)**: List tuples for compound releases such as `chai1`, which publishes five independent TorchScript modules plus a custom distogram head [converters/sources.py:106-121]().

Sources: [converters/sources.py:1-128]()

---

## 4. The Conversion CLI and Registry (`converters/__init__.py`)

The `converters` package exposes a centralized lazy-loading registry (`CONVERTERS`) and an entry point map (`_ENTRY_POINTS`) [converters/__init__.py:1-86]().

### Lazy Loading and Partial Binding
Importing the converter package avoids loading heavy dependencies (such as PyTorch and large model definitions) until conversion is explicitly invoked [converters/__init__.py:44-51](). 
* `_Converters.__missing__` looks up model names in `_ENTRY_POINTS`, imports the corresponding vendor module, inspects the function signature for `model_name`, and partially binds it using `functools.partial` [converters/__init__.py:53-73]().

| Model Key | Converter Module | Entry Point Function |
| :--- | :--- | :--- |
| `openfold3` / `openbind0` | `openfold3.py` | `convert_openfold3_weights` / `convert_openbind0_weights` [converters/__init__.py:11-15]() |
| `esmfold2` family | `esmfold2.py` | `convert_esmfold2_weights` (with bound `model_name`) [converters/__init__.py:16-20]() |
| `boltz2` | `boltz2.py` | `convert_boltz2_weights` [converters/__init__.py:23]() |
| `protenix2` / `protenix1` | `protenix2.py` | `convert_protenix2_weights` [converters/__init__.py:24-29]() |
| `chai1` | `chai1.py` | `convert_chai1_weights` [converters/__init__.py:31]() |
| `esmc` / `esm2` | `esm_lm.py` | `convert_esmc_weights` / `convert_esm2_weights` [converters/__init__.py:36-40]() |

Sources: [converters/__init__.py:1-107]()

---

## 5. Per-Vendor Converter Modules

Each vendor module adapts upstream naming conventions to the shared Haiku target scopes. Key architectural adaptations include:

* **`converters/esmfold2.py`**: Handles models lacking a single track in the trunk, relying instead on pair-only blocks and linear recurrences (`parcae`) [converters/esmfold2.py:1-31](). It derives dimensions directly from checkpoint tensor shapes via `derive_dims(sd)` rather than hardcoding constants [converters/esmfold2.py:58-114]().
* **`converters/chai1.py`**: Adapts frozen, inlined TorchScript archives (`models_v2/*.pt`) [converters/chai1.py:1-32](). It decomposes merged bidirectional triangle multiplications and fused `qkvg` attention grids into standard AF3 scopes (`pair_attention1`/`2`) [converters/chai1.py:85-158]().
* **`converters/protenix2.py`**: Maps OpenFold-derived architectures featuring widened trunk pair channels (`c_z=256`) and flat SwiGLU transition names (`linear_no_bias_a`/`b`) [converters/protenix2.py:1-51]().

```mermaid
graph TD
    subfileInit["converters/__init__.py"]
    subfileCommon["converters/common.py"]
    
    CLIInput["Conversion Request (e.g. protenix2)"] --> RegistryLookup["CONVERTERS[model_name]"]
    RegistryLookup --> ModuleImport["Import Vendor Module (e.g. converters/protenix2.py)"]
    ModuleImport --> DeriveDims["derive_dims(sd)"]
    DeriveDims --> MapScopes["Map PyTorch Tensors -> Haiku Scopes"]
    MapScopes --> CheckDead["_check_no_dead_sibling()"]
    CheckDead --> WriteBlob["write_params_blob()"]
    WriteOutput["Final Blob (.bin.zst)"] --> RuntimeLoad["Runtime Inference Engine"]
```
Sources: [converters/esmfold2.py:1-114](), [converters/__init__.py:1-86](), [converters/chai1.py:1-83](), [converters/protenix2.py:1-51]()

---