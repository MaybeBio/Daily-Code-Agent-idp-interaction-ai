# Featurisation Diffs and Native Dumps

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [converters/mol1.py](converters/mol1.py)
- [dev/audit_coverage.py](dev/audit_coverage.py)
- [dev/oracles/block0_subs_parity.py](dev/oracles/block0_subs_parity.py)
- [dev/oracles/dumps/ca_idx68_esmfold2.npy](dev/oracles/dumps/ca_idx68_esmfold2.npy)
- [dev/oracles/dumps/ca_idx68_esmfold2_exp.npy](dev/oracles/dumps/ca_idx68_esmfold2_exp.npy)
- [dev/oracles/dumps/ca_idx68_esmfold2_exp_cutoff2025.npy](dev/oracles/dumps/ca_idx68_esmfold2_exp_cutoff2025.npy)
- [dev/oracles/dumps/ca_idx68_esmfold2_exp_fast.npy](dev/oracles/dumps/ca_idx68_esmfold2_exp_fast.npy)
- [dev/oracles/dumps/ca_idx68_esmfold2_exp_fast_cutoff2025.npy](dev/oracles/dumps/ca_idx68_esmfold2_exp_fast_cutoff2025.npy)
- [dev/oracles/dumps/ca_idx68_esmfold2_fast.npy](dev/oracles/dumps/ca_idx68_esmfold2_fast.npy)
- [dev/oracles/dumps/ca_idx68_esmfold2_lm300m.npy](dev/oracles/dumps/ca_idx68_esmfold2_lm300m.npy)
- [dev/oracles/dumps/ca_idx68_esmfold2_lm600m.npy](dev/oracles/dumps/ca_idx68_esmfold2_lm600m.npy)
- [dev/oracles/featurisation_diff.py](dev/oracles/featurisation_diff.py)
- [dev/oracles/native_boltz_featdump.py](dev/oracles/native_boltz_featdump.py)
- [dev/oracles/native_dde_featdump.py](dev/oracles/native_dde_featdump.py)
- [dev/oracles/native_if2_featdump.py](dev/oracles/native_if2_featdump.py)
- [dev/oracles/native_json/dimer_ubq.json](dev/oracles/native_json/dimer_ubq.json)
- [dev/oracles/native_json/ligand_1stp.json](dev/oracles/native_json/ligand_1stp.json)
- [dev/oracles/native_of3/nw0.yml](dev/oracles/native_of3/nw0.yml)
- [dev/oracles/native_of3/query.json](dev/oracles/native_of3/query.json)
- [dev/oracles/native_of3/query_dimer.json](dev/oracles/native_of3/query_dimer.json)
- [dev/oracles/native_of3/query_ligand.json](dev/oracles/native_of3/query_ligand.json)
- [dev/oracles/native_of3_block0_subs.py](dev/oracles/native_of3_block0_subs.py)
- [dev/oracles/native_of3_dump.py](dev/oracles/native_of3_dump.py)
- [dev/oracles/native_of3_pf_floor.py](dev/oracles/native_of3_pf_floor.py)
- [dev/oracles/native_rf3_featdump.py](dev/oracles/native_rf3_featdump.py)
- [dev/oracles/real_msa_inject.py](dev/oracles/real_msa_inject.py)
- [dev/oracles/real_pf_bisect.py](dev/oracles/real_pf_bisect.py)
- [dev/oracles/real_pf_inject.py](dev/oracles/real_pf_inject.py)
- [scripts/of3_verification/_paths.py](scripts/of3_verification/_paths.py)
- [scripts/of3_verification/audit_probed.py](scripts/of3_verification/audit_probed.py)
- [scripts/of3_verification/audit_structure.py](scripts/of3_verification/audit_structure.py)
- [scripts/of3_verification/audit_unconsumed.py](scripts/of3_verification/audit_unconsumed.py)
- [scripts/of3_verification/compare_confidence_pairformer.py](scripts/of3_verification/compare_confidence_pairformer.py)
- [scripts/of3_verification/compare_diffusion_conditioning.py](scripts/of3_verification/compare_diffusion_conditioning.py)
- [scripts/of3_verification/compare_diffusion_transformer.py](scripts/of3_verification/compare_diffusion_transformer.py)
- [scripts/of3_verification/compare_msa_block.py](scripts/of3_verification/compare_msa_block.py)
- [scripts/of3_verification/compare_pair_features.py](scripts/of3_verification/compare_pair_features.py)
- [src/alphafold3/model/network/torch_philox.py](src/alphafold3/model/network/torch_philox.py)
- [src/alphafold3/model/network/torch_philox_test.py](src/alphafold3/model/network/torch_philox_test.py)
- [src/alphafold3/model/pipeline/protenix_rng.py](src/alphafold3/model/pipeline/protenix_rng.py)
- [src/alphafold3/model/pipeline/protenix_rng_test.py](src/alphafold3/model/pipeline/protenix_rng_test.py)

</details>



## Purpose and Scope
This page details the verification infrastructure used in `colabfold-jax` to ensure native parity at the feature and input boundaries, covering featurisation diff tooling, vendor-specific native feature dump scripts, checkpoint coverage audits, randomness replaying mechanisms, and OpenFold3 verification scripts. Because standard module-level gates (L0–L4) often feed native tensors directly into individual components, they are blind to upstream featurisation bugs such as atom ordering, token padding masks, or element indexing shifts. Featurisation diffs and native dumps resolve this blind spot by comparing vendor-native feature dictionaries against the JAX pipeline's outputs field-by-field.

---

## 1. Featurisation Parity and `featurisation_diff.py`

Standard validation gates (L0–L4) bypass the upstream data pipeline by initializing modules directly from native checkpoints using pre-existing native feature tensors. Consequently, port failures arising from input conventions—such as MSA depths, empty template residue types, structural atom axes, or ligand template visibilities—cannot be detected by modular execution alone `[dev/oracles/featurisation_diff.py:6-9]()`.

The featurisation diff harness (`dev/oracles/featurisation_diff.py`) resolves this by loading a vendor's native feature dump (`.npz`) and comparing its fields against the JAX pipeline output (`_fold_setup`) `[dev/oracles/featurisation_diff.py:3-4, 114]()`.

### Key Implementation Mechanisms
* **Atom Ordering via Name Alignment**: Before numerical arrays are compared, atom axes are aligned and verified by their atomic names (`ref_atom_name_chars`) to guarantee that index `k` on the vendor side corresponds to index `k` on the JAX side `[dev/oracles/featurisation_diff.py:11-14, 121-132]()`.
* **Vendor Pad Mask Filtering**: Vendors often pad their atom and token axes (e.g., Boltz-2 padding 574 real atoms into 576 slots). The harness strips these extra dimensions using the vendor's own pad masks (`atom_pad_mask`, `token_pad_mask`, or `ref_mask`) before computing maximum absolute differences `[dev/oracles/featurisation_diff.py:92-113]()`.
* **Element One-Hot Indexing Resolution**: Different vendors encode element one-hot vectors differently (e.g., OpenFold3 and Protenix index elements from 0, while Boltz-2 indexes from 1). The harness dynamically detects and resolves this base shift rather than assuming a hardcoded offset `[dev/oracles/featurisation_diff.py:142-152]()`.

```mermaid
graph TD
    subcode ["Code Entity Space"]
        A["dev/oracles/featurisation_diff.py::main"] --> B["fold_check::_fold_setup"]
        B --> C["JAX Batch (b)"]
        D["Native .npz Dump"] --> E["_Dump Interface & Prefix Stripping"]
        E --> F["Pad Mask Filtering (_pad, _ntok)"]
        C & F --> G["Atom Name Character Alignment"]
        G --> H["Per-Atom & Per-Token _cmp() Validation"]
    end
    subnlp ["Natural Language Space"]
        N1["Vendor Featuriser Output"] --> N2["Input Convention Alignment"]
        N2 --> N3["Field-by-Field Parity Check"]
    end
    N1 -.-> D
    N3 -.-> H

    classDef default fill:#fff,stroke:#000,stroke-width:1px;
```
*Sources: [dev/oracles/featurisation_diff.py:1-160]()*.

---

## 2. Vendor Native Dumps Infrastructure

To feed `featurisation_diff.py`, specialized dump scripts hook into each vendor's native execution tree to export intermediate tensors and feature dictionaries.

### Vendor-Specific Dump Scripts
* **OpenFold3 (`native_of3_dump.py`)**: Hooks into `OpenFold3.run_trunk` to intercept `s_input`, `s_trunk`, and `z_trunk` alongside input batch tensors (`ref_*`, `token_mask`, `restype`, `asym_id`, etc.) across recycling cycles `[dev/oracles/native_of3_dump.py:1-68]()`. It also wraps sub-modules via `_stage()` and hooks the `DistogramHead` to capture raw logits `[dev/oracles/native_of3_dump.py:79-110, 171-185]()`.
* **RoseTTAFold3 (`native_rf3_featdump.py`)**: Constructs an atomworks Transform pipeline using `build_af3_transform_pipeline` and executes `InferenceInput.to_pipeline_input()` directly without requiring the full engine or hydra configuration `[dev/oracles/native_rf3_featdump.py:1-41]()`.
* **Boltz-2 (`native_boltz_featdump.py`)**: Instantiates `Boltz2InferenceDataModule` with processed manifests and extracts prediction dataloader batches into `.npz` files `[dev/oracles/native_boltz_featdump.py:1-35]()`.

```mermaid
graph TD
    subcode ["Code Entity Space"]
        F1["dev/oracles/native_of3_dump.py"] --> F2["OpenFold3::run_trunk"]
        F3["dev/oracles/native_rf3_featdump.py"] --> F4["build_af3_transform_pipeline"]
        F5["dev/oracles/native_boltz_featdump.py"] --> F6["Boltz2InferenceDataModule"]
        F2 & F4 & F6 --> D["Saved .npz Featurisation Dumps"]
    end
    subnlp ["Natural Language Space"]
        N1["Vendor Native Execution"] --> N2["Hook Interception"]
        N2 --> N3["Feature Serialization"]
    end
    N1 -.-> F1
    N3 -.-> D

    classDef default fill:#fff,stroke:#000,stroke-width:1px;
```
*Sources: [dev/oracles/native_of3_dump.py:1-68](), [dev/oracles/native_rf3_featdump.py:1-41](), [dev/oracles/native_boltz_featdump.py:1-35]()*.

---

## 3. Randomness Replay and Vendor RNG

Replicating vendor-native execution requires bit-exact reproduction of inference-time pseudo-random number generator (PRNG) draws. For instance, native Protenix relies on PyTorch (which invokes cuRAND Philox4_32_10 on CUDA) to handle Monte Carlo dropout decisions, MSA row sampling, and leaving-group bond draws `[src/alphafold3/model/pipeline/protenix_rng.py:1-11]()`.

### Implementation of RNG Replay
* **`protenix_rng.py`**: Replays native PyTorch/cuRAND execution streams on the host by implementing the cuRAND Philox4_32_10 counter-based PRNG in pure NumPy/JAX `[src/alphafold3/model/pipeline/protenix_rng.py:24-31, src/alphafold3/model/network/torch_philox.py:1-6]`.
* **Leaving-Group & Dropout Tracking**: Computes polymer bond drawing sequences from mmCIF chemical component dictionaries (`CCD`) and replays `random.sample` and `mc_dropout_decision` draws to maintain identical PRNG stream consumption `[src/alphafold3/model/pipeline/protenix_rng.py:87-162]()`.
* **In-Graph Dropout Mask (`torch_philox.py`)**: Reconstructs PyTorch's fused dropout keep mask directly inside JAX for large tensors (such as pair representations) where shipping full-size feature masks is prohibitive `[src/alphafold3/model/network/torch_philox.py:1-65]()`.

| Function / Module | Target Framework | Purpose | Cited File |
| :--- | :--- | :--- | :--- |
| `protenix_rng.philox()` | NumPy / JAX | cuRAND Philox4_32_10 counter-based draw emulation | `[src/alphafold3/model/pipeline/protenix_rng.py:24-31]()` |
| `protenix_rng.leaving_group_draws()`| NumPy | Simulates polymer builder bond sampling steps | `[src/alphafold3/model/pipeline/protenix_rng.py:117-144]()` |
| `torch_philox.dropout_keep()` | JAX | In-graph fused dropout mask generation | `[src/alphafold3/model/network/torch_philox.py:44-65]()` |

*Sources: [src/alphafold3/model/pipeline/protenix_rng.py:1-162](), [src/alphafold3/model/network/torch_philox.py:1-65]()*.

---

## 4. Checkpoint Coverage Audits

When converting vendor checkpoints to AF3 Haiku parameter blobs, trained tensors that lack graph slots are silently dropped. The coverage audit script (`dev/audit_coverage.py`) detects these orphaned parameters `[dev/audit_coverage.py:11-19]()`.

### Audit Mechanism
* **State Dict Wrapper (`_Watched`)**: Subclasses `dict` to monitor every key addressed by name via `__getitem__` and `__contains__` `[dev/audit_coverage.py:51-75]()`.
* **Value-Based Indexing (`_value_index`)**: For modules that scan parameters rather than querying by key (such as Protenix's atom transformers or OpenDDE), key-by-key tracking fails. Instead, `_value_index` indexes converted leaf tensors by size and sorted element values—accounting for SwiGLU concatenations, triangle multiplication interleavings, and multi-level layer stacks `[dev/audit_coverage.py:31-36, 76-135]()`.
* **Audit Execution**: Compares all checkpoint tensors against the indexed converted parameters to report unread tensors `[dev/audit_coverage.py:138-152]()`.

*Sources: [dev/audit_coverage.py:1-152]()*.

---

## 5. Verification Scripts and Fixtures

The codebase maintains standalone verification scripts under `scripts/of3_verification/` and serialized fixtures under `dev/oracles/dumps/` to validate modular sub-components against OpenFold3 and ESMFold2 references.

### Key Verification Utilities
* **Confidence & Pairformer Comparison**: Scripts such as `scripts/of3_verification/compare_confidence_pairformer.py` and `scripts/of3_verification/compare_pair_features.py` check intermediate pair representations against native dumps.
* **Diffusion Conditioning & Transformer Verification**: `scripts/of3_verification/compare_diffusion_conditioning.py` and `scripts/of3_verification/compare_diffusion_transformer.py` verify AdaLN-zero scaling and atom attention blocks.
* **Fixtures (`dev/oracles/dumps/`)**: Contains numpy `.npy` fixtures (e.g., `ca_idx68_esmfold2.npy`, `ca_idx68_esmfold2_lm600m.npy`) used in regression tests for backbone atom coordinate parity.

*Sources: [dev/oracles/dumps/ca_idx68_esmfold2.npy](), [scripts/of3_verification/compare_confidence_pairformer.py](), [scripts/of3_verification/compare_diffusion_transformer.py]()*.

---