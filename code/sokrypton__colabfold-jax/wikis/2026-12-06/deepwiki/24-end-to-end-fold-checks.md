# End-to-End Fold Checks

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [dev/oracles/boltz2_upstream_runner.py](dev/oracles/boltz2_upstream_runner.py)
- [dev/oracles/bond_ratio.py](dev/oracles/bond_ratio.py)
- [dev/oracles/chai1_upstream_runner.py](dev/oracles/chai1_upstream_runner.py)
- [dev/oracles/diagnose_bad_cells.sh](dev/oracles/diagnose_bad_cells.sh)
- [dev/oracles/esmfold2_audit_biases.py](dev/oracles/esmfold2_audit_biases.py)
- [dev/oracles/esmfold2_bench_sweep.sh](dev/oracles/esmfold2_bench_sweep.sh)
- [dev/oracles/esmfold2_dumps.py](dev/oracles/esmfold2_dumps.py)
- [dev/oracles/esmfold2_fold_from_native_z.py](dev/oracles/esmfold2_fold_from_native_z.py)
- [dev/oracles/esmfold2_gate_esmc_int8.py](dev/oracles/esmfold2_gate_esmc_int8.py)
- [dev/oracles/esmfold2_localise_exp.py](dev/oracles/esmfold2_localise_exp.py)
- [dev/oracles/esmfold2_ref_pos.json](dev/oracles/esmfold2_ref_pos.json)
- [dev/oracles/esmfold2_upstream_runner.py](dev/oracles/esmfold2_upstream_runner.py)
- [dev/oracles/fold_check.py](dev/oracles/fold_check.py)
- [dev/oracles/gate_applies.py](dev/oracles/gate_applies.py)
- [dev/oracles/modality_check.py](dev/oracles/modality_check.py)
- [dev/oracles/native_trunk_dump.sh](dev/oracles/native_trunk_dump.sh)
- [dev/oracles/vendor_native_parity.py](dev/oracles/vendor_native_parity.py)
- [src/alphafold3/constants/esmfold2_ref_pos.py](src/alphafold3/constants/esmfold2_ref_pos.py)
- [src/alphafold3/model/pipeline/model_features_test.py](src/alphafold3/model/pipeline/model_features_test.py)

</details>



## Purpose and Scope
This page documents the end-to-end evaluation harness for `colabfold-jax`. While module-level tests verify individual blocks against vendor reference tensors, end-to-end fold checks evaluate complete prediction runs — encompassing custom featurization, full model inference via `Model.__call__` [dev/oracles/vendor_native_parity.py:8](), and structural comparison against experimental references using Kabsch root-mean-square deviation (CA-RMSD) [dev/oracles/fold_check.py:1-8](). We detail the core components responsible for whole-model execution (`fold_check.py`), multi-modality screening (`modality_check.py`), distinguishing structural holes from inapplicable cells (`gate_applies.py`), and diagnosing divergence across variant lineages (`diagnose_bad_cells.sh`).

---

## 1. End-to-End Fold Validation (`fold_check.py`)

Module-level parity ensures isolated blocks match synthetic reference activations, but it does not validate input featurization or trajectory stability over a multi-step diffusion process. The script `dev/oracles/fold_check.py` runs an entire model prediction on a target and computes the CA-RMSD against a known reference structure [dev/oracles/fold_check.py:1-8]().

### Implementation and Data Flow
The fold check process starts by constructing the input batch using the model-specific featurization convention via `build_batch` and `_fold_setup` [dev/oracles/fold_check.py:33-51](). 

```mermaid
title "End-to-End Fold Evaluation Flow"
graph TD
    A["CLIInputSequence"] --> B["folding_input.Input[dev/oracles/fold_check.py:65]"]
    B --> C["model_features.prepare_input[dev/oracles/fold_check.py:73]"]
    C --> D["featurisation.featurise_input[dev/oracles/fold_check.py:92]"]
    D --> E["model_features.apply[dev/oracles/fold_check.py:127]"]
    E --> F["af3_model.Model[dev/oracles/fold_check.py:131]"]
    F --> G["kabsch_rmsd[dev/oracles/fold_check.py:22]"]
```
*Sources: [dev/oracles/fold_check.py:65-131](), [dev/oracles/fold_check.py:22-28]()*

The pipeline handles model-specific nuances during batch creation:
* **Residue Atomisation & Non-Standard Residues:** AF3 atomises modified residues (producing individual tokens per atom under a parent restype), whereas models like Boltz-2 use specialized token branches (`modified=True`) [dev/oracles/fold_check.py:79-91]().
* **Language Model Shims:** For models like `ESMFold2`, precomputed language model embeddings (`ESM_EMB`) or hidden states (`ESMC_HIDDEN`) are loaded and passed through the vendor's shim to construct the pair representation (`lm_pair`) [dev/oracles/fold_check.py:97-123]().
* **Precision Control:** JAX matmul precision defaults to `highest` to prevent accumulation errors across long sampling trajectories (`JAX_DEFAULT_MATMUL_PRECISION`) [dev/oracles/vendor_native_parity.py:40-42](), while flash attention flags can be toggled to evaluate kernel parity [dev/oracles/fold_check.py:137-138]().

### Kabsch Alignment
To quantify structural deviation, `kabsch_rmsd` centers coordinates, computes the optimal rotation matrix using Singular Value Decomposition (SVD) on the covariance matrix, handles reflection correction via the determinant sign check, and computes the root-mean-square error [dev/oracles/fold_check.py:22-28]().

Sources: [dev/oracles/fold_check.py:1-141]()

---

## 2. Modality Coverage and Multi-Entity Screens (`modality_check.py`)

While `fold_check.py` focuses primarily on single-chain protein targets, `dev/oracles/modality_check.py` implements Level 6 (L6) parity checks [dev/oracles/modality_check.py:1-16](). These validate non-protein or multi-entity inputs (RNA, DNA, ligands, complexes, and post-translational modifications) [dev/oracles/modality_check.py:32-60]().

### Modality Scoring Strategies
Different chemical entities require distinct scoring frames and atom selection filters:
* **Proteins:** Scored on $\text{C}_\alpha$ atoms.
* **Nucleic Acids:** Scored on $\text{C}1'$ atoms to avoid base-stacking drift confusion [dev/oracles/modality_check.py:12-15]().
* **Ligands:** Heavy atoms are scored after aligning the binding pocket protein backbone to the reference structure [dev/oracles/modality_check.py:12-15]().
* **PTMs:** Validates the persistence of specific modifications (e.g., phosphoserine `SEP` at position 20 in Ubiquitin case `5k9p`) through the complete featurization and folding pipeline [dev/oracles/modality_check.py:49-58]().

### CCD Parent Resolution
To map non-standard residues in mmCIF files (such as modified nucleotides in tRNA `1ehz`), `modality_check.py` resolves component IDs to their standard parents using the Chemical Component Dictionary (CCD) table (`mon_nstd_parent_comp_id`), ensuring sequence-to-coordinate alignment is preserved [dev/oracles/modality_check.py:125-162]().

Sources: [dev/oracles/modality_check.py:1-162]()

---

## 3. Gate Applicability and Holes (`gate_applies.py`)

When tracking parity validation across disparate model architectures, binary pass/fail reporting often conflates true implementation bugs ("holes") with features intentionally absent from a specific model variant [dev/oracles/gate_applies.py:1-16](). The utility `dev/oracles/gate_applies.py` queries model registries and configuration profiles to determine whether a given test cell is genuinely applicable [dev/oracles/gate_applies.py:22-30]().

```mermaid
title "Gate Applicability Resolution Flow"
graph TD
    A["gate_applies.reason(gate, model)"] --> B{{"model == 'alphafold3'?"}}
    B -- Yes --> C["Return: Reference Model (N/A)"]
    B -- No --> D{{"gate matches missing module?"}}
    D -- Yes --> E["Return: Vendor Lacks Feature (N/A)"]
    D -- No --> F{{"Covered by alternate cell?"}}
    F -- Yes --> E
    F -- No --> G["Return: '' (Applies - True Hole)"]
```
*Sources: [dev/oracles/gate_applies.py:22-89]*

### Classification Logic
* **Reference Models:** `alphafold3` serves as the reference implementation; therefore, module gates (L0–L4) are marked as not applicable since there is no independent upstream implementation to compare against [dev/oracles/gate_applies.py:31-37]().
* **TorchScript Constraints:** `chai1` stores internal modules within TorchScript archives without accessible submodule forward functions, restricting module-level verification to injection gates (`*_inject`) [dev/oracles/gate_applies.py:38-46]().
* **Family-Specific Architecture Limits:** Variant characteristics — such as `ESMFOLD2_VARIANTS` lacking MSA encoders (`msa=0`) or template embedders — are automatically evaluated using `alphafold3.model.model_config` and `model_registry` metadata rather than hardcoded lists [dev/oracles/gate_applies.py:47-59]().

Sources: [dev/oracles/gate_applies.py:1-104]()

---

## 4. Diagnostic Automation (`diagnose_bad_cells.sh`)

When regression or parity suites flag divergence (such as anomalous `p_atom_pair` deviations or conditioning residuals), automated triage is handled by `dev/oracles/diagnose_bad_cells.sh` [dev/oracles/diagnose_bad_cells.sh:1-7]().

```
dev/oracles/diagnose_bad_cells.sh
├── 1. Isolates p_atom_pair tensions across Protenix and OpenFold3 variants
├── 2. Evaluates RosettaFold3 atom-set conditioning terms (RF3_CHIRAL=1)
├── 3. Profiles IntelliFold2 template embedding & denoiser correlations
├── 4. Inspects RosettaFold3 single-conditioning & denoising outputs
├── 5. Executes initial conditioning parity checks for Boltz-2 and OpenDDE
└── 6. Sweeps ESMFold2 MSA-path residuals across row-count configurations
```
*Sources: [dev/oracles/diagnose_bad_cells.sh:22-79]*

This script sets environment controls (`JAX_DEFAULT_MATMUL_PRECISION=highest`) [dev/oracles/diagnose_bad_cells.sh:10](), activates vendor virtual environments dynamically based on overlay maps [dev/oracles/diagnose_bad_cells.sh:15-20](), and pipes targeted diagnostics for modules like `atom_parity.py`, `template_parity.py`, and `denoise_parity.py` [dev/oracles/diagnose_bad_cells.sh:26-57]().

Sources: [dev/oracles/diagnose_bad_cells.sh:1-79]()

---

## 5. Upstream Runners and Reference Alignments

End-to-end fold checks rely on strict isolation between our JAX implementations and stock upstream Python environments [dev/oracles/vendor_native_parity.py:1-16](). Each vendor ecosystem runs within a dedicated virtual environment (`venv_boltz`, `venv_protenix`, `venv_of3`, `venv_chai`, `venv_esm341`, etc.) defined in `VENDORS` [dev/oracles/vendor_native_parity.py:52-111]().

### Runner Contract
Upstream runners (`boltz2_upstream_runner.py`, `chai1_upstream_runner.py`, `protenix_upstream_runner.py`, `esmfold2_upstream_runner.py`) implement a uniform contract:
1. **Featurisation:** `featurise MODEL CASE.json DIR` writes normalized layout arrays (`layout.npz` containing atom names, tokens, padding masks, and reference coordinates `ref_pos`) [dev/oracles/vendor_native_parity.py:16-19]().
2. **Forward Execution:** `forward MODEL DIR IN.npz OUT.npz` processes standardized noisy positions and noise levels through the stock model weights, outputting single/pair representations and head predictions in a flat atom ordering [dev/oracles/vendor_native_parity.py:20-25]().

This architecture guarantees that discrepancies detected in `fold_check.py` reflect true algorithmic or numerical divergences rather than featurization setup mismatches.

Sources: [dev/oracles/vendor_native_parity.py:1-122](), [dev/oracles/esmfold2_upstream_runner.py:1-32](), [dev/oracles/chai1_upstream_runner.py:1-35]()

---