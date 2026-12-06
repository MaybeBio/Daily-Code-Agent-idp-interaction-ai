# Vendor Upstream Runners

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [dev/oracles/af3_native_parity.py](dev/oracles/af3_native_parity.py)
- [dev/oracles/boltz2_upstream_runner.py](dev/oracles/boltz2_upstream_runner.py)
- [dev/oracles/chai1_upstream_runner.py](dev/oracles/chai1_upstream_runner.py)
- [dev/oracles/esm2_tower_parity.py](dev/oracles/esm2_tower_parity.py)
- [dev/oracles/esmfold2_upstream_runner.py](dev/oracles/esmfold2_upstream_runner.py)
- [dev/oracles/fold_check.py](dev/oracles/fold_check.py)
- [dev/oracles/helixfold3_upstream_runner.py](dev/oracles/helixfold3_upstream_runner.py)
- [dev/oracles/intellifold2_upstream_runner.py](dev/oracles/intellifold2_upstream_runner.py)
- [dev/oracles/opendde_upstream_runner.py](dev/oracles/opendde_upstream_runner.py)
- [dev/oracles/openfold3_upstream_runner.py](dev/oracles/openfold3_upstream_runner.py)
- [dev/oracles/protenix_upstream_runner.py](dev/oracles/protenix_upstream_runner.py)
- [dev/oracles/rosettafold3_upstream_runner.py](dev/oracles/rosettafold3_upstream_runner.py)
- [dev/oracles/vendor_native_parity.py](dev/oracles/vendor_native_parity.py)
- [src/alphafold3/model/esm.py](src/alphafold3/model/esm.py)
- [src/alphafold3/model/pipeline/model_features_test.py](src/alphafold3/model/pipeline/model_features_test.py)

</details>



## Purpose and Scope
The vendor upstream runner infrastructure provides the testing and validation foundation for `colabfold-jax`. Because ported model architectures (such as Boltz-2, Protenix, OpenFold3, Chai-1, RoseTTAFold3, and ESMFold2) are maintained in separate upstream repositories with distinct Python package dependencies, direct in-process execution is impossible due to dependency conflicts and conflicting framework runtimes (PyTorch, JAX, PaddlePaddle). 

The upstream runner framework establishes an isolated subprocess execution contract. It executes each vendor's stock repository natively using dedicated virtual environments (`venv`) and intercepts only at well-defined boundaries (such as featurisation outputs and single-step diffusion sampling) to enforce strict numerical and structural parity against JAX ports.

Sources: `dev/oracles/vendor_native_parity.py:1-30` [dev/oracles/vendor_native_parity.py:1-30]()

---

## 1. The Runner Contract and Data Exchange Protocol

To compare native PyTorch (or alternative framework) executions against JAX implementations without re-implementing vendor featurisers or configuration logic, `dev/oracles/vendor_native_parity.py` defines a strict bidirectional subprocess runner contract. Every vendor must implement two primary CLI subcommands: `featurise` and `forward`.

```mermaid
graph TD
    subgraph "Orchestrator Space"
        A["vendor_native_parity.py"] -->|1. invoke featurise| B["Vendor Upstream Runner Script"]
        A -->|3. invoke forward| B
    end
    subgraph "Vendor Subprocess Environment"
        B -->|2. write layout.npz| C["layout.npz (atom_name, atom_token, ref_pos)"]
        B -->|4. write output.npz| D["out.npz (s_inputs, distogram_logits, denoised, pae, plddt)"]
    end
    C --> A
    D --> A

    classDef default stroke:#000,fill:#fff;
```
*Figure 1: Subprocess execution contract between the parity orchestrator and vendor runner scripts.*

### Subcommand Specifications
* **`featurise MODEL CASE.json OUT_DIR`**: Reads an AlphaFold 3 style input JSON, runs the vendor's native data pipeline and feature builder, and serialises the resulting structural layout. The output `layout.npz` contains:
  * `atom_name`, `atom_token`, `atom_pad`, `token_pad`
  * `feat.ref_pos` (the vendor's reference-conformer draw)
  * `feat.ref_space_uid`
  Sources: `dev/oracles/vendor_native_parity.py:16-19` [dev/oracles/vendor_native_parity.py:16-19]()
* **`forward MODEL DIR IN.npz OUT.npz`**: Loads the vendor's compiled model checkpoint, ingests noisy coordinates, noise levels (`sigma`), recycling step counts, and precision modes (all mapped to the vendor's flat atom ordering), executes a single forward pass or conditioned denoise step, and serialises activations, distogram logits, denoised coordinates, and confidence metrics (`pae`, `pde`, `plddt`).
  Sources: `dev/oracles/vendor_native_parity.py:20-25` [dev/oracles/vendor_native_parity.py:20-25]()

Sources: `dev/oracles/vendor_native_parity.py:16-30` [dev/oracles/vendor_native_parity.py:16-30]()

---

## 2. Virtual Environment Isolation and Subprocess Dispatch

Because different vendors require mutually exclusive Python package pins (e.g., PyTorch 2.6 vs 2.7, specific RDKit versions, or PaddlePaddle), the orchestrator manages a dictionary of isolated virtual environments (`VENDORS`) located in the host home directory.

```mermaid
graph TD
    subgraph "Dispatch Registry"
        V["VENDORS Dictionary"] --> B2["boltz2 -> venv_boltz/bin/python"]
        V --> P2["protenix2 -> venv_protenix/bin/python"]
        V --> OF3["openfold3 -> venv_of3/bin/python"]
        V --> CH1["chai1 -> venv_chai/bin/python"]
        V --> RF3["rosettafold3 -> venv_rf3/bin/python"]
        V --> ES2["esmfold2 -> venv_esm341/bin/python"]
    end
    subgraph "Execution Layer"
        B2 --> RB["boltz2_upstream_runner.py"]
        P2 --> RP["protenix_upstream_runner.py"]
        OF3 --> RO["openfold3_upstream_runner.py"]
        CH1 --> RC["chai1_upstream_runner.py"]
        RF3 --> RR["rosettafold3_upstream_runner.py"]
        ES2 --> RE["esmfold2_upstream_runner.py"]
    end

    classDef default stroke:#000,fill:#fff;
```
*Figure 2: Vendor environment dispatch mapping models to isolated virtual environment binaries and runners.*

Each entry in `VENDORS` defines a tuple: `(python_executable_path, optional_pythonpath_addition, runner_script_name)`. For instance:
* **Boltz-2**: Runs via `~/venv_boltz/bin/python` using `boltz2_upstream_runner.py`.
  Sources: `dev/oracles/vendor_native_parity.py:53-53` [dev/oracles/vendor_native_parity.py:53-53]()
* **Protenix (v1 / v2)**: Executes via `~/venv_protenix/bin/python` with `protenix_upstream_runner.py` on the `~/protenix` source tree.
  Sources: `dev/oracles/vendor_native_parity.py:54-57` [dev/oracles/vendor_native_parity.py:54-57]()
* **OpenFold3 & OpenBind0**: Shared environment `~/venv_of3/bin/python` dispatching to `openfold3_upstream_runner.py` with distinct worktree paths (`~/openfold-3-045` and `~/openfold-3-v050`).
  Sources: `dev/oracles/vendor_native_parity.py:69-72` [dev/oracles/vendor_native_parity.py:69-72]()
* **Chai-1**: Isolated under `~/venv_chai/bin/python` (or overridden via `CHAI_VENDOR_PY`) running `chai1_upstream_runner.py`.
  Sources: `dev/oracles/vendor_native_parity.py:87-91` [dev/oracles/vendor_native_parity.py:87-91]()

Sources: `dev/oracles/vendor_native_parity.py:52-111` [dev/oracles/vendor_native_parity.py:52-111]()

---

## 3. Per-Vendor Runner Implementations

Specific vendor runner scripts bridge AF3 JSON schemas to native upstream dataloaders and execution pipelines:

### Boltz-2 Runner (`boltz2_upstream_runner.py`)
Translates input JSON specifications into Boltz YAML format, invoking `process_inputs` and `Boltz2InferenceDataModule`. It loads checkpoint weights using `Boltz2.load_from_checkpoint` and hooks into `structure_module.sample` to intercept stochastic sampling.
Sources: `dev/oracles/boltz2_upstream_runner.py:1-19` [dev/oracles/boltz2_upstream_runner.py:1-19]()

### Protenix Runner (`protenix_upstream_runner.py`)
Merges inference configurations via `runner/inference.py`, constructs dataloaders, initializes `InferenceRunner`, and executes prediction steps while overriding `sample_diffusion` to evaluate single-step denoiser parity.
Sources: `dev/oracles/protenix_upstream_runner.py:1-13` [dev/oracles/protenix_upstream_runner.py:1-13]()

### OpenFold3 Runner (`openfold3_upstream_runner.py`)
Drives the stock `run_openfold.py predict` CLI using `InferenceExperimentConfig`. It manages EMA checkpoint loading through `InferenceExperimentRunner.setup` and handles specific release version discrepancies (such as tag `0.4.5` vs tag `v0.5.0` triangle attention conventions) via diagnostic patch functions like `_diag_fix_profile()` and `_diag_fix_paired()`.
Sources: `dev/oracles/openfold3_upstream_runner.py:1-34` [dev/oracles/openfold3_upstream_runner.py:1-34](), `dev/oracles/openfold3_upstream_runner.py:86-108` [dev/oracles/openfold3_upstream_runner.py:86-108]()

### Chai-1 Runner (`chai1_upstream_runner.py`)
Drives `chai_lab.chai1.run_inference`, wrapping TorchScript component loading (`load_exported`). It executes ESM2 3B embedding generation on GPU, serialising per-residue rows to `esm2_rows.npz` so that JAX and PyTorch models fold from identical language model representations.
Sources: `dev/oracles/chai1_upstream_runner.py:1-35` [dev/oracles/chai1_upstream_runner.py:1-35]()

### RoseTTAFold3 Runner (`rosettafold3_upstream_runner.py`)
Builds an `RF3InferenceEngine` from Foundry configuration files, loading checkpoint train configs and atomworks transform pipelines. It coordinates random conformer roto-translation draws (`feat.ref_pos`) and per-recycle MSA subsampling.
Sources: `dev/oracles/rosettafold3_upstream_runner.py:1-33` [dev/oracles/rosettafold3_upstream_runner.py:1-33]()

Sources: 
`dev/oracles/boltz2_upstream_runner.py:1-19` [dev/oracles/boltz2_upstream_runner.py:1-19](),
`dev/oracles/protenix_upstream_runner.py:1-13` [dev/oracles/protenix_upstream_runner.py:1-13](),
`dev/oracles/openfold3_upstream_runner.py:1-34` [dev/oracles/openfold3_upstream_runner.py:1-34](),
`dev/oracles/chai1_upstream_runner.py:1-35` [dev/oracles/chai1_upstream_runner.py:1-35](),
`dev/oracles/rosettafold3_upstream_runner.py:1-33` [dev/oracles/rosettafold3_upstream_runner.py:1-33]()

---

## 4. Taps, Overrides, and State Injection

To isolate deterministic model graph correctness from stochastic sampling noise, upstream runners apply targeted execution taps. 

```mermaid
graph TD
    subgraph "Upstream Sampling Loop"
        SL["Native Sampler / Diffusion Module"] -->|1. receives| NS["Noised Coordinates & Sigma"]
        NS -->|2. intercept call| OV["Runner Override Hook (sample_diffusion)"]
        OV -->|3. run exactly once| RDM["Real Denoising Network Forward"]
        RDM -->|4. return| IC["Injected Reference Coordinates"]
        IC -->|5. score via| CHF["Confidence Scoring Head"]
    end

    classDef default stroke:#000,fill:#fff;
```
*Figure 3: Interception of the stochastic sampling loop for deterministic head scoring.*

### Key Overrides
* **Stochastic Sampler Cut-off**: Functions such as `structure_head.sample` (ESMFold2), `SampleDiffusion.forward` (OpenFold3), or `sample_diffusion_like_af3` (RF3) are intercepted. Instead of running a full 200-step trajectory, the loop is cut to a single step executed on a shared, orchestrator-provided random draw (`positions_noisy`, `sigma`).
  Sources: `dev/oracles/esmfold2_upstream_runner.py:12-20` [dev/oracles/esmfold2_upstream_runner.py:12-20](), `dev/oracles/openfold3_upstream_runner.py:21-26` [dev/oracles/openfold3_upstream_runner.py:21-26](), `dev/oracles/rosettafold3_upstream_runner.py:17-21` [dev/oracles/rosettafold3_upstream_runner.py:17-21]()
* **Recurrence Initialisation**: Recurrence modules (such as ESMFold2's `_init_pair_state`) start from truncated normal draws returned to the harness (`inject/pair_state0`) to ensure both JAX and upstream networks begin recurrence from identical latent states.
  Sources: `dev/oracles/esmfold2_upstream_runner.py:16-18` [dev/oracles/esmfold2_upstream_runner.py:16-18]()

Sources: 
`dev/oracles/esmfold2_upstream_runner.py:12-20` [dev/oracles/esmfold2_upstream_runner.py:12-20](),
`dev/oracles/chai1_upstream_runner.py:14-18` [dev/oracles/chai1_upstream_runner.py:14-18](),
`dev/oracles/rosettafold3_upstream_runner.py:17-21` [dev/oracles/rosettafold3_upstream_runner.py:17-21]()

---

## 5. Numerical Precision and Environment Guards

Small floating-point discrepancies can compound across deep transformer trunks and multi-step samplers. Upstream runners enforce strict environment controls:
* **Matmul Precision**: `JAX_DEFAULT_MATMUL_PRECISION` is forced to `'highest'` across both orchestrator and subprocess runners to prevent default TF32 tensor-core modes from introducing discrepancies in matrix multiplication accumulations.
  Sources: `dev/oracles/vendor_native_parity.py:40-42` [dev/oracles/vendor_native_parity.py:40-42](), `dev/oracles/af3_native_parity.py:62-66` [dev/oracles/af3_native_parity.py:62-66]()
* **XLA Memory Management**: `XLA_PYTHON_CLIENT_PREALLOCATE` is set to `false` to prevent JAX from reserving 75% of GPU memory upfront, allowing concurrent PyTorch vendor subprocesses to share the accelerator without CUDA OOM exceptions.
  Sources: `dev/oracles/af3_native_parity.py:56-61` [dev/oracles/af3_native_parity.py:56-61]()

Sources: 
`dev/oracles/vendor_native_parity.py:40-43` [dev/oracles/vendor_native_parity.py:40-43](),
`dev/oracles/af3_native_parity.py:50-67` [dev/oracles/af3_native_parity.py:50-67]()

---