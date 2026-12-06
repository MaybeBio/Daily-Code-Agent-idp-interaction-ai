# Publishing, Auditing and Dev Notes

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CONTRIBUTING.md](CONTRIBUTING.md)
- [dev/AF2_MERGE_NOTES.md](dev/AF2_MERGE_NOTES.md)
- [dev/AF3_DROPOUT_SPEC.md](dev/AF3_DROPOUT_SPEC.md)
- [dev/README.md](dev/README.md)
- [dev/audit_published.py](dev/audit_published.py)
- [dev/bench/README.md](dev/bench/README.md)
- [dev/bench/blob_ab.py](dev/bench/blob_ab.py)
- [dev/bench/e2e_esm.py](dev/bench/e2e_esm.py)
- [dev/bench/esm_design.py](dev/bench/esm_design.py)
- [dev/bench/grad_esm_2026-09-07.txt](dev/bench/grad_esm_2026-09-07.txt)
- [dev/bench/native/NATIVE_SETUP.md](dev/bench/native/NATIVE_SETUP.md)
- [dev/bench/results/builddata.py](dev/bench/results/builddata.py)
- [dev/bench/results/colab_af2_smoke.ipynb](dev/bench/results/colab_af2_smoke.ipynb)
- [dev/bench/results/colab_smoke.ipynb](dev/bench/results/colab_smoke.ipynb)
- [dev/bench/results/foldtest.py](dev/bench/results/foldtest.py)
- [dev/bench/results/jaxpin.py](dev/bench/results/jaxpin.py)
- [dev/bench/results/probe.py](dev/bench/results/probe.py)
- [dev/bench/results/slim.ipynb](dev/bench/results/slim.ipynb)
- [dev/live/README.md](dev/live/README.md)
- [dev/module_trace/README.md](dev/module_trace/README.md)
- [dev/publish.py](dev/publish.py)
- [docs/community_tools.md](docs/community_tools.md)
- [src/alphafold3/constants/chai1_conformers.py](src/alphafold3/constants/chai1_conformers.py)

</details>



## Purpose and Scope
This page documents the engineering tools, publishing workflows, audit scripts, and developer utilities used to maintain `colabfold-jax`. It covers model weight publication via Hugging Face (`dev/publish.py`) [dev/publish.py:1-12](), automated pre-publication blob verification (`dev/audit_published.py`) [dev/audit_published.py:1-27](), module-level tracing and activation fingerprinting (`dev/module_trace/`) [dev/module_trace/README.md:1-12](), native benchmarking setups (`dev/bench/`) [dev/bench/native/NATIVE_SETUP.md:1-19](), and contributor guidelines (`CONTRIBUTING.md`) [CONTRIBUTING.md:1-12]().

---

## 1. Weight Publishing and Hugging Face Sync (`dev/publish.py`)

The `dev/publish.py` script manages uploading converted JAX/Haiku parameter blobs to the Hugging Face repositories queried at runtime [dev/publish.py:1-12](). Because AlphaFold 3's official parameters are proprietary and restricted by DeepMind, only ported or alternative model checkpoints (such as OpenFold3, Protenix, Boltz-2, and Chai-1) are published.

### Key Functions and Registry Mapping
* `_registry()`: Safely attempts to import `alphafold3.model.model_registry`, failing gracefully if running in a lightweight environment lacking `jax` or full model code dependencies [dev/publish.py:20-37].
* `_folder(model, registry)`: Maps model identifiers to their canonical Hugging Face repository directory, failing closed if an unknown model is supplied [dev/publish.py:69-93].
* `files_for(model, root, precisions)`: Discovers local weight paths for requested storage precisions (`fp32`, `fp16`, `int8`) alongside required companion files such as language model shims [dev/publish.py:96-140].

```mermaid
graph TD
  A["dev/publish.py main()"] --> B["_registry()"]
  B -->|Imports model_registry| C["alphafold3.model"]
  A --> D["_folder(model, registry)"]
  D -->|Validates _FOLDERS and _COMPANIONS| E["Files Discovery"]
  E --> F["files_for(model, root, precisions)"]
  F -->|Collects .bin.zst and .npz| G["huggingface_hub Upload API"]
```
*Sources: [dev/publish.py:1-140]()*

Sources: [dev/publish.py:1-140]()

---

## 2. Blob Auditing and Graph Application Checks (`dev/audit_published.py`)

Before publishing weight blobs, `dev/audit_published.py` executes strict structural validation against the compiled JAX/Haiku graph [dev/audit_published.py:1-27]().

### Audit Checks
1. **Sorted Records Verification**: Ensures parameters inside the compressed `.bin.zst` archive are deterministically sorted via `write_params_blob` [dev/audit_published.py:7-8].
2. **Graph Application Check (`_applies`)**: Instantiates the target model configuration, initializes a canonical batch via `fold_check`, and compares the expected Haiku parameter tree against the provided weight blob to catch shape or width divergences (e.g., LayerNorm dimension shifts or missing head scopes) [dev/audit_published.py:71-116].

```mermaid
graph TD
  A["dev/audit_published.py audit()"] --> B["os.listdir(root)"]
  B --> C["converters.common.read_blob()"]
  C --> D{do_apply flag set?}
  D -->|Yes| E["_applies(model_name, model_dir)"]
  E --> F["fold_check._fold_setup()"]
  F --> G["jax.eval_shape(hk.transform().init)"]
  G --> H["Compare wanted vs blob params"]
  H -->|Mismatch found| I["Report FAILS / Extra weights"]
  H --> J["Report TRUE (Match)"]
  D -->|No| K["Verify record sorting & SHA256"]
```
*Sources: [dev/audit_published.py:42-116]()*

Sources: [dev/audit_published.py:1-153]()

---

## 3. Module Trace Diagnostic Tooling (`dev/module_trace/`)

The `dev/module_trace/` package intercepts Haiku module executions to isolate regression bugs when modifying model architectures or converters [dev/module_trace/README.md:1-12]().

### Core Instrumentation Mechanism
* `hk.intercept_methods`: Wraps every module call dynamically without manual instrumentation [dev/module_trace/README.md:48-52].
* `jax.debug.callback`: Intercepts activation tensors inside loops and scans (such as the Evoformer trunk or Pairformer stacks) to compute concrete statistical fingerprints on-the-fly [dev/module_trace/README.md:52-57].
* **Fingerprinting**: Each tensor activation is reduced to its shape, dtype, mean, standard deviation, minimum, maximum, absolute maximum, fraction of zeros, count of non-finite values, and a fixed-seed random projection vector [dev/module_trace/README.md:58-63].

```mermaid
graph TD
  subgraph NaturalLanguageSpace["Diagnostic Goals"]
    A["Find First Divergent Module"] --> B["Compare Baseline vs Modified Run"]
  end
  subgraph CodeEntitySpace["Code Entity Implementation"]
  C["dev.module_trace.trace"] --> D["haiku.intercept_methods"]
    D --> E["alphafold3.model.model.Model"]
    E --> F["jax.debug.callback"]
    F --> G["Compute Statistical Fingerprints"]
  end
  subgraph Comparison["Analysis Layer"]
    H["dev.module_trace.compare"] --> I["Walk execution order"]
    I --> J["Report FIRST DIVERGENCE"]
  end
  NaturalLanguageSpace --> CodeEntitySpace
  CodeEntitySpace --> Comparison
```
*Sources: [dev/module_trace/README.md:1-88](), [dev/module_trace/trace.py]()()*

Sources: [dev/module_trace/README.md:1-104]()

---

## 4. Benchmarking Infrastructure and Contributor Guidelines

### Native Framework Benchmarks (`dev/bench/`)
Performance comparisons against PyTorch upstream implementations (Boltz-2, RosettaFold3, Chai-1, Protenix, OpenFold3) require isolated GPU environments and precise side-load hygiene (e.g., managing NumPy and SciPy compatibility layers on `PYTHONPATH`) [dev/bench/native/NATIVE_SETUP.md:1-79].

```mermaid
graph TD
  A["Benchmark Execution"] --> B["dev/bench/native/"]
  B --> C["Isolate Vendor Venv (e.g. ~/boltz_gpu_venv)"]
  C --> D["Filter Side-Loads (Purge NumPy/SciPy shadows)"]
  D --> E["Execute Native PyTorch Runner"]
  E --> F["Compare Runtime & Memory vs JAX Port"]
```
*Sources: [dev/bench/native/NATIVE_SETUP.md:1-124]()*

### Contribution Policy (`CONTRIBUTING.md`)
* **AI-Generated Code**: Permitted under the condition that contributions are transparently labeled, manually reviewed, and verified against functional test inputs [CONTRIBUTING.md:13-25].
* **Contributor License Agreement (CLA)**: All pull requests must be accompanied by a signed Google CLA [CONTRIBUTING.md:26-37].

Sources: [dev/bench/native/NATIVE_SETUP.md:1-130](), [CONTRIBUTING.md:1-43]()

---