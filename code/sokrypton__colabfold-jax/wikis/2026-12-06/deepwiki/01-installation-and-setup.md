# Installation and Setup

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.github/workflows/ci.yaml](.github/workflows/ci.yaml)
- [.github/workflows/release_wheel.yaml](.github/workflows/release_wheel.yaml)
- [docker/Dockerfile](docker/Dockerfile)
- [docker/jackhmmer_seq_limit.patch](docker/jackhmmer_seq_limit.patch)
- [docs/installation.md](docs/installation.md)
- [docs/known_issues.md](docs/known_issues.md)
- [docs/performance.md](docs/performance.md)
- [fetch_databases.sh](fetch_databases.sh)
- [pyproject.toml](pyproject.toml)
- [src/alphafold3/__init__.py](src/alphafold3/__init__.py)
- [src/alphafold3/build_data.py](src/alphafold3/build_data.py)
- [src/alphafold3/data/tools/subprocess_utils.py](src/alphafold3/data/tools/subprocess_utils.py)
- [src/alphafold3/model/mkdssp_pybind.cc](src/alphafold3/model/mkdssp_pybind.cc)
- [src/alphafold3/scripts/copy_to_ssd.sh](src/alphafold3/scripts/copy_to_ssd.sh)
- [src/alphafold3/scripts/gcp_mount_ssd.sh](src/alphafold3/scripts/gcp_mount_ssd.sh)
- [src/alphafold3/version.py](src/alphafold3/version.py)
- [uv.lock](uv.lock)

</details>



### Purpose and Scope

This page covers the complete installation, environment provisioning, database acquisition, chemical component data generation, performance tuning, and known troubleshooting issues for running the `alphafold3-colabfold` package and its underlying JAX-based graph engine. 

To run the complete local AlphaFold 3 pipeline (including genetic search and local model inference with `--model=alphafold3`), you need a Linux environment, an NVIDIA GPU with Compute Capability 8.0 or greater (e.g., A100, H100), up to 1 TB of disk space for genetic databases, and at least 64 GB of system RAM. Alternative ported models (such as Boltz-2, Protenix, Chai-1, and ESMFold2) fetch their own weights on first use and do not require the massive local genetic databases.

---

## 1. Package Installation and Environment Setup

The package is built using `scikit-build-core` and relies on `uv` for lightning-fast dependency resolution and environment management. The python runtime dependencies include JAX, Haiku, RDKit, and Tokamax, declared under the `runtime` dependency group in `pyproject.toml`.

```mermaid
graph TD
    A["User Request"] -->| "uv sync --frozen --all-groups" | B["pyproject.toml"]
    B -->| "Build Backend" | C["scikit_build_core.build"]
    C -->| "Compiles C++ Extensions" | D["alphafold3.cpp / mkdssp_pybind"]
    B -->| "Installs Runtime Group" | E["Runtime Dependencies"]
    E -->| "Includes" | F["jax==0.10.2"]
    E -->| "Includes" | G["dm-haiku==0.0.17"]
    E -->| "Includes" | H["rdkit==2025.9.4"]
    E -->| "Includes" | I["tokamax==0.0.12"]

    sub5["Sources: pyproject.toml:1-91"]
    style sub5 fill:none,stroke:none
```

*Sources: `pyproject.toml:1-91`*

---

## 2. Docker Image Construction

For production deployments, a containerized workflow is recommended. The Docker image uses an NVIDIA CUDA 12.6 base, provisions Python 3.12, builds HMMER 3.4 from source with a sequence-limit patch (`jackhmmer_seq_limit.patch`), and initializes the python environment using `uv`.

```mermaid
graph TD
    A["nvidia/cuda:12.6.3-base-ubuntu24.04"] -->| "Apt Install" | B["Python 3.12, Git, GCC, Zlib"]
    B -->| "Download & Patch" | C["HMMER 3.4 + jackhmmer_seq_limit.patch"]
    C -->| "uv sync" | D["alphafold3_venv"]
    D -->| "uv run build_data" | E["Chemical Components Database"]
    E -->| "Set XLA Flags" | F["Runtime Container Ready"]

    sub2["Sources: docker/Dockerfile:1-99"]
    style sub2 fill:none,stroke:none
```

*Sources: `docker/Dockerfile:1-99`*

---

## 3. Genetic Databases and Chemical Component Initialization

Running local genetic searches requires downloading large sequence databases (such as Uniref90, MGnify, BFD, and PDB mmCIF files) and compiling the Chemical Component Dictionary (CCD).

### Fetching Databases
The script `fetch_databases.sh` pulls compressed genetic databases and mmCIF files from Google Cloud Storage into a target directory:

```bash
bash fetch_databases.sh /path/to/public_databases
```

### Building Chemical Component Data (`build_data`)
Once the wwPDB `components.cif` file is available (either via `libcifpp` or pointed to by `LIBCIFPP_DATA_DIR`), the entry point `build_data` processes the CIF file into runtime pickling formats (`ccd.pickle`, `chemical_component_sets.pickle`, and `ccd_codes.txt`).

```mermaid
graph TD
    A["fetch_databases.sh"] -->| "Downloads from GCS" | B["pdb_2022_09_28_mmcif_files.tar.zst"]
    C["libcifpp / components.cif"] -->| "Invokes build_data()" | D["src/alphafold3/build_data.py"]
    D -->| "Validates Component Count >= 1000" | E["ccd_pickle_gen.main()"]
    E -->| "Generates Pickles" | F["alphafold3.constants.converters: ccd.pickle"]
    D -->| "Registers DSSP Bindings" | G["src/alphafold3/model/mkdssp_pybind.cc: RegisterModuleMkdssp"]

    sub3["Sources: fetch_databases.sh:1-58, src/alphafold3/build_data.py:1-90, src/alphafold3/model/mkdssp_pybind.cc:36-94"]
    style sub3 fill:none,stroke:none
```

*Sources: `fetch_databases.sh:1-58`, `src/alphafold3/build_data.py:1-90`, `src/alphafold3/model/mkdssp_pybind.cc:36-94`*

---

## 4. Hardware and Performance Configuration

Targeting large-scale predictions requires tuning platform execution parameters and memory management flags.

### Staged Execution
To separate resource-heavy CPU genetic searches from GPU-bound model inference, `run_alphafold.py` supports stage-wise execution:
* **Data Pipeline Only**: `--run_inference=false` generates MSAs and templates without occupying a GPU.
* **Inference Only**: `--run_data_pipeline=false` skips MSA generation, consuming pre-computed JSON files containing `unpairedMsa`, `pairedMsa`, and `templates`.

### Sharded Genetic Databases
For multi-core CPU architectures, splitting large genetic databases into shards (`@s` specifier) enables parallel searches via Jackhmmer/Nhmmer, yielding significant speedups.

*Sources: `docs/installation.md:15-34`, `docs/performance.md:1-142`*

---

## 5. Known Issues and Workarounds

| Issue | Affected Environment | Resolution / Workaround |
| :--- | :--- | :--- |
| **CUDA Capability 7.x Clashes** | NVIDIA V100 / Compute Capability 7.x GPUs | Set `XLA_FLAGS="--xla_disable_hlo_passes=custom-kernel-fusion-rewriter"`. |
| **SMILES Two-Letter Atoms** | Commits between `f8df1c7` and `4e4023c` | Update to latest codebase revision; handles `Cl`, `Br` correctly. |
| **MSA Search Filter Discrepancy** | Local runs vs. AlphaFold Server | Local Jackhmmer defaults differ from AlphaFold Server sharded runs; increase `--domE` filter sensitivity if replicating server-level deep MSAs. |

*Sources: `docs/known_issues.md:1-63`*

---