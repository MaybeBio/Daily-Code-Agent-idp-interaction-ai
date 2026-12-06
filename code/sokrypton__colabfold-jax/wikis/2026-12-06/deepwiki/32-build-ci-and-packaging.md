# Build, CI and Packaging

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.github/workflows/ci.yaml](.github/workflows/ci.yaml)
- [.github/workflows/release_wheel.yaml](.github/workflows/release_wheel.yaml)
- [.gitignore](.gitignore)
- [pyproject.toml](pyproject.toml)
- [src/alphafold3/__init__.py](src/alphafold3/__init__.py)
- [src/alphafold3/build_data.py](src/alphafold3/build_data.py)
- [src/alphafold3/data/cpp/msa_profile_pybind.h](src/alphafold3/data/cpp/msa_profile_pybind.h)
- [src/alphafold3/model/mkdssp_pybind.cc](src/alphafold3/model/mkdssp_pybind.cc)
- [src/alphafold3/model/mkdssp_pybind.h](src/alphafold3/model/mkdssp_pybind.h)
- [src/alphafold3/parsers/cpp/cif_dict_lib.h](src/alphafold3/parsers/cpp/cif_dict_lib.h)
- [src/alphafold3/parsers/cpp/cif_dict_pybind.h](src/alphafold3/parsers/cpp/cif_dict_pybind.h)
- [src/alphafold3/parsers/cpp/fasta_iterator_lib.h](src/alphafold3/parsers/cpp/fasta_iterator_lib.h)
- [src/alphafold3/parsers/cpp/fasta_iterator_pybind.h](src/alphafold3/parsers/cpp/fasta_iterator_pybind.h)
- [src/alphafold3/parsers/cpp/msa_conversion_pybind.h](src/alphafold3/parsers/cpp/msa_conversion_pybind.h)
- [src/alphafold3/structure/cpp/aggregation_pybind.h](src/alphafold3/structure/cpp/aggregation_pybind.h)
- [src/alphafold3/structure/cpp/membership_pybind.h](src/alphafold3/structure/cpp/membership_pybind.h)
- [src/alphafold3/structure/cpp/mmcif_altlocs.h](src/alphafold3/structure/cpp/mmcif_altlocs.h)
- [src/alphafold3/structure/cpp/mmcif_atom_site_pybind.h](src/alphafold3/structure/cpp/mmcif_atom_site_pybind.h)
- [src/alphafold3/version.py](src/alphafold3/version.py)
- [uv.lock](uv.lock)

</details>



## Purpose and Scope
This section details the build infrastructure, continuous integration (CI) workflows, packaging configurations, and release pipelines for `alphafold3-colabfold`. The codebase employs `scikit-build-core` with CMake to compile high-performance C++ extensions (such as mmCIF and FASTA parsers, MSA profile calculators, and DSSP secondary structure wrappers) while packaging a pure-Python JAX/Haiku inference engine. Dependency resolution and environment locking are managed using `uv`, and automated GitHub Actions workflows execute cross-platform testing and wheel generation.

Sources: [pyproject.toml:1-91](), [.github/workflows/ci.yaml:1-54](), [.github/workflows/release_wheel.yaml:1-56]()

---

## 1. Build System Configuration (`pyproject.toml`)

The build system relies on PEP 517 standards configured via `pyproject.toml`. The project uses `scikit-build-core` as its build backend, orchestrating CMake (version 3.28 or higher), Ninja, and `pybind11` to build native C++ modules [pyproject.toml:1-10]().

The project metadata and dependencies are split into core requirements (such as `dm-tree`, `ml_collections`, `etils[epath]`, `numpy`, and `zstandard`), optional dependency extras like `gcsfs`, and development/runtime dependency groups [pyproject.toml:11-48](). The `[tool.scikit-build]` section explicitly defines wheel packaging paths (`src/alphafold3`) and exclusions that omit build artifacts, test sources, and local database files [pyproject.toml:57-73]().

```mermaid
graph TD
    A["pyproject.toml"] --> B["scikit_build_core.build"]
    B --> C["CMake >= 3.28"]
    C --> D["Ninja Build Tool"]
    D --> E["pybind11 C++ Extensions"]
    A --> F["uv Dependency Groups"]
    F --> G["runtime (jax, haiku, tokamax, rdkit)"]
    F --> H["dev (pytest)"]

    subgraph "Code Entities"
    B
    E
    end
```
Sources: [pyproject.toml:1-91]()

---

## 2. C++ Extensions and Pybind11 Integration

Native C++ routines are exposed to the Python runtime via `pybind11` wrapper modules. A prominent example is the DSSP integration module defined in [src/alphafold3/model/mkdssp_pybind.cc:36-94](), which exposes the `get_dssp` function to Python.

To prevent import failures when chemical component dictionaries (`components.cif`) are absent at module load time, the module defers dictionary lookups until `get_dssp` is explicitly invoked [src/alphafold3/model/mkdssp_pybind.cc:37-70]():

```cpp
void RegisterModuleMkdssp(pybind11::module m) {
  auto find_data = []() -> bool {
    if (getenv("LIBCIFPP_DATA_DIR") != nullptr) return true;
    py::module site = py::module::import("site");
    py::list paths = py::cast<py::list>(site.attr("getsitepackages")());
    for (const auto& py_path : paths) {
      auto path_str =
          std::filesystem::path(py::cast<absl::string_view>(py_path)) /
          "share/libcifpp/components.cif";
      if (std::filesystem::exists(path_str)) {
        setenv("LIBCIFPP_DATA_DIR", path_str.parent_path().c_str(), 0);
        return true;
      }
    }
    return false;
  };
  m.def("get_dssp", [find_data](...) { ... });
}
```
[src/alphafold3/model/mkdssp_pybind.cc:36-94]()

```mermaid
graph TD
    A["Python Import: alphafold3.cpp"] --> B["RegisterModuleMkdssp"]
    B --> C["Deferred Lookup: find_data()"]
    C -->|Environment Variable Set| D["Use LIBCIFPP_DATA_DIR"]
    C -->|Site Packages Found| E["Set LIBCIFPP_DATA_DIR dynamically"]
    C -->|Not Found| F["Raise py::value_error on get_dssp call"]

    subgraph "Code Entities"
    B["RegisterModuleMkdssp"]
    C["find_data()"]
    end
```
Sources: [src/alphafold3/model/mkdssp_pybind.cc:36-94]()

---

## 3. Data Asset Generation (`build_data.py`)

The package provides a console script entry point `build_data` mapped to `alphafold3.build_data:build_data` [pyproject.toml:90-91](). This script processes Chemical Component Dictionary (`components.cif`) files to generate internal lookup tables and pickles required by the featurisation pipeline [src/alphafold3/build_data.py:36-89]().

The function `build_data()` performs the following sequence:
1. Locates `components.cif` via the `LIBCIFPP_DATA_DIR` environment variable or Python `site-packages` [src/alphafold3/build_data.py:38-52]().
2. Validates that the input CIF file is a full dictionary rather than a minimal subset by counting `data_` records [src/alphafold3/build_data.py:61-76](). If fewer than 1,000 components are detected, it aborts to prevent silent failures.
3. Invokes `ccd_pickle_gen.main` to compile `ccd.pickle` [src/alphafold3/build_data.py:77-81]().
4. Extracts ion and glycan sets, writing `chemical_component_sets.pickle` and `ccd_codes.txt` [src/alphafold3/build_data.py:82-89]().

Sources: [src/alphafold3/build_data.py:36-89]()

---

## 4. Dependency Management and Locking (`uv.lock`)

Dependency resolution is locked using `uv` via `uv.lock` [uv.lock:1-3](). The lockfile specifies pinned versions, hashes, and distribution URLs for cross-platform runtime environments (Linux x86_64, Linux aarch64, and macOS arm64) [uv.lock:1-19](). Core runtime dependencies include specific pinned versions such as `jax==0.10.2`, `dm-haiku==0.0.17`, `tokamax==0.0.12`, and `rdkit==2025.9.4` [pyproject.toml:41-47]().

Sources: [pyproject.toml:41-47](), [uv.lock:1-19]()

---

## 5. Continuous Integration (`.github/workflows/ci.yaml`)

The CI pipeline executes on pushes and pull requests to the `main` branch [.|github/workflows/ci.yaml:1-10](). The workflow matrix tests Python versions `3.12` and `3.13` on `ubuntu-latest` [.|github/workflows/ci.yaml:13-25]().

The execution flow for the CI job:
1. Checks out the repository and sets up `uv` with caching enabled [.|github/workflows/ci.yaml:27-32]().
2. Installs system requirements including `hmmer` [.|github/workflows/ci.yaml:37-38]().
3. Synchronizes Python dependencies using `uv sync --frozen --group dev --group runtime` [.|github/workflows/ci.yaml:40-41]().
4. Fetches the test `components.cif` archive from AWS S3, unzips it into a temporary runner directory, and exports `LIBCIFPP_DATA_DIR` [.|github/workflows/ci.yaml:43-48]().
5. Executes `uv run build_data` followed by CPU-only test suites (`run_alphafold_data_test.py`) [.|github/workflows/ci.yaml:50-54]().

```mermaid
graph TD
    A["GitHub Push / PR"] --> B["ci.yaml Workflow"]
    B --> C["Setup uv & Python 3.12 / 3.13"]
    C --> D["Install system hmmer"]
    D --> E["uv sync --frozen"]
    E --> F["Fetch components.cif from S3"]
    F --> G["Run build_data"]
    G --> H["Run CPU Tests (run_alphafold_data_test.py)"]

    subgraph "Code Entities"
    G["build_data"]
    end
```
Sources: [.github/workflows/ci.yaml:1-54]()

---

## 6. Wheel Release and Publishing (`.github/workflows/release_wheel.yaml`)

Releasing binary wheels is automated via `.github/workflows/release_wheel.yaml`, triggered upon pushing version tags (`v*`) or via manual dispatch [.|github/workflows/release_wheel.yaml:1-7]().

The `build-wheel` job utilizes `pypa/cibuildwheel@v4.2.1` to build wheels across a matrix of platforms [.|github/workflows/release_wheel.yaml:9-38]():
* **Linux x86_64** (`ubuntu-latest`, `manylinux_2_28`) [.|github/workflows/release_wheel.yaml:16-18]()
* **Linux aarch64** (`ubuntu-24.04-arm`, `manylinux_2_28`) [.|github/workflows/release_wheel.yaml:19-21]()
* **macOS arm64** (`macos-latest`, `macos_arm64`) [.|github/workflows/release_wheel.yaml:22-24]()

Once built, artifacts are uploaded and published to PyPI using trusted publishing (`pypa/gh-action-pypi-publish`) [.|github/workflows/release_wheel.yaml:39-57]().

Sources: [.github/workflows/release_wheel.yaml:1-56]()

---