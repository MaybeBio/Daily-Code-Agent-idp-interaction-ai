# Development and Release Engineering

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.github/workflows/ci.yaml](.github/workflows/ci.yaml)
- [.github/workflows/release_wheel.yaml](.github/workflows/release_wheel.yaml)
- [CONTRIBUTING.md](CONTRIBUTING.md)
- [dev/AF2_MERGE_NOTES.md](dev/AF2_MERGE_NOTES.md)
- [dev/AF3_DROPOUT_SPEC.md](dev/AF3_DROPOUT_SPEC.md)
- [dev/README.md](dev/README.md)
- [dev/bench/README.md](dev/bench/README.md)
- [dev/bench/native/NATIVE_SETUP.md](dev/bench/native/NATIVE_SETUP.md)
- [dev/live/README.md](dev/live/README.md)
- [dev/module_trace/README.md](dev/module_trace/README.md)
- [pyproject.toml](pyproject.toml)
- [src/alphafold3/version.py](src/alphafold3/version.py)
- [uv.lock](uv.lock)

</details>



The purpose of this page is to provide a high-level overview of the contributor tooling, continuous integration (CI) workflows, packaging configurations, and publishing infrastructure supporting the `colabfold-jax` codebase. 

As a parent page, this section summarizes core release and development sub-topics and links to dedicated child pages for deep technical details.

---

## 8.1 Build, CI and Packaging

The packaging and dependency management of `colabfold-jax` rely on modern Python packaging standards, utilizing `scikit-build-core` alongside CMake for compiling native C++ extensions and `uv` for deterministic dependency resolution via `uv.lock` [pyproject.toml:1-56](). Continuous integration pipelines defined in GitHub Actions automate multi-platform builds, wheel generation via `cibuildwheel`, and automated publishing to PyPI [pyproject.toml:85-89](), [.github/workflows/release_wheel.yaml:1-56]().

For detailed information on packaging configurations, CMake bindings, and CI execution steps, see [Build, CI and Packaging](#8.1).

```mermaid
graph TD
    sub-project["Project Configuration"]
    PyProject["pyproject.toml"] --> ScikitBuild["scikit-build-core"]
    PyProject --> UVLock["uv.lock"]
    ScikitBuild --> CMakeExt["CMake C++ Extensions"]
    
    sub-graph CI["GitHub Workflows"]
    CIYAML[".github/workflows/ci.yaml"] --> TestExec["uv run python run_alphafold_data_test.py"]
    ReleaseYAML[".github/workflows/release_wheel.yaml"] --> Cibuild["cibuildwheel"]
    Cibuild --> PyPIPublish["pypa/gh-action-pypi-publish"]

    Sources["Sources: pyproject.toml:1-92, .github/workflows/ci.yaml:1-55, .github/workflows/release_wheel.yaml:1-57"]
```

Sources: [pyproject.toml:1-91](), [.github/workflows/ci.yaml:1-54](), [.github/workflows/release_wheel.yaml:1-56](), [uv.lock:1-20]()

---

## 8.2 Testing and Test Data

Testing infrastructure ensures correctness across model variants, handling miniature databases, test fixtures, and regression examples. The CI workflow automatically provisions test environments, fetches necessary chemical components (`components.cif`), and runs CPU-only suite checks [.github/workflows/ci.yaml:43-54](). 

For deep dives into test harness layout, fixtures, and regression checks, see [Testing and Test Data](#8.2).

```mermaid
graph TD
    CI["Continuous Integration (.github/workflows/ci.yaml)"] --> FetchCIF["Fetch components.cif"]
    FetchCIF --> BuildData["uv run build_data"]
    BuildData --> TestRunner["run_alphafold_data_test.py"]
    
    sub-system["Test Infrastructure"]
    TestRunner --> Fixtures["Test Data Fixtures"]
    TestRunner --> Regression["Regression Examples"]

    Sources["Sources: .github/workflows/ci.yaml:43-55"]
```

Sources: [.github/workflows/ci.yaml:43-54]()

---

## 8.3 Publishing, Auditing and Dev Notes

Contributor tooling located under the `dev/` directory includes specialized scripts for weight publishing (`publish.py`), checkpoint audit coverage (`audit_coverage.py`), pre-upload checks (`audit_published.py`), module-level execution tracing (`dev/module_trace/`), and live-fold visualization helpers (`dev/live/`) [dev/README.md:1-58](). These tools operate outside the served package namespace but are critical for maintaining upstream vendor parity.

For details on publishing scripts, auditing tools, and debugging utilities, see [Publishing, Auditing and Dev Notes](#8.3).

```mermaid
graph TD
    DevTools["dev/ Utilities"] --> AuditCov["dev/audit_coverage.py"]
    DevTools --> AuditPub["dev/audit_published.py"]
    DevTools --> Publish["dev/publish.py"]
    DevTools --> ModTrace["dev/module_trace/"]
    DevTools --> LiveFrames["dev/live/"]

    Publish --> HuggingFace["Hugging Face Weight Repository"]

    Sources["Sources: dev/README.md:1-58"]
```

Sources: [CONTRIBUTING.md:1-43](), [dev/README.md:1-58](), [dev/module_trace/README.md:1-47](), [dev/live/README.md:1-20]()

---