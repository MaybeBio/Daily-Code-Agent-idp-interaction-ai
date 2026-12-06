# Testing and Test Data

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CMakeLists.txt](CMakeLists.txt)
- [docs/output.md](docs/output.md)
- [run_alphafold_data_test.py](run_alphafold_data_test.py)
- [run_alphafold_test.py](run_alphafold_test.py)
- [src/alphafold3/data/msa_server.py](src/alphafold3/data/msa_server.py)
- [src/alphafold3/data/tools/rdkit_utils.py](src/alphafold3/data/tools/rdkit_utils.py)
- [src/alphafold3/model/network/modules_test.py](src/alphafold3/model/network/modules_test.py)
- [src/alphafold3/model/post_processing.py](src/alphafold3/model/post_processing.py)
- [src/alphafold3/model/scoring/chirality.py](src/alphafold3/model/scoring/chirality.py)
- [src/alphafold3/model/staged.py](src/alphafold3/model/staged.py)
- [src/alphafold3/structure/mmcif.py](src/alphafold3/structure/mmcif.py)
- [src/alphafold3/test_data/featurised_example.json](src/alphafold3/test_data/featurised_example.json)
- [src/alphafold3/test_data/featurised_example.pkl](src/alphafold3/test_data/featurised_example.pkl)
- [src/alphafold3/test_data/miniature_databases/pdb_mmcif/5y2e.cif](src/alphafold3/test_data/miniature_databases/pdb_mmcif/5y2e.cif)
- [src/alphafold3/test_data/miniature_databases/pdb_mmcif/6s61.cif](src/alphafold3/test_data/miniature_databases/pdb_mmcif/6s61.cif)
- [src/alphafold3/test_data/miniature_databases/pdb_mmcif/6ydw.cif](src/alphafold3/test_data/miniature_databases/pdb_mmcif/6ydw.cif)
- [src/alphafold3/test_data/miniature_databases/pdb_mmcif/7rye.cif](src/alphafold3/test_data/miniature_databases/pdb_mmcif/7rye.cif)
- [src/alphafold3/test_data/model_config.json](src/alphafold3/test_data/model_config.json)

</details>



## Purpose and Scope
This page details the unit testing, integration testing, test data fixtures, miniature sequence databases, and regression verification infrastructure used within `colabfold-jax`. The testing framework validates data featurisation, end-to-end inference execution, individual model stage components via decoupled graph execution, and downstream file persistence.

---

## 1. Test Suite Architecture and Runners

The test suite is built on top of `absl.testing.absltest` and `absl.testing.parameterized` [run_alphafold_test.py:31-33](), utilizing temporary test directories managed via `absltest.TEST_TMPDIR.value` [run_alphafold_test.py:56]() for safe parallel execution and artifact isolation. 

Tests are partitioned into distinct functional coverage areas:
* **End-to-End Inference Testing (`run_alphafold_test.py`)**: Validates model configuration construction, model runner initialization, and full inference passes using pre-featurized examples [run_alphafold_test.py:75-185]().
* **Data Pipeline Testing (`run_alphafold_data_test.py`)**: Executes full sequence searching and featurisation pipelines against subsampled database fixtures and compares outputs against golden files [run_alphafold_data_test.py:109-196]().

```mermaid
graph TD
    A["absltest.TestCase"] --> B["run_alphafold_test.py:InferenceTest"]
    A --> C["run_alphafold_data_test.py:DataPipelineTest"]
    B --> D["run_alphafold.ModelRunner"]
    C --> E["pipeline.DataPipelineConfig"]
    D --> F["model.Model"]
    E --> G["testing_data.Data"]

    subgraph "Execution Space"
    D
    E
    F
    end

    subgraph "Test Space"
    B
    C
    G
    end
```
*Sources: [run_alphafold_test.py:31-185](), [run_alphafold_data_test.py:33-196]()*

---

## 2. Miniature Databases and Test Fixtures

To enable hermetic, fast local testing without relying on massive production sequence databases (such as full BFD, UniRef30, or PDB), the repository bundles subsampled miniature databases under `src/alphafold3/test_data/miniature_databases/`.

| Fixture Path / Category | Description | Source File / Implementation |
| :--- | :--- | :--- |
| `miniature_databases/bfd-..._subsampled_1000.fasta` | Subsampled BFD non-consensus sequences | `run_alphafold_test.py:80-83` |
| `miniature_databases/mgy_clusters__subsampled_1000.fa` | Subsampled MGnify clusters | `run_alphafold_test.py:84-87` |
| `miniature_databases/uniref90__subsampled_1000.fasta` | Subsampled UniRef90 sequences | `run_alphafold_test.py:92-95` |
| `miniature_databases/pdb_mmcif/` | Miniature PDB mmCIF files (e.g., `7rye.cif`, `5y2e.cif`, `6ydw.cif`, `6s61.cif`) | `run_alphafold_test.py:108-110` |
| `featurised_example.pkl` / `.json` | Pre-computed serialized feature tensors for running inference tests directly | `run_alphafold_test.py:167-169()`, `src/alphafold3/test_data/featurised_example.json:1-69()` |
| `model_config.json` | Baseline JSON configuration specifying attention blocks, layer counts, and channels | `src/alphafold3/test_data/model_config.json:1-251()` |

*Sources: [run_alphafold_test.py:80-114](), [run_alphafold_test.py:167-169](), [src/alphafold3/test_data/featurised_example.json:1-69](), [src/alphafold3/test_data/model_config.json:1-251]()*

---

## 3. Data Pipeline Testing and Golden File Comparison

The data pipeline test (`DataPipelineTest` in `run_alphafold_data_test.py`) configures sequence tools (`jackhmmer`, `nhmmer`, `hmmsearch`, etc.) using binary paths resolved via `shutil.which` [run_alphafold_data_test.py:50-54]() and links them against miniature database paths [run_alphafold_data_test.py:114-166]().

To verify deterministic feature generation across refactorings, `DataPipelineTest` implements a recursive hashing mechanism (`_hash_data`) that computes SHA-256 hashes of arrays, strings, JSON structures, and serialized states while masking non-deterministic elements [run_alphafold_data_test.py:63-95](). Output files are compared against pre-calculated golden files via unified diff generation [run_alphafold_data_test.py:97-196]().

```mermaid
graph TD
    A["DataPipelineTest.setUp"] --> B["pipeline.DataPipelineConfig"]
    B --> C["pipeline.run_data_pipeline"]
    C --> D["_hash_data"]
    D --> E["compare_golden"]
    E --> F["difflib.unified_diff"]

    subgraph "Verification Flow"
    C
    D
    E
    F
    end
```
*Sources: [run_alphafold_data_test.py:50-196]()*, [src/alphafold3/data/pipeline.py]()*

---

## 4. Inference Testing and Staged Model Execution

Inference tests (`InferenceTest` in `run_alphafold_test.py`) load pre-featurized pickle batches (`featurised_example.pkl`) and execute forward passes via `run_alphafold.ModelRunner.run_inference()` [run_alphafold_test.py:167-175](). The test validates output presence, extracts inference results, and verifies single/pair embedding shapes [run_alphafold_test.py:173-185]().

To facilitate granular unit testing of individual model components without triggering full graph compilation or memory-intensive fused passes, `src/alphafold3/model/staged.py` provides separable execution stages via `make_stages()` and `staged_fold()` [src/alphafold3/model/staged.py:56-95]().

```mermaid
graph TD
    A["make_stages"] --> B["embed"]
    A --> C["trunk"]
    A --> D["diff_cond"]
    A --> E["score"]
    B --> F["model.Model"]
    C --> F
    D --> F
    E --> F
    
    subgraph "Code Entity Space"
    A
    B
    C
    D
    E
    F
    end
```
*Sources: [src/alphafold3/model/staged.py:56-78](), [src/alphafold3/model/model.py]()*

The staged architecture allows inspection of intermediate representations (such as recycle contact probabilities and diffusion trajectories) step-by-step [src/alphafold3/model/staged.py:81-95]() while maintaining strict parity boundaries within execution modes [src/alphafold3/model/staged.py:23-31]().

---

## 5. Post-Processing and Output Validation

Post-processing utilities in `src/alphafold3/model/post_processing.py` convert raw inference outputs into structured files (mmCIF, summary confidence JSON, and full confidence JSON) [src/alphafold3/model/post_processing.py:57-96]() and handle disk persistence [src/alphafold3/model/post_processing.py:99-133]() with optional Zstandard compression [src/alphafold3/model/post_processing.py:117-120](). Integration tests verify that these writers correctly emit output directories matching downstream parsing requirements.

*Sources: [src/alphafold3/model/post_processing.py:57-133]()*, [docs/output.md:1-103]()*

---