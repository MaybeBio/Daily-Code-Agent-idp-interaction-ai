# MSA and Template Search Tools

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CMakeLists.txt](CMakeLists.txt)
- [run_alphafold_data_test.py](run_alphafold_data_test.py)
- [src/alphafold3/common/base_config.py](src/alphafold3/common/base_config.py)
- [src/alphafold3/common/resources.py](src/alphafold3/common/resources.py)
- [src/alphafold3/data/msa.py](src/alphafold3/data/msa.py)
- [src/alphafold3/data/msa_config.py](src/alphafold3/data/msa_config.py)
- [src/alphafold3/data/msa_features.py](src/alphafold3/data/msa_features.py)
- [src/alphafold3/data/msa_server.py](src/alphafold3/data/msa_server.py)
- [src/alphafold3/data/parsers.py](src/alphafold3/data/parsers.py)
- [src/alphafold3/data/templates.py](src/alphafold3/data/templates.py)
- [src/alphafold3/data/tools/hmmalign.py](src/alphafold3/data/tools/hmmalign.py)
- [src/alphafold3/data/tools/hmmbuild.py](src/alphafold3/data/tools/hmmbuild.py)
- [src/alphafold3/data/tools/hmmsearch.py](src/alphafold3/data/tools/hmmsearch.py)
- [src/alphafold3/data/tools/jackhmmer.py](src/alphafold3/data/tools/jackhmmer.py)
- [src/alphafold3/data/tools/msa_tool.py](src/alphafold3/data/tools/msa_tool.py)
- [src/alphafold3/data/tools/nhmmer.py](src/alphafold3/data/tools/nhmmer.py)
- [src/alphafold3/jax/geometry/rigid_matrix_vector.py](src/alphafold3/jax/geometry/rigid_matrix_vector.py)
- [src/alphafold3/model/data3.py](src/alphafold3/model/data3.py)
- [src/alphafold3/model/staged.py](src/alphafold3/model/staged.py)
- [src/alphafold3/structure/bonds.py](src/alphafold3/structure/bonds.py)
- [src/alphafold3/structure/structure.py](src/alphafold3/structure/structure.py)
- [src/alphafold3/structure/structure_tables.py](src/alphafold3/structure/structure_tables.py)
- [src/alphafold3/test_data/featurised_example.json](src/alphafold3/test_data/featurised_example.json)
- [src/alphafold3/test_data/model_config.json](src/alphafold3/test_data/model_config.json)

</details>



## Purpose and Scope

This page details the implementation of Multiple Sequence Alignment (MSA) and template search tools within `colabfold-jax`. It covers Python wrappers for bioinformatic search binaries (`jackhmmer`, `nhmmer`, `hmmsearch`, `hmmbuild`, `hmmalign`), sharded database management and parallel execution strategies, remote MSA server clients, high-performance C++ parsers, and downstream MSA feature extraction layers.

---

## 1. Sequence Search Binaries and Python Wrappers

The pipeline provides robust Python wrappers around standard sequence search executables. These classes inherit from `msa_tool.MsaTool` [src/alphafold3/data/tools/jackhmmer.py:38] and manage temporary directories, command construction, and process execution via `subprocess_utils`.

### Jackhmmer Wrapper
`Jackhmmer` executes iterative profile hidden Markov model searches against protein sequence databases [src/alphafold3/data/tools/jackhmmer.py:38]. It supports multi-iteration searches, E-value filtering, pre-filter parameters (`filter_f1`, `filter_f2`, `filter_f3`), and sequence limit patches:

```python
jackhmmer_runner = jackhmmer.Jackhmmer(
    binary_path=_JACKHMMER_BINARY_PATH,
    database_path=small_bfd_database_path,
    n_iter=3,
    e_value=1e-3,
)
result = jackhmmer_runner.query(target_sequence)
```

- **File Reference**: `src/alphafold3/data/tools/jackhmmer.py` [src/alphafold3/data/tools/jackhmmer.py:38-146]

### Nhmmer Wrapper
`Nhmmer` executes nucleotide sequence searches against DNA or RNA databases [src/alphafold3/data/tools/nhmmer.py:44]. It supports strand-specific searches (`watson` or `crick`) and integrates profile building via `hmmbuild` and alignment via `hmmalign`:

- **File Reference**: `src/alphafold3/data/tools/nhmmer.py` [src/alphafold3/data/tools/nhmmer.py:44-147]

### Hmmsearch Wrapper
`Hmmsearch` searches profile HMMs against a target sequence database [src/alphafold3/data/tools/hmmsearch.py:31]. It is primarily used during template search pipelines to query profile representations against PDB sequence databases:

```python
hmmsearch_runner = hmmsearch.Hmmsearch(
    binary_path=_HMMSEARCH_BINARY_PATH,
    hmmbuild_binary_path=_HMMBUILD_BINARY_PATH,
    database_path=pdb_database_path,
    alphabet='amino',
)
a3m_out = hmmsearch_runner.query_with_a3m(a3m_in)
```

- **File Reference**: `src/alphafold3/data/tools/hmmsearch.py` [src/alphafold3/data/tools/hmmsearch.py:31-105]

Sources:
- `src/alphafold3/data/tools/jackhmmer.py` [src/alphafold3/data/tools/jackhmmer.py:38-146]
- `src/alphafold3/data/tools/nhmmer.py` [src/alphafold3/data/tools/nhmmer.py:44-147]
- `src/alphafold3/data/tools/hmmsearch.py` [src/alphafold3/data/tools/hmmsearch.py:31-105]

---

## 2. Sharded Databases and Parallel Execution

To scale searches across massive sequence databases (such as BFD or UniRef90), databases can be split into numbered shards using the syntax `<db_path>@<num_shards>`.

### Sharding Logic and Constraints
When a sharded database path is provided:
1. `n_iter` is restricted to `1` [src/alphafold3/data/tools/jackhmmer.py:102].
2. A valid `z_value` (representing total database size) must be explicitly provided to correctly scale E-values across shards [src/alphafold3/data/tools/jackhmmer.py:104].
3. Shards are queried in parallel using a thread pool executor, and results are merged based on E-values and bit scores.

```mermaid
graph TD
    A["QuerySequence"] --> B["Jackhmmer.query"]
    B --> C["shards.get_sharded_paths"]
    C --> D["ParallelThreadPoolExecutor"]
    D --> E["ShardQuery_1"]
    D --> F["ShardQuery_N"]
    E --> G["MergeTbloutAndAlignments"]
    F --> G
    G --> H["MsaToolResult"]
```

Sources:
- `src/alphafold3/data/tools/jackhmmer.py` [src/alphafold3/data/tools/jackhmmer.py:101-124]
- `src/alphafold3/data/tools/nhmmer.py` [src/alphafold3/data/tools/nhmmer.py:105-127]

---

## 3. Remote MSA Server Client

When local binaries or large sequence databases are unavailable or bypassed, `colabfold-jax` supports querying remote MSA generation servers via REST APIs.

- **Implementation**: `src/alphafold3/data/msa_server.py`
- **Data Flow**: Submits FASTA payloads to external endpoints, handles polling/retries, and retrieves resulting A3M or Stockholm alignments for downstream feature extraction.

Sources:
- `src/alphafold3/data/msa_server.py` [src/alphafold3/data/msa_server.py:1-100]

---

## 4. Parsers and C++ Accelerations

Parsing large alignment files (FASTA, A3M, Stockholm) is accelerated via C++ bindings exposed through pybind11 modules.

### Key Parser Functions
- `lazy_parse_fasta_string(fasta_string)`: Utilizes `fasta_iterator.FastaStringIterator` to lazily parse FASTA/A3M strings without loading all sequences into Python memory simultaneously [src/alphafold3/data/parsers.py:32-55].
- `convert_a3m_to_stockholm(a3m)` / `convert_stockholm_to_a3m(...)`: Translates between alignment formats using conversion rules and C++ helpers (`msa_conversion.convert_a3m_to_stockholm`) [src/alphafold3/data/parsers.py:73-174].

```mermaid
graph TD
    A["RawFileString"] --> B["lazy_parse_fasta_string"]
    B --> C["fasta_iterator.FastaStringIterator"]
    C --> D["ParsedSequenceTuples"]
    A --> E["convert_stockholm_to_a3m"]
    E --> F["msa_conversion.align_sequence_to_gapless_query"]
    F --> G["A3MFormattedString"]
```

Sources:
- `src/alphafold3/data/parsers.py` [src/alphafold3/data/parsers.py:20-188]

---

## 5. MSA Feature Extraction and Container Management

The `Msa` class (`src/alphafold3/data/msa.py`) encapsulates alignment sequences and metadata, providing deduplication and validation methods.

### Deduplication and Validation
- **Deduplication**: Sequences are deduplicated while preserving input order, ignoring lowercase insertion characters using string translation tables [src/alphafold3/data/msa.py:90-107].
- **Feature Equivalence**: The first sequence in the MSA must match the query sequence in featurized form (`sequences_are_feature_equivalent`) [src/alphafold3/data/msa.py:112-119].
- **Feature Extraction**: `msa_features.extract_msa_features` converts sequences into numerical arrays representing amino acid types, deletion matrices, and profiles [src/alphafold3/data/msa.py:41-48].

Sources:
- `src/alphafold3/data/msa.py` [src/alphafold3/data/msa.py:61-162]
- `src/alphafold3/data/msa_features.py` [src/alphafold3/data/msa_features.py:1-150]

---