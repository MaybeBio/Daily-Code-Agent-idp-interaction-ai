# Weight Conversion and Storage

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [converters/__init__.py](converters/__init__.py)
- [converters/convert.py](converters/convert.py)
- [converters/openfold3.py](converters/openfold3.py)
- [converters/protenix2.py](converters/protenix2.py)
- [converters/rosettafold3.py](converters/rosettafold3.py)
- [converters/sources.py](converters/sources.py)
- [dev/bench/native/bench_table.py](dev/bench/native/bench_table.py)
- [dev/module_trace/gen_param_shapes.py](dev/module_trace/gen_param_shapes.py)
- [dev/oracles/bioemu2_steering_runner.py](dev/oracles/bioemu2_steering_runner.py)
- [docs/benchmarks/plot_protenix2.py](docs/benchmarks/plot_protenix2.py)
- [docs/of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md)
- [src/alphafold3/model/weights.py](src/alphafold3/model/weights.py)

</details>



This page provides a high-level overview of how vendor checkpoints from various structural biology architectures (such as OpenFold3, Boltz-2, Protenix, and Chai-1) are translated into standardized AlphaFold 3 JAX/Haiku parameter blobs (`.bin.zst`). By performing weight conversion as an offline, standalone step, the runtime engine is entirely decoupled from PyTorch and heavy checkpoint dependencies, enabling clean, lightweight execution `[converters/sources.py:1-13]`, `[converters/convert.py:1-13]()`.

```mermaid
graph TD
    subgraph "NaturalLanguageSpace"
        A["OriginalVendorPyTorchCheckpoint"]
        B["ConverterCLI"]
        C["HaikuParameterBlob"]
    end
    subgraph "CodeEntitySpace"
        D["converters/sources.py:SOURCES"]
        E["converters/convert.py:main()"]
        F["converters/__init__.py:CONVERTERS"]
        G["common.py:write_params_blob()"]
    end
    A --> D
    B --> E
    E --> F
    F --> G
    G --> C
```
*Sources: `converters/sources.py:1-121]`, `[converters/convert.py:81-114]`, `[converters/__init__.py:11-85`[]*

---

## 4.1 Converter Framework

The conversion framework bridges the gap between disparate vendor state-dict layouts and the AlphaFold 3 Haiku graph structure. It relies on a central source registry (`converters/sources.py`), a command-line interface (`converters/convert.py`), and modular per-vendor translator scripts integrated through a lazy-loading registry (`converters/__init__.py`) `[converters/sources.py:1-17]`, `[converters/convert.py:81-114]`, `[converters/__init__.py:44-85]()`. 

Shared primitives in `converters/common.py` handle structural transformations—such as tensor transpositions, SwiGLU weight concatenations, layer stack aggregation, and residue alphabet permutations—allowing individual vendor converters (e.g., `converters/openfold3.py`, `converters/protenix2.py`) to focus strictly on leaf-name dialects and structural mappings `[converters/openfold3.py:1-38]`, `[docs/of3_af3_porting_notes.md:70-85]()`.

For full details on dialects, blob conventions, the source registry, the CLI tool, and per-vendor conversion modules, see [Converter Framework](#4.1).

*Sources: `converters/sources.py:1-121]`, `[converters/__init__.py:1-107]`, `[converters/convert.py:1-114]`, `[converters/openfold3.py:1-38]`, `[docs/of3_af3_porting_notes.md:1-87`[]*

---

## 4.2 Quantisation and Weight Loading

Once parameter blobs are generated, storage and runtime retrieval are managed through precision-aware caching mechanisms `[src/alphafold3/model/weights.py:39-52]()`. Weights can be serialized and stored at different precision levels (`fp32`, `fp16`, or `int8`) via quantisation utilities (`converters/quantise.py`) to reduce disk footprint and memory bandwidth requirements `[src/alphafold3/model/weights.py:107-112]()`.

At runtime, `alphafold3.model.weights.ensure_weights` inspects the target directory, verifies precision constraints, and automatically fetches missing blobs from remote repositories (such as Hugging Face) using robust retry logic before loading the parameters into the JAX model `[src/alphafold3/model/weights.py:32-89]`, `[src/alphafold3/model/weights.py:99-158]()`.

```mermaid
graph TD
    subgraph "NaturalLanguageSpace"
        H["RuntimeModelInitialization"]
        I["WeightCacheDirectory"]
        J["RemoteHuggingFaceMirror"]
    end
    subgraph "CodeEntitySpace"
        K["src/alphafold3/model/weights.py:ensure_weights()"]
        L["src/alphafold3/model/weights.py:default_dir()"]
        M["src/alphafold3/model/weights.py:_download()"]
    end
    H --> K
    K --> L
    K --> M
    L --> I
    M --> J
```
*Sources: `[src/alphafold3/model/weights.py:39-158`[]*

For details on quantisation schemes, precision formats, and runtime weight loading, see [Quantisation and Weight Loading](#4.2).

*Sources: `[src/alphafold3/model/weights.py:1-234`[]*

---