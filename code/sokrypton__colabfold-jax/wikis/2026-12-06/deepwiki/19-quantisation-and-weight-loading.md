# Quantisation and Weight Loading

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [converters/chai1.py](converters/chai1.py)
- [converters/convert.py](converters/convert.py)
- [converters/openfold3.py](converters/openfold3.py)
- [converters/quantise.py](converters/quantise.py)
- [dev/bench/native/bench_table.py](dev/bench/native/bench_table.py)
- [dev/int8_roundtrip_check.py](dev/int8_roundtrip_check.py)
- [dev/module_trace/gen_param_shapes.py](dev/module_trace/gen_param_shapes.py)
- [dev/oracles/bioemu2_steering_runner.py](dev/oracles/bioemu2_steering_runner.py)
- [docs/benchmarks/plot_protenix2.py](docs/benchmarks/plot_protenix2.py)
- [docs/of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md)
- [src/alphafold3/model/feat_batch.py](src/alphafold3/model/feat_batch.py)
- [src/alphafold3/model/params.py](src/alphafold3/model/params.py)
- [src/alphafold3/model/weights.py](src/alphafold3/model/weights.py)

</details>



## Purpose and Scope
This page details the storage formats, quantisation routines, remote weight downloading, caching mechanisms, and runtime parameter loading pipelines used across the codebase. It covers how offline converted checkpoints are compressed into `int8`, `fp16`, or `bf16` via `converters/quantise.py`, managed and fetched via `src/alphafold3/model/weights.py`, and streamed, parsed, and dequantised at runtime via `src/alphafold3/model/params.py`.

Sources: `[src/alphafold3/model/params.py:1-203]()`, `[src/alphafold3/model/weights.py:1-160]()`, `[converters/quantise.py:1-156]()`

---

## 1. Weight Storage Formats and Precision Schemes
Model parameters are stored in custom binary archives ending in `.bin` or `.bin.zst` (compressed with Zstandard). To optimize download sizes and memory footprints, the codebase supports multiple quantisation schemes defined in `converters/quantise.py`:

* `fp32`: Standard uncompressed single-precision floats written directly by the vendor converters.
* `fp16` / `bf16`: Halves the storage of all float arrays by casting to IEEE `float16` or custom bit-manipulated `bfloat16` representations [converters/quantise.py:38-50, 101-121]().
* `int8`: Converts large 2-D matrices into signed 8-bit integers using symmetric per-channel, per-row-block scaling while keeping small arrays and 1-D tensors (biases, LayerNorm scales/offsets) in floating-point [converters/quantise.py:21-27, 61-98]().
* `int8-bf16`: Similar to `int8`, but retains non-quantised arrays in `bfloat16` instead of `fp16` for benchmarking and precision analysis [converters/quantise.py:141-152]().

### Int8 Block-Quantisation Mechanics
For `int8` storage, matrices are flattened along their reduction axis and partitioned into blocks of rows (defaulting to `BLOCK_ROWS = 128`) [converters/quantise.py:56-86](). A scaling factor is computed per channel per block:
$$\text{scale} = \frac{\max(|v|}{127.0}$$
If the relative root-mean-square (RMS) error against the original array exceeds `TARGET_RMS = 1e-2`, the block size is halved recursively down to `FINEST_ROWS = 16` [converters/quantise.py:56-81](). The scale factors are written out as companion records using the suffix `__q_scale` [converters/quantise.py:9, 34]().

Sources: `[converters/quantise.py:1-156]()`

---

## 2. Weight Downloading and Caching (`weights.ensure_weights`)
The `src/alphafold3/model/weights.py` module manages remote checkpoint acquisition directly via plain HTTPS from Hugging Face repositories, avoiding heavy external dependencies like `huggingface_hub` for standard runs [src/alphafold3/model/weights.py:6-12]().

```mermaid
graph TD
    Start["ensure_weights(model_name, precision)"] --> CheckDir["Check model_dir existence"]
    CheckDir -->|Exists & Wanted File Found| ReturnDir["Return model_dir"]
    CheckDir -->|Missing| CheckRepo{"spec.weights_repo is None?"}
    CheckRepo -->|Yes (e.g. native AF3)| RaiseError["Raise FileNotFoundError (Google license)"]
    CheckRepo -->|No| Download["_download with HTTP Retry Logic"]
    Download --> FetchCompanions["Fetch Companion Artifacts (_COMPANIONS)"]
    FetchCompanions --> ReturnDir
```
*Figure 1: Control flow for `ensure_weights` in `src/alphafold3/model/weights.py`.*

Sources: `[src/alphafold3/model/weights.py:1-160]()`

### Caching Paths and Robust Downloads
* **Default Directory**: Weights are cached under `~/.cache/alphafold3/weights/<model_name>[-precision]` unless overridden by the `AF3_WEIGHTS_DIR` environment variable or `--model_dir` CLI arguments [src/alphafold3/model/weights.py:39-51]().
* **Precision Separation**: Each precision tier resides in a distinct subdirectory suffix to prevent filename collisions between `x.bin.zst` and `x.int8.bin.zst` [src/alphafold3/model/weights.py:39-47]().
* **HTTP Retry Logic**: The internal `_download` function handles transient server errors (HTTP codes `429`, `500`, `502`, `503`, `504`) up to 6 attempts with exponential backoff, honoring server-supplied `Retry-After` headers to gracefully navigate Hugging Face rate limits [src/alphafold3/model/weights.py:34-89]().
* **Companion Artifacts**: Certain models require auxiliary files alongside their main weights blob. For instance, ESMFold2 fetches a language model shim (`.lm.npz`) via `_COMPANIONS` [src/alphafold3/model/weights.py:91-97, 148-157]().

Sources: `[src/alphafold3/model/weights.py:1-160]()`

---

## 3. Offline Quantisation Tooling (`converters/quantise.py`)
Model conversion pipelines invoke `converters/quantise.py` to compress parameter records before publishing [converters/quantise.py:1-27](). 

### Guardrails and Exclusions
To safeguard numerical stability in sensitive regions of the model graph, `quantise_records()` explicitly bypasses:
* Non-floating-point records (integer tables and metadata strings) [converters/quantise.py:21-23]().
* 1-D arrays (biases, LayerNorm scales/offsets) which contribute negligibly to total file size and lack matmul averaging protection [converters/quantise.py:23-24]().
* Small arrays whose element count falls below `min_elements` (`2**16 = 65,536`) [converters/quantise.py:25-27, 35]().

Sources: `[converters/quantise.py:1-156]()`

---

## 4. Runtime Parameter Loading (`src/alphafold3/model/params.py`)
At runtime, `src/alphafold3/model/params.py` reads parameter files, streams binary records, handles multi-file archives, and reconstructs quantized matrices.

```mermaid
graph TD
    FileStream["Binary Stream (.bin or .bin.zst)"] --> Decompress["zstandard.ZstdDecompressor (if compressed)"]
    Decompress --> ReadHeader["_read_record: Unpack Little-Endian Header (<5i)"]
    ReadHeader --> ParsePayload["Extract Scope, Name, Dtype, Shape, Buffer"]
    ParsePayload --> CheckInt8{"Int8 / Quantised Scale Present?"}
    CheckInt8 -->|Yes| Dequantize["dequantise_int8(arr, scale)"]
    CheckInt8 -->|No| YieldArray["Yield Haiku Parameter Array"]
    Dequantize --> YieldArray
```
*Figure 2: Data flow for binary parameter record decoding and on-the-fly dequantisation.*

Sources: `[src/alphafold3/model/params.py:41-94, 172-180]()`

### Key Functions and Classes
* `encode_record()` / `_read_record()`: Low-level binary serialization helpers using a little-endian 5-integer header (`<5i`) tracking scope length, name length, dtype length, shape length, and buffer length [src/alphafold3/model/params.py:45-88]().
* `_MultiFileIO`: A custom `io.RawIOBase` subclass that presents a seamless, concatenated stream view across multiple split model files by managing absolute and relative file offsets via binary search (`bisect`) [src/alphafold3/model/params.py:96-170]().
* `open_for_reading()`: Context manager that wraps `_MultiFileIO` with a Zstandard (`zstandard.ZstdDecompressor`) decompression stream reader when handling `.zst` archives [src/alphafold3/model/params.py:172-180]().

Sources: `[src/alphafold3/model/params.py:41-180]()`

---