

This page documents the storage-precision layer of the converter pipeline: how a converted weight blob is shrunk from float32 to bfloat16, float16, or int8-with-scales, and how the runtime loader expands it back transparently. The single module behind this is `converters/quantise.py`, with its inverse living in the shipped library at `src/alphafold3/model/params.py`. The guiding constraint is that quantization is a *download-size* optimization only — nothing downstream of the loader may know or care which scheme a blob was written under. For how blobs are produced in the first place, see [Converter Registry & Weight Remapping](11-converter-registry-and-weight-remapping).

Sources: [quantise.py](converters/quantise.py#L1-L27), [params.py](src/alphafold3/model/params.py#L308-L313)

## Why Storage Quantization Exists

A converted blob is written as float32 by `converters.common.write_params_blob`, while the model runs in bfloat16 at inference time — so two of every four bytes a Colab user downloads are thrown away on load. The quantization module exists to close that gap, offering a spectrum from a lossless-layout half-precision rewrite down to int8 payloads whose accuracy cost "has to be measured rather than assumed". The module's docstring explicitly points to measured results in `docs/ported_models.md` rather than asserting a quality claim.

Sources: [quantise.py](converters/quantise.py#L1-L6), [common.py](converters/common.py#L50-L53)

Five storage schemes are defined as a closed set (`SCHEMES`), and anything else raises immediately:

| Scheme | Big matrices (ndim ≥ 2, ≥ 2¹⁶ elements) | Everything else float | Use |
|---|---|---|---|
| `fp32` | unchanged | unchanged | legacy baseline, what converters originally wrote |
| `fp16` | float16 | float16 | default half-precision rewrite |
| `bf16` | bfloat16 (uint16 bit pattern) | bfloat16 | kept to measure against fp16 |
| `int8` | int8 + `__q_scale` records | float16 | smallest published form |
| `int8-bf16` | int8 + `__q_scale` records | bfloat16 | measurement variant pairing int8 with bf16 |

Sources: [quantise.py](converters/quantise.py#L141-L156)

## The Record Layout: A Quantized Array Is Two Records

The blob format itself predates quantization and is unchanged by it. Each parameter is one length-prefixed record — a `<5i` header giving scope/name/dtype/shape/payload sizes, followed by the raw bytes — so a quantized tensor exploits the format's dtype string rather than any special container: the int8 payload is written under the parameter's *own* name, and its fp32 scales are written as a sibling record under `<name>__q_scale`. The suffix constant is shared by both sides of the format (`SCALE_SUFFIX` in the writer, `_Q_SCALE_SUFFIX` in the loader), so there is exactly one spelling of the convention.

Sources: [params.py](src/alphafold3/model/params.py#L45-L60), [quantise.py](converters/quantise.py#L33-L34), [params.py](src/alphafold3/model/params.py#L234-L234)

```mermaid
flowchart LR
    subgraph original["Original blob (float32)"]
        R1["scope/name · 'float32' · payload"]
    end
    subgraph quantized["Quantized blob (int8 scheme)"]
        R2["scope/name · 'int8' · q payload"]
        R3["scope/name__q_scale · 'float32' · scales"]
    end
    original -->|"quantise_records"| quantized
    quantized -->|"dequantise_records<br/>consumes scale, emits float32"| BACK["scope/name · float32"]
```

Half-precision schemes likewise lean on dtype strings: `to_bfloat16` stores the *uint16 bit pattern* of bfloat16 rather than an `ml_dtypes.bfloat16` array, so the record dtype stays something plain numpy can always read back — the loader's `from_bfloat16` reconstructs by shifting the bits left 16 places into a uint32 view. This is why `dequantise_records` treats every `uint16` record as a bfloat16 pattern; a real uint16 integer table would be a feature, and there are none in these graphs.

Sources: [quantise.py](converters/quantise.py#L38-L49), [quantise.py](converters/quantise.py#L202-L205)

> [!TIP]
> The block layout is *implicit in the scale shape*: the number of blocks is not stored anywhere — the loader recovers it as `scale.shape[0]` and derives rows-per-block as `ceil(rows / blocks)`, exactly mirroring the writer's derivation. There is no metadata record; the two sides agree by construction because they share one function.

## int8 Mechanics: Symmetric, Per-Channel, Per-Row-Block

`quantise_int8` produces a symmetric quantization with two axes of granularity, both motivated by the attention projections where naive schemes fail:

- **Per-channel over the last axis** — the output axis of every Linear in this graph — so each output feature gets its own range. A single scale per tensor "is markedly worse on the attention projections, whose columns differ in magnitude".
- **Per-block of rows down the reduction axis** — starting at `BLOCK_ROWS = 128` — so one outlying row no longer coarsens a whole column's step size.

Sources: [quantise.py](converters/quantise.py#L8-L14), [quantise.py](converters/quantise.py#L52-L58)

The per-block refinement is *adaptive per tensor*. After each candidate quantization, the writer measures the relative RMS error (`err / norm`) of the dequantized tensor against `TARGET_RMS = 1e-2` and halves the block size until the target is met or the floor of `FINEST_ROWS = 16` is reached. The target is **relative, not absolute**: these tensors span many orders of magnitude, and an absolute target "would block the large ones finely and the small ones not at all". Halving blocks only for tensors that miss the target is cheaper in bytes than blocking every tensor finely.

Sources: [quantise.py](converters/quantise.py#L61-L80)

```mermaid
flowchart TD
    A["flat = a.reshape(-1, channels)"] --> B["pad rows to a multiple of g = ceil(rows / blocks)"]
    B --> C["v = reshape(blocks, g, channels)"]
    C --> D["scale = max(|v|, axis=rows) / 127"]
    D --> E["all-zero block → scale = 1.0<br/>(stays all-zero)"]
    E --> F["q = rint(v / scale).clip(±127).astype(int8)"]
    F --> G{"rel RMS err ≤ 1e-2?<br/>or block ≤ 16?"}
    G -->|yes| H["return (q, scale)"]
    G -->|no| I["block //= 2"] --> B
```

Within `_quantise_blocked`, two details carry the correctness: zero-padding of the row axis to a whole number of blocks (the pad rows are stripped from the returned payload but the scale shape must still line up), and the `scale[scale == 0] = 1.0` guard that keeps an all-zero block decoding to all zeros rather than dividing by zero.

Sources: [quantise.py](converters/quantise.py#L83-L98)

## The Writer/Loader Contract: One Implementation of an Agreement

The inverse operation, `dequantise_int8`, deliberately does **not** live in the converter package. It lives in the shipped library (`alphafold3.model.params`) and the converter *imports* it. The stated reason is failure-mode engineering: "the writer and the loader have to agree about the block layout, and two copies of an agreement is how half a fix ships". If the layout ever changes, there is exactly one place to change it, and it cannot drift between a new writer and an old reader.

Sources: [quantise.py](converters/quantise.py#L16-L19), [params.py](src/alphafold3/model/params.py#L237-L253)

```mermaid
flowchart LR
    subgraph converters["converters/quantise.py (offline tool)"]
        W["_quantise_blocked<br/>(writer half of layout)"]
        D["dequantise_records"]
    end
    subgraph lib["alphafold3/model/params.py (shipped library)"]
        Q["dequantise_int8<br/>(THE ONE implementation)"]
        L["_dequantise_records"]
    end
    W -->|"imports"| Q
    D -->|"imports"| Q
    BLOB[("x.bin.zst")] -->|"read_records"| L
    L --> Q
    L --> P["get_model_haiku_params<br/>sees float32 either way"]
```

Two compatibility rules are baked into the loader:

| Legacy input | Loader behavior |
|---|---|
| 1-D scale (pre-blocking blob) | treated as per-channel-only scales; still loads — these "are what is published today" |
| Scale record with a non-int8 payload | hard `ValueError` naming the scope/name |
| Scale records with no payload record | hard `ValueError` listing the orphans (writer side) / `RecordError` (loader side) |

Sources: [params.py](src/alphafold3/model/params.py#L246-L262), [params.py](src/alphafold3/model/params.py#L287-L299), [quantise.py](converters/quantise.py#L196-L213)

For the same isolation reason, the loader-side `_dequantise_records` is a re-statement inside `params.py` rather than an import from `converters`: "loading a published blob never depends on the conversion package being installed — converters is a standalone tool, run once, off the inference path". The result is that `get_model_haiku_params` is scheme-agnostic: "everything above this line sees float32 either way, so a smaller download is not a different code path".

Sources: [params.py](src/alphafold3/model/params.py#L269-L275), [params.py](src/alphafold3/model/params.py#L308-L311)

## Scheme Dispatch: What Gets int8, What Gets fp16, What Stays

`quantise_records` walks `(scope, name, array)` records and applies a strict priority order. Anything that is not float is passed through untouched (integer lookup tables and the `__meta__` identifier). Anything not float32 is first upcast — because "not every blob is float32": intellifold-2's converter wrote 61% of its bytes as bfloat16 already, and an earlier version of this module that tested `dtype == float32` skipped all of it, shrinking if2 only 1.34× where every other model shrank 2.4×. Hence `_is_float` tests dtype *names* too, since `ml_dtypes.bfloat16` is a numpy extension dtype whose kind is `'V'` (void) and `np.issubdtype(..., np.floating)` is false for it.

Sources: [quantise.py](converters/quantise.py#L145-L166), [quantise.py](converters/quantise.py#L123-L134)

```mermaid
flowchart TD
    A["record (scope, name, arr)"] --> B{"float dtype?"}
    B -->|no| C["passthrough<br/>(int tables, __meta__)"]
    B -->|yes| D["upcast to float32"]
    D --> E{"scheme uses int8<br/>AND ndim ≥ 2<br/>AND size ≥ 2^16?"}
    E -->|yes| F["int8 + __q_scale record"]
    E -->|no| G{"fp16 scheme AND<br/>max(|arr|) > 65504?"}
    G -->|yes| H["keep float32<br/>(constant table, not a weight)"]
    G -->|no| I["to_half → fp16 or bf16"]
```

Two exclusion rules define the boundary of quantization itself. First, `_quantisable` requires `ndim >= 2` and `size >= MIN_ELEMENTS = 2**16`: 1-D arrays — biases and LayerNorm scales/offsets — are "a rounding error of the total bytes and sit where an error is not attenuated by a matmul average", so they are never risked. Second, under the fp16 half-scheme, an array whose finite magnitudes exceed float16's max (65504) stays float32: "outside float16's range it would store inf" — BioEmu2's time-embedding timescales reach 1e9 — and such an array "is a constant table, not a weight".

Sources: [quantise.py](converters/quantise.py#L21-L26), [quantise.py](converters/quantise.py#L137-L138), [quantise.py](converters/quantise.py#L167-L175)

> [!TIP]
> The default half is fp16, not bfloat16 — despite "bfloat16" appearing everywhere in the runtime graph. Both cost two bytes, but fp16 spends three more bits on the mantissa and two fewer on the exponent; every weight in every ported blob fits its range with room to spare (largest anywhere is chai-1's 70.4 against a 65504 ceiling). That buys roughly 8× the precision (rms/std 0.0004 vs bfloat16's 0.0031) for ~19% more compressed bytes. It matters only for parameters that stay float32 at runtime — the `precision='highest'` Linears and the coordinate/chirality projections — because the bfloat16 getter casts the rest on load anyway, making the two choices numerically identical for them.

Sources: [quantise.py](converters/quantise.py#L101-L120)

## Lifecycle: From fp32 Blob to Published Precision

Quantization is a *post-conversion* rewrite, not a step inside each of the fourteen converters. `requantise_blob` reads any existing `.bin.zst`, applies `quantise_records` under the chosen scheme, and streams the records back out through zstd level 10, returning `(bytes, ratio)`. It is exposed as a CLI: `python -m converters.quantise <src.bin.zst> <dst.bin.zst> <scheme>`.

Sources: [quantise.py](converters/quantise.py#L217-L229), [quantise.py](converters/quantise.py#L232-L241)

Because a quantized blob mixes dtypes per record, it must be written with `write_records_blob` (records verbatim, no dtype coercion) rather than `write_params_blob` (which casts everything to float32). This distinction carries a second, harder constraint: the record header packs payload length as a signed 32-bit int, so 2 GiB is the ceiling per record. ESM-C's fused fc1 stack is one 5.27 GiB tensor that `write_params_blob` cannot express at all — quantising to int8 during conversion brings every record under the limit and never materialises the impossible float32 blob.

Sources: [common.py](converters/common.py#L140-L149), [common.py](converters/common.py#L159-L166)

The runtime side resolves storage precision at *fetch* time, with directory-level separation enforced at both ends:

| Stage | Mechanism | Guarantee |
|---|---|---|
| Publishing | `dev/publish.py --precision fp16/int8` | fp16/int8 uploaded **beside** fp32 as `<stem>.<precision>.bin.zst`; existing links keep resolving to the same bytes |
| Fetching | `weights.default_dir(model, precision)` | each precision gets its own directory (`model-int8`), because `x.bin.zst` beside `x.int8.bin.zst` is two candidates for one slot |
| Selection | `params.select_model_files` | hard-refuses a directory holding two blobs, with an error naming storage-precision co-location as the likely cause |
| Loading | `params.get_model_haiku_params` | precision-aware existence check: a directory with the float32 blob must not satisfy an int8 request, "or --weights_precision would silently do nothing" |

Sources: [publish.py](dev/publish.py#L96-L105), [publish.py](dev/publish.py#L150-L157), [weights.py](src/alphafold3/model/weights.py#L39-L51), [params.py](src/alphafold3/model/params.py#L217-L231), [weights.py](src/alphafold3/model/weights.py#L99-L128)

## Verification: The Roundtrip Check

Publishing a storage format nobody has read back is how a blob goes out broken, so `dev/int8_roundtrip_check.py` must run before an int8 blob is published. It loads *both* the fp32 and int8 blobs through the real loader (`get_model_haiku_params`, which dequantises on the way in) and compares every leaf. A healthy model reports a worst relative error of 0.0039 — exactly 1/256, the int8 floor — across every leaf.

Sources: [int8_roundtrip_check.py](dev/int8_roundtrip_check.py#L1-L24), [int8_roundtrip_check.py](dev/int8_roundtrip_check.py#L70-L77)

The check encodes two hard-won measurement lessons. First, read **absolute** error, not just relative: some LayerNorm offsets hold denormal-scale values (protenix2 carries 4.9e-37), and quantising those to zero is *correct* — but dividing by that scale reports a relative error of 1.0 and looks like a destroyed tensor. The first run of the check raised exactly that false alarm on two of seven models, so near-zero tensors are now judged by absolute error. Second, the parameter-set diff compares **full `(scope, name)` pairs**, not scope names: an earlier version merely printed a count, so a blob quantised before a parameter existed sailed through — boltz2 shipped without a cyclic-conditioning weight and opendde without a distogram bias, neither of which loads. A missing parameter is a different failure from a coarse one, and must fail closed.

Sources: [int8_roundtrip_check.py](dev/int8_roundtrip_check.py#L13-L23), [int8_roundtrip_check.py](dev/int8_roundtrip_check.py#L36-L53), [int8_roundtrip_check.py](dev/int8_roundtrip_check.py#L62-L69)

## Design Principles Summary

The module's decisions reduce to a coherent set of trade-offs, each measured rather than assumed:

| Decision | Rationale | Evidence in code |
|---|---|---|
| Two-record layout (`__q_scale`) | reuses the existing record format; loader absorbs the difference | shared suffix constant on both sides |
| Per-channel × per-block scales | single scale per tensor fails on attention projections; one outlier row coarsens a whole column | `BLOCK_ROWS`/`TARGET_RMS`/`FINEST_ROWS` adaptive halving |
| Relative (not absolute) error target | weights span many orders of magnitude | `err / norm <= target_rms` |
| fp16 default over bf16 | 8× mantissa precision at ~19% more compressed bytes; runtime getter casts most params anyway | `to_half` docstring measurements |
| int8 inverse lives in the shipped library | two copies of a layout agreement "is how half a fix ships" | `params.dequantise_int8` imported by the writer |
| 1-D scales still load | backward compatibility with what is published today | `scale.ndim == 1` branch |
| Everything scheme-agnostic above the loader | "a smaller download is not a different code path" | `_dequantise_records` in `get_model_haiku_params` |

Sources: [quantise.py](converters/quantise.py#L52-L58), [quantise.py](converters/quantise.py#L61-L80), [quantise.py](converters/quantise.py#L101-L120), [params.py](src/alphafold3/model/params.py#L237-L266)

## Where to Go Next

The quantization module sits inside a larger weight-engineering workflow. To understand how raw vendor checkpoints become the fp32 blobs this module rewrites, read [Converter Registry & Weight Remapping](11-converter-registry-and-weight-remapping). For how unmapped or stale tensors are caught — the same fail-closed philosophy the roundtrip check applies — see [Coverage Audit for Unmapped Tensors](13-coverage-audit-for-unmapped-tensors) and [Parity Testing Against Vendor Code](14-parity-testing-against-vendor-code). The per-model registry that defines `weights_file_for(precision)` and the published folder layout is covered in [Model Registry & Per-Model Config](7-model-registry-and-per-model-config), and the runtime performance consequences of running from int8 are treated in [Performance, Memory & GPU Portability](23-performance-memory-and-gpu-portability).