

This page explains the core engineering contract behind `thermoidp-rs`: how the native accelerator achieves near-metal throughput for variant scoring while every computational module holds the compiler-enforced `#![forbid(unsafe_code)]` guarantee. The analysis covers the crate's module layering (`lib.rs`, `scales.rs`, `scorer.rs`), the memory-discipline patterns that keep hot paths allocation-free, the O(L)-precompute / O(k)-incremental algorithm structure, threshold-gated `rayon` parallelism, and the release build profile. The Python bridge mechanics are intentionally out of scope here — they are covered in [PyO3 Zero-Copy Bindings](14-pyo3-zero-copy-bindings), and the underlying physics in [Incremental Mutation Scoring Algorithm](10-incremental-mutation-scoring-algorithm).

Sources: [lib.rs](rust/src/lib.rs#L1-L12), [Cargo.toml](rust/Cargo.toml#L23-L46)

## The Central Thesis: Safety as a Compile-Time Contract

The crate's design inverts the usual assumption that native performance requires `unsafe`. The crate root declares `#![cfg_attr(not(feature = "python"), forbid(unsafe_code))]`, meaning pure-Rust builds (the `rlib` and binary targets) make any unsafe block a hard compile error. The Python-facing bindings feature relaxes this lint only at the crate level, but each computational module independently re-asserts `#![forbid(unsafe_code)]` at its own top — `scales.rs` and `scorer.rs` both open with it, and the crate documentation states that all four modules (`scales`, `scorer`, `calvados2`, `fusion`) enforce it. The consequence is architectural: since unchecked pointer arithmetic, uninitialized memory, and hand-rolled SIMD shims are unavailable, every gain must come from **algorithm design, data layout, and allocation discipline** — all statically verifiable by the borrow checker.

Sources: [lib.rs](rust/src/lib.rs#L1-L12), [scales.rs](rust/src/scales.rs#L1-L6), [scorer.rs](rust/src/scorer.rs#L1-L7)

The second half of the contract is validation-at-the-boundary. Sequence cleaning, window-length checks, and positivity constraints run once inside `WtState::new`, which returns `Result<Self, String>`; mode strings are parsed once through `ScoringMode::parse` / `BetaMode::parse` enums and mapped to Python exceptions only at the API boundary. The hot numeric loops therefore contain no error paths at all — they branch solely on physics, never on input validity.

Sources: [scorer.rs](rust/src/scorer.rs#L302-L316), [lib.rs](rust/src/lib.rs#L69-L74)

The following concept map shows how the safety mechanism is the *cause* of the performance strategy, not merely a constraint on it:

```mermaid
flowchart LR
    A["#![forbid(unsafe_code)]<br/>crate + module level"] --> B["Compiler verifies every<br/>index, borrow, and init path"]
    B --> C["No unchecked-memory escape hatch"]
    C --> D["Performance must come from<br/>algorithm + data layout"]
    D --> E1["O(L) WtState precompute<br/>(scorer.rs)"]
    D --> E2["Zero-alloc stack buffers<br/>in delta evaluators"]
    D --> E3["Prefix-sum window algebra<br/>+ merged clusters"]
    D --> E4["Threshold-gated rayon<br/>data parallelism"]
    D --> E5["LTO + single codegen unit<br/>(release profile)"]
    E1 & E2 & E3 & E4 & E5 --> F["Native speed with<br/>statically proven memory safety"]
```

Each node above maps to a concrete section below; the arrows represent the design causality rather than runtime data flow.

Sources: [lib.rs](rust/src/lib.rs#L1-L12), [scorer.rs](rust/src/scorer.rs#L1-L13), [Cargo.toml](rust/Cargo.toml#L42-L46)

## The Const-Table Data Layer

The substrate of the safe-fast design is `scales.rs`, where every physical-chemistry scale is a `pub const` fixed-size array — `WW_OCT: [f64; 20]`, `WW_IF: [f64; 20]`, `PACE_HELIX: [f64; 20]`, `CF_BETA` / `CF_ALPHA`, `KD_HYDRO`, plus the alphabetical amino-acid index `AA20` (`b"ACDEFGHIKLMNPQRSTVWY"`) and scalar constants like `RT_KCAL` and `G_MEM_ANIONIC_KCAL`. These live in read-only static memory: zero heap allocation, zero initialization cost at runtime, and a single cache line serves any per-residue lookup. Fixed-size arrays also let the compiler reason about indices statically — table access by amino-acid index (guaranteed `0..20` by construction and by explicit range validation at the bindings boundary) is cheap and safe.

Sources: [scales.rs](rust/src/scales.rs#L8-L15), [scales.rs](rust/src/scales.rs#L19-L40), [lib.rs](rust/src/lib.rs#L176-L195)

| Constant table | Origin | Consumed by |
|---|---|---|
| `WW_OCT` / `WW_IF` | Wimley–White transfer free energies | `g_int_b`, `g_hel_a` channel tables |
| `PACE_HELIX` | Alpha-helix propensity | Reported helix delta channel |
| `CF_BETA` / `CF_ALPHA` | Chou–Fasman propensities | Additive `beta_propensity` channel |
| `KD_HYDRO` | Kyte–Doolittle hydropathy | Reported `hydropathy_kd_kcal` channel |
| `RT_KCAL`, `G_MEM_ANIONIC_KCAL` | Derived / membrane electrostatics | Boltzmann β scaling, α-helix window term |

Sources: [scales.rs](rust/src/scales.rs#L8-L15), [scales.rs](rust/src/scales.rs#L42-L65), [scales.rs](rust/src/scales.rs#L68-L113), [scorer.rs](rust/src/scorer.rs#L333-L345)

## Memory Discipline: The Zero-Allocation Hot Path

The single-mutant evaluator is explicitly documented as a "zero-allocation exact `O(k_b + k_a)`" delta computation, and its implementation shows the signature safe-Rust idiom of the codebase: **stack-array buffers with a heap fallback**. A mutation at position `p` touches at most `k_b` sliding windows; for the default `k_b = 13` (and `k_a = 11`), the affected window prefix sums fit in three fixed `[0.0_f64; 32]` stack buffers. When `n_wb_loc < 32`, the code takes `&mut stack_d[..=n_wb_loc]` — no allocator round-trip. For larger custom windows, deferred-initialized `heap_d/heap_i/heap_m` variables receive `Vec`s in the `else` branch, and both branches converge to the same `&mut [f64]` slice type so the downstream loop is written once. This is a pattern that would traditionally require `alloca` or manual memory; here the compiler statically verifies definite initialization on every path.

Sources: [scorer.rs](rust/src/scorer.rs#L610-L652), [scorer.rs](rust/src/scorer.rs#L701-L713)

The return type reinforces the discipline: `eval_single_delta` returns a bare `[f64; 5]` (the five macrostate-channel deltas), a stack value with no `Box` or `Vec` wrapper. The multi-mutant evaluator extends the theme at cluster granularity — its scratch vectors (`w_dq`, `w_dd`, `csw_d`, …) are sized to the merged-cluster span rather than the whole sequence, and the documentation highlights "zero HashMap allocations, cache-friendly sequential sweeps": duplicate positions are deduplicated with a linear scan plus `sort_unstable_by_key`, deliberately avoiding hash-table overhead for the small `m` typical of multi-mutants.

Sources: [scorer.rs](rust/src/scorer.rs#L741-L747), [scorer.rs](rust/src/scorer.rs#L750-L787), [scorer.rs](rust/src/scorer.rs#L836-L878)

| Hot-path object | Representation | Allocation cost |
|---|---|---|
| Window prefix sums (single mutant) | Stack `[f64; 32]`, sliced as `&mut [f64]` | None (k ≤ 31) |
| Same, custom `k ≥ 32` | Heap `Vec` fallback | 1 allocation per channel |
| Channel delta payload | Fixed `[f64; 5]` | None |
| `WtState` precomputed vectors | `Vec::with_capacity(l)` at construction | One O(L) pass, amortized over all variants |
| Multi-mutant cluster scratch | Small per-cluster `Vec`s | Bounded by cluster span, never O(L) |

Sources: [scorer.rs](rust/src/scorer.rs#L629-L652), [scorer.rs](rust/src/scorer.rs#L347-L355), [scorer.rs](rust/src/scorer.rs#L762-L787)

> [!TIP]
> The stack-buffer-with-heap-fallback pattern is the load-bearing trick of this codebase: it delivers allocator-free hot loops for the default physics parameters while remaining *correct* for arbitrary window sizes — and unlike C/C++ alternatives, every byte of it is memory-safe by construction.

## Algorithmic Performance: O(L) Precompute → O(k) Incremental Deltas

`WtState` is the performance keystone. Its constructor runs one O(L) pass over the wild-type sequence and caches everything the delta evaluators will ever need: per-residue energy tables collapsed into four `[f64; 20]` channel arrays (`g_dry_b`, `g_int_b`, `g_mix_b`, `g_hel_a`); per-residue sliding-window bounds `lo_b/hi_b` with precomputed inverse window counts `inv_cnt_kb` (built with `saturating_sub`, eliminating boundary branches inside loops); prefix sums `cs_q`/`cs_aq`/`cs_p` that turn any window sum into O(1) subtraction; exponentially-screened Green's-kernel powers `a_pow`; helix phase terms `cos_a`/`sin_a`; and the five baseline potentials `wt_v: [f64; 5]` together with their log-sum-exp constants.

Sources: [scorer.rs](rust/src/scorer.rs#L237-L300), [scorer.rs](rust/src/scorer.rs#L318-L373), [scorer.rs](rust/src/scorer.rs#L383-L408), [scorer.rs](rust/src/scorer.rs#L496-L523)

Given this state, variant scoring never rebuilds the sequence: a single substitution updates only the `k_b + k_a` windows overlapping its position and folds the local change into the cached baseline — an exact delta, not an approximation. For multi-mutants, `eval_subs_delta` first merges substitution window-intervals that lie within `k` residues of each other into disjoint clusters, so residue re-sum sweeps remain sequential and cache-friendly; the electrostatic core term is then closed exactly with an O(m²) pairwise Green's-function update over only the charge-changing positions.

Sources: [scorer.rs](rust/src/scorer.rs#L750-L752), [scorer.rs](rust/src/scorer.rs#L804-L833), [scorer.rs](rust/src/scorer.rs#L1001-L1018)

| Operation | Complexity | Parallelizable |
|---|---|---|
| `WtState::new` (once per WT sequence) | O(L) | No (trivial one-time cost) |
| `eval_single_delta` | O(k_b + k_a) | Per-variant |
| `eval_subs_delta` | O(m·k + m²) | Per-variant |
| `score_deltas_batch` (N variants) | O(N·(m·k + m²)) | Yes — `rayon`, threshold-gated |

Sources: [scorer.rs](rust/src/scorer.rs#L610-L612), [scorer.rs](rust/src/scorer.rs#L750-L752), [scorer.rs](rust/src/scorer.rs#L1100-L1111)

The scoring pipeline, from one-time construction to parallel batch dispatch:

```mermaid
flowchart TB
    S["WtState::new(wt_seq, cfg)<br/>O(L), one-time, Result-guarded"] --> T1["[f64; 20] channel tables<br/>g_dry_b / g_int_b / g_mix_b / g_hel_a"]
    S --> T2["Window bounds lo/hi<br/>+ inv_cnt, prefix sums"]
    S --> T3["a_pow, cos_a/sin_a<br/>Green's kernel geometry"]
    T1 & T2 & T3 --> W["Baseline wt_v: [f64; 5]<br/>+ wt_lse2 / wt_lse3"]
    W --> D["eval_single_delta<br/>O(k_b + k_a), zero heap alloc"]
    W --> M["eval_subs_delta<br/>merged clusters, O(m·k + m²)"]
    D & M --> B["score_deltas_batch<br/>rayon par_iter when len ≥ 256"]
    B --> R["Vec&lt;[f64; 5]&gt;<br/>exact channel deltas"]
    R --> V["build_variant_score<br/>+ additive scale deltas → VariantScore"]
```

The heavy `exp`-screening kernel is implemented as `exp_sweep_1d`, a two-pass forward/backward recurrence over the whole sequence — linear time with perfectly sequential memory access, which is why it is safe *and* fast. For the mathematical derivation of these channels, see [Macrostate Potentials and Boltzmann Weights](9-macrostate-potentials-and-boltzmann-weights).

Sources: [scorer.rs](rust/src/scorer.rs#L156-L171), [scorer.rs](rust/src/scorer.rs#L1023-L1098)

## Numerical Stability Without `unsafe`

Safe-Rust float handling in this crate is not just correct, it is engineered for **bit-level reproducibility**. `softplus_scalar` short-circuits at `x > 30` (returning `x`) and `x < -50` (returning a precomputed constant), preventing `exp` overflow/underflow; `lse2` and `lse3` use max-shifted log-sum-exp; sigmoid arguments are clamped to `[-40, 40]`. Because every delta computation is a fixed-order sequential sweep, floating-point summation order is deterministic — which is precisely what makes the module docstring's guarantee of `< 1e-12` numerical parity against the reference Python engine achievable, and what the cross-language test suite verifies.

Sources: [scorer.rs](rust/src/scorer.rs#L133-L154), [scorer.rs](rust/src/scorer.rs#L502), [scorer.rs](rust/src/scorer.rs#L689), [scorer.rs](rust/src/scorer.rs#L2-L7)

> [!TIP]
> Parallelism is applied at the coarsest safe granularity — one variant per rayon task — never *inside* a delta computation. This preserves deterministic floating-point reduction order and is the structural reason the cross-language parity guarantee survives multithreading.

## Data Parallelism: rayon Behind a Feature Flag and a Batch Threshold

Parallelism is optional and threshold-gated. The import sits behind `#[cfg(feature = "parallel")] use rayon::prelude::*`, and `score_deltas_batch` dispatches to `par_iter()` only when `parallel` is requested **and** the batch has at least 256 variants — below that, thread-pool coordination would cost more than the work itself, so a sequential iterator runs instead. A `let _ = parallel;` keeps the function signature identical when the feature is compiled out. Safety-wise, rayon tasks share the entire `WtState` as an immutable `&self`; since every field is plain data (`String`, `Vec<f64>`, `usize`, `[f64; 20]`), the type is auto-`Send + Sync` and needs no locks — data races are impossible by the type system, not by discipline. At the Python boundary, the batch entry points release the GIL via `py.detach(...)` around the same batch scorer, letting multiple Python threads drive the pool; the binding mechanics belong to [PyO3 Zero-Copy Bindings](14-pyo3-zero-copy-bindings).

Sources: [scorer.rs](rust/src/scorer.rs#L15-L16), [scorer.rs](rust/src/scorer.rs#L1100-L1111), [lib.rs](rust/src/lib.rs#L76-L136)

## Build Profile and Feature Architecture

The release profile is tuned for scalar-heavy numeric code: `opt-level = 3` for maximum optimization, `lto = "thin"` so rayon and pyo3 glue code can inline across crate boundaries, and `codegen-units = 1` so the whole crate is one codegen unit — trading compile time for better inlining of the small, hot delta functions (which additionally carry explicit `#[inline]` hints on `softplus_scalar`, `lse2`, `lse3`). Feature flags decouple consumers: `parallel` (with `rayon`) is on by default, while `python`, `extension-module`, and `abi3-py39` are opt-in so pure-Rust builds never link `libpython`. The dual `crate-type = ["cdylib", "rlib"]` means a single source tree serves both the Python extension module and native Rust/binary consumers.

Sources: [Cargo.toml](rust/Cargo.toml#L23-L46), [Cargo.toml](rust/Cargo.toml#L4-L5), [scorer.rs](rust/src/scorer.rs#L133-L154)

| Configuration | Value | Rationale |
|---|---|---|
| `opt-level` | `3` | Maximize scalar optimization of numeric loops |
| `lto` | `"thin"` | Cross-crate inlining of dependency glue |
| `codegen-units` | `1` | Whole-crate codegen; stronger inlining |
| `edition` / `rust-version` | 2021 / 1.85 | Modern language features, pinned MSRV |
| `crate-type` | `cdylib` + `rlib` | One build for Python extension and Rust consumers |
| `default` features | `parallel` | rayon batch parallelism on by default |
| `python` / `extension-module` / `abi3-py39` | optional | Pure-Rust builds avoid linking libpython |

Sources: [Cargo.toml](rust/Cargo.toml#L31-L46)

## Pattern Ledger: The Safe Idiom versus the Unsafe Alternative

The final comparison consolidates the recurring patterns, contrasting each safe-Rust choice with the unsafe technique it replaces and why the safe version wins in this workload:

| Safe-Rust idiom (as implemented) | Typical `unsafe` alternative | Why the safe idiom wins here |
|---|---|---|
| Const `[f64; 20]` tables, indices validated to `0..20` | Raw-pointer table indexing | Cache-resident static data; compiler-checkable indices; zero runtime cost |
| Stack `[f64; 32]` + heap `Vec` fallback | `alloca` / uninitialized buffers | Allocator-free default path with statically verified initialization |
| Prefix sums + precomputed `lo/hi` bounds (`saturating_sub`) | Nested window loops or branchy bounds | O(1) window sums, branch-free residue sweeps |
| Linear dedup + `sort_unstable_by_key` clusters | `HashMap` grouping | No hashing overhead for tiny `m`; sequential, cache-friendly spans |
| `abs_diff` / checked iteration in distance terms | Wrapping pointer arithmetic | No overflow UB, identical codegen cost |
| `Result<Self, String>` constructors | Panics or sentinel values mid-loop | Errors paid once at the boundary; hot loops branch only on physics |
| `&self` + rayon `par_iter` | Mutex-guarded shared state or manual threads | Auto `Send + Sync` plain data; races impossible by typing |

Sources: [scales.rs](rust/src/scales.rs#L8-L15), [scorer.rs](rust/src/scorer.rs#L629-L652), [scorer.rs](rust/src/scorer.rs#L347-L373), [scorer.rs](rust/src/scorer.rs#L762-L787), [scorer.rs](rust/src/scorer.rs#L1100-L1111)

## Scope Boundaries and Where to Go Next

This page deliberately stops at the performance-design layer. The statistical-mechanical derivation of the channels and macrostates lives in [Macrostate Potentials and Boltzmann Weights](9-macrostate-potentials-and-boltzmann-weigths) and [Incremental Mutation Scoring Algorithm](10-incremental-mutation-scoring-algorithm); the memory-exhaustive Python↔Rust data bridge is detailed in [PyO3 Zero-Copy Bindings](14-pyo3-zero-copy-bindings); the Langevin dynamics and FEP modules (`calvados2.rs`, `fusion.rs`), which enforce the same `forbid(unsafe_code)` regime per the crate docs, are covered in [CALVADOS-2 Langevin Dynamics](15-calvados-2-langevin-dynamics), [Zwanzig Free-Energy Perturbation](16-zwanzig-free-energy-perturbation), and [Deterministic PRNG Design](17-deterministic-prng-design). To see the `< 1e-12` parity claim put to the test, continue to [Cross-Language Parity Testing](20-cross-language-parity-testing); for the system-level context of where this crate sits, return to [Architecture Overview](6-architecture-overview).
