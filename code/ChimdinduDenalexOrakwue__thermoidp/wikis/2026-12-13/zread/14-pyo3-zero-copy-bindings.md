

This page documents the foreign-function boundary between the pure-Python `thermoidp` package and the native Rust extension module `thermoidp_rs`. It covers the architectural contract that the crate header calls "zero-copy GIL-releasing PyO3 bindings": borrowed string inputs at the FFI edge, dict-free raw numeric returns for the hot batch path, and GIL-released execution that lets rayon use every core while Python threads stay responsive. The analysis stays strictly at the binding layer — the internal scoring math belongs to [Incremental Mutation Scoring Algorithm](10-incremental-mutation-scoring-algorithm) and the parallelism strategy belongs to [Safe Rust Performance Design](13-safe-rust-performance-design).

Sources: [lib.rs](/rust/src/lib.rs#L1-L7)

## Boundary Architecture Overview

The binding layer is deliberately thin. A single `#[cfg(feature = "python")]` module (`py_bindings`) inside `rust/src/lib.rs` wraps the four computational modules (`scales`, `scorer`, `calvados2`, `fusion`) and re-exports them as 11 PyO3 functions under the module name `thermoidp_rs`. Nothing in the binding layer reimplements physics: every `#[pyfunction]` is an argument-validation, GIL-management, and result-materialization shim around a public Rust API. On the Python side, both `core.py` and `fusion.py` attempt `import thermoidp_rs` inside `try/except ImportError` and degrade to pure-Python (or NumPy) fallbacks when the wheel is absent — the extension is strictly optional, with zero required runtime dependencies declared anywhere in the packaging.

```mermaid
flowchart LR
    subgraph Python["Python package (src/thermoidp)"]
        CORE["core.py\nThermoIDPPredictor"]
        FUS["fusion.py"]
    end
    subgraph FFI["Optional FFI boundary"]
        HOOK["try: import thermoidp_rs\nexcept ImportError: fallback"]
    end
    subgraph Rust["thermoidp_rs (cdylib + rlib)"]
        PYB["py_bindings module\n11 × #[pyfunction]"]
        SCORER["scorer.rs\n#![forbid(unsafe_code)]"]
        SCALES["scales.rs\n#![forbid(unsafe_code)]"]
        CALV["calvados2.rs\n#![forbid(unsafe_code)]"]
        FUSR["fusion.rs\n#![forbid(unsafe_code)]"]
    end
    CORE --> HOOK --> PYB
    FUS --> HOOK
    PYB --> SCORER
    PYB --> SCALES
    PYB --> CALV
    PYB --> FUSR
```

This one-way dependency — bindings depend on core, never the reverse — is what makes the dual `crate-type = ["cdylib", "rlib"]` build work: pure-Rust consumers link the `rlib` and see only the core modules, while maturin builds the `cdylib` with the `extension-module` feature to produce the importable Python extension.

Sources: [lib.rs](/rust/src/lib.rs#L14-L23), [Cargo.toml](/rust/Cargo.toml#L23-L25), [core.py](/src/thermoidp/core.py#L55-L61), [fusion.py](/src/thermoidp/fusion.py#L27-L30)

## What "Zero-Copy" Means Here — Precisely

The crate docstring promises "zero-copy GIL-releasing PyO3 bindings," and it is worth decomposing that claim into its three verifiable mechanisms, because the crate conspicuously does *not* use the `numpy` crate — there is no ndarray-buffer-view machinery anywhere in `Cargo.toml`. The realized design rests on borrowed string extraction, minimal-materialization tuple returns, and GIL release.

| Mechanism | Where | Data-flow semantics | Rationale |
|---|---|---|---|
| Borrowed `&str` arguments | `wt_seq: &str` in `score_mutation`, `evaluate_wt`, `simulate_calvados2_rg` | PyO3 extracts `&str` as a view over the Python string's internal UTF-8 buffer — no sequence copy while the GIL is held | Sequences are the largest per-call payload (100s–1000s of residues); validation/parsing reads them in place |
| Raw tuple return path | `score_deltas_idx` → `(Vec<f64>, Vec<(f64, f64, f64, f64, f64)>)` | Fixed-shape numeric payload; zero per-variant Python object construction beyond bare tuples | Bypasses the 20-key `PyDict` build of `variant_score_to_pydict` for million-variant DMS batches |
| GIL-released execution | `py.detach(move \|..\|)` around all long-running work | Native thread pool executes without holding the GIL; Python threads remain schedulable | Rayon parallelism on all cores + responsive interpreter during 200k-step Langevin runs |
| Explicit owned copy at detach | `wt_seq.to_string()` before `py.detach` | One deliberate UTF-8 copy to obtain `'static` data | Detached closures cannot borrow GIL-protected objects — a soundness invariant, not waste |

The fourth row is the honest caveat: every function that releases the GIL first converts its borrowed `&str` into an owned `String` (`lib.rs#L89`, `L120`, `L274`, `L334`, `L383`). Zero-copy applies to the GIL-held boundary and to output materialization; crossing into detached, parallel code necessarily transfers ownership because Rust cannot prove a borrowed reference outlives the detached region.

> [!TIP]
> The `to_string()` before `py.detach()` is not a missed optimization — `Python::detach` requires `'static` closures, and a `&str` borrowed from a Python object is only valid while the GIL token lives. Any "optimization" that smuggled a borrowed reference into detached code would be undefined behavior under interpreter shutdown.

Sources: [lib.rs](/rust/src/lib.rs#L5-L7), [lib.rs](/rust/src/lib.rs#L77-L106), [lib.rs](/rust/src/lib.rs#L138-L209), [Cargo.toml](/rust/Cargo.toml#L38-L40)

## The GIL-Release Pattern: `py.detach`

Every expensive binding follows one identical three-phase template: (1) validate and convert configuration *while holding the GIL*, using borrowed views where possible; (2) move owned data into a closure and hand it to `py.detach`, which releases the GIL for the duration of the call; (3) re-acquire the GIL and materialize Python objects from the plain Rust results. `score_mutations` is the canonical instance:

```mermaid
flowchart TD
    A["pyfunction score_mutations(wt_seq: &str, mutations: Vec&lt;String&gt;, ...)"] --> B["Phase 1 — GIL held:\nScoringMode::parse(mode) validates mode string"]
    B --> C["wt_owned = wt_seq.to_string()\nborrowed view → owned 'static String"]
    C --> D["Phase 2 — py.detach(move \|..\|):\nGIL RELEASED → scorer::score_mutations_batch\nrayon parallel across mutations"]
    D --> E["Phase 3 — GIL reacquired:\nvariant_score_to_pydict per result\nVec&lt;Bound&lt;PyDict&gt;&gt; returned"]
```

The same skeleton recurs in `score_all_singles` (`lib.rs#L121-L131`), `score_deltas_idx` (`lib.rs#L203-L208`), `fuse_plm_scores` (`lib.rs#L276-L279`), `fuse_af2_gated` (`lib.rs#L301-L314`), and both CALVADOS-2 entry points (`lib.rs#L335-L348`, `lib.rs#L384-L398`). Note the configuration-string conversions in `fuse_plm_scores`: `standardize.to_string()` and `sign_mode.to_string()` are hoisted above the detach precisely because tiny enum-selector strings must become owned before crossing the boundary — the pattern is applied uniformly, without special cases.

Sources: [lib.rs](/rust/src/lib.rs#L77-L106), [lib.rs](/rust/src/lib.rs#L263-L316), [lib.rs](/rust/src/lib.rs#L318-L363)

## Raw Accelerator Path: `score_deltas_idx`

`score_deltas_idx` is the purpose-built hot path, documented as the "Fast raw accelerator returning `(wt_v[5], dM[N][5])` for `thermoidp` backend hooks." Its contract is engineered around the observation that, at ProteinGym scale (~2.47M variants), the dominant FFI cost is not the arithmetic but the materialization of twenty Python floats per dict, times millions. The high-level `score_mutations` binding retains the full dict interface for interactive use, while backend hooks consume the tuple pair:

| Design decision | Implementation | Payoff |
|---|---|---|
| Flexible mutation spec input | `#[derive(FromPyObject)] enum AaTarget { Str(String), Idx(usize) }` | Callers pass either `"E22G"`-style letter targets or integer indices `0..20` in the same `Vec<Vec<(usize, AaTarget)>>` shape |
| GIL-side validation | Position bounds check (`pos >= seq_len`), single-letter check, `aa_to_idx` mapping, index range check `idx >= 20` | All user-input errors raise `PyValueError` with precise messages *before* any GIL release |
| One `WtState` per call | `WtState::new(wt_seq, cfg)` built once, then `py.detach(move \|\| st.score_deltas_batch(&specs_idx, parallel))` | The O(L) wild-type precomutation amortizes across the whole batch under released GIL |
| Fixed-shape output | `(wt_v: Vec<f64>, deltas: Vec<(f64, f64, f64, f64, f64)>)` — exactly 5 floats each | Python side unpacks with flat comprehensions; no keys, no dicts, no per-variant attribute lookups |

The 5-slot payload layout is stable across the entire codebase: `[ΔΦ_dry_β, ΔΦ_int_β, ΔΦ_mix_β, ΔΦ_amph_α, Δ(−G_core_elec)]`, matching `wt_v: [f64; 5]` inside `WtState` and the tuple order the Python fallback chain reassembles.

> [!TIP]
> The Python side guards the call with `hasattr(_thermoidp_rs, "score_deltas_idx")` rather than assuming it exists — an installed wheel built from an older tag silently falls back to the dict-returning `score_mutations` path. This duck-typed tiering is also exactly why `tests/test_rust_hook.py` can substitute a `SimpleNamespace` fake for the extension and exercise the full dispatch logic without a Rust toolchain.

Sources: [lib.rs](/rust/src/lib.rs#L25-L29), [lib.rs](/rust/src/lib.rs#L138-L209), [scorer.rs](/rust/src/scorer.rs#L237-L262), [core.py](/src/thermoidp/core.py#L1092-L1098), [test_rust_hook.py](/tests/test_rust_hook.py#L50-L58)

## Python-Side Dispatch Contract

The extension never decides alone whether it runs. `ThermoIDPPredictor` gates the native path through `_can_use_rust()`, which requires the module to be importable (`HAS_RUST`), the backend to be `"auto"` or `"rust"`, *and* `_is_default_physics` to hold — if a caller overrides any physics parameter (window sizes, offsets, beta mode), the Rust path is refused because the compiled defaults would silently diverge from the requested configuration. The full dispatch in `score_variants_raw` then forms a four-tier fallback chain:

```mermaid
flowchart TD
    A["score_variants_raw(wt_seq, mut_specs)"] --> B{"_can_use_rust()\nAND hasattr score_deltas_idx"}
    B -- yes --> C["Tier 1: _thermoidp_rs.score_deltas_idx\nraw (wt_v, 5-tuples) — minimal materialization"]
    B -- no --> D{"_can_use_rust()\nAND hasattr score_mutations"}
    D -- yes --> E["Tier 2: score_mutations\nper-variant dicts, unpack 5 channels"]
    D -- no --> F{"NumPy available AND\n(backend=='numpy' OR n >= 64)"}
    F -- yes --> G["Tier 3: NumpyEngine.score_deltas"]
    F -- no --> H["Tier 4: pure-Python\n_eval_single_pure / _eval_multi_pure"]
```

The same optional-import and duck-typing contract exists in `fusion.py` for `fuse_plm_scores` and `fuse_af2_gated`, and `tests/test_rust_hook.py` verifies both directions: a missing module raises an actionable `ImportError` mentioning the `thermoidp[fast]` / `thermoidp[cg]` extras, while a monkeypatched `SimpleNamespace` proves the hook dispatches exactly once and matches pure-Python results to `< 1e-14`.

Sources: [core.py](/src/thermoidp/core.py#L1065-L1071), [core.py](/src/thermoidp/core.py#L1073-L1128), [fusion.py](/src/thermoidp/fusion.py#L27-L30), [test_rust_hook.py](/tests/test_rust_hook.py#L12-L19)

## ABI Stability and Packaging

The wheel is built by maturin with a feature stack that trades flexibility for binary portability. `abi3-py39` enables the stable Python ABI, so one compiled wheel serves every CPython from 3.9 through 3.13 (as the classifier list in `rust/pyproject.toml` declares), and `extension-module` prevents linking against `libpython` so the `.so` loads inside any interpreter. The declared Python-side dependency list is literally empty — `dependencies = []` — making `thermoidp_rs` a drop-in accelerator with no transitive wheel burden.

| Feature flag | Unlocks | Composability |
|---|---|---|
| `python` (optional dep: pyo3 0.30) | The `py_bindings` module and PyO3 types | Root-level `forbid(unsafe_code)` is lifted only while this is on |
| `parallel` (default; rayon 1.12) | Data-parallel batch scoring, exported as `HAS_RAYON = true` | Composable with `python` |
| `extension-module` | `pyo3/extension-module` — no `libpython` link for cdylib builds | Implies `python` |
| `abi3-py39` | Stable ABI 3.9+ — single wheel across CPython 3.9–3.13 | Implies `python` |

Release-profile settings (`opt-level = 3`, thin LTO, `codegen-units = 1`) and `strip = true` in the maturin section round out a packaging story optimized for a small, fast, dependency-free binary.

Sources: [Cargo.toml](/rust/Cargo.toml#L23-L46), [pyproject.toml](/rust/pyproject.toml#L41), [pyproject.toml](/rust/pyproject.toml#L48-L53), [lib.rs](/rust/src/lib.rs#L460-L461)

## Exposed Module Surface

The `#[pymodule]` registration is the complete, exhaustive API surface — eleven functions plus two module attributes (`__version__` from the crate version, `HAS_RAYON` from compile-time feature detection). The table maps each export to its GIL behavior, which is the binding layer's primary performance lever:

| Function | Signature core | GIL | Return shape |
|---|---|---|---|
| `score_mutation` | `(wt_seq: &str, mutant: &str, mode, offset, validate_wt)` | held | dict, 20 keys |
| `score_mutations` | `(wt_seq, mutations: Vec<String>, mode, offset, validate_wt, parallel)` | **detached** | list of dicts |
| `score_all_singles` | `(wt_seq, mode, offset, include_synonymous, parallel)` | **detached** | list of dicts |
| `score_deltas_idx` | `(wt_seq, mut_specs: Vec<Vec<(usize, AaTarget)>>, k_b, k_a, hb_offset, l_s, stack_mult, beta_mode, parallel)` | **detached** | `(Vec<f64>, Vec<(f64;5)>)` |
| `evaluate_wt` | `(wt_seq: &str, k_b, k_a, hb_offset, l_s, t_macro, stack_mult, beta_mode)` | held | dict, 9 keys |
| `zscore` | `(values: Vec<f64>)` | held | `Vec<f64>` |
| `spearman_correlation` | `(x: Vec<f64>, y: Vec<f64>)` | held | `f64` |
| `fuse_plm_scores` | `(plm: Vec<f64>, thermo: Vec<f64>, weight, standardize, sign_mode)` | **detached** | `Vec<f64>` |
| `fuse_af2_gated` | `(plm, thermo, plddt: Vec<Option<f64>>, alpha, cutoff, scale, sign_mode, gate_mode, ...)` | **detached** | `Vec<f64>` |
| `simulate_calvados2_rg` | `(seq: &str, temp_k, ionic_m, ph, n_eq, n_prod, stride, n_replicas, seed)` | **detached** | dict, 10 keys |
| `simulate_calvados2_fep` | `(wt_seq, mutations, temp_k, ionic_m, ph, offset, n_eq, n_prod, stride, n_replicas, seed)` | **detached** | dict, 12 keys |

The held-GIL functions are exactly the O(n)-or-cheaper ones where release overhead would dominate; everything with iterative or Monte-Carlo cost detaches. `Vec<Option<f64>>` for pLDDT encodes missing confidence values as `None` rather than sentinel floats, so the FFI carries missingness explicitly.

Sources: [lib.rs](/rust/src/lib.rs#L458-L474), [lib.rs](/rust/src/lib.rs#L282-L298), [lib.rs](/rust/src/lib.rs#L319-L333)

## Safety Invariants at the Boundary

The safety story is layered rather than blanket. At the crate root, `#![cfg_attr(not(feature = "python"), forbid(unsafe_code))]` permits `unsafe` only when the PyO3 feature is compiled in — the concession exists purely because binding macros may expand to unsafe internals. The four computational modules each carry their own *unconditional* `#![forbid(unsafe_code)]` on line 1, and an inspection of all 476 lines of the binding module confirms the concession is never even exercised: zero handwritten `unsafe` blocks exist anywhere in the crate. The boundary is therefore safe-Rust end to end; all memory-safety reasoning is delegated to PyO3's audited abstraction layer.

| Layer | Directive | Effect |
|---|---|---|
| Crate root (`lib.rs#L1`) | `cfg_attr(not(feature = "python"), forbid(unsafe_code))` | Unsafe possible only in Python-binding builds |
| `scales.rs`, `scorer.rs`, `fusion.rs`, `calvados2.rs` | `#![forbid(unsafe_code)]` (unconditional, line 1 each) | Computational core can never contain unsafe, in any build |
| `py_bindings` module | No handwritten `unsafe` | FFI entry points composed entirely from safe PyO3 APIs |

This layering complements the performance design covered in [Safe Rust Performance Design](13-safe-rust-performance-design) and underwrites the numerical-parity guarantee verified in [Cross-Language Parity Testing](20-cross-language-parity-testing): with no unsafe and shared test vectors, the Rust path is held to `< 1e-14` agreement with the reference Python engine (`test_rust_hook.py#L61-L62`).

Sources: [lib.rs](/rust/src/lib.rs#L1-L7), [scorer.rs](/rust/src/scorer.rs#L1-L7), [scales.rs](/rust/src/scales.rs#L1-L6), [fusion.rs](/rust/src/fusion.rs#L1-L7), [calvados2.rs](/rust/src/calvados2.rs#L1-L12)

## Where to Go Next

The binding layer is the seam connecting three deeper subsystems. Continue downward into what runs behind `simulate_calvados2_rg` / `simulate_calvados2_fep` in [CALVADOS-2 Langevin Dynamics](15-calvados-2-langevin-dynamics), the FEP reweighting math in [Zwanzig Free-Energy Perturbation](16-zwanzig-free-energy-perturbation), and the reproducibility contract of the `seed` parameter in [Deterministic PRNG Design](17-deterministic-prng-design). To understand what the `(wt_v, dM)` payload means physically, read [Macrostate Potentials and Boltzmann Weights](9-macrostate-potentials-and-boltzmann-weights); for the Python and TypeScript engines that mirror this API contract, see [Optional NumPy Backend](21-optional-numpy-backend) and [TypeScript Engine Parity](18-typescript-engine-parity).
