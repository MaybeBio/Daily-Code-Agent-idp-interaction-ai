

ThermoIDP's Python engine ships with a strict contract: **zero required third-party dependencies**, yet it can still score *millions of DMS variants in seconds on CPU* when NumPy happens to be installed. This page explains how the optional NumPy backend is wired in — the lazy-import mechanism, the `backend` selection semantics on `ThermoIDPPredictor`, the vectorized `NumpyEngine` internals, and the machine-precision parity tests that guarantee both backends produce identical results.

Sources: [core.py](/src/thermoidp/core.py#L1-L10), [_numpy_backend.py](/src/thermoidp/_numpy_backend.py#L1-L6)

## Zero Dependencies by Design

The package metadata makes the constraint explicit: the `[project]` table declares `dependencies = []`, meaning a bare `pip install thermoidp` pulls in nothing beyond the Python standard library. NumPy appears only under `[project.optional-dependencies]` as the `numpy` extra (`numpy>=1.22`), alongside `dev` (pytest + numpy for testing) and `fast`/`cg` (the Rust accelerator `thermoidp-rs`). This design ensures the package installs and runs on constrained environments — air-gapped clusters, minimal containers, or exotic platforms without NumPy wheels — while the same code automatically accelerates when richer environments are detected.

Sources: [pyproject.toml](/pyproject.toml#L41-L47)

| Install command | What you get | Third-party deps pulled in |
|---|---|---|
| `pip install thermoidp` | Full pure-Python scoring engine | None |
| `pip install 'thermoidp[numpy]'` | Vectorized batch acceleration | `numpy>=1.22` |
| `pip install 'thermoidp[fast]'` | Rust-accelerated deltas | `thermoidp-rs>=0.1.0` |
| `pip install 'thermoidp[dev]'` | Test suite tooling | `pytest>=7.0`, `numpy>=1.22` |

Sources: [pyproject.toml](/pyproject.toml#L43-L47)

## Lazy Import and the HAS_NUMPY Flag

The optional wiring lives at the top of `core.py` and follows a classic guard pattern: a `try/except` around `from ._numpy_backend import NumpyEngine` sets the module-level boolean `HAS_NUMPY`. If NumPy (or the backend module) is unavailable, the import failure is swallowed, `_NumpyEngine` is set to `None`, and `HAS_NUMPY` becomes `False` — the rest of the engine never notices. The identical pattern handles the optional Rust binding (`HAS_RUST`). Both flags are re-exported through the package's public API, so callers can introspect the environment at runtime:

```python
import thermoidp
print(thermoidp.HAS_NUMPY)  # True only if numpy is importable
```

The `_numpy_backend.py` module itself is never imported eagerly by package startup — its docstring states it is "loaded lazily only when NumPy is available", and the `try/except` in `core.py` is the only import site.

Sources: [core.py](/src/thermoidp/core.py#L47-L61), [\_\_init\_\_.py](/src/thermoidp/__init__.py#L5-L23), [_numpy_backend.py](/src/thermoidp/_numpy_backend.py#L1-L6)

```mermaid
flowchart TD
    A["import thermoidp"] --> B{"try: from ._numpy_backend<br/>import NumpyEngine"}
    B -- "numpy present" --> C["HAS_NUMPY = True<br/>_NumpyEngine = NumpyEngine"]
    B -- "any Exception" --> D["HAS_NUMPY = False<br/>_NumpyEngine = None"]
    C --> E["Predictor can use<br/>vectorized batch paths"]
    D --> F["Pure stdlib engine<br/>used for everything"]
    E --> G["Public flag: thermoidp.HAS_NUMPY"]
    F --> G
```

Sources: [core.py](/src/thermoidp/core.py#L47-L53)

## Backend Selection on ThermoIDPPredictor

The `ThermoIDPPredictor` constructor exposes a `backend` parameter with four values — `"auto"` (default), `"pure"`, `"numpy"`, and `"rust"` — and rejects anything else with a `ValueError`. Selection semantics are fail-fast: requesting `backend="numpy"` when NumPy is absent raises an `ImportError` immediately at construction, and requesting `backend="rust"` without `thermoidp-rs` raises an `ImportError` that includes the install hint (`pip install 'thermoidp[fast]'`). There is no silent downgrade when you explicitly ask for a backend — explicit requests are contracts.

With `backend="auto"` (or `"numpy"`), the constructor eagerly instantiates a `NumpyEngine` with the exact physics parameters (`k_b`, `k_a`, `hb_offset`, `l_s`, `stack_mult`, `beta_mode`) so both backends share one source of truth for the channel energies. The engine is only constructed when `HAS_NUMPY` is true *and* the backend is not explicitly `"pure"` or `"rust"`.

Sources: [core.py](/src/thermoidp/core.py#L437-L476), [core.py](/src/thermoidp/core.py#L503-L514)

| `backend=` | NumPy installed? | Behavior |
|---|---|---|
| `"auto"` | Yes | NumPy engine available; Rust takes priority for default physics; pure path as fallback |
| `"auto"` | No | Pure stdlib engine only — fully functional |
| `"numpy"` | Yes | Vectorized `NumpyEngine` constructed |
| `"numpy"` | No | `ImportError` raised at construction |
| `"pure"` | Yes or No | NumPy engine deliberately skipped; stdlib path enforced |
| `"rust"` | — | Requires `thermoidp-rs`; skips NumPy engine |

Sources: [core.py](/src/thermoidp/core.py#L458-L466), [core.py](/src/thermoidp/core.py#L512)

## Dispatch Order in score_variants_raw

At scoring time, `score_variants_raw` walks a priority ladder rather than a hard switch. First, the private `_can_use_rust()` gate checks that the Rust module is importable, the backend is `"auto"`/`"rust"`, and the physics configuration matches the audited defaults — non-default physics silently drops to the Python paths. If Rust applies, `score_deltas_idx` produces the wild-type vector and delta matrix directly. Otherwise the prebuilt `NumpyEngine` (when present) evaluates the batch with vectorized NumPy kernels, and the pure-stdlib incremental engine remains the guaranteed fallback for every configuration. This ordering means installing NumPy never changes *results* — only throughput.

Sources: [core.py](/src/thermoidp/core.py#L1065-L1099), [core.py](/src/thermoidp/core.py#L478-L486)

```mermaid
flowchart TD
    S["score_variants_raw(wt_seq, mut_specs)"] --> R{"_can_use_rust()?<br/>HAS_RUST ∧ backend auto/rust<br/>∧ default physics"}
    R -- "yes" --> RS["thermoidp_rs.score_deltas_idx"]
    R -- "no" --> N{"NumpyEngine available?<br/>HAS_NUMPY ∧ backend not pure/rust"}
    N -- "yes" --> NP["NumpyEngine vectorized batch"]
    N -- "no" --> P["Pure stdlib incremental engine"]
    RS --> OUT["Identical score vectors<br/>< 1e-12 parity"]
    NP --> OUT
    P --> OUT
```

Sources: [core.py](/src/thermoidp/core.py#L1065-L1099)

## Inside the NumpyEngine

`NumpyEngine` mirrors the audited ProteinGym engine in vectorized form. Three implementation layers distinguish it from the pure backend:

**Table vectorization at import.** The 20-element chemistry scale tuples from `scales.py` (`TUP_WW_OCT`, `TUP_Q`, `TUP_DG_BETA`, …) are converted once into `float64` NumPy arrays (`ARR_*`), and the four per-residue channel energies (`g_dry_b`, `g_int_b`, `g_mix_b`, `g_hel_a`) are computed as array expressions in the constructor — algebraically identical to the tuple-based computations in `ThermoIDPPredictor.__init__`.

Sources: [_numpy_backend.py](/src/thermoidp/_numpy_backend.py#L31-L39), [_numpy_backend.py](/src/thermoidp/_numpy_backend.py#L61-L83)

**Vectorized wild-type precomputation.** `prepare_wt_state` reproduces the O(L) wild-type pipeline using whole-array operations: `np.arange` window bounds, `np.cumsum` prefix sums for charge and channel energies, an exponential-decay sweep for screened charge (`Q_scr`), trigonometric arrays for the 100°-per-residue amphipathic helix moment, and numerically-guarded elementwise `_softplus_np` (inputs clipped to `[-50, 30]`, bypassed above 30). It returns a state dictionary — `lo_b/hi_b` window bounds, prefix sums, softplus caches, `p_core`, `Q_scr`, scalar aggregates `A_wt`/`B_wt` — that downstream mutation kernels patch incrementally.

Sources: [_numpy_backend.py](/src/thermoidp/_numpy_backend.py#L42-L58), [_numpy_backend.py](/src/thermoidp/_numpy_backend.py#L85-L215)

**Batched single-mutant kernels.** `_eval_singles` processes *all* single mutants simultaneously: residue-substitution deltas (`dq`, `dg_*`) are gathered by array indexing, window-membership masks (`M_b`, `M_a`) encode which windows each mutated residue touches, and `np.einsum("bw,rw->br", …)` scatters window deltas onto affected residues in one call. Work is processed in chunks of 8192 variants to bound peak memory (`chunk = 8192`), with `np.clip`-based safe indexing and `np.where` masking preserving exact boundary semantics for edge windows. Multi-mutants fall to `_eval_multi_one`, which accumulates overlapping window contributions per variant using the same algebra as the pure path.

Sources: [_numpy_backend.py](/src/thermoidp/_numpy_backend.py#L217-L338), [_numpy_backend.py](/src/thermoidp/_numpy_backend.py#L272-L273), [_numpy_backend.py](/src/thermoidp/_numpy_backend.py#L304-L306)

> [!TIP]
> The parity guarantee is *architectural*, not accidental: both backends derive `g_dry_b`/`g_int_b`/`g_mix_b`/`g_hel_a` from the same `TUP_*` scale tuples in `scales.py`, use the same softplus clipping bounds (±30 bypass, −50 floor) and the same ±40 sigmoid clip, so the two implementations are algebraic twins of one specification rather than independently tuned estimators.

## Module Interaction Map

The backend sits at the third layer of a three-layer dependency chain. `scales.py` owns the published physical-chemistry tables; `core.py` owns the predictor API, backend selection, and the pure engine; `_numpy_backend.py` is a leaf module that depends only on `scales` and NumPy — it never imports `core`, avoiding any circular-import risk in the lazy `try/except` handshake. The test suite validates the full lattice: pure vs. brute-force O(L²), pure vs. NumPy, and short-sequence edge cases.

Sources: [core.py](/src/thermoidp/core.py#L47-L53), [_numpy_backend.py](/src/thermoidp/_numpy_backend.py#L15-L29)

```mermaid
flowchart LR
    subgraph "Layer 1 — Data"
        SC["scales.py<br/>TUP_* chemistry tables<br/>(pure tuples)"]
    end
    subgraph "Layer 2 — Engines"
        CORE["core.py<br/>ThermoIDPPredictor<br/>backend selection + pure engine"]
        NP["_numpy_backend.py<br/>NumpyEngine<br/>(vectorized kernels)"]
        RUST["thermoidp_rs (optional)<br/>Rust accelerator"]
    end
    subgraph "Layer 3 — Verification"
        T20["test_parity.py<br/>brute-force oracle O(L²)<br/>pure↔numpy↔rust parity"]
    end
    SC --> CORE
    SC --> NP
    CORE -- "lazy try/except import" --> NP
    CORE -- "optional import" --> RUST
    T20 --> CORE
    T20 --> NP
```

Sources: [_numpy_backend.py](/src/thermoidp/_numpy_backend.py#L15-L29), [core.py](/src/thermoidp/core.py#L47-L61)

## Machine-Precision Parity Verification

The claim "optional, never different" is enforced by `tests/test_parity.py`. The oracle is an *independent, unoptimized O(L²) brute-force evaluator written in pure Python* — it recomputes screened charges by direct double loops, window sums by slicing, and softplus by scalar branches, sharing no code with either production engine. Three tests cover the lattice:

1. **Pure vs. brute force** — every preset protein plus ~25 random mutants (depths 1–6), all five macrostate channels and the additive score matched to `< 1e-12`.
2. **Short-sequence edge cases** — sequences shorter than `k_b=13`/`k_a=11` (`"KLVFF"`, `"DAEFRHDSGY"`, …) validated against the same oracle, confirming clipped-window math agrees.
3. **Pure vs. NumPy** — the dedicated `test_pure_vs_numpy_backend_parity` constructs `ThermoIDPPredictor(backend="pure")` and `backend="numpy"`, runs all-preset single mutants *plus* ≥ 30 multi-mutants per preset (explicitly "to exercise both vectorized fast paths"), and asserts `< 1e-12` agreement across nine output fields.

Crucially, the NumPy parity test **gracefully skips** when `HAS_NUMPY` is false (`if not HAS_NUMPY: return`), so the suite passes on dependency-free environments while still proving parity wherever NumPy exists — mirroring the optional-dependency philosophy end to end.

Sources: [test_parity.py](/tests/test_parity.py#L22-L85), [test_parity.py](/tests/test_parity.py#L88-L142), [test_parity.py](/tests/test_parity.py#L145-L180)

| Verified property | Backends compared | Tolerance | Guard when NumPy missing |
|---|---|---|---|
| Macrostate deltas vs. O(L²) oracle | pure ↔ brute force | < 1e-12 | Not needed (pure always present) |
| Short sequences (< k windows) | pure ↔ brute force | < 1e-12 | Not needed |
| All 9 score fields, all presets, singles + multis | pure ↔ numpy | < 1e-12 | Test returns early |

Sources: [test_parity.py](/tests/test_parity.py#L147-L148), [test_parity.py](/tests/test_parity.py#L167-L179)

## Backend Trade-off Summary

For an intermediate developer deciding how to deploy, the decision reduces to environment constraints versus batch size. The pure backend is the universal floor; NumPy multiplies throughput on large variant libraries; Rust adds compiled-kernel speed but only for the audited default physics.

| Dimension | `pure` (stdlib) | `numpy` (optional) | `rust` (optional, see [Safe Rust Performance Design](13-safe-rust-performance-design)) |
|---|---|---|---|
| Install footprint | Zero deps | `numpy>=1.22` | Compiled wheel `thermoidp-rs` |
| Batch throughput | Baseline incremental O(m·k) | Vectorized, chunked 8192, "millions of variants in seconds" | Fastest compiled path |
| Custom physics params | Full support | Full support | Only default physics (`_is_default_physics` gate) |
| Fallback behavior | Always available | `ImportError` if explicitly requested without NumPy | `ImportError` with install hint |
| Result parity | Reference | < 1e-12 vs. pure | < 1e-12 vs. pure |

Sources: [_numpy_backend.py](/src/thermoidp/_numpy_backend.py#L1-L6), [_numpy_backend.py](/src/thermoidp/_numpy_backend.py#L272-L273), [core.py](/src/thermoidp/core.py#L1065-L1071), [core.py](/src/thermoidp/core.py#L460-L466)

> [!TIP]
> For DMS-scale workloads the recommended setup is `pip install 'thermoidp[numpy]'` with the default `backend="auto"`: you keep a dependency-free install path for reproducibility environments while getting the vectorized singles/multis kernels automatically whenever NumPy is present — and `thermoidp.HAS_NUMPY` lets CI assert which code path actually ran.

## Where to Go Next

This page closes the quality-and-evaluation block on runtime flexibility. To understand what the NumPy kernels actually compute, read [Additive Energy Channels](8-additive-energy-channels) and [Macrostate Potentials and Boltzmann Weights](9-macrostate-potentials-and-boltzmann-weights); for the compiled sibling of this backend, see [PyO3 Zero-Copy Bindings](14-pyo3-zero-copy-bindings); for how parity testing generalizes across the Python/Rust/TypeScript triple, continue to [Cross-Language Parity Testing](20-cross-language-parity-testing), then see these scores applied in [ProteinGym Benchmark Methodology](22-proteingym-benchmark-methodology).
