

ThermoIDP is a zero-dependency protein variant-effect predictor built around one algorithm expressed in three programming languages: a **pure-Python reference engine**, an optional **Rust accelerator** with PyO3 bindings, and a **TypeScript browser port**. This page maps the repository's architecture — how the packages relate, how backend selection works, and how numerical parity (< 1e-12) across languages is enforced as a first-class design invariant. Deep algorithmic detail is intentionally deferred to the Deep Dive pages linked at the end.

![ThermoIDP Disordered-Protein Clumping Physics & Zero-Shot AI Fusion](https://github.com/ChimdinduDenalexOrakwue/thermoidp/blob/main/docs/figures/thermoidp_hero.svg?raw=true)

## Design Philosophy: One Algorithm, Three Runtimes

The repository's central architectural decision is to replicate the exact scoring engine in Python, Rust, and TypeScript rather than binding a single implementation everywhere. Each runtime serves a distinct deployment constraint: Python is the canonical audited reference and PyPI package, Rust provides native-speed batch scoring plus a 3D coarse-grained simulator (CALVADOS-2), and TypeScript runs the identical computation 100% client-side in under 2 ms for the web app at thermoidp.com. All three implement the same `O(L)` wild-type precomputation plus `O(m·k + m²)` incremental variant update and target `< 1e-12` floating-point agreement with the reference.

Sources: [README.md](README.md#L83-L99), [core.py](src/thermoidp/core.py#L1-L10), [thermoidp.ts](web/src/engine/thermoidp.ts#L1-L16)

## System Topology

The three engines converge on the same chemistry constants and are locked together by a parity-test pyramid. Consumers (CLI, Python API, web UI) either talk to the Python facade — which internally dispatches to pure-Python, NumPy, or Rust — or directly to the TypeScript engine in the browser:

```mermaid
flowchart TB
    subgraph Consumers["Consumers"]
        CLI["thermoidp CLI<br/>(score / fuse / presets)"]
        SDK["Python SDK<br/>score_mutations / fuse_af2_gated"]
        WEBUI["React Web App<br/>(thermoidp.com)"]
    end

    subgraph PyFacade["Python Facade (src/thermoidp)"]
        CORE["core.py<br/>ThermoIDPPredictor"]
        FUSION["fusion.py<br/>fuse_plm_scores / fuse_af2_gated"]
        PRESETS["presets.py<br/>PRESETS registry"]
        SCALES["scales.py<br/>published chemistry tables"]
    end

    subgraph Backends["Execution Backends"]
        PURE["Pure Python<br/>(stdlib only)"]
        NUMPY["_numpy_backend.py<br/>(optional)"]
        RUST["thermoidp-rs<br/>(PyO3, rayon)"]
        TS["engine/thermoidp.ts<br/>(browser, no server)"]
    end

    CLI --> CORE
    SDK --> CORE
    SDK --> FUSION
    CLI --> PRESETS
    CORE --> SCALES
    CORE --> PURE
    CORE --> NUMPY
    CORE -->|"thermoidp_rs import"| RUST
    WEBUI --> TS
    TS -.->|"scales copied"| SCALES

    PARITY["tests/test_parity.py<br/>+ web/scripts/test_parity.ts<br/>O(L²) brute-force oracle"]
    PURE & NUMPY & RUST & TS -.->|"&lt; 1e-12"| PARITY
```

Sources: [cli.py](src/thermoidp/cli.py#L1-L7), [__init__.py](src/thermoidp/__init__.py#L13-L33), [test_parity.py](tests/test_parity.py#L1-L19)

## Project Structure Map

The repository separates each language into an independent, self-contained subtree with its own packaging metadata, so the Python wheel, the Rust wheel (`thermoidp-rs`), and the static web bundle build and version independently:

```
thermoidp/
├── src/thermoidp/          # Python reference package (pure stdlib)
│   ├── core.py             # ThermoIDPPredictor, scoring modes, backend dispatch
│   ├── scales.py           # Published chemistry tables (1978–1999 + CALVADOS-2)
│   ├── fusion.py           # Zero-shot pLM fusion + AF2 pLDDT gating
│   ├── presets.py          # Amyloid/IDP preset registry
│   ├── _numpy_backend.py   # Optional vectorized acceleration
│   └── cli.py              # argparse CLI: score / fuse / presets
├── rust/                   # thermoidp-rs crate (maturin → PyPI)
│   └── src/
│       ├── scorer.rs       # Exact port of the scoring engine
│       ├── scales.rs       # Chemistry tables (Rust mirror)
│       ├── calvados2.rs    # Coarse-grained Langevin MD simulation
│       ├── fusion.rs       # Fusion rules (Rust mirror)
│       └── lib.rs          # PyO3 bindings behind cfg(feature = "python")
├── web/                    # Vite + React + TypeScript SPA
│   └── src/
│       ├── engine/         # thermoidp.ts: exact client-side engine port
│       └── components/     # Visualization React components
├── tests/                  # Parity, API, fusion, scales, rust-hook tests
└── scripts/                # Benchmark CI computation scripts
```

Sources: [README.md](README.md#L128-L135), [pyproject.toml](pyproject.toml#L8-L31), [rust/pyproject.toml](rust/pyproject.toml#L8-L29)

## The Python Core Package

The facade package exposes a deliberately small API surface defined in `__init__.py`: the `ThermoIDPPredictor` class and its functional wrappers (`score_mutations`, `scan_single_mutants`, `score_dms_csv`), the fusion pair (`fuse_plm_scores`, `fuse_af2_gated`), the `PRESETS` registry, and the raw chemistry scale tables. Frozen dataclasses (`MutationScore`, `BiophysicalBreakdown`, `WTMacrostateSummary`, `FusionResult`, `PresetProtein`) form a typed, immutable boundary between the engine and consumers. Every module in the package imports nothing beyond the standard library unless an optional backend is explicitly requested.

Sources: [__init__.py](src/thermoidp/__init__.py#L13-L93), [core.py](src/thermoidp/core.py#L80-L120), [fusion.py](src/thermoidp/fusion.py#L36-L47)

| Module | Responsibility | Key Exports |
|---|---|---|
| `core.py` | Engine: WT precomputation, incremental variant updates, backend selection, DMS CSV I/O | `ThermoIDPPredictor`, `score_mutations`, `scan_single_mutants`, `MutationScore` |
| `scales.py` | Frozen amino-acid physics tables (Wimley–White, Kyte–Doolittle, Chou–Fasman, Pace–Scholtz, CALVADOS-2, TOP-IDP) | `WW_OCT`, `WW_IF`, `KD_HYDRO`, `CF_BETA`, `PACE_HELIX`, `RT_KCAL` |
| `fusion.py` | Label-free score blending; exact stdlib z-score and Spearman | `fuse_plm_scores`, `fuse_af2_gated`, `FusionResult` |
| `presets.py` | Curated disordered-protein benchmark sequences with verified metrics | `PRESETS`, `get_preset`, `PresetProtein` |
| `cli.py` | Terminal interface resolving `--seq`/`--fasta`/`--preset` | `thermoidp` entry point |
| `_numpy_backend.py` | Vectorized batch scoring when NumPy is present | `NumpyEngine` |

Sources: [core.py](src/thermoidp/core.py#L1-L10), [scales.py exports via](src/thermoidp/__init__.py#L44-L59), [fusion.py](src/thermoidp/fusion.py#L1-L18), [presets.py](src/thermoidp/presets.py#L9-L30), [cli.py](src/thermoidp/cli.py#L29-L40)

## Backend Dispatch Architecture

Backend selection is resolved at `ThermoIDPPredictor.__init__` through two module-level feature flags, `HAS_NUMPY` and `HAS_RUST`, which are set by guarded imports that silently degrade to `False` on failure (core.py lines 47–61). This is the architectural hinge of the whole package: the four accepted values (`"auto"`, `"pure"`, `"numpy"`, `"rust"`) let callers pin an exact execution environment for reproducibility, or accept the fastest available one. Requesting an unavailable backend raises a descriptive `ImportError` instead of silently degrading — an intentional fail-loud contract. A companion `_is_default_physics` check verifies that all seven physics hyperparameters sit at their benchmarked defaults, since the NumPy/Rust acceleration contract only guarantees parity at default physics.

```mermaid
flowchart LR
    START["backend argument"] --> V{"auto?"}
    V -->|"pure"| PURE["Pure Python<br/>interpreter loop"]
    V -->|"numpy"| CHK1{"HAS_NUMPY?"}
    CHK1 -->|"yes"| NP["NumpyEngine<br/>(vectorized)"]
    CHK1 -->|"no"| ERR1["ImportError<br/>(fail loud)"]
    V -->|"rust"| CHK2{"HAS_RUST?"}
    CHK2 -->|"yes"| RS["thermoidp_rs<br/>(rayon parallel)"]
    CHK2 -->|"no"| ERR2["ImportError<br/>+ install hint"]
    V -->|"auto"| BEST["NumPy → Rust →<br/>pure Python fallback"]
```

Sources: [core.py](src/thermoidp/core.py#L47-L61), [core.py](src/thermoidp/core.py#L446-L514)

> [!TIP]
> The `backend="rust"` path does not hand the whole workflow to Rust — the Python `ThermoIDPPredictor` still owns mutation parsing, validation, and result assembly, and calls into `thermoidp_rs` only for the numeric inner loop. This keeps error messages, offsets, and dataclass construction identical across all backends.

## The Algorithmic Core: Precompute Once, Update Incrementally

The engine's performance profile comes from splitting evaluation into two asymmetric phases. First, an `O(L)` wild-type precomputation (`_prepare_wt_state_pure`) builds sliding-window prefix sums, exponential charge-screening sweeps, softplus Boltzmann state weights, and Green's-function electrostatic accumulators into a single state dictionary. Second, each variant is scored by an `O(m·k + m²)` incremental update (`_eval_single_pure` / `_eval_multi_pure`) that adjusts only the `k`-sized windows touching mutated positions — never rescanning the full sequence. An independent, unoptimized `O(L²)` brute-force reimplementation of the same math lives in the test suite as an oracle, and the parity suite asserts agreement to `< 1e-12` on randomized sequences and mutation batches.

```mermaid
sequenceDiagram
    participant C as Caller (CLI/API)
    participant P as ThermoIDPPredictor
    participant S as _prepare_wt_state_pure (O(L))
    participant E as _eval_single/_multi_pure (O(m·k + m²))
    participant B as Backend (NumPy/Rust)

    C->>P: score_mutations(wt_seq, ["E22G", "D23N", ...])
    P->>P: clean_sequence + parse_mutant_string
    P->>S: build prefix sums, screening sweeps, softplus weights
    S-->>P: WT state dict (windows, Phi, P_state, A/B accumulators)
    alt backend = numpy or rust
        P->>B: delegate batch numeric loop
        B-->>P: raw ΔΦ arrays per variant
    else backend = pure
        P->>E: per-variant incremental delta
        E-->>P: (dPhi_dry, dPhi_int, dPhi_mix, dPhi_amph, dNeg_elec)
    end
    P->>P: assemble MutationScore + BiophysicalBreakdown
    P-->>C: List[MutationScore]
```

Sources: [core.py](src/thermoidp/core.py#L437-L444), [core.py](src/thermoidp/core.py#L516-L577), [core.py](src/thermoidp/core.py#L780-L819), [core.py](src/thermoidp/core.py#L821-L852), [test_parity.py](tests/test_parity.py#L22-L61)

Four scoring tiers share this machinery, differing only in how macrostate free energies are combined into the final score:

| Mode | Physics Model | Typical Use |
|---|---|---|
| `zs_additive` (default) | Sum of cross-β stacking + amphipathic helix − electrostatic barrier; no macrostate switching | General runs; robust to domain cropping |
| `zs_2macro` / `zs_3macro` | Boltzmann-weighted 2/3-state equilibrium over dry β, interfacial β, membrane-α states | Sequences with mixed phase behavior |
| `zs_3macro_cg` | 3-macrostate tier + CALVADOS-2 coarse-grained 3D simulation (Rust only) | Single-chain packing (e.g., Aβ42 AUROC 0.7193) |

Sources: [core.py](src/thermoidp/core.py#L64-L75), [core.py](src/thermoidp/core.py#L108-L120), [README.md](README.md#L36-L41)

## The Rust Accelerator Boundary

The Rust crate is a standalone maturin-packaged project (`thermoidp-rs` on PyPI) that mirrors the Python modules module-for-module: `scales.rs`, `scorer.rs`, `fusion.rs`, and — uniquely to Rust — `calvados2.rs`, the Langevin dynamics simulator. The PyO3 bindings are entirely isolated inside a `#[cfg(feature = "python")] mod py_bindings` block, so the crate builds as a pure library without Python, and every core module carries `#![forbid(unsafe_code)]`. Bindings convert `VariantScore` structs into Python dicts field-by-field (matching `BiophysicalBreakdown` exactly) and expose batch scoring with an optional `rayon` data-parallel path. Packaging uses `abi3-py39`, so one wheel serves all CPython 3.9+ interpreters.

Sources: [lib.rs](rust/src/lib.rs#L1-L13), [lib.rs](rust/src/lib.rs#L25-L57), [scorer.rs](rust/src/scorer.rs#L1-L7), [rust/pyproject.toml](rust/pyproject.toml#L37-L44)

## The Web Frontend Engine

The browser app re-implements the engine in `web/src/engine/thermoidp.ts` (≈1,370 lines), copying the chemistry tables verbatim into plain `Record<string, number>` constants so the file is fully self-contained and runs server-free. The React layer (`web/src/components/`) consumes this engine purely through its typed exports, which makes the visualization components trivially testable and keeps all physics off the UI thread boundary. A dedicated `web/scripts/test_parity.ts` harness re-runs the same parity assertions against Python-generated fixtures before deployment.

Sources: [thermoidp.ts](web/src/engine/thermoidp.ts#L18-L26), [web/src structure](web/src), [README.md](README.md#L131-L135)

## Parity as an Architectural Invariant

Numerical agreement is not an afterthought — it is the contract that makes three runtimes safe to substitute for one another. The measured worst-case deviations are published in the README: **1.42e-14** for Rust-vs-Python across 18,504 amyloid variants and **3.55e-15** for TypeScript-vs-Python, both comfortably inside the guaranteed `< 1e-12` envelope. This invariant is what licenses the backend choices: a user who verifies results with pure Python can rerun at 78.8×–94.2× speed on Rust and obtain bit-identical channel breakdowns.

| Implementation | Max Parity Error vs Python Reference | Enforcement Mechanism |
|---|---|---|
| Rust (`thermoidp-rs`) | 1.42e-14 | `tests/test_parity.py` + `tests/test_rust_hook.py` |
| TypeScript (`web/src/engine`) | 3.55e-15 | `web/scripts/test_parity.ts` |
| NumPy backend | < 1e-12 (guarantee) | `tests/test_parity.py` backend matrix |
| Internal incremental path | < 1e-12 vs brute-force O(L²) oracle | `_brute_force_eval_sequence_pure` oracle |

Sources: [test_parity.py](tests/test_parity.py#L1-L3), [README.md](README.md#L39-L42), [README.md](README.md#L131-L135)

## Configuration Surface

The package's dependency strategy is "zero required, optional acceleration": the base wheel installs with no third-party packages, and extras pull in acceleration only when requested.

| Extra | Installs | Effect |
|---|---|---|
| *(none)* | — | Pure-stdlib engine, CLI, fusion |
| `[numpy]` | `numpy>=1.22` | Vectorized `NumpyEngine` batch path |
| `[fast]` | `thermoidp-rs>=0.1.0` | 78.8×–94.2× scoring + `zs_3macro_cg` |
| `[cg]` | `thermoidp-rs>=0.1.0` | Same as `fast`; CALVADOS-2 simulation alias |

Sources: [pyproject.toml](pyproject.toml#L25-L32), [core.py](src/thermoidp/core.py#L460-L466)

## Suggested Reading Progression

With the architectural map established, the natural progression through the Deep Dive follows the data flow you just saw. Start with the physics layer — [Chemistry Scales Reference](7-chemistry-scales-reference) then [Additive Energy Channels](8-additive-energy-channels) — to understand what the sliding windows compute; continue with [Macrostate Potentials and Boltzmann Weights](9-macrostate-potentials-and-boltzmann-weights) and [Incremental Mutation Scoring Algorithm](10-incremental-mutation-scoring-algorithm) for the `O(L) + O(m·k + m²)` machinery in depth. On the fusion side, [pLM Score Blending Rules](11-plm-score-blending-rules) and [AlphaFold2 pLDDT Confidence Gating](12-alphafold2-plddt-confidence-gating) explain `fusion.py`'s two rules. For the performance tier, proceed through [Safe Rust Performance Design](13-safe-rust-performance-design), [PyO3 Zero-Copy Bindings](14-pyo3-zero-copy-bindings), [CALVADOS-2 Langevin Dynamics](15-calvados-2-langevin-dynamics), [Zwanzig Free-Energy Perturbation](16-zwanzig-free-energy-perturbation), and [Deterministic PRNG Design](17-deterministic-prng-design). Finally, [TypeScript Engine Parity](18-typescript-engine-parity) and [Cross-Language Parity Testing](20-cross-language-parity-testing) close the loop on the parity invariant, with [Optional NumPy Backend](21-optional-numpy-backend) covering the middle backend tier.