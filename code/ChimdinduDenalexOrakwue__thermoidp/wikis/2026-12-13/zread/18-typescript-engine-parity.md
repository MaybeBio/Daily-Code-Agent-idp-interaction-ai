

This page explains how `web/src/engine/thermoidp.ts` — a dependency-free TypeScript engine running entirely in the browser — reproduces the Python reference implementation (`src/thermoidp`) to **strict floating-point agreement below 1e-12**. Rather than approximating the physics, the TypeScript engine is a deliberate, operation-order-faithful transliteration of the pure-Python scoring and fusion code, verified by an automated cross-language harness that spawns a real Python interpreter on every run.

Sources: [thermoidp.ts](web/src/engine/thermoidp.ts#L1-L16), [core.py](src/thermoidp/core.py#L1-L10)

## The Parity Contract: Why "Close Enough" Is Not Enough

The engine header states the contract explicitly: it "implements the exact O(L) wild-type precomputation + O(m*k + m²) incremental variant evaluator matching the Python `thermoidp` package and audited ProteinGym v1.3 reference to < 1e-12 floating-point agreement," running "100% client-side in < 2ms" ([thermoidp.ts](web/src/engine/thermoidp.ts#L1-L16)). The Python side makes the mirror-image guarantee: the same O(L)/O(m·k + m²) algorithm "guaranteeing < 1e-12 numerical parity with full-sequence O(L²) evaluation" ([core.py](src/thermoidp/core.py#L1-L10)). A 1e-12 tolerance is far tighter than typical scientific-port tolerances (often 1e-6 or relative), and this tightness is strategic: it means the browser demo, the Python SDK, and audited benchmark numbers are not merely "the same physics" — they are the *same computation*, so any figure a user sees on the web matches what they would reproduce locally to the last meaningful digit.

Sources: [thermoidp.ts](web/src/engine/thermoidp.ts#L1-L16), [core.py](src/thermoidp/core.py#L1-L10)

## One Model, Three Runtimes

The architecture can be understood as a reference implementation with two derivative runtimes. The Python package is the single source of truth: `core.py` is pure standard-library Python with optional NumPy and Rust accelerators that may speed things up but must never change results ([core.py](src/thermoidp/core.py#L47-L61)). The TypeScript engine is a standalone transliteration with zero runtime dependencies, which is what lets the React demo compute in-browser with no server round-trip. Closing the loop, `web/scripts/test_parity.ts` is the *only* component allowed to cross the language boundary at runtime — it marshals identical inputs to both engines and asserts numerical equality.

```mermaid
flowchart TB
    subgraph REF["Python reference — src/thermoidp/"]
        CORE["core.py<br/>pure-stdlib engine<br/>(optional NumPy / Rust accelerators)"]
        SCALES["scales.py<br/>published physchem tables"]
        FUSION["fusion.py<br/>z-score + Spearman fusion"]
    end
    subgraph TS["TypeScript port — web/src/engine/"]
        TSE["thermoidp.ts<br/>typed-array transliteration"]
        TSF["fusePlmScores / fuseAf2Gated"]
    end
    HARNESS["scripts/test_parity.ts<br/>seeded cases · tolerance 1e-12"]
    PY["python3 child process<br/>backend='pure'"]
    BROWSER["Browser (React demo)<br/>no network, &lt; 2 ms"]

    SCALES --> CORE
    CORE --> TSE
    FUSION --> TSF
    TSE --> BROWSER
    TSF --> BROWSER
    TSE --> HARNESS
    TSF --> HARNESS
    HARNESS --> PY
    PY --> CORE
    PY --> FUSION
```

Sources: [core.py](src/thermoidp/core.py#L47-L61), [thermoidp.ts](web/src/engine/thermoidp.ts#L1-L16), [test_parity.ts](web/scripts/test_parity.ts#L1-L8)

## A Line-for-Line Numerical Substrate

Parity at 1e-12 is only achievable if both languages perform floating-point operations in the *same order*, not just the same math. The TypeScript engine therefore transliterates Python's numerical kernels one-for-one: `_softplus_scalar` becomes `softplus` with identical clamp thresholds (`x > 30` returns `x`; `x < -50` returns `log1p(exp(-50))`), `_lse2`/`_lse3` become `lse2`/`lse3` with the identical max-shift trick, and `_exp_sweep_1d_pure` becomes `expSweep1d` with the same forward-then-backward accumulation loop ([core.py](src/thermoidp/core.py#L201-L235), [thermoidp.ts](web/src/engine/thermoidp.ts#L252-L290)). Input hygiene is ported with equal fidelity: `clean_sequence` and `parse_mutant_string` (FASTA stripping, 20-letter validation, offset handling, `:`/`+` multi-mutant delimiters, duplicate-position rejection) reappear as `cleanSequence` and `parseMutantString` with the same error conditions ([core.py](src/thermoidp/core.py#L238-L256), [thermoidp.ts](web/src/engine/thermoidp.ts#L292-L369)).

> [!TIP]
> Any "mathematically equivalent" optimization breaks the contract. Reordering summations (e.g., pairwise summation), using fused multiply-add, or vectorizing with NumPy changes low-order bits — which is exactly why the parity harness pins the Python side to `backend="pure"` rather than letting it drift into the NumPy or Rust fast paths.

Sources: [core.py](src/thermoidp/core.py#L201-L235), [thermoidp.ts](web/src/engine/thermoidp.ts#L252-L290), [core.py](src/thermoidp/core.py#L238-L256), [thermoidp.ts](web/src/engine/thermoidp.ts#L292-L369)

The same discipline applies to data representation. Published physical-chemistry tables (Wimley–White octanol/interface, Kyte–Doolittle, Chou–Fasman, Pace–Scholtz, CALVADOS-2 λ and charges, TOP-IDP) are declared as `Record<string, number>` maps in TypeScript for readability, then compiled at module load into `Float64Array` lookup tables indexed by amino-acid position via `toF64()` — with every derived quantity (`ARR_DG_BETA_CF = -RT_KCAL * log(CF_BETA)`, the ±3.16 proline correction, side-chain-corrected hydrophobicity `ARR_DHV`) computed with the same constants and expression shapes as the Python tuples in `scales.py` ([thermoidp.ts](web/src/engine/thermoidp.ts#L28-L130)). Both runtimes thus share IEEE-754 doubles from the first table lookup to the final score.

| Concept | Python (`src/thermoidp`) | TypeScript (`web/src/engine`) | Notes |
|---|---|---|---|
| Physchem tables | tuples in `scales.py` | `Record` + `Float64Array` via `toF64()` | Identical constants |
| Numerical kernels | `_softplus_scalar`, `_lse2/_lse3`, `_exp_sweep_1d_pure` | `softplus`, `lse2/lse3`, `expSweep1d` | Same clamps, same op order |
| Sequence hygiene | `clean_sequence`, `parse_mutant_string` | `cleanSequence`, `parseMutantString` | Same validation & errors |
| Result records | frozen `@dataclass` + `to_dict()` | `interface` object literals | `to_dict` drives the JSON harness |
| Fusion API | `fuse_plm_scores`, `fuse_af2_gated` | `fusePlmScores`, `fuseAf2Gated` | Same defaults (weight 0.2, etc.) |

Sources: [thermoidp.ts](web/src/engine/thermoidp.ts#L28-L130), [core.py](src/thermoidp/core.py#L108-L159), [fusion.py](src/thermoidp/fusion.py#L1-L18)

## Engine Anatomy: `ThermoIDPPredictor` in the Browser

The TypeScript engine is organized so that the browser pays the structural cost once and the per-variant cost many times. A module-level `DEFAULT_PREDICTOR` singleton exposes `scoreMutations`, `scanSingleMutants`, and `evaluateWT` as free functions, mirroring the Python module-level API ([thermoidp.ts](web/src/engine/thermoidp.ts#L1143-L1162)). The constructor accepts the same hyperparameters as the Python engine — window sizes `k_b=13`, `k_a=11`, `hb_offset=RT_KCAL`, correlation length `l_s=15`, macrostate temperature `T_macro=RT_KCAL`, stacking multiplier, and `beta_mode='sqrt_k'` — and precomputes the four residue-level free-energy tables (`g_dry_b`, `g_int_b`, `g_mix_b`, `g_hel_a`) exactly as `core.py` defines them ([thermoidp.ts](web/src/engine/thermoidp.ts#L425-L466)). Its result types are structural clones of the Python dataclasses: `MutationScore` carries `score` plus six channel terms (`d_phi_mix_beta`, `d_phi_amph_alpha`, `d_neg_core_elec`, `d_phi_dry_beta`, `d_phi_int_beta`, `d_f_3macro`) and a 16-field `BiophysicalBreakdown` ([thermoidp.ts](web/src/engine/thermoidp.ts#L131-L205), [core.py](src/thermoidp/core.py#L108-L176)).

```mermaid
flowchart LR
    API["scoreMutations / scanSingleMutants / evaluateWT<br/>(module-level API on DEFAULT_PREDICTOR)"] --> CLS["ThermoIDPPredictor"]
    CLS --> PREP
    subgraph PREP["prepareWtState — O(L), once per sequence"]
        P1["prefix sums (charges, g-tables, moments)"]
        P2["expSweep1d → screened charge Q_scr"]
        P3["window sums wqb / q_pen_b, helix cos_a·sin_a"]
        P4["per-residue g and softplus tables"]
    end
    PREP --> STATE["WTState<br/>Float64Array / Int32Array"]
    STATE --> SINGLE["evalSingle — O(k)"]
    STATE --> MULTI["evalMulti — O(m·k + m²)"]
    SINGLE --> OUT["MutationScore + BiophysicalBreakdown"]
    MULTI --> OUT
```

Sources: [thermoidp.ts](web/src/engine/thermoidp.ts#L425-L466), [thermoidp.ts](web/src/engine/thermoidp.ts#L1143-L1162), [core.py](src/thermoidp/core.py#L108-L176), [thermoidp.ts](web/src/engine/thermoidp.ts#L131-L205)

## Incremental Complexity, Identical Arithmetic

The heart of parity is the incremental evaluator. `prepareWtState` performs the O(L) wild-type pass: prefix sums over per-residue free energies and charges, exponential sweeps that produce the screened charge field `Q_scr`, windowed charge penalties, per-residue softplus weights for each beta macrostate, and the 100°-per-residue helix moment arrays ([thermoidp.ts](web/src/engine/thermoidp.ts#L468-L599)). A single mutation then runs `evalSingle`, which touches only the k-residue windows overlapping the mutated position and updates the core-electrostatics quadratic form through `A_mut = A_wt + 2·dq·C_vec[p] + dq²·D_pp + ΣΔp·q_loc²` ([thermoidp.ts](web/src/engine/thermoidp.ts#L760-L805)). Multi-point mutants use `evalMulti`, which accumulates window deltas in `Map` structures (`wbSet`, `waSet`, `rbAcc`, `raAcc`) so m substitutions cost O(m·k) plus an O(m²) pairwise term for charge-charge interactions between mutated sites ([thermoidp.ts](web/src/engine/thermoidp.ts#L807-L959)). This is what makes the browser's full 19×L single-mutant heatmap feasible in milliseconds — and because `scanSingleMutants` generates exactly the same `AA20`-ordered mutant strings as the Python equivalent, downstream consumers see row-for-row identical outputs ([thermoidp.ts](web/src/engine/thermoidp.ts#L1118-L1140)).

> [!TIP]
> The `Map`-based window accumulation in `evalMulti` is not just a performance idiom — it also defines *summation order*. Iterating positions in input order and windows in ascending index order is what keeps multi-mutant sums bit-compatible with the Python dict-based accumulation, so both the algorithm and its iteration order were ported together.

Sources: [thermoidp.ts](web/src/engine/thermoidp.ts#L468-L599), [thermoidp.ts](web/src/engine/thermoidp.ts#L760-L805), [thermoidp.ts](web/src/engine/thermoidp.ts#L807-L959), [thermoidp.ts](web/src/engine/thermoidp.ts#L1118-L1140)

## Fusion Parity: Reproducing scipy-Grade Statistics Without scipy

The zero-shot fusion layer is ported with the same exactness discipline as the physics. `fusePlmScores` implements the ungated rule `z(plm) + weight·z(thermo)` and `fuseAf2Gated` implements the pLDDT-gated rule `z(plm) + α·r_bt·clip((75 − pLDDT)/25, 0, 1)·z(thermo)`, matching the documented `fusion.py` rules including the default weight of 0.20 ([fusion.py](src/thermoidp/fusion.py#L1-L18), [thermoidp.ts](web/src/engine/thermoidp.ts#L1164-L1299)). Every statistical primitive has a behavioral contract preserved on both sides: median-fill for non-finite values, population z-score (`ddof=0`) that returns zeros when `std ≤ 1e-12`, 1-based average ranks for ties ("identical to `scipy.stats.rankdata`"), and a Spearman correlation clamped to [−1, 1] ([fusion.py](src/thermoidp/fusion.py#L49-L88), [thermoidp.ts](web/src/engine/thermoidp.ts#L1166-L1235)). The returned `FusionResult` exposes the same seven fields as the Python dataclass — `scores`, `r_bt`, `sign_factor`, `gate_weights`, `mean_gate`, `n_gated_variants`, `n_untouched_variants` — so the React UI can render gate statistics directly from engine output ([fusion.py](src/thermoidp/fusion.py#L36-L46), [thermoidp.ts](web/src/engine/thermoidp.ts#L197-L205)).

| Primitive | Behavioral contract (identical in both runtimes) |
|---|---|
| `fillNanWithMedian` / `_fill_nan_with_median` | Replace non-finite values with the finite-set median; all-NaN → 0.0 |
| `zscore` | Population std (ddof=0); `std ≤ 1e-12` → all zeros |
| `averageRanks` / `_average_ranks` | 1-based average ranks over ties (scipy `rankdata` semantics) |
| `spearmanCorrelation` / `spearman_correlation` | Rank correlation, result clamped to [−1, 1] |
| Sign handling | `fixed_pos` → +1; `unsupervised_sign` → sign of `r_bt`; `unsupervised_corr` → `r_bt` itself |

Sources: [fusion.py](src/thermoidp/fusion.py#L1-L18), [fusion.py](src/thermoidp/fusion.py#L36-L46), [fusion.py](src/thermoidp/fusion.py#L49-L88), [thermoidp.ts](web/src/engine/thermoidp.ts#L1166-L1299), [thermoidp.ts](web/src/engine/thermoidp.ts#L197-L205)

## The Automated Harness: `test_parity.ts`

Parity is not asserted by documentation — it is proven by `npm run test:parity`, which executes `node scripts/test_parity.ts` ([package.json](web/package.json#L10)). The harness generates its cases deterministically: a `mulberry32` PRNG seeded with `20261201` produces, for each of the three amyloid presets, the wild type, the preset's default mutations, boundary mutations (first residue → P, last residue → W), a double mutant, and 45 random single- to four-point mutants ([test_parity.ts](web/scripts/test_parity.ts#L31-L71)). A 9-residue synthetic peptide exercises the L < k_b clamping path ([test_parity.ts](web/scripts/test_parity.ts#L73-L79)). It then embeds a Python program that calls `score_mutations` with `backend="pure"`, plus `compute_disorder_descriptors`, `fuse_plm_scores`, and `fuse_af2_gated`, serializes results to JSON, and runs it via `execFileSync('python3', ...)` with `PYTHONPATH` resolved to the repository's `src` tree — meaning CI always validates the *actual shipping Python code*, not a snapshot ([test_parity.ts](web/scripts/test_parity.ts#L81-L135)).

```mermaid
flowchart TD
    A["mulberry32(20261201)<br/>deterministic RNG"] --> B["Build cases: 3 presets × ~50 variants<br/>+ 9-residue short peptide"]
    B --> C["Synthetic 60-variant fusion arrays<br/>with patterned pLDDT"]
    C --> D["Spawn python3 -c …<br/>PYTHONPATH → src/thermoidp<br/>backend='pure'"]
    C --> E["Run TS engine on identical JSON input"]
    D --> F
    E --> F{"check(a, b):<br/>|a − b| < 1e-12 ?"}
    F -- "any violation" --> G["throw PARITY FAILURE<br/>(TS vs PY values + err)"]
    F -- "all pass" --> H["Report max_err +<br/>'CROSS-LANGUAGE PARITY … PASSED'"]
```

The comparison loop is exhaustive per variant: all three scoring modes, the aggregate score, all six channel terms, every key of the biophysical breakdown, and every disorder descriptor are passed through the same `check()` function, which tracks the running maximum error and throws a labeled `PARITY FAILURE` on the first violation ([test_parity.ts](web/scripts/test_parity.ts#L137-L183)). Fusion parity is checked field-by-field — ungated scores, `r_bt`, the untouched-variant count, per-variant gate weights, and gated scores ([test_parity.ts](web/scripts/test_parity.ts#L185-L199)). The final summary line reports the observed maximum error against the 1e-12 bound across all mutations, all modes, and both fusion paths ([test_parity.ts](web/scripts/test_parity.ts#L1312-L1319)).

| Coverage dimension | What the harness exercises |
|---|---|
| Sequences | 3 amyloid presets + 9-residue short peptide (window-clamping edge case) |
| Mutations | WT + defaults + boundary/double mutants + 45 seeded random multi-point per preset |
| Scoring modes | `zs_additive`, `zs_2macro`, `zs_3macro` |
| Compared fields | score, 6 Δφ channel terms, full 16-key breakdown, all disorder descriptors |
| Fusion | ungated (weight 0.2) + AF2-gated (`r_bt`, gate weights, `n_untouched`, scores) |
| Tolerance | strict absolute 1e-12, with observed `max_err` printed on success |

Sources: [package.json](web/package.json#L10), [test_parity.ts](web/scripts/test_parity.ts#L31-L71), [test_parity.ts](web/scripts/test_parity.ts#L73-L79), [test_parity.ts](web/scripts/test_parity.ts#L81-L135), [test_parity.ts](web/scripts/test_parity.ts#L137-L183), [test_parity.ts](web/scripts/test_parity.ts#L185-L199), [test_parity.ts](web/scripts/test_parity.ts#L1312-L1319)

## Scope Boundary: What Lives Outside the Browser

The TypeScript engine ports the *scoring and fusion* layers only — the parts of the model that are pure functions of a sequence and score tables, which is precisely what a client-side demo needs. Molecular simulation and free-energy estimation remain in the Rust accelerator: CALVADOS-2 Langevin dynamics and the Zwanzig perturbation loop have no browser counterpart, and the optional NumPy vectorization backend likewise exists only on the Python side. This is a deliberate scoping decision, not an omission: shipping a deterministic, audited scorer to the browser requires no stochastic components, while the stochastic Rust modules would need the deterministic PRNG guarantees described on their own pages.

| Capability | In the TS engine? | Home runtime |
|---|---|---|
| 3-mode biophysical scoring + breakdowns | Yes | `thermoidp.ts` ↔ `core.py` |
| Disorder descriptors (Uversky, FCR/NCPR, entropy) | Yes | `thermoidp.ts` ↔ `core.py` |
| Ungated + AF2-gated pLM fusion | Yes | `thermoidp.ts` ↔ `fusion.py` |
| CALVADOS-2 Langevin dynamics | No | Rust (`rust/src/calvados2.rs`) |
| Zwanzig free-energy perturbation | No | Rust (`rust/src/scorer.rs`) |
| NumPy batch acceleration | No | Python (`_numpy_backend.py`) |

Sources: [thermoidp.ts](web/src/engine/thermoidp.ts#L1-L16), [core.py](src/thermoidp/core.py#L47-L61), [fusion.py](src/thermoidp/fusion.py#L1-L18)

## Where to Go Next

To see how the ported engine feeds the UI, continue with [React Visualization Components](19-react-visualization-components), which consumes `MutationScore` arrays for the heatmap and results table. For the algorithmic content that both implementations share, read [Incremental Mutation Scoring Algorithm](10-incremental-mutation-scoring-algorithm) and [pLM Score Blending Rules](11-plm-score-blending-rules); for how parity is enforced between the *other* runtime pair, see [Cross-Language Parity Testing](20-cross-language-parity-testing); and for a hands-on tour of the browser experience this engine powers, see [Browser Demo Walkthrough](5-browser-demo-walkthrough).
