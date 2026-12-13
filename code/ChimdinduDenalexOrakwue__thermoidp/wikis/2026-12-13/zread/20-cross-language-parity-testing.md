

ThermoIDP ships one physics engine as three independent implementations: a pure-Python reference, a Rust accelerator, and a TypeScript browser engine. This page explains how the repository *proves* these implementations agree numerically — not approximately, but to within `1e-12` kcal/mol — through a four-layer testing strategy: a brute-force algorithmic oracle, backend equivalence checks, Rust `cargo test` parity suites, and a Python↔TypeScript subprocess bridge. By the end, you will know exactly what is compared, against what reference, and what measured errors were achieved.

## Why Numerical Parity Is the Contract

Cross-language parity here is not a cosmetic concern — it is the product contract. The browser demo ([thermoidp.com](https://thermoidp.com)) must produce the same free-energy deltas as the Python SDK that produced the published ProteinGym results, and the Rust accelerator must be a drop-in speed upgrade that changes *nothing* about the science. Both engine headers state this obligation explicitly: the Rust `scorer.rs` module guarantees "`< 1e-12` numerical parity against the audited reference Python engine" as a documented property of its `O(L) + O(m*k + m^2)` incremental design, and the TypeScript engine declares itself an "exact port ... to < 1e-12 floating-point agreement" running "100% client-side in < 2ms".

The reason such a tight tolerance is achievable at all is that every implementation is deterministic float64 arithmetic over identical, published chemistry scales (Wimley–White, Kyte–Doolittle, Chou–Fasman, Pace–Scholtz) with no trained parameters and no randomness in the scoring path. Parity failures therefore indicate *logic* divergence, not statistical noise — which is what makes `1e-12` a meaningful threshold rather than an arbitrary one.

Sources: [scorer.rs](rust/src/scorer.rs#L1-L7), [thermoidp.ts](web/src/engine/thermoidp.ts#L1-L16), [test_parity.py](tests/test_parity.py#L1-L2)

## The Verification Topology

The repository verifies agreement in concentric layers, each answering a different question. The innermost layer asks "is the incremental algorithm mathematically correct?" (checked against an independent brute-force oracle). The next asks "do the two Python backends agree?" Then "does the Rust port match Python?" Finally, "does the TypeScript port match Python?" Each layer uses a *different reference*, so a bug would need to survive multiple independent checks to ship.

```mermaid
graph TD
    Oracle["Brute-force O(L²) oracle<br/>pure Python, zero shared code"] -->|"< 1e-12<br/>tests/test_parity.py"| Pure["Python incremental engine<br/>backend='pure' (stdlib only)"]
    Pure <-->|"< 1e-12<br/>9 output fields"| Np["NumPy backend<br/>vectorized fast paths"]
    Pure -.->|"cargo test --release<br/>measured max 1.42e-14"| Rust["Rust engine (thermoidp-rs)<br/>18,504 DMS variants"]
    Pure -.->|"node scripts/test_parity.ts<br/>measured max 3.55e-15"| Ts["TypeScript engine<br/>web/src/engine/thermoidp.ts"]
```

| Layer | Suite | Command | Reference | Tolerance |
|---|---|---|---|---|
| Algorithmic correctness | `tests/test_parity.py` | `pytest` | O(L²) brute-force oracle | < 1e-12 |
| Backend equivalence | `tests/test_parity.py` | `pytest` | pure-stdlib engine | < 1e-12 |
| Rust port | `rust/` crate | `cargo test --release` | audited Python reference | measured 1.42e-14 |
| TypeScript port | `web/scripts/test_parity.ts` | `npm run test:parity` | Python subprocess (`backend="pure"`) | < 1e-12 |

Sources: [test_parity.py](tests/test_parity.py#L88-L179), [test_parity.ts](web/scripts/test_parity.ts#L1-L8), [rust/README.md](rust/README.md#L56-L63), [package.json](web/package.json#L6-L11)

## Layer 1: The Brute-Force Oracle (Algorithmic Self-Check)

The incremental scorer is fast because it computes the wild-type state once in `O(L)` and updates variants incrementally in `O(mk + m²)`. That cleverness is exactly what needs independent verification. `test_exact_parity_against_brute_force_all_presets_and_multis` resolves this by building `_brute_force_eval_sequence_pure` — an "Independent unoptimized O(L^2) brute-force oracle in pure Python" that shares no code with the production engine: it recomputes screened charges over all residue pairs, rebuilds every sliding-window energy from scratch, and applies its own numerically-guarded `softplus`. The test then scores all three amyloid presets against this oracle across deliberately adversarial mutation sets: identity specs, first/last-position swaps, charge-flipping termini doubles, and 25 seeded-random multi-mutants at depths 1 through 6 — comparing five channel deltas plus the additive total, each to `< 1e-12`.

Two design details make this oracle trustworthy. First, it is seeded (`random.Random(2026)`), so the mutant set is reproducible across machines and CI runs — a parity failure is always a *specific* sequence you can debug. Second, the suite separately exercises `test_short_sequence_edge_cases` on peptides shorter than the window sizes (`k_b=13`, `k_a=11`: `"KLVFF"`, `"DAEFRHDSGY"`, `"KLVFFAEDVGSN"`), where window clamping logic is most likely to diverge between an incremental implementation and its specification. A mismatch here means the algorithm itself is wrong — no porting question involved.

Sources: [test_parity.py](tests/test_parity.py#L22-L126), [test_parity.py](tests/test_parity.py#L129-L142)

## Layer 2: Backend Parity — pure vs NumPy

The optional NumPy backend exists purely for speed on large variant libraries (see [Optional NumPy Backend](21-optional-numpy-backend)); it must never change a score. `test_pure_vs_numpy_backend_parity` runs both backends over every preset with a full single-mutant sweep plus 30 seeded multi-mutants (depths 2–5) — the mix deliberately chosen, per the test comment, to "exercise both vectorized fast paths". It then compares **nine** output fields: `pred_additive`, `pred_2macro`, `pred_3macro_seq`, `dF_3macro`, and the five biophysical channel deltas, asserting `abs(a - b) < 1e-12` for every variant and field.

This test doubles as a graceful-degradation check: it returns silently when NumPy is not installed (`if not HAS_NUMPY: return`), so the same suite passes on a zero-dependency install. The architectural takeaway for intermediate developers is that the NumPy backend is treated as a *numerical clone*, not an approximation — vectorization changes the evaluation order, so achieving `1e-12` agreement requires careful summation discipline in the vectorized code.

Sources: [test_parity.py](tests/test_parity.py#L145-L179)

## Layer 3: Rust vs Python — `cargo test --release`

The Rust crate (`thermoidp-rs`) is verified in two ways. First, its parity obligations are declared in code: `scorer.rs` documents the `< 1e-12` guarantee against the audited Python engine as a module invariant, and the crate README instructs `cargo test --release` to run "Rust unit, numerical parity, and CALVADOS-2 physics tests (zero Python required)" — the Rust test suite embeds its expectations rather than spawning Python, so the Rust CI lane is self-contained.

Second, the measured results are reported honestly and precisely. The parity verification covers **all 18,504 experimental DMS variants** (`A4_HUMAN` 14,811 singles+doubles, `TADBP_HUMAN` 1,196 singles, `SYUA_HUMAN` 2,497 singles) plus synthetic multi-mutants at depths 1–8:

| Comparison | Measured max error | Interpretation |
|---|---:|---|
| Rust vs audited reference | `2.27e-14` | ~4 orders of magnitude inside tolerance |
| Rust vs pure-Python `thermoidp` | `1.42e-14` | the number cited in the main README |
| Rust fusion (`fuse_plm_scores`, `fuse_af2_gated`) | `1.11e-16` | exact bitwise no-op on folded sites (`pLDDT ≥ 75`) |

The fusion number is worth pausing on: `1.11e-16` is at float64 machine-epsilon scale, and the README specifies the gated path is a "bitwise no-op" at high confidence. That is only possible because the gating rule itself is designed to be all-or-nothing per site (see [AlphaFold2 pLDDT Confidence Gating](12-alphafold2-plddt-confidence-gating)) — parity testing and API design reinforce each other here.

Sources: [rust/README.md](rust/README.md#L56-L67), [rust/README.md](rust/README.md#L79-L84), [scorer.rs](rust/src/scorer.rs#L1-L7), [README.md](README.md#L46)

## Layer 4: TypeScript vs Python — the Subprocess Bridge

Unlike the Rust suite, the TypeScript parity harness cannot embed Python expectations (the browser engine must track the live Python package), so `web/scripts/test_parity.ts` runs a genuine cross-language exchange at test time. The flow:

```mermaid
flowchart TD
    A["mulberry32 PRNG<br/>seed 20261201"] --> B["Generate cases: 3 presets × ~50 variants each<br/>+ SHORT_PEPTIDE 'KLVFFAEDV' edge case"]
    B --> C["Spawn python3 subprocess<br/>engine pinned to backend='pure'"]
    B --> D["TS engine scores identical cases<br/>3 modes × full breakdown"]
    C --> E["JSON payload over stdin/stdout<br/>32 MB buffer"]
    D --> E
    E --> F{"Per-variant check:<br/>score + 5 channels + dF_3macro + breakdown<br/>|TS − PY| < 1e-12"}
    F -->|pass| G["Fusion parity + high-pLDDT invariant<br/>+ CSV parser validation suite"]
    G --> H["Summary: N mutations × 3 modes<br/>max_err reported (measured 3.55e-15)"]
    F -->|fail| I["'PARITY FAILURE [label]:<br/>TS=… vs PY=… (err=…)'"]
```

The mechanics reward close reading. Case generation uses a deterministic `mulberry32` PRNG so TypeScript and Python compare *byte-identical mutation lists*; per preset the harness generates the wild type, the preset's default mutations, terminal edge mutations (`→P`, `→W`, and a charge double at both termini), plus 45 seeded randoms at depths 1–4. The Python oracle is invoked via `execFileSync('python3', ...)` with an embedded script that calls `score_mutations(..., backend="pure")`, with `PYTHONPATH` resolved to either the monorepo `src/` or a workspace layout — so the comparison runs against actual source, not a stale installed package. On the comparison side, a single `check()` helper tracks the running `maxErr` and throws a labeled failure naming the exact field, both values, and the error magnitude; the final line prints the measured maximum (the main README records `3.55e-15` for the shipped site).

> [!TIP]
> Notice the embedded Python script pins `backend="pure"` explicitly. This makes the pure-stdlib engine the single canonical reference for *all* cross-language comparisons — the browser never inherits NumPy-specific rounding behavior, keeping one clearly-defined parity target.

Beyond raw scores, the harness verifies the full public surface: disorder descriptors, ungated fusion (`fusePlmScores` at `weight=0.2`), AF2-gated fusion (`r_bt`, per-site `gate_weights`, exact `n_untouched` count), and a dedicated invariant — at `pLDDT ≥ 75` the gate weight must be exactly `0.0` and fused scores must equal the z-standardized pLM scores. The remainder of the 1,320-line script (~1,100 lines) is a separate `parseFusionTable` validation battery (tiered CSV column selection, tie rejection, ragged-row and bare-fitness exclusion), which runs in the same invocation but tests single-language input handling rather than cross-language parity.

| Compared quantity | Python field | TypeScript field | Check type |
|---|---|---|---|
| Additive total | `score` | `score` | float, < 1e-12 |
| β dry/int/mix channels | `d_phi_dry/int/mix_beta` | `d_phi_dry/int/mix_beta` | float, < 1e-12 |
| α amphipathic channel | `d_phi_amph_alpha` | `d_phi_amph_alpha` | float, < 1e-12 |
| Core electrostatics | `d_neg_core_elec` | `d_neg_core_elec` | float, < 1e-12 |
| 3-macrostate delta | `d_f_3macro` | `d_f_3macro` | float, < 1e-12 |
| Full breakdown dict | `breakdown.to_dict()` | `breakdown` (all keys) | float, < 1e-12 |
| Untouched variant count | `n_untouched_variants` | `n_untouched_variants` | exact integer equality |

Sources: [test_parity.ts](web/scripts/test_parity.ts#L27-L85), [test_parity.ts](web/scripts/test_parity.ts#L87-L134), [test_parity.ts](web/scripts/test_parity.ts#L137-L199), [test_parity.ts](web/scripts/test_parity.ts#L201-L214), [test_parity.ts](web/scripts/test_parity.ts#L1312-L1319), [README.md](README.md#L137)

## Guarding the Auto-Acceleration Path

There is a final parity surface that pure score comparisons miss: the *dispatch* that transparently routes Python calls to the installed Rust module. If `thermoidp-rs` is present, `ThermoIDPPredictor(backend="rust")` and the fusion helpers delegate to native code — and a dispatch bug (wrong argument order, per-mutant instead of per-batch calls, silently dropped fields) would corrupt results while every individual engine still passes its own tests. `tests/test_rust_hook.py` closes this gap with `monkeypatch`ed fake Rust modules: the fake `score_mutations` delegates back to the pure Python backend and the test asserts (a) the hook was invoked **exactly once** for a three-variant batch, and (b) every returned score and channel delta matches the pure reference to `< 1e-14`.

> [!TIP]
> The `called["count"] == 1` assertion is the subtle one: it verifies batch-level dispatch, so a regression that quietly falls back to one native call per mutant — correct results, but destroying the Rust throughput advantage — would still fail this test. The suite also checks the failure mode in the other direction: when Rust is absent but `backend="rust"` or CALVADOS-2 simulation is requested, users get a helpful `ImportError` pointing to `thermoidp[fast]` / `thermoidp[cg]` rather than a bare `ModuleNotFoundError`. Relatedly, `test_score_dms_csv_zero_leakage_and_gzip` applies the same "results cannot depend on irrelevant inputs" philosophy within Python: CSV scores must be *bitwise identical* whether or not the input file carries a (possibly corrupted) `DMS_score` column.

Sources: [test_rust_hook.py](tests/test_rust_hook.py#L12-L19), [test_rust_hook.py](tests/test_rust_hook.py#L21-L65), [test_rust_hook.py](tests/test_rust_hook.py#L68-L82), [test_api_cli.py](tests/test_api_cli.py#L56-L107)

## Reading the Measured Errors

A common misreading of parity documentation is treating the tolerance (`1e-12`) as the observed error. The actual numbers tell a layered story about floating-point arithmetic: pure-Python and NumPy agree to `< 1e-12` by construction discipline; Rust lands at `1.42e-14`, roughly two orders of magnitude tighter than required, reflecting a faithful port of the same summation order; TypeScript reaches `3.55e-15`, close to the float64 epsilon scale (`~2.2e-16`), which is plausible because JS `Number` *is* IEEE-754 float64 — remaining differences come only from library-function (`exp`, `log1p`, `hypot`) rounding across standard libraries.

For an intermediate developer the practical guidance is: any parity failure you encounter is a hard defect, not numerical drift. The harnesses are built for diagnosis — the TS bridge prints the labeled field, both values, and the error; the Python suite prints the failing preset and channel; the Rust tests are self-contained. Reproduce the failing case with the same seed, and you have a minimal failing input.

## Running the Suites Yourself

```bash
# Layer 1 + 2: Python oracle and backend parity (zero dependencies)
pytest tests/test_parity.py

# Layer 3: Rust parity + CALVADOS-2 physics (zero Python required)
cd rust && cargo test --release

# Layer 4: TypeScript ↔ Python bridge (requires python3 on PATH)
cd web && npm run test:parity

# Dispatch-path honesty checks
pytest tests/test_rust_hook.py
```

To go deeper on the engines these suites protect, continue to [TypeScript Engine Parity](18-typescript-engine-parity) for how the browser port is structured, [Safe Rust Performance Design](13-safe-rust-performance-design) and [PyO3 Zero-Copy Bindings](14-pyo3-zero-copy-bindings) for the accelerated path, [Optional NumPy Backend](21-optional-numpy-backend) for the vectorized backend contract, and [Incremental Mutation Scoring Algorithm](10-incremental-mutation-scoring-algorithm) for the `O(mk + m²)` scheme the brute-force oracle validates.
