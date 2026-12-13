

This page explains the exact arithmetic by which ThermoIDP's zero-parameter physics scores are combined with zero-shot protein language model (pLM) scores. It covers the shared preprocessing contract (median imputation, z-score/rank standardization), the two fusion rules — **ungated linear blending** (`fuse_plm_scores`) and **AlphaFold2 pLDDT-gated blending** (`fuse_af2_gated`) — the label-free polarity alignment options, and the numerical guarantees that hold identically across the Python, Rust, and TypeScript runtimes. The deep mechanics of the pLDDT gate itself are covered in [AlphaFold2 pLDDT Confidence Gating](12-alphafold2-plddt-confidence-gating); here we focus on the blending equations.

## Why Blending, and Why Strictly Zero-Shot

ThermoIDP's physics engine produces clumping-likelihood scores from fixed amino-acid chemistry tables, while models like ESM2, ESMC, GEMME, and VenusREM learn evolutionary statistics. These two signals are complementary: pLMs excel on well-folded proteins where evolution strongly constrains the sequence, but degrade on intrinsically disordered regions where sequence variability is high and AlphaFold2 confidence is low. The fusion module exists to add the physics channel *on top of* a base model without ever training on DMS (deep mutational scanning) labels — the module docstring calls this "strictly zero-shot complementary physics + pLM fusion," validated across all 217 ProteinGym v1.3 assays (~2.47M variants) using pure-stdlib exact Spearman and z-score implementations.

```mermaid
graph TB
    subgraph Inputs["Per-variant score vectors (aligned)"]
        PLM["pLM scores<br/>e.g. ESM2-650M"]
        TH["ThermoIDP scores<br/>additive energy channels"]
        PLDDT["Per-variant mean pLDDT<br/>(optional)"]
    end
    subgraph Shared["Shared preprocessing"]
        CLEAN["Median imputation<br/>of non-finite values"]
        STD["Standardization<br/>zscore / rank / none"]
        RBT["Spearman r_bt<br/>(unlabeled polarity probe)"]
    end
    subgraph Rules["Two fusion rules"]
        R1["Rule 1: fuse_plm_scores<br/>z(plm) + w·sign·z(thermo)"]
        R2["Rule 2: fuse_af2_gated<br/>z(plm) + α·sign·w_dis·z(thermo)"]
    end
    OUT["Fused scores + FusionResult<br/>(r_bt, sign_factor, gate diagnostics)"]
    PLM --> CLEAN --> STD --> RBT --> R1
    TH --> CLEAN
    PLM --> RBT
    TH --> RBT
    STD --> R1 --> OUT
    PLDDT --> R2
    STD --> R2 --> OUT
```

The decisive design constraint is that **every coefficient is fixed before any benchmark is run** — the weight `0.20`, the gate `α = 0.70`, the pLDDT cutoff `75`, and the scale `25` are constants in the API defaults, not fitted parameters. The only quantity computed from data is `r_bt = Spearman(plm, thermo)`, which uses *unlabeled model outputs only* to decide how physics should be signed and scaled.

Sources: [fusion.py](/src/thermoidp/fusion.py#L1-L17), [README.md](/README.md#L24-L28), [fusion.py](/src/thermoidp/fusion.py#L242-L246)

## The Shared Preprocessing Contract: Cleaning and Standardization

Both fusion rules begin with the same three-step normalization of the input vectors. First, **non-finite imputation**: every `NaN` or `±inf` in either score vector is replaced with the median of the finite values (or `0.0` if no finite values exist), so downstream arithmetic can never propagate `NaN`. Second, **standardization**, which makes heterogeneous score scales (log-likelihood ratios, energy changes in kcal/mol, ranks) directly additive. Third, a **degenerate-variance guard**: if the population standard deviation is `≤ 1e-12` (e.g., all variants identical), the standardized output is all zeros rather than dividing by zero.

| Standardization mode | Transformation | Typical use |
|---|---|---|
| `"zscore"` (default) | Population z-score `(x − mean) / std`, `ddof=0` | Canonical ProteinGym protocol; matches the published benchmark numbers |
| `"rank"` | Z-score of 1-based **average ranks** (ties averaged, identical to `scipy.stats.rankdata`) | Robust to heavy-tailed / outlier score distributions |
| `"none"` | Identity — raw values passed through | When both inputs are already on comparable scales |

The rank transform is worth understanding because it changes *what* gets blended: with `"rank"`, the physics channel contributes only its within-assay ordering, not its magnitude, and ties in either input receive the averaged rank position. All three modes are implemented as the pure function `_standardize(values, method)`, and an unknown method raises a `ValueError` in Python and returns an `Err` in Rust — there is no silent fallback.

Sources: [fusion.py](/src/thermoidp/fusion.py#L49-L70), [fusion.py](/src/thermoidp/fusion.py#L119-L126), [fusion.rs](/rust/src/fusion.rs#L10-L44), [fusion.rs](/rust/src/fusion.rs#L101-L110), [thermoidp.ts](/web/src/engine/thermoidp.ts#L1166-L1190)

## Rule 1 — Ungated Linear Blending (`fuse_plm_scores`)

The ungated rule is a single linear superposition applied *per assay* (i.e., per protein, over all its variants simultaneously):

```
s_fused(v) = z(plm)(v) + weight × sign_factor × z(thermo)(v)
```

With the defaults `weight=0.20`, `standardize="zscore"`, `sign_mode="fixed_pos"`, this is exactly the configuration benchmarked on ProteinGym v1.3, yielding `+0.0107` (5.5σ) on ESMC-600M, `+0.0101` (5.2σ) on ESM2-650M, and `+0.0052` on GEMME — with zero DMS labels. The pipeline executes in strict order:

```mermaid
flowchart TD
    A["plm_scores, thermo_scores<br/>(equal length enforced)"] --> B["Median-impute non-finite values"]
    B --> C["Standardize both vectors<br/>(zscore / rank / none)"]
    C --> D["r_bt = Spearman(plm, thermo)"]
    D --> E{"sign_mode?"}
    E -->|fixed_pos| F["sign_factor = +1.0"]
    E -->|unsupervised_sign| G["sign_factor = sign(r_bt)"]
    E -->|unsupervised_corr| H["sign_factor = r_bt"]
    F --> I["fused = zb + weight·sign_factor·zt<br/>(element-wise)"]
    G --> I
    H --> I
    I --> J["List[float] or<br/>FusionResult details"]
```

Two structural details matter for developers. The function validates that both vectors have equal length and raises on mismatch *before* any computation, and it short-circuits empty inputs to an empty list (or an empty `FusionResult`). The heavy default path (`fixed_pos`, no details requested) delegates wholesale to the Rust accelerator when the `thermoidp_rs` package is importable — the Python function becomes a thin adapter that converts argument types and calls `thermoidp_rs.fuse_plm_scores` — so under default flags intermediate developers are actually executing the Rust port, which is bit-identical by test contract.

Sources: [fusion.py](/src/thermoidp/fusion.py#L129-L215), [fusion.py](/src/thermoidp/fusion.py#L168-L182), [fusion.rs](/rust/src/fusion.rs#L112-L155), [test_fusion.py](/tests/test_fusion.py#L45-L58)

## Polarity Alignment Without Labels: The Three Sign Modes

A physics score's "higher = more clumping" polarity does not automatically match a given pLM's "higher = fitter" convention (e.g., in the Bolognesi 2019 TDP-43 yeast assay, clumps are protective, so raw clumping scores correlate *negatively* with the label). The `sign_mode` parameter resolves this using only `r_bt`, the Spearman correlation between the two score vectors — no assay measurements involved:

| Sign mode | `sign_factor` | Behavior | Trade-off |
|---|---|---|---|
| `"fixed_pos"` (Rule 1 default) | `+1.0` | Always adds physics positively | Simplest and benchmark-canonical; wrong if the base model's score convention inverts the physics direction |
| `"unsupervised_sign"` | `+1` if `r_bt ≥ 0`, else `−1` | Binary flip from rank agreement | Corrects inverted conventions, but the physics magnitude is fixed at `weight` regardless of agreement strength |
| `"unsupervised_corr"` (Rule 2 default) | `r_bt` itself | Continuous coupling in `[−1, 1]` | Scales the physics contribution by how much the two signals actually agree; automatically attenuates when they disagree |

> [!TIP]
> `unsupervised_corr` has a built-in safety property: when `r_bt ≈ 0` (the two signals are unrelated on a given protein), the physics term vanishes without any special-casing, because `coeff = alpha × r_bt` collapses to zero. The fusion strength is thus *self-regulating per protein* — this is why the gated rule adopts it as the default even though the ungated benchmark rule pins `fixed_pos`.

The three modes are exhaustively validated in tests across both polarity regimes: the parity test constructs `thermo` vectors with correlation `+1` and `−1` against `plm` and asserts that the recovered `sign_factor` has the correct sign in each case, with the full formula `zb[i] + 0.70 · r_bt · gate · zt[i]` reproduced to `1e-14`.

Sources: [fusion.py](/src/thermoidp/fusion.py#L189-L199), [fusion.py](/src/thermoidp/fusion.py#L201-L215), [test_fusion.py](/tests/test_fusion.py#L61-L94)

## Rule 2 — Confidence-Gated Blending (`fuse_af2_gated`)

The gated rule (`AF2Mut_corr`) makes the physics coefficient *variant-dependent*, driven by AlphaFold2's per-residue confidence. The gate weight is a clipped linear ramp, and the fused score is:

```
w_dis(v)    = clip((plddt_cutoff − pLDDT(v)) / plddt_scale, 0.0, 1.0)      # defaults: 75.0, 25.0
s_fused(v)  = z(plm)(v) + alpha × sign_factor × w_dis(v) × z(thermo)(v)     # alpha default: 0.70
```

The ramp semantics: at `pLDDT ≥ 75` the gate is identically `0.0` (fully folded — physics is switched off); it grows linearly through the "twilight zone" (`50 < pLDDT < 75`) and saturates at full weight `1.0` for `pLDDT ≤ 50` (confidently disordered). Missing or non-finite pLDDT values are treated conservatively as `85.0` (`missing_plddt_default`), i.e., folded/no-op — the system never injects physics based on absent confidence data. A second gate mode, `"assay"`, replaces the per-variant ramp with a single scalar `g = fraction of valid pLDDT < assay_plddt_cutoff` applied uniformly to all variants of the assay.

> [!TIP]
> The implementation enforces a **bitwise no-op guarantee**: because the fused score is computed as `b if g == 0.0 else b + coeff·g·t`, variants at or above the cutoff return `z(plm)(v)` *exactly* — not `z(plm) + 0.0·z(thermo)` through the float-add path. The Rust unit test asserts literal `assert_eq!` equality between fused and standardized pLM scores at folded sites, and the Python test asserts `res.scores[i] == zb[i]` (identity, not tolerance). This means gated fusion can only ever *change* scores at low-confidence sites.

With defaults (`alpha=0.70`, `cutoff=75`, `scale=25`, `sign_mode="unsupervised_corr"`, `gate_mode="per_mutant"`), this rule reproduces the published `AF2Mut_corr` result: positive all-217 point estimates across 6/6 diverse ProteinGym baselines, with grouped 95% CIs strictly positive for 3/6 and crossing zero for 3/6. The pLDDT gate's biological rationale, the choice of the 75/25 constants, and per-baseline effects are analyzed on the next page, [AlphaFold2 pLDDT Confidence Gating](12-alphafold2-plddt-confidence-gating).

Sources: [fusion.py](/src/thermoidp/fusion.py#L218-L265), [fusion.py](/src/thermoidp/fusion.py#L299-L340), [fusion.py](/src/thermoidp/fusion.py#L342-L359), [fusion.rs](/rust/src/fusion.rs#L157-L257), [fusion.rs](/rust/src/fusion.rs#L280-L313)

## Empirical Anchors: Why These Exact Coefficients

The default constants are not arbitrary hyperparameters — they are the specific values at which the label-free rules were *pre-committed* and then evaluated. The benchmark protocol (reproduced deterministically by `scripts/compute_gated_fusion_cis.py`) uses a grouped hierarchical bootstrap: groups are `(UniProt_ID, Selection Type)` pairs sorted lexicographically (200 groups over 5 selection types), `n_boot=5000` resamples from `numpy.random.default_rng(seed=42)`, averaged equally across selection types — the exact ProteinGym v1.3 two-level aggregation.

| Rule / configuration | Baselines | All-217 result (Δρ) |
|---|---|---|
| Ungated, `weight=0.20`, `fixed_pos` | ESMC-600M | `+0.0107` (5.5σ), won 161/217 |
| Ungated, `weight=0.20`, `fixed_pos` | ESM2-650M | `+0.0101` (5.2σ), won 154/217 |
| Ungated, `weight=0.20`, `fixed_pos` | GEMME | `+0.0052` |
| Gated `AF2Mut_corr_0.7`, per-mutant | VenusREM, ProSST-2048, VespaG, GEMME, ESM2-650M, ESMC-600M | Positive point estimate 6/6; CI > 0 for 3/6 |

Note the deliberate asymmetry in defaults: the *ungated* rule ships with `fixed_pos` because that is the exact configuration behind the published 5σ-scale sequence-only results, while the *gated* rule ships with `unsupervised_corr` because the gate makes per-assay polarity alignment valuable once physics only fires on disordered sites. On the three disordered amyloid benchmarks specifically, gating lifts strong baselines substantially (VenusREM `0.509 → 0.551`; ProSST-2048 `0.525 → 0.563`), and across the 161 studies with mean pLDDT ≥ 85 the gate changes `|ρ|` by only `−0.0003` — quantifying the cost of the no-op guarantee. Full benchmark methodology lives in [ProteinGym Benchmark Methodology](22-proteingym-benchmark-methodology) and caveats in [Results Interpretation and Honest Limits](23-results-interpretation-and-honest-limits).

Sources: [fusion.py](/src/thermoidp/fusion.py#L8-L10), [fusion.py](/src/thermoidp/fusion.py#L142-L144), [compute_gated_fusion_cis.py](/scripts/compute_gated_fusion_cis.py#L1-L30), [compute_gated_fusion_cis.py](/scripts/compute_gated_fusion_cis.py#L42-L60), [README.md](/README.md#L57-L65)

## One Contract, Three Runtimes: Python, Rust, and TypeScript Parity

The blending rules are implemented three times with a shared behavioral contract, and each runtime preserves the same `FusionResult` diagnostic shape (`scores`, `r_bt`, `sign_factor`, `gate_weights`, `mean_gate`, `n_gated_variants`, `n_untouched_variants`):

| Aspect | Python (`fusion.py`) | Rust (`fusion.rs`) | TypeScript (`thermoidp.ts`) |
|---|---|---|---|
| Standard library | Pure stdlib (`math`, `statistics.median`) | `#![forbid(unsafe_code)]`, no deps | No deps, 100% client-side |
| Return convention | `List[float]`, or `FusionResult` when `return_details=True` | `Result<Vec<f64>, String>` (errors as `Err`) | Always returns full `FusionResult` |
| Constant-variance guard | `std <= 1e-12` → zeros | Same `1e-12` guard | Same `1e-12` guard |
| Spearman ties | Exact average ranks, matches `scipy.stats.spearmanr` to `< 1e-12` | Same algorithm, `total_cmp` ordering | Same algorithm, JS number sort |
| Rust delegation | `fixed_pos` + no-details path delegates to `thermoidp_rs` | Canonical | N/A (browser) |

The parity is enforced by tests, not by convention: `tests/test_fusion.py` verifies the exact ungated formula `f = b + 0.20·t` to `< 1e-14` (including raw `standardize="none"` mode), and the web parity suite checks the TypeScript engine against the audited reference to `< 1e-12` floating-point agreement. Cross-runtime enforcement strategy is detailed in [Cross-Language Parity Testing](20-cross-language-parity-testing) and the TypeScript side in [TypeScript Engine Parity](18-typescript-engine-parity).

Sources: [thermoidp.ts](/web/src/engine/thermoidp.ts#L197-L205), [thermoidp.ts](/web/src/engine/thermoidp.ts#L1237-L1284), [thermoidp.ts](/web/src/engine/thermoidp.ts#L1286-L1369), [test_fusion.py](/tests/test_fusion.py#L45-L58)

## Boundary Conditions and Deterministic Guarantees

The fusion functions define precise behavior at every edge case, all of which are test-pinned:

| Edge case | Guaranteed behavior |
|---|---|
| Empty input vectors | Return `[]` / zeroed `FusionResult` (`r_bt=0.0`, empty gates) — no error |
| Length mismatch (`plm` vs `thermo` vs `plddt`) | `ValueError` / `Err` raised before any computation, with per-vector lengths in the message |
| `plddt_scale <= 0` | Rejected with `ValueError` / `Err` (division-by-zero in the gate ramp is unreachable) |
| `NaN`/`inf`/`None` pLDDT | Treated as `missing_plddt_default=85.0` → gate `0.0` → bitwise no-op |
| All-folded assay (every pLDDT ≥ 85) | `n_gated_variants == 0`, fused scores `== z(plm)` exactly, and `Spearman(fused, plm) == 1.0` to `< 1e-14` |
| Constant score vector | Standardization yields zeros (the `1e-12` guard) |
| All-non-finite input | Imputation falls back to `0.0` for every element |
| Unknown `sign_mode` / `standardize` / `gate_mode` | Explicit error listing the three accepted values — no silent default |

The all-folded guarantee deserves emphasis because it converts the gate from a heuristic into a *contract*: an assay composed entirely of high-confidence residues receives a fused ranking provably identical to the base pLM's standardized ranking. This is verified in both directions in the Rust and Python test suites (`test_af2_gated_folded_noop_guarantee` and `test_fuse_af2_gated_exact_formula_and_plddt85_noop_guarantee`), including `None` and `NaN` pLDDT entries.

Sources: [test_fusion.py](/tests/test_fusion.py#L61-L103), [test_fusion.py](/tests/test_fusion.py#L106-L123), [fusion.rs](/rust/src/fusion.rs#L259-L313), [fusion.py](/src/thermoidp/fusion.py#L271-L276)

## Invoking the Rules: API and CLI Surface

Both rules are exported at package top level (`fuse_plm_scores`, `fuse_af2_gated`, plus the primitives `zscore` and `spearman_correlation`) alongside `FusionResult`, so the full blending math is reachable from a single import. The CLI exposes them as the `thermoidp fuse` subcommand, which reads a CSV of variant scores and either takes a `--thermo-col` of precomputed ThermoIDP scores or *recomputes them on the fly* from `--seq/--fasta/--preset` plus a mutant column. Supplying a `--plddt-col` routes to the gated rule with `alpha`, `plddt-cutoff`, `plddt-scale`, `sign-mode`, and `gate-mode` flags; omitting it routes to the ungated rule.

> [!TIP]
> The CLI contains one deliberate mapping: when no pLDDT column is provided, a requested `sign_mode="unsupervised_corr"` is silently remapped to `"fixed_pos"` for the ungated path (cli.py L194–L200). This keeps the CLI's ungated output bit-identical to the published ProteinGym sequence-only protocol regardless of the flag passed — if you need continuous correlation coupling without a gate, call `fuse_plm_scores(sign_mode="unsupervised_corr")` from the Python API directly.

Sources: [__init__.py](/src/thermoidp/__init__.py#L24-L30), [__init__.py](/src/thermoidp/__init__.py#L88-L91), [cli.py](/src/thermoidp/cli.py#L1-L7), [cli.py](/src/thermoidp/cli.py#L142-L200)

## Where to Go Next

The blending rules above answer *how* the two signal channels combine. The natural continuation in this documentation set:

- [AlphaFold2 pLDDT Confidence Gating](12-alphafold2-plddt-confidence-gating) — the biological rationale for the 75/25 gate constants and per-baseline gating effects
- [Additive Energy Channels](8-additive-energy-channels) and [Incremental Mutation Scoring Algorithm](10-incremental-mutation-scoring-algorithm) — how the `thermo_scores` fed into the fusion are computed
- [ProteinGym Benchmark Methodology](22-proteingym-benchmark-methodology) — how the +0.20/AF2Mut_corr_0.7 configurations were evaluated across 217 assays
- [Cross-Language Parity Testing](20-cross-language-parity-testing) and [TypeScript Engine Parity](18-typescript-engine-parity) — how the three-runtime `< 1e-12` agreement is enforced in CI
- [Results Interpretation and Honest Limits](23-results-interpretation-and-honest-limits) — where blending helps, where it does not, and why 3/6 gated CIs cross zero
