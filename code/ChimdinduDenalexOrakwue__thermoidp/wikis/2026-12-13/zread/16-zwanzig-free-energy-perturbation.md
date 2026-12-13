

This page documents the **exact Zwanzig Boltzmann free-energy perturbation (FEP) engine** implemented in the Rust accelerator at `rust/src/calvados2.rs`. Rather than re-simulating every mutant, ThermoIDP samples one converged wild-type (WT) CALVADOS-2 Langevin ensemble and reweights it under each mutant's perturbed pair potential — computing ΔF, its energy decomposition, reweighted R_g, and sampling-quality diagnostics in closed form per frame. This page sits immediately after [CALVADOS-2 Langevin Dynamics](15-calvados-2-langevin-dynamics) and covers everything from the estimator's mathematical contract down to the memory-layout decisions that make it exact and fast. All quantities are in **kJ/mol and nm** throughout.

Sources: [calvados2.rs](rust/src/calvados2.rs#L1-L13)

## Two Zwanzig Layers in ThermoIDP: Disambiguation First

ThermoIDP contains two distinct statistical-mechanical layers, and conflating them is the most common reading error. The **closed-form macrostate engine** (`scorer.rs`) evaluates three-state Boltzmann weights (`ZS_Additive`, `ZS_2Macro`, `ZS_3Macro`) analytically from residue-scale scales with O(L) precomputation — that engine is documented in [Macrostate Potentials and Boltzmann Weights](9-macrostate-potentials-and-boltzmann-weights) and [Incremental Mutation Scoring Algorithm](10-incremental-mutation-scoring-algorithm). The **trajectory-reweighting FEP engine** (`calvados2.rs`) documented here operates on sampled conformations instead: it takes MD frames of the WT ensemble, computes per-frame energy differences ΔU(x) between mutant and WT force fields, and applies the Zwanzig exponential average. One works from sequence alone; the other works from explicit 3D coordinates.

Sources: [calvados2.rs](rust/src/calvados2.rs#L1-L13), [scorer.rs](rust/src/scorer.rs#L1-L7), [scorer.rs](rust/src/scorer.rs#L39-L66)

## The Estimator: ΔF = −RT ln⟨exp(−βΔU)⟩

The engine implements the classical Zwanzig relation between the mutant free energy ΔF and the WT ensemble average of the perturbation energy ΔU(x) = U_mut(x) − U_WT(x):

```
ΔF = −RT · ln⟨ exp(−β·ΔU) ⟩_WT        with β = 1/(RT)
```

The thermal energy RT is derived from the physical gas constant at the simulation temperature (`rt = GAS_CONSTANT * temp_k * 1e-3` in kJ/mol), and `beta = 1.0 / wt.rt` is computed once per batch. Direct exponentiation of `exp(−β·ΔU)` overflows or underflows for large perturbations, so the implementation applies the standard **max-shift trick**: it first finds `min_bdu = min_f(β·ΔU_f)` across frames, then accumulates weights `w_f = exp(−(β·ΔU_f − min_bdu))`, which are guaranteed to lie in (0, 1]. Since ⟨e^(−βΔU)⟩ = e^(min_bdu) · ⟨w⟩, the identity collapses to the implemented expression `df_mono_kj = (min_bdu − ln(⟨w⟩)) / β` — a mathematically exact reformulation, not an approximation.

| Formulation | Expression | Numerical risk |
|---|---|---|
| Naive | `ln(mean(exp(−β·ΔU)))` | Overflow/underflow for \|β·ΔU\| ≳ 700 |
| Shifted (implemented) | `(min βΔU − ln(mean(w)))/β`, `w = exp(−(βΔU − min βΔU))` | Weights ∈ (0, 1]; no overflow path |

Sources: [calvados2.rs](rust/src/calvados2.rs#L145-L154), [calvados2.rs](rust/src/calvados2.rs#L1085-L1086), [calvados2.rs](rust/src/calvados2.rs#L1144-L1167)

## Pipeline Architecture: One Ensemble, Many Mutants

The entry point `simulate_calvados2_fep` orchestrates three stages: (1) sample the WT ensemble across replicas, (2) precompute per-site perturbation tables for all 20 amino-acid substitutions at every residue, and (3) evaluate the exact Zwanzig sum per mutant by composing table rows with pairwise cross-terms. The mutant strings are parsed and validated against the WT sequence up-front (respecting a user `offset` for residue numbering), and an empty mutation string is accepted as the identity label `"WT"`.

```mermaid
flowchart TD
    A["simulate_calvados2_fep(wt_seq, mutations, temp_k, ionic_m, ph, offset, ...)"] --> B["ChainModel::new: per-bead MW/sigma/lambda/q + N x N pair matrices"]
    B --> C["Stage 1: WT ensemble\nrun_langevin_replica x n_replicas\n(rayon parallel, seed + r*7919)"]
    C --> D["frames: M conformations\nrgs: M radius-of-gyration values"]
    D --> E["Stage 2: compute_site(i) for i in 0..N\nDelta-U_AH and Delta-U_DH for all 20 AA\nper frame, stored as f32 rows"]
    E --> F["site_tables: N sites x 20 AA x M frames"]
    F --> G["Stage 3: eval_mut per mutant\nsum single-site rows + exact\npairwise cross-terms"]
    G --> H["Max-shifted Zwanzig weights\nw = exp(-(beta*DeltaU - min))"]
    H --> I["Vec of FepMutantResult"]
    I --> J["FepBatchResult (WT Rg stats + mutants)"]
```

Stage 1 reuses the exact replica machinery of [CALVADOS-2 Langevin Dynamics](15-calvados-2-langevin-dynamics): replicas run in parallel via `rayon` when `n_replicas > 1` and the `parallel` feature is on, and frames are only captured during the production phase. Guard rails are validated at entry (`n_replicas >= 1`, `save_stride >= 1`) and a batch fails loudly if no production frames were sampled.

Sources: [calvados2.rs](rust/src/calvados2.rs#L904-L939), [calvados2.rs](rust/src/calvados2.rs#L941-L1011), [calvados2.rs](rust/src/calvados2.rs#L1006-L1008)

## Exact ΔU Decomposition: Why the Sum Is Closed-Form

CALVADOS-2's potential is **pairwise additive**: harmonic bonds depend only on distance and the fixed constants `K_BOND = 8033 kJ/(mol·nm²)`, `R0_BOND = 0.38 nm` — neither depends on residue identity, so bonded terms cancel **exactly** in ΔU and never enter the FEP code. What remains is the nonbonded pair energy over pairs with |i − j| ≥ 2: Ashbaugh-Hatch Lennard-Jones (cutoff 2.0 nm) plus Debye-Hückel Yukawa (cutoff 4.0 nm). A mutation at one bead changes only that bead's σ, λ, and q, so ΔU decomposes into single-site terms (mutated bead vs. every untouched neighbor) plus **pairwise cross-terms** when two mutated beads interact with each other. Because κ, ε_yu, and the Yukawa shift are functions of temperature and ionic strength only — not of sequence — the electrostatic perturbation at a site is exactly `(q_mut − q_WT)·V_Yukawa(r)` with the WT potential evaluated as-is.

```mermaid
graph LR
    S1["Single-site terms\nsum over mutations p:\ndU_AH(p) + dU_DH(p)\nfrom site_tables"] --> T
    S2["Pairwise cross-terms\nfor mutated pairs p,q with\n|p-q| >= 2:\nmixed 4-term AH difference\n+ dq_p * dq_q * V_Yukawa"] --> T
    S3["Bonded terms\ncancel exactly\n(k, r0 are identity-independent)"] --> T["du_tot per frame"]
    T --> W["w_f = exp(-(beta*dU_f - min beta*dU))"]
    W --> F["dF = (min beta*dU - ln(mean w)) / beta"]
```

> [!TIP]
> The cross-term loop silently skips mutation pairs with |p₁ − p₂| ≤ 1. This is not an approximation: the nonbonded energy excludes |i − j| ≤ 1 pairs entirely, and bonded energy is identity-independent, so two mutations on adjacent residues genuinely have zero interaction cross-term. The skip condition is an exactness guarantee, not a shortcut.

Sources: [calvados2.rs](rust/src/calvados2.rs#L25-L36), [calvados2.rs](rust/src/calvados2.rs#L152-L154), [calvados2.rs](rust/src/calvados2.rs#L237-L277), [calvados2.rs](rust/src/calvados2.rs#L292-L295), [calvados2.rs](rust/src/calvados2.rs#L1017-L1064), [calvados2.rs](rust/src/calvados2.rs#L1105-L1142)

## Single-Site Perturbation Tables: The Amortization Core

Stage 2 is the performance linchpin. For each residue i, `compute_site` walks every saved frame and every non-adjacent neighbor j (within the 4 nm Yukawa cutoff) and accumulates, for **all 20 amino-acid substitutions simultaneously**, the AH difference `E(mut_a, j) − E(WT_i, j)` and the DH difference `(q_a + terminal − q_WT)·V(r)`. The results are stored as two f32 arrays of shape `20 × M` per site, laid out **site-major** so that the (site, amino-acid) row is contiguous — enabling the per-mutant stage to consume a clean slice `site_tables[p][a*M .. (a+1)*M]` per mutation. Terminal charges (+1 on residue 0, −1 on the last) and pH-dependent histidine charge are folded into the candidate charges `q_a` so the tables are correct at chain termini. Along the way the same pass counts WT heavy contacts (r < 0.8 nm at sequence separation ≥ 3) per site, averaged over frames.

The table cost is O(N · M · 20 · ⟨neighbors⟩), paid **once per sequence**, after which each additional mutant costs only O(m · M) row summations — the entire batch of mutants amortizes a single MD sampling budget. Note the deliberate mixed precision: tables are stored as `f32` (halving memory bandwidth; for M = 1000 frames and N = 100 residues the two tables occupy ~16 MB total), while per-frame accumulation into `du_tot` and all Zwanzig sums are computed in `f64`.

> [!TIP]
> The f32 storage is a bandwidth-optimized lossy cache of ΔU per (residue, substitution, frame), but it is the only lossy step in the pipeline: everything downstream — cross-terms, weights, ΔF, ESS — accumulates in f64. This matches the zero-unsafe, exact-parity philosophy documented in [Safe Rust Performance Design](13-safe-rust-performance-design).

Sources: [calvados2.rs](rust/src/calvados2.rs#L1013-L1024), [calvados2.rs](rust/src/calvados2.rs#L1027-L1071), [calvados2.rs](rust/src/calvados2.rs#L1074-L1083), [calvados2.rs](rust/src/calvados2.rs#L1092-L1103)

## Multi-Mutant Cross-Terms: The Exact Mixed Difference

For multi-point mutants, single-site tables are insufficient whenever two mutated beads interact with *each other* — the energy contains terms quadratic in both perturbations. The engine adds, for every mutation pair (p, q) with |p − q| ≥ 2 and every frame, the exact **four-term AH mixed difference**:

```
E(mut_p, mut_q) − E(mut_p, WT_q) − E(WT_p, mut_q) + E(WT_p, WT_q)
```

and, when both substitutions change charge, the electrostatic cross-term `Δq_p · Δq_q · ε_yu · (e^(−κr)/r − shift)`. This is the discrete mixed second derivative of the pair energy surface, and it is what upgrades the FEP from "valid for single mutants only" to **exact for arbitrary multi-mutants** on a pairwise-additive force field. The four AH evaluations reuse the parameterized helper `pair_energy_ah_params`, and cross terms are accumulated both into the per-frame `du_tot` (feeding the exponential average) and into a separate `sum_pair` accumulator for reporting.

| Term type | Formula | Where computed |
|---|---|---|
| Single-site AH | `E(σ_a,λ_a ; σ_j,λ_j) − E(σ_WT,λ_WT ; σ_j,λ_j)` | Site tables (stage 2) |
| Single-site DH | `(q_a + terminal − q_WT_i) · V_Yukawa(r)` | Site tables (stage 2) |
| Pair AH cross | 4-term mixed difference above | Per-mutant loop (stage 3) |
| Pair DH cross | `Δq_p · Δq_q · V_Yukawa(r)` | Per-mutant loop (stage 3) |
| Bonded | exact cancellation (identity-independent) | Omitted by design |

Sources: [calvados2.rs](rust/src/calvados2.rs#L1105-L1142), [calvados2.rs](rust/src/calvados2.rs#L254-L268)

## Diagnostics: Reweighted R_g, Linear Response, and Effective Sample Size

Beyond ΔF, each `FepMutantResult` carries observables that make the estimate auditable. **Reweighted R_g** computes the mutant's mean radius of gyration directly from the Boltzmann weights, `Σ w_f·Rg_f / Σ w_f − ⟨Rg⟩_WT` — the ratio form makes any overall weight normalization cancel. The **linear-response estimate** `Δ⟨Rg⟩ ≈ −β·Cov(Rg, ΔU)` is reported alongside as `drg_lin_nm`, providing a cheap first-order cross-check: large divergence between the two signals heavy reweighting. **Kish effective sample size fraction**, `ess_frac = (Σw)² / (M·Σw²) ∈ (0, 1]`, quantifies how many frames effectively survive the reweighting — the single most important honesty metric for any FEP estimate, connecting directly to the limitations discussed in [Results Interpretation and Honest Limits](23-results-interpretation-and-honest-limits).

| Field | Meaning | Computation |
|---|---|---|
| `df_mono_kj` | Mutant folding-free-energy shift (kJ/mol) | `(min βΔU − ln⟨w⟩)/β` |
| `du_mean_kj` | Mean perturbation energy | `mean(ΔU)` over frames |
| `du_ah_kj` / `du_dh_kj` | AH / DH contributions to ⟨ΔU⟩ | Single-site accumulators ÷ M |
| `du_pair_cross_kj` | Multi-mutant cross-term contribution to ⟨ΔU⟩ | Cross-term accumulator ÷ M |
| `drg_reweight_nm` | Fully reweighted ΔR_g | `Σw·Rg/Σw − ⟨Rg⟩_WT` |
| `drg_lin_nm` | Linear-response ΔR_g | `−β·Cov(Rg, ΔU)` |
| `ess_frac` | Kish effective sample size fraction | `(Σw)²/(M·Σw²)` |
| `wt_contact_sum` | WT intrachain contacts at the mutated site (r < 0.8 nm, sep ≥ 3) | Frame-averaged count |

Note that `du_mean_kj` is exactly the sum of the three decomposition fields — the mean is linear, so the AH/DH/cross split partitions it without residue — whereas ΔF itself, being an exponential average, is not decomposable this way.

Sources: [calvados2.rs](rust/src/calvados2.rs#L878-L891), [calvados2.rs](rust/src/calvados2.rs#L1155-L1176), [calvados2.rs](rust/src/calvados2.rs#L1043-L1045)

## API Surface and Data Contracts

The batch entry point has a fixed physics-parameterized signature; every parameter below maps to a verified branch in `simulate_calvados2_fep` or the underlying `ChainModel::new` constructor (which validates temperature positivity, non-negative ionic strength, finite pH, and sequence length ≥ 2). The return value `FepBatchResult` bundles WT ensemble statistics with the per-mutant vector, so downstream consumers can interpret mutant ΔR_g values against the sampled WT baseline in a single object.

| Parameter | Type | Role |
|---|---|---|
| `wt_seq` | `&str` | Wild-type sequence (cleaned and validated) |
| `mutations` | `&[String]` | Mutant strings, e.g. `"E22G"` or `"E22G:D23N"`; empty ⇒ `"WT"` |
| `temp_k` / `ionic_m` / `ph` | `f64` | Physical conditions; fix ε_w(T), Bjerrum length, κ, His charge |
| `offset` | `i32` | Residue numbering offset for mutant parsing |
| `n_eq_steps` / `n_prod_steps` / `save_stride` | `usize` | Langevin phase lengths and frame capture stride |
| `n_replicas` | `usize` | Independent WT trajectories pooled into one ensemble |
| `seed` | `u64` | Base seed; replica r uses `seed + r·7919` |

Sources: [calvados2.rs](rust/src/calvados2.rs#L904-L924), [calvados2.rs](rust/src/calvados2.rs#L131-L146), [calvados2.rs](rust/src/calvados2.rs#L893-L900), [calvados2.rs](rust/src/calvados2.rs#L1192-L1198)

On the Python boundary, the crate is compiled with an optional `python` feature that exposes the engine through PyO3 bindings (`abi3-py39`, GIL released around heavy compute via `py.detach()`), following the same binding architecture used by the batch scorer — the mechanics of that layer are covered in [PyO3 Zero-Copy Bindings](14-pyo3-zero-copy-bindings).

Sources: [lib.rs](rust/src/lib.rs#L1-L23), [lib.rs](rust/src/lib.rs#L77-L100)

## Determinism, Parallelism, and Complexity

Reproducibility is structural: replica r of the WT ensemble is seeded with `seed.wrapping_add(r * 7_919)` in the FEP path — a different multiplier than the 100_003 used by the R_g-only simulator, so identical base seeds produce *different but individually deterministic* trajectories across the two entry points. Parallelism operates at two granularities: replica sampling parallelizes whenever `n_replicas > 1` (rayon `into_par_iter` under the `parallel` feature), and per-mutant evaluation switches to rayon only when **≥ 16 mutants** are requested — below that threshold, task-spawn overhead would exceed the O(m·M) evaluation cost of small batches. Site-table construction is parallelized over residues unconditionally (when the feature is enabled).

| Workload | Cost model | Parallel trigger |
|---|---|---|
| WT sampling (per replica) | O(steps · pair interactions) | `n_replicas > 1` |
| Site tables | O(N · M · 20 · ⟨neighbors⟩), once per sequence | Always (feature-gated) |
| Mutant evaluation | O(m·M) single-site + O(m²·M) cross-terms | `mutations.len() >= 16` |

Compared against the naive alternative — running separate MD for every mutant — the amortized design trades one ensemble's sampling cost for a table build plus cheap reweighting: for B mutants, brute force scales as O(B · MD-cost) while the FEP path scales as O(MD-cost + N·20·M + B·(m·M + m²·M)). Correctness of the underlying forces and potentials is pinned by in-crate tests, including finite-difference force/energy consistency and validation of computed R_g against experimental SAXS values for reference IDPs from the Tesei benchmark.

Sources: [calvados2.rs](rust/src/calvados2.rs#L943-L996), [calvados2.rs](rust/src/calvados2.rs#L1074-L1083), [calvados2.rs](rust/src/calvados2.rs#L1179-L1190), [calvados2.rs](rust/src/calvados2.rs#L950-L983), [calvados2.rs](rust/src/calvados2.rs#L806-L811), [calvados2.rs](rust/src/calvados2.rs#L1200-L1264), [calvados2.rs](rust/src/calvados2.rs#L1266-L1299)

## Structural Summary and Reading Path

The data flow can be compressed into one interaction view: `ChainModel` supplies parameters to both the replica integrator (producing frames and Rg) and the site-table builder; site tables feed the per-mutant Zwanzig evaluator; evaluator outputs aggregate into `FepBatchResult`. Everything runs under `#![forbid(unsafe_code)]` with optional rayon — consistent with the design constraints documented in [Safe Rust Performance Design](13-safe-rust-performance-design).

```mermaid
classDiagram
    class ChainModel {
        +n: usize
        +rt: f64
        +kappa: f64
        +eps_yu: f64
        +sig_ij: Vec_f64
        +lam_ij: Vec_f64
        +qq_eps_ij: Vec_f64
    }
    class FepBatchResult {
        +wt_rg_rms_nm: f64
        +wt_rg_mean_nm: f64
        +n_frames: usize
        +mutants: Vec_FepMutantResult
    }
    class FepMutantResult {
        +df_mono_kj: f64
        +du_ah_kj: f64
        +du_dh_kj: f64
        +du_pair_cross_kj: f64
        +drg_reweight_nm: f64
        +ess_frac: f64
    }
    ChainModel ..> FepMutantResult : rt, kappa, eps_yu, WT params
    FepMutantResult *-- FepBatchResult : aggregated per batch
```

Three properties distinguish this implementation from textbook FEP: **exactness** (closed-form pairwise decomposition with no cross-term truncation), **diagnostics-first reporting** (ESS and dual R_g estimators shipped with every result), and **amortized sampling** (one WT ensemble serves an unbounded mutant batch). For the machinery underneath — the BAOAB integrator and force field that generate the frames — continue to [CALVADOS-2 Langevin Dynamics](15-calvados-2-langevin-dynamics); for the seed hierarchy that makes replica ensembles reproducible, see [Deterministic PRNG Design](17-deterministic-prng-design); for how parity between this Rust engine and the reference Python implementation is enforced, see [Cross-Language Parity Testing](20-cross-language-parity-testing).
