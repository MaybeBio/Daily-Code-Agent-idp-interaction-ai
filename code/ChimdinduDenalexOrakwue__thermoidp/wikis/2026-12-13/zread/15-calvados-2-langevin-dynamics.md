

This page documents ThermoIDP's native Rust implementation of the **CALVADOS-2 coarse-grained Langevin molecular dynamics** engine — a zero-`unsafe`, deterministic simulator for intrinsically disordered protein (IDP) chains that produces ensemble observables (radius of gyration, end-to-end distance) and feeds wild-type ensembles into the downstream Zwanzig free-energy perturbation machinery. We walk through the physics model, the precomputation strategy, the exact BAOAB integrator, the initialization protocol, the multi-replica aggregation, and the Python-facing API.

Sources: [calvados2.rs](rust/src/calvados2.rs#L1-L17), [lib.rs](rust/src/lib.rs#L1-L6)

## Where the Engine Sits in ThermoIDP

The engine lives in a single self-contained module, `rust/src/calvados2.rs` (~1400 lines), compiled under `#![forbid(unsafe_code)]` and exposed to Python via the `thermoidp_rs` PyO3 crate. The design is a strict pipeline: a `ChainModel` precomputes all physics tables once per sequence, replica runners integrate BAOAB dynamics in parallel via `rayon`, and observables collapse into an `RgSimResult` before crossing the language boundary. Everything below runs on the GIL-free path described in [PyO3 Zero-Copy Bindings](14-pyo3-zero-copy-bindings); the random-number backbone is detailed in [Deterministic PRNG Design](17-deterministic-prng-design).

```mermaid
graph TD
    PY["thermoidp.simulate_calvados2_rg<br/>(Python wrapper, needs extra 'cg')"] --> RS["PyO3 binding simulate_calvados2_rg<br/>(GIL released via py.detach)"]
    RS --> CM["ChainModel::new<br/>per-bead tables + n x n pair matrices"]
    RS --> ORCH["Orchestrator<br/>(rayon replica fan-out)"]
    ORCH -->|"replica seed = seed + r x 100003"| REP["run_langevin_replica x R"]
    REP --> INIT["SAW init + Maxwell-Boltzmann velocities"]
    INIT --> LOOP["BAOAB phases:<br/>soft eq -> eq -> production"]
    LOOP --> FORCES["compute_forces:<br/>bonds + Ashbaugh-Hatch + Yukawa"]
    FORCES --> LOOP
    LOOP --> OBS["Rg / ReE / block-averaged SE"]
    OBS --> RES["RgSimResult"]
    RES --> DICT["Python dict:<br/>rg_mean_nm, rg_se_nm, ..."]
    ORCH -.->|WT ensemble| FEP["simulate_calvados2_fep<br/>(Zwanzig reweighting, Page 16)"]
```

Sources: [calvados2.rs](rust/src/calvados2.rs#L1-L17), [lib.rs](rust/src/lib.rs#L318-L363)

## The CALVADOS-2 Force Field, Verbatim

The module implements the exact CALVADOS-2 force field from Tesei et al. (PNAS 2021) and Tesei & Lindorff-Larsen (Open Research Europe 2023), in simulation units of **nm / Da / kJ/mol / ps**. Three energy terms act on the chain: harmonic backbone bonds, Ashbaugh-Hatch short-range Lennard-Jones, and Debye-Hückel (Yukawa) electrostatics — integrated with the BAOAB Langevin scheme. All numerical constants are compile-time `pub const` values rather than magic literals scattered through the code.

| Interaction | Potential form | Key parameters |
|---|---|---|
| Backbone bonds | `U = ½·k·(r − r₀)²` | `k = 8033 kJ/(mol·nm²)`, `r₀ = 0.38 nm` |
| Short-range (Ashbaugh-Hatch) | Piecewise LJ, λ-scaled attractive branch | `ε = 0.8368 kJ/mol`, `r_c = 2.0 nm`, `R_WCA = 2^(1/6)·σ` |
| Electrostatics (Debye-Hückel) | Shifted, truncated Yukawa | `r_c = 4.0 nm`, temperature-dependent `ε_w(T)`, screening `κ` |
| Thermostat | BAOAB Langevin | `dt = 0.01 ps`, `γ = 0.01 ps⁻¹` (production) |

Sources: [calvados2.rs](rust/src/calvados2.rs#L1-L17), [calvados2.rs](rust/src/calvados2.rs#L25-L36)

## ChainModel: Precomputing the Physics

`ChainModel::new` is the single constructor that validates inputs and materializes every quantity the integrator will ever need, so the hot loop performs **no amino-acid lookups and no chemistry arithmetic**. It enforces sequence length ≥ 2, positive temperature, non-negative ionic strength, and finite pH. Per bead, it copies molecular weight, hydropathy λ, and σ from the CALVADOS-2 scales (documented in [Chemistry Scales Reference](7-chemistry-scales-reference)), assigns pH-dependent histidine charge via `his_charge(ph)`, and applies CALVADOS-2 terminal patches: the N-terminus gains `+1` charge and `+2 Da`, the C-terminus gains `−1` charge and `+16 Da`.

Electrostatics are fully derived from the environment instead of being tabulated: the dielectric constant of water follows the empirical polynomial `ε_w(T) = 5321/T + 233.76 − 0.9297·T + 1.417×10⁻³·T² − 8.292×10⁻⁷·T³`, from which the Bjerrum length `l_B`, Yukawa prefactor `ε_YU = l_B·R·T`, inverse Debye length `κ = √(8π·l_B·I·N_A/10)`, and the cutoff shift `e^(−κ·r_c)/r_c` are computed once. Finally, five `n × n` symmetric pair matrices (`sig_ij`, `lam_ij`, `rwca2_ij`, `ah_shift_ij`, `qq_eps_ij`) precombine bead pairs — e.g. `σ_ij = (σᵢ+σⱼ)/2` and `qq_eps_ij = qᵢ·qⱼ·ε_YU` — turning per-step pair evaluation into pure table lookups.

| Derived quantity | Formula | Role |
|---|---|---|
| `ε_w(T)` | 4-term polynomial in `T` | Water dielectric constant |
| `l_B` | `e²/(4π·ε₀·ε_w)·N_A·1000/R·T` | Bjerrum length (nm) |
| `ε_YU` | `l_B·R·T` | Yukawa energy prefactor (kJ/mol) |
| `κ` | `√(8π·l_B·I·N_A/10)` | Inverse Debye screening length (nm⁻¹) |
| `yu_shift` | `e^(−κ·r_c)/r_c` | Makes Yukawa energy vanish at `r_c = 4 nm` |

Sources: [calvados2.rs](rust/src/calvados2.rs#L98-L235), [calvados2.rs](rust/src/calvados2.rs#L198-L209)

## Pair Potentials and Their Analytical Forces

The **Ashbaugh-Hatch** potential blends a purely repulsive WCA limit with a λ-scaled attractive LJ branch inside `r_c = 2.0 nm`. For `r² ≤ R_WCA²` (where `R_WCA = 2^(1/6)·σ`) the pair is purely repulsive; beyond that, the attractive part is damped by the pair hydropathy `λ_ij`. The energy function uses an inline early exit (`r² ≥ r_c²` → `0.0`) so the integrator can skip pairs without a function call cost:

```rust
if r2 <= rwca2 {
    EPS_LJ * (4.0 * (sr12 - sr6 - l * shift) + (1.0 - l))
} else {
    EPS_LJ * (4.0 * l * (sr12 - sr6 - shift))
}
```

The **Debye-Hückel** term is a shifted-truncated Yukawa, `qᵢqⱼ·ε_YU·(e^(−κr)/r − e^(−κ·r_c)/r_c)`, active only inside `r_c = 4.0 nm` and only for pairs where both beads carry charge (non-zero `qq_eps_ij`). Forces are evaluated analytically, not by finite differences: the LJ force uses the standard `24·ε·scale·(2σ¹²/r² − σ⁶/r²)·r⃗` form with `scale` switching between 1.0 (repulsive regime) and `λ_ij` (attractive regime), while the Yukawa force contributes `qq·ε_YU·e^(−κr)·(κr+1)/r³·r⃗`. Both force loops iterate only over pairs with `|i − j| ≥ 2`, since bonded neighbors are handled by the harmonic term, and write symmetric force contributions in one pass.

Sources: [calvados2.rs](rust/src/calvados2.rs#L237-L277), [calvados2.rs](rust/src/calvados2.rs#L279-L317), [calvados2.rs](rust/src/calvados2.rs#L380-L538)

## Verlet Neighbor List and the n ≥ 90 Crossover

For long chains, brute-force `O(n²)` pair scanning is dominated by distance checks on pairs that are far outside every cutoff. The `NeighborList` builds a CSR-style index (`head` offsets + `pairs_j` targets) of all pairs within `r_list = 2.8 nm` (`r_c + 0.8 nm` skin), and rebuilds only when **any bead has drifted more than 0.4 nm** (half the skin) from its position at build time — a displacement-based criterion that avoids per-step rebuilds. A distinct engineering decision follows: `compute_forces` uses the neighbor list **only when `n ≥ 90`** (`nlist.filter(|_| n >= 90)`), because for short chains the bookkeeping cost of list maintenance exceeds the savings of the direct double loop.

| AH force path | Complexity | Used for | Trade-off |
|---|---|---|---|
| Direct pair loop | `O(n²)` | `n < 90` | Zero bookkeeping; fastest for short chains |
| Neighbor list | ~`O(n·ρ)` after build | `n ≥ 90` | Rebuild amortized via 0.8 nm skin + 0.4 nm displacement trigger |

> [!TIP]
> The neighbor list indexes only Ashbaugh-Hatch pairs (2.0 nm cutoff + skin). Yukawa electrostatics (4.0 nm cutoff) intentionally bypass it and iterate directly over the compact `charged_idx` list — for typical IDP charge patterns this list is small enough that list maintenance would cost more than it saves.

Sources: [calvados2.rs](rust/src/calvados2.rs#L319-L378), [calvados2.rs](rust/src/calvados2.rs#L412-L455), [calvados2.rs](rust/src/calvados2.rs#L496-L537)

## The BAOAB Langevin Integrator

The time integrator is the **BAOAB splitting** of the Langevin equation — the same scheme popularized for correct configurational sampling with one force evaluation per step. Each phase closure precomputes the Ornstein-Uhlenbeck coefficients once: `c₁ = e^(−γ·dt)` and `c₂ᵢ = √((1 − c₁²)·R·T/mᵢ)`, where `m.rt = R·T·10⁻³` is already in kJ/mol, matching the nm/Da/ps unit system. Per step the code applies: a half velocity kick (B), a half position drift (A), the exact OU velocity refresh (O), a second half drift (A), a force recomputation, and a trailing half kick (B). The trailing `B(½)` of step *k* and the leading `B(½)` of step *k+1* act on identical positions with the identical cached force vector, so they merge into one full velocity-Verlet kick — this is why exactly one `compute_forces` call per step suffices.

```mermaid
flowchart TD
    F0["F(x): forces at current positions"] --> B1["B: v += dt/2 x F/m"]
    B1 --> A1["A: x += dt/2 x v"]
    A1 --> O["O: v = c1 v + c2 xi<br/>exact Ornstein-Uhlenbeck"]
    O --> A2["A: x += dt/2 x v"]
    A2 --> F1["F(x): recompute forces once"]
    F1 --> B2["B: v += dt/2 x F/m"]
    B2 --> MERGE["Trailing B of step k merges<br/>with leading B of step k+1"]
    MERGE --> NEXT["Next step: one force evaluation per step"]
```

Sources: [calvados2.rs](rust/src/calvados2.rs#L662-L726), [calvados2.rs](rust/src/calvados2.rs#L1-L17)

## Three-Phase Simulation Schedule

Each replica never integrates with a single set of parameters. Instead, `run_langevin_replica` runs three sequential phases through the same `integrate_phase` closure, with recording enabled only in production:

| Phase | Steps | `dt` (ps) | `γ` (ps⁻¹) | Records observables |
|---|---|---|---|---|
| Soft equilibration | `min(n_eq_steps/2, 5000)` | 0.005 | 0.1 | No |
| Regular equilibration | `n_eq_steps` (default 40 000) | 0.01 | 0.01 | No |
| Production | `n_prod_steps` (default 200 000) | 0.01 | 0.01 | Every `save_stride` |

> [!TIP]
> The soft phase is deliberately stiff: doubling the friction to `γ = 0.1 ps⁻¹` while halving `dt` to `0.005 ps` rapidly dissipates the residual clashes left by the random initial configuration before production parameters take over. With defaults, production runs 2.0 ns per replica (200 000 × 0.01 ps), sampling 1000 frames at `save_stride = 200`.

Sources: [calvados2.rs](rust/src/calvados2.rs#L728-L731), [lib.rs](rust/src/lib.rs#L318-L363)

## Initialization: Self-Avoiding Walk + Maxwell-Boltzmann

Positions start from a **self-avoiding walk (SAW)** on bond length `r₀ = 0.38 nm`: each new bead samples a random direction on the sphere (uniform in `cosθ`, `φ`), retries up to 80 times if it lands within `0.65 nm` of any earlier bead (the immediate predecessor is exempt, being exactly `r₀` away), and the whole-chain attempt is repeated up to 20 times. If every attempt fails — possible only for pathological inputs — a deterministic fallback places beads on a gentle helix with backbone spacing `r₀`, guaranteeing the integrator always receives a clash-free configuration. Velocities are then drawn from the Maxwell-Boltzmann distribution componentwise: `vᵢ = √(R·T/mᵢ)·ξ` with `ξ ~ N(0,1)` produced by the cached-pairing Box-Muller transform of the module's private Xoshiro256++ generator, so the initial kinetic energy is consistent with the target temperature from step one.

Sources: [calvados2.rs](rust/src/calvados2.rs#L595-L655)

## Observables and Multi-Replica Aggregation

During production, each recorded frame contributes the **mass-weighted radius of gyration** `Rg² = Σwᵢ|rᵢ − c|²/Σwᵢ` (with mass-weighted centroid `c`), the plain per-frame `Rg`, and the squared end-to-end distance. Statistical error is estimated by **block averaging**: frames are split into 5 contiguous blocks, `Rg` is averaged within each block, and the standard error is taken across the five block means with the `n_blocks(n_blocks−1)` denominator — a cheap correction for the strong serial correlation of MD trajectories that a naive per-frame SE would badly underestimate.

The orchestrator `simulate_calvados2_rg` runs `n_replicas` independent trajectories, each with a derived seed `seed + r·100_003` (prime multiplier), fan-out out via `rayon`'s `into_par_iter` when the `parallel` feature is enabled. Replica results are pooled **frame-weighted** (`Rg_rms = √(Σ rg_rms²·n_frames / Σ n_frames)`), while the replica-level SE uses the spread of per-replica means. Because every replica owns a privately seeded generator and touches no shared mutable state, trajectories are reproducible run-to-run for a fixed build — the generator design itself is dissected in [Deterministic PRNG Design](17-deterministic-prng-design).

| `RgSimResult` field | Meaning |
|---|---|
| `rg_rms_nm` | √ of frame-mean Rg², pooled across replicas (mass-weighted) |
| `rg_mean_nm` | Arithmetic mean of per-frame Rg |
| `rg_se_nm` | 5-block SE within a replica; across-replica SE when pooling |
| `ree_rms_nm` | RMS end-to-end distance |
| `n_frames`, `n_replicas` | Sample counts (total frames pooled) |
| `length`, `temp_k`, `ph`, `ionic_m` | Echoed simulation conditions |

Sources: [calvados2.rs](rust/src/calvados2.rs#L540-L576), [calvados2.rs](rust/src/calvados2.rs#L749-L766), [calvados2.rs](rust/src/calvados2.rs#L782-L876)

## Python API: `simulate_calvados2_rg` and the FEP Hand-Off

The PyO3 binding mirrors the Rust signature with production-tuned defaults and releases the GIL for the entire simulation via `py.detach`. The Python package re-exports `simulate_calvados2_rg` from `thermoidp.core`; when the native crate is absent, calling it raises an `ImportError` pointing at the `thermoidp[cg]` extra, and when present the call dispatches straight through the `_thermoidp_rs` hook — both behaviors are pinned by tests.

```python
from thermoidp import simulate_calvados2_rg

res = simulate_calvados2_rg(seq, temp_k=298.0, ionic_m=0.15, ph=7.4)
# res["rg_mean_nm"], res["rg_se_nm"], res["ree_rms_nm"], res["n_frames"], ...
```

| Parameter | Default | Notes |
|---|---|---|
| `seq` | — | Cleaned amino-acid sequence, length ≥ 2 |
| `temp_k` / `ionic_m` / `ph` | `298.0` / `0.15` / `7.4` | Feed the electrostatics derivation in `ChainModel` |
| `n_eq_steps` / `n_prod_steps` | `40 000` / `200 000` | 0.4 ns equilibration, 2.0 ns production per replica |
| `save_stride` | `200` | Frame interval; 1000 frames per replica at defaults |
| `n_replicas` | `2` | `rayon`-parallel when the `parallel` feature is on |
| `seed` | `1337` | Replica *r* uses `seed + r·100_003` |

The sibling binding `simulate_calvados2_fep` reuses the identical WT Langevin ensemble (defaults: `save_stride = 400`, `seed = 424242`) and hands the saved frames to exact Zwanzig Boltzmann reweighting per mutant — that machinery, including per-mutant `ΔF`, energy decompositions, and effective sample size, is covered in [Zwanzig Free-Energy Perturbation](16-zwanzig-free-energy-perturbation). Binding-level details such as GIL release and zero-copy argument conversion belong to [PyO3 Zero-Copy Bindings](14-pyo3-zero-copy-bindings).

Sources: [lib.rs](rust/src/lib.rs#L318-L399), [__init__.py](src/thermoidp/__init__.py#L8-L24), [test_rust_hook.py](tests/test_rust_hook.py#L12-L19), [test_rust_hook.py](tests/test_rust_hook.py#L47-L65)

## Suggested Reading Progression

Within the *Rust Accelerator* track, a natural route is [Safe Rust Performance Design](13-safe-rust-performance-design) → [PyO3 Zero-Copy Bindings](14-pyo3-zero-copy-bindings) → this page → [Zwanzig Free-Energy Perturbation](16-zwanzig-free-energy-perturbation) → [Deterministic PRNG Design](17-deterministic-prng-design). For the parameter sources behind `ChainModel` (λ hydropathy, σ, charges), consult [Chemistry Scales Reference](7-chemistry-scales-reference); for how simulation-derived observables complement the statistical-mechanical scorer, continue to [Architecture Overview](6-architecture-overview).