

Stochastic simulation is only scientifically useful if it can be reproduced bit-for-bit. This page documents how ThermoIDP's Rust CALVADOS-2 engine achieves exact reproducibility through a hand-rolled, zero-dependency pseudorandom number generator (PRNG): a **Xoshiro256++** core seeded by **SplitMix64**, wrapped with a **Box–Muller** Gaussian transform. We cover the generator's internals, the seed-plumbing scheme that keeps rayon-parallel replicas deterministic, and how every random draw is ordered so that one seed always yields one trajectory.

## Why Langevin Dynamics Needs a Purpose-Built RNG

The CALVADOS-2 simulator is a BAOAB Langevin integrator: it combines deterministic conservative forces with a stochastic Ornstein–Uhlenbeck thermostat that injects Gaussian noise into bead velocities every step. Randomness therefore enters the simulation at three points: initial self-avoiding chain placement, Maxwell–Boltzmann initial velocities, and the thermostat "O" step at every timestep. If any of these draws differ between runs — due to thread scheduling, library versions, or platform quirks — the trajectory, and with it the Rg estimate and Zwanzig FEP reweighting, diverges irrecoverably.

The engine's answer is a completely self-contained PRNG with three hard constraints, all visible in the module header and dependency manifest: it must be `#![forbid(unsafe_code)]`, it must not depend on any RNG crate (the only optional dependencies are `rayon` and `pyo3`), and it must consume randomness in a fixed order independent of parallelism. The module even documents this in its own doc comment: *"Deterministic zero-unsafe Xoshiro256++ PRNG seeded via SplitMix64 + Box-Muller Gaussian."*

Sources: [calvados2.rs](/rust/src/calvados2.rs#L1-L12), [calvados2.rs](/rust/src/calvados2.rs#L45-L50), [Cargo.toml](/rust/Cargo.toml#L38-L40)

## The RNG Core: Xoshiro256++ with SplitMix64 Seeding

The entire generator is a 44-line private `Rng` struct holding a 256-bit state (`s: [u64; 4]`) plus one cached Gaussian. Seeding is the subtle part: Xoshiro256++ must never be initialized with zero or low-entropy states, so `from_seed` first expands a single user `u64` into four well-mixed words using the canonical **SplitMix64** conditioner — each round adds the golden-ratio constant `0x9E37_79B9_7F4A_7C15`, then applies two xorshift-multiply mixes and a final xorshift.

```mermaid
flowchart LR
    A["User seed: u64"] -->|"wrapping_add<br/>golden gamma"| B["SplitMix64<br/>4 rounds"]
    B --> C["state s0..s3<br/>(256-bit)"]
    C --> D["Xoshiro256++<br/>next_u64()"]
    D -->|"shift + 2^-53 scale"| E["Uniform [0,1)"]
    D -->|"Box-Muller"| F["Gaussian N(0,1)<br/>+ 1 cached"]
    E --> G["SAW placement<br/>bond angles"]
    F --> H["Maxwell-Boltzmann<br/>velocities"]
    F --> I["BAOAB O-step<br/>thermostat noise"]
```

The output function itself uses only **wrapping addition and rotate-left** — no multiplication, no division, no system calls — which is what makes the stream identical on every platform and every optimization profile:

| Method | Algorithm | Output | Lines |
|---|---|---|---|
| `from_seed` | SplitMix64 state expansion | `[u64; 4]` initial state | [L53-L65](/rust/src/calvados2.rs#L53-L65) |
| `next_u64` | Xoshiro256++: `(s0 ⊕rot23 s3) + s0` | 64-bit integer | [L68-L81](/rust/src/calvados2.rs#L68-L81) |
| `next_f64` | `(next_u64() >> 11) × 2⁻⁵³` | Uniform in `[0, 1)` | [L85-L87](/rust/src/calvados2.rs#L85-L87) |
| `next_gaussian` | Box–Muller with polar cache | Standard normal `N(0,1)` | [L91-L101](/rust/src/calvados2.rs#L91-L101) |

Two properties deserve emphasis. First, the uniform conversion `(u64 >> 11) * (1.0 / 2^53)` uses only the top 53 bits, giving exactly-representable floats with no rounding-mode ambiguity. Second, wrapping arithmetic means debug builds (where Rust panics on overflow) can never crash mid-trajectory — the stream wraps identically to release builds.

> [!TIP]
> Xoshiro256++ was chosen over the stdlib-favored `rand` ecosystem deliberately: pinning the algorithm in ~40 auditable lines means the random stream can never silently change across `rand` version bumps, and the crate keeps zero transitive RNG dependencies in a `cdylib` that ships to Python users.

Sources: [calvados2.rs](/rust/src/calvados2.rs#L45-L102), [calvados2.rs](/rust/src/calvados2.rs#L53-L65)

## Gaussian Noise: Box–Muller with Pair Caching

The thermostat needs roughly three Gaussians per bead per step — the dominant RNG cost of the simulation. `next_gaussian` amortizes this with the **polar (paired) Box–Muller trick**: each call transforms two uniforms `(u1, u2)` into two independent Gaussians `r·cos(θ)` and `r·sin(θ)`, returns the cosine half, and parks the sine half in `cached_gauss` for the next call. Over a trajectory this halves the number of uniform draws consumed per Gaussian.

```mermaid
flowchart TB
    U1["u1 = 1 - uniform"] -->|"max(1e-300)<br/>avoids ln(0)"| LN["r = sqrt(-2 ln u1)"]
    U2["u2 = uniform"] -->|"theta = 2π u2"| COS
    LN --> COS["return r·cos θ"]
    COS --> SIN["cache r·sin θ"]
    SIN -.->|"next call<br/>returns cached"| OUT["N(0,1) sample"]
```

The `u1` construction is a small but critical correctness detail: since `next_f64` can return exactly `0.0`, the code uses `1.0 - u` to map `[0, 1)` onto `(0, 1]` and then clamps at `1e-300`, making `-ln(u1)` finite even in the degenerate case. A naive `(-u1.ln())` would produce `+inf`, poison the velocity with `NaN`, and cascade through the entire trajectory — determinism is worthless without numerical safety.

Sources: [calvados2.rs](/rust/src/calvados2.rs#L85-L101)

## Deterministic Seed Plumbing: One RNG per Replica, Fixed Draw Order

The public entry points `simulate_calvados2_rg` and `simulate_calvados2_fep` both accept a single `seed: u64`. Inside `run_langevin_replica`, that seed instantiates a **fresh, private** `Rng` — replicas never share generator state, so rayon's parallel execution cannot create data races on the stream and, more importantly, cannot reorder draws.

| Randomness consumer | What it draws | Draw pattern | Lines |
|---|---|---|---|
| Self-avoiding walk init | Uniform `[0,1)` per bond (cos θ, φ) | Up to 20 attempts × 80 trials/bead; deterministic helix fallback if exhausted | [L596-L645](/rust/src/calvados2.rs#L596-L645) |
| Maxwell–Boltzmann velocities | 3 Gaussians per bead, scaled by `√(RT/m)` | Sequential `x, y, z` per bead | [L647-L655](/rust/src/calvados2.rs#L647-L655) |
| BAOAB "O" step | 3 Gaussians per bead per step, scaled by `c2 = c1⁻γ²...` | Sequential `x, y, z` per bead, every step | [L686-L692](/rust/src/calvados2.rs#L686-L692) |

Per-replica seeds are derived by **static arithmetic**, not by spawning order: replica `r` receives `seed + r × 100_003` in the Rg path and `seed + r × 7_919` in the FEP path (both multipliers are primes, preventing short-cycle state collisions between neighbors). Because replica `r`'s seed depends only on `r`, any thread finishes with the same trajectory it would have produced serially.

```mermaid
flowchart TB
    SEED["seed: u64<br/>(user-facing)"] --> R0["replica 0: seed"]
    SEED -->|"seed + 1×100003 (RG)<br/>seed + 1×7919 (FEP)"| R1["replica 1"]
    SEED -->|"seed + r×multiplier"| RN["replica r"]
    R0 --> RNG0["Rng::from_seed<br/>private instance"]
    R1 --> RNG1["Rng::from_seed"]
    RN --> RNGN["Rng::from_seed"]
    RNG0 --> PH["SAW init → MB velocities →<br/>BAOAB O-step (fixed order)"]
    RNG1 --> PH
    RNGN --> PH
    PH --> AGG["Deterministic frame/rg records<br/>→ replica aggregation"]
```

> [!TIP]
> Note that the RG and FEP paths deliberately use *different* replica multipliers (100003 vs 7919): the same user seed drives statistically independent replica families across the two experiment types, while remaining perfectly reproducible within each.

Sources: [calvados2.rs](/rust/src/calvados2.rs#L578-L593), [calvados2.rs](/rust/src/calvados2.rs#L803-L833), [calvados2.rs](/rust/src/calvados2.rs#L941-L997)

## How Determinism Serves Testing and Validation

Fixed seeds turn the simulator into a regression oracle. The Rust unit tests pin specific seeds to specific physical claims: seed `42` for the finite-difference force-gradient check, seed `1337` across all three Tesei-benchmark IDPs (Hst5, Hst52, DSS1) whose simulated Rg values are asserted against experimental SAXS measurements, and seeds `424242` / `7777` for the FEP exactness tests — where a WT ensemble must yield ΔF, ΔRg reweighted, and ESS = 1.0 to within `1e-12`, and the pairwise-additive ΔU must match a direct full-chain potential difference to `1e-4`. Because the stream is fully determined by the seed, CI on any machine reproduces these numbers exactly; a changed trajectory means a changed force field or integrator, never "simulation noise."

```mermaid
flowchart LR
    RNG["Deterministic PRNG<br/>(Xoshiro256++/SplitMix64)"] --> SIM["run_langevin_replica<br/>BAOAB trajectory"]
    SIM --> FEP["Zwanzig FEP<br/>ΔF, ESS (exact)"]
    SIM --> RG["Rg ensemble stats"]
    FEP --> T1["FEP exactness tests<br/>seeds 424242 / 7777"]
    RG --> T2["Tesei SAXS Rg benchmarks<br/>seed 1337"]
    SIM --> T3["Force FD-consistency test<br/>seed 42"]
```

The design also keeps honest limits visible: determinism guarantees *reproducibility*, not *convergence*. Replica-to-replica standard errors (computed via block averaging and across-replica variance) remain the authoritative uncertainty measure, and changing the seed legitimately changes per-frame values — just not the statistical conclusions at fixed methodology.

Sources: [calvados2.rs](/rust/src/calvados2.rs#L1204-L1264), [calvados2.rs](/rust/src/calvados2.rs#L1266-L1325), [calvados2.rs](/rust/src/calvados2.rs#L1327-L1389)

## Summary of Design Decisions

| Decision | Rationale | Consequence |
|---|---|---|
| Hand-rolled Xoshiro256++ | No `rand` dependency; stream frozen across dependency updates | ~44 lines, `forbid(unsafe_code)`, cross-platform identical |
| SplitMix64 seeding | Avoids Xoshiro zero/low-entropy states | Any `u64` seed yields a full-quality 256-bit state |
| Box–Muller + polar cache | Thermostat needs ~3 Gaussians/bead/step | Halves uniform draws; `1e-300` clamp guards `-ln(0)` |
| One private `Rng` per replica | Rayon parallelism without shared state | No locks, no scheduling-dependent streams |
| Prime-stride replica seeds (`+r·100003` RG, `+r·7919` FEP) | Static mapping keeps parallel results deterministic | Same seed ⇒ same trajectory, serial or parallel |
| Fixed test seeds (42, 1337, 424242, 7777) | CI regression oracle against SAXS/FEP references | Any stream change fails loudly in tests |

The deterministic PRNG is the substrate that makes the rest of the Rust accelerator auditable: the BAOAB integrator it feeds is covered in [CALVADOS-2 Langevin Dynamics](15-calvados-2-langevin-dynamics), the FEP statistics it enables in [Zwanzig Free-Energy Perturbation](16-zwanzig-free-energy-perturbation), and the broader zero-unsafe engineering philosophy in [Safe Rust Performance Design](13-safe-rust-performance-design). For how numerical outputs are validated across the whole stack, continue to [Cross-Language Parity Testing](20-cross-language-parity-testing).
