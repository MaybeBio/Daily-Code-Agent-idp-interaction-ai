

This page explains the physics noodle-md actually simulates: the **HPS model** (hydropathy scale, Dignon et al. 2018) for coarse-grained intrinsically disordered proteins. It covers the residue parameter table, the electrostatic foundations (Bjerrum length and Debye screening), every force term between residues, the residue–surface forces of the grafted geometries, the Langevin integration scheme, and the automated checks that verify the implementation against its own formulas. All force definitions live in one pure-function module, `src/forcefield.py`; every parameter value comes from the run's frozen `physics.yaml`; and `simulate.py` wires the resulting force objects into the HOOMD integrator.

Sources: [forcefield.py](src/forcefield.py#L1-L21), [REFERENCE.md](REFERENCE.md#L83-L87)

## Architectural Principles of the Force Field Module

`forcefield.py` follows a strict purity contract stated in its own header: *"Nothing in here reads files or knows about runs; simulate.py calls these functions with numbers taken from the run's physics.yaml."* The module exposes plain functions (`residue_pair_forces`, `wall_forces`, `charged_surface`, `debye_huckel`) that accept a resolved physics dictionary and return lists of HOOMD force objects. This makes the physics independently testable — `check_physics.py` constructs two-bead systems and interrogates the same functions the production path uses — and reusable by commands that never simulate (`noodle analyze`, `export`, `clean`, and launch's plan all read `AA_PARAMS` for sequence descriptors without touching HOOMD).

Two structural decisions follow from cluster realities. First, **HOOMD is imported lazily inside the force-building functions**: loading it can take up to minutes on a cluster's shared filesystem, and non-simulating commands only need the residue table and formulas, which are plain NumPy. Second, the module embraces HOOMD's force-object model rather than fighting it: each force is an object holding parameters *per particle type*, with one type per amino-acid letter, so `force.params["K"]` configures lysine and `force.params[("K", "E")]` configures the lysine–glutamate pair. The integrator simply sums all returned objects at every step.

```mermaid
graph TD
    PY["physics.yaml values<br/>(frozen into runs/<name>/physics.yaml at launch)"] --> AF["simulate.add_forces"]
    AF --> FF["forcefield.py<br/>pure functions, no I/O"]
    FF --> RP["residue_pair_forces<br/>returns lj_core + lj_tail + yukawa + bonds"]
    FF --> WF["wall_forces<br/>returns repulsive surface + ceiling + optional attractive tail"]
    FF --> CS["charged_surface<br/>returns Morse wall carrying Debye-Hueckel physics"]
    RP --> INT["hoomd.md.Integrator(dt)<br/>adds up every force object each step"]
    WF --> INT
    CS --> INT
    LG["hoomd.md.methods.Langevin<br/>kT = thermal_energy(temperature_K)"] --> INT
    INT --> SIM["Simulation state evolves<br/>anchor beads filtered out of the integrator"]
```

Sources: [forcefield.py](src/forcefield.py#L1-L21), [simulate.py](src/simulate.py#L197-L216)

## The Residue Alphabet: AA_PARAMS

The model maps each amino acid to a single bead with four parameters: mass (g/mol), permanent charge (in elementary charges e), diameter σ (nm), and hydropathy λ, an attraction scale running from 0 (no attraction, hydrophilic) to 1 (most hydrophobic). Only the 20 standard letters are accepted; sequences containing any other letter are skipped at launch. `AMINO_ACIDS = list(AA_PARAMS)` also fixes the **particle type order** used in every simulation snapshot.

| Residue | mass (g/mol) | charge (e) | σ (nm) | hydropathy λ |
|---|---|---|---|---|
| A | 71.08 | 0.0 | 0.504 | 0.730 |
| R | 156.20 | +1.0 | 0.656 | 0.000 |
| N | 114.10 | 0.0 | 0.568 | 0.432 |
| D | 115.10 | −1.0 | 0.558 | 0.378 |
| C | 103.10 | 0.0 | 0.548 | 0.595 |
| Q | 128.10 | 0.0 | 0.602 | 0.514 |
| E | 129.10 | −1.0 | 0.592 | 0.459 |
| G | 57.05 | 0.0 | 0.450 | 0.649 |
| H | 137.10 | **+0.5** | 0.608 | 0.514 |
| I | 113.20 | 0.0 | 0.618 | 0.973 |
| L | 113.20 | 0.0 | 0.618 | 0.973 |
| K | 128.20 | +1.0 | 0.636 | 0.514 |
| M | 131.20 | 0.0 | 0.618 | 0.838 |
| F | 147.20 | 0.0 | 0.636 | 1.000 |
| P | 97.12 | 0.0 | 0.556 | 1.000 |
| S | 87.08 | 0.0 | 0.518 | 0.595 |
| T | 101.10 | 0.0 | 0.562 | 0.676 |
| W | 186.20 | 0.0 | 0.678 | 0.946 |
| Y | 163.20 | 0.0 | 0.646 | 0.865 |
| V | 99.07 | 0.0 | 0.586 | 0.892 |

Three details deserve attention for advanced users. Histidine carries a **partial charge of +0.5**, a modeling choice that makes it interact weakly with charged partners without full salt-bridge strength. Arginine's hydropathy is exactly 0.0, so it contributes zero attraction — a fact `check_physics.py` exploits as a boundary test. And because the values come from the Dignon et al. 2018 parameterization, they are fixed constants, not user-configurable settings.

For any residue pair, the interaction parameters are the **arithmetic means** of the individual beads: σᵢⱼ = (σᵢ + σⱼ)/2 and λᵢⱼ = (λᵢ + λⱼ)/2. Every force below is parameterized through these two combined values.

Sources: [forcefield.py](src/forcefield.py#L26-L51), [REFERENCE.md](REFERENCE.md#L94-L99)

## Electrostatic Foundations: Bjerrum Length and Debye Screening

All electrostatic interactions in the model — residue pairs *and* charged surfaces — derive from two temperature- and salt-dependent numbers computed once by `debye_huckel(T_kelvin, ionic_concentration_M)`:

- **Bjerrum length** l_B = e²/(4π ε₀ ε_water kT): the separation at which two unit charges interact with energy kT in water. The vacuum Coulomb constant is precomputed as `COULOMB_KCAL_NM` (e²/4πε₀ converted to kcal/mol·nm, ≈ 332), and the water dielectric comes from the empirical Akerlof & Oshry (1950) fit `ε(T) = 5321/T + 233.76 − 0.9297T + 1.417e−3 T² − 8.292e−7 T³`, which gives ≈ 78.5 at 298 K and l_B ≈ 0.71 nm.
- **Inverse Debye length** κ = √(8π l_B n) for a 1:1 salt with n ions per nm³, converted from the molar concentration setting. At the baseline state (298 K, 150 mM), the Debye length 1/κ ≈ 0.79 nm.

The design point is that `debye_huckel` is the **single source of truth**: both `residue_pair_forces` and `charged_surface` call it, so a charged wall is screened by exactly the same l_B and κ as the chain's internal electrostatics. Unit consistency runs through the whole file: nm, kcal/mol, g/mol, e — from which HOOMD's time unit follows as √(g/mol · nm² / (kcal/mol)) = 0.489 ps.

Sources: [forcefield.py](src/forcefield.py#L54-L93), [REFERENCE.md](REFERENCE.md#L111-L116)

## Pair Forces: Ashbaugh-Hatch + Debye-Hückel + Harmonic Bonds

The non-bonded HPS potential between residues a and b at distance r combines a hydropathy-scaled Lennard-Jones term with screened Coulomb electrostatics:

- **Short range (Ashbaugh-Hatch)**, with ε = `epsilon_lj`:
  - U(r) = U_LJ(r) + (1 − λ)·ε for r < 2^(1/6)·σ — a purely repulsive core (the shift makes it non-negative);
  - U(r) = λ·U_LJ(r) for 2^(1/6)·σ ≤ r < `lj_r_cut` — an attractive well whose *depth scales with the pair's mean hydropathy*.
- **Long range (Debye-Hückel)**: U(r) = qᵢ qⱼ l_B kT exp(−κr)/r, shifted to zero at `yukawa_r_cut`.
- **Bonds**: harmonic springs U = (k/2)(r − r₀)² with k = `harmonic_k` (1920 kcal/mol/nm²) and r₀ = `harmonic_r0` (0.38 nm). Bonded pairs are excluded from the neighbour list, so they feel *only* the spring.

HOOMD has no Ashbaugh-Hatch potential, so it is reconstructed from two ordinary LJ objects whose sum reproduces the piecewise form exactly — a core with depth ε(1−λ), cut at its minimum 2^(1/6)σ and shifted up to zero there, plus a tail with depth ελ truncated at `lj_r_cut` (the truncation jump is tiny; at the baseline 2.0 nm cutoff the tail's energy is below 0.005 kT per residue). The Yukawa term runs with `mode="shift"` so it vanishes continuously at its cutoff. Pairwise iteration covers each combination once — `(A, A), (A, R), … (V, V)` — by looping the inner index from `i` onward.

```mermaid
graph LR
    subgraph HOOMD["Two HOOMD md.pair.LJ force objects"]
        C["lj_core<br/>epsilon*(1 - lambda)<br/>mode=shift<br/>r_cut = 2^(1/6)*sigma"]
        D["lj_tail<br/>epsilon*lambda<br/>plain truncation<br/>r_cut = lj_r_cut"]
    end
    subgraph FORM["Ashbaugh-Hatch potential U(r)"]
        A["repulsive core:<br/>U_LJ + (1-lambda)*epsilon<br/>below 2^(1/6)*sigma"]
        B["attractive tail:<br/>lambda*U_LJ<br/>out to lj_r_cut"]
    end
    C -. sum of both reproduces U(r) .-> A
    D -. sum of both reproduces U(r) .-> B
```

The complete force inventory assembled by `residue_pair_forces` and `wall_forces`:

| Force object | HOOMD class | Functional form | Cutoff | Active when |
|---|---|---|---|---|
| `lj_core` | `md.pair.LJ` (shift) | ε(1−λ)·LJ, repulsive only | 2^(1/6)·σᵢⱼ | always |
| `lj_tail` | `md.pair.LJ` | ελ·LJ, attractive | `lj_r_cut` | always |
| `yukawa` | `md.pair.Yukawa` (shift) | qᵢqⱼ l_B kT e^(−κr)/r | `yukawa_r_cut` or **0** | both residues charged |
| `bonds` | `md.bond.Harmonic` | (k/2)(r−r₀)² | — | consecutive residues |
| `core_surface` | `md.external.wall.Mie` | 9-3 or 12-6, ε(1−λᵢ) | contact distance | grafted geometry |
| `core_ceiling` | `md.external.wall.Mie` | same, full ε (repulsive) | contact distance | grafted geometry |
| `tail_surface` | `md.external.wall.Mie` | ελᵢ·Mie, attractive | `wall_r_cut` or 0 | `wall_attraction > 0` |
| `charged_surface` | `md.external.wall.Morse` | A·e^(−κh), A ∝ q·σₛ | box height (ceiling) | `wall_charge_density ≠ 0` |

Sources: [forcefield.py](src/forcefield.py#L96-L142), [physics.yaml](physics.yaml#L21-L28), [REFERENCE.md](REFERENCE.md#L101-L118)

### Performance Algebra in the Pair Loop

The header comment records the governing constraint: **pair forces consume ~85% of run time**, and HOOMD evaluates every force for every pair within its cutoff even when the result is identically zero. The code exploits that observation algebraically. For any pair that is not charged on *both* sides, the Yukawa energy is exactly zero, so `yukawa.r_cut` is set to 0 — switching the type off entirely — which makes runs **~1.5× faster**. Because `lj_r_cut` (2.0 nm) is deliberately kept below `yukawa_r_cut` (3.5 nm), those uncharged pairs also carry shorter neighbour-list entries, compounding the saving.

> [!TIP]
> The cutoff asymmetry is a two-for-one optimization: setting `lj_r_cut < yukawa_r_cut` both bounds the truncated-LJ energy error (< 0.005 kT) *and* shrinks the neighbour list of neutral pairs, because HOOMD sizes list cells by the largest active cutoff per pair. Changing either cutoff independently breaks this coupling — raise `lj_r_cut` and you pay in neighbour-list memory and tree-build time across the entire pair matrix.

Sources: [forcefield.py](src/forcefield.py#L113-L117), [physics.yaml](physics.yaml#L23-L26), [REFERENCE.md](REFERENCE.md#L209-L214)

## Wall Forces: Surface, Attraction, and Charge

Grafted geometries add residue–surface interactions through `wall_forces`. HOOMD's Mie potential — parameterized by exponents (n, m) with the well depth normalized to ε — covers both surface models via `WALL_EXPONENTS`: `wall_potential: lj93` (n=9, m=3, the standard potential obtained by integrating LJ sites over a solid half-space, i.e. a smooth featureless surface) and `lj126` (n=12, m=6, the plain form used between residues). Each residue's σ against the wall combines as (σ_residue + `wall_sigma`)/2.

The potential minimum sits at the **contact distance** d = (n/m)^(1/(n−m)) · σ. The repulsive core is cut exactly there, so a bead resting at that height feels no force at all — which is also why the grafted anchor bead is parked at its contact distance, in mechanical equilibrium from the start. A safety mechanism guards against integration accidents: `r_extrap = 0.1·σ` replaces the near-infinite repulsive force of a bead pushed past the surface with a **linear extrapolation** of the force, so the bead is smoothly pushed back instead of exploding.

The surface reuses the **same Ashbaugh-Hatch split as the residue pairs**, with the setting `wall_attraction` playing the role of λ:

| `wall_attraction_scale` | Well depth per residue λᵢ | Behaviour |
|---|---|---|
| `hydropathy` (default) | `wall_attraction` × residue hydropathy λ | chemical selectivity: F, P, I, L stick; R, K barely feel the wall |
| `uniform` | `wall_attraction` for every residue | non-specific adhesion |

With `wall_attraction = 0` (the default) the tail's cutoff is 0 for all types and the force object is not even created. One documented caveat: HOOMD shifts the attractive tail to zero at `wall_r_cut`, which makes the well about **1% shallower** than ε·λᵢ — forces are unaffected. Any other `wall_attraction_scale` value raises a `ValueError` at force-construction time, before a single step is run. The **ceiling** — a second plane above the chain — is always purely repulsive at full ε, existing only to stop beads wrapping through the periodic z boundary; its geometry and placement belong to the [Simulation Geometries page](7-simulation-geometries-bulk-grafted-brush).

Sources: [forcefield.py](src/forcefield.py#L145-L218), [physics.yaml](physics.yaml#L51-L66), [REFERENCE.md](REFERENCE.md#L141-L160)

### The Charged Surface: Linearized Poisson-Boltzmann via a Morse Wall

A surface carrying charge density σₛ (e/nm²) adds electrostatics from the linearized Poisson-Boltzmann solution for a plane with salt water on one side: a residue of charge q at height h feels U(h) = A·exp(−κh) with A = 4π l_B kT q σₛ/κ — using the *same* l_B and κ as the residue pairs. Image charges from the dielectric jump at the surface are neglected, standard at this coarse-graining level. The linearization is accurate while the surface potential |eψ/kT| = 4π l_B|σₛ|/κ stays below ~1 (at 150 mM: 0.35 for 0.05 e/nm², 0.71 for 0.1, 1.41 for 0.2); `noodle launch` prints this number for every charged physics set and warns above 1.

HOOMD has no wall potential of exactly this form, but its Morse wall contains it. With α = κ and r₀ = −OFFSET/κ (OFFSET = 30, a point far *below* the surface), the Morse potential's second term −2D₀e^(−α(h−r₀)) becomes exactly A·exp(−κh) when D₀ = −(A/2)·e^OFFSET, while the first term is suppressed by a factor e^(−OFFSET)/2 ≈ 5×10⁻¹⁴ — zero for all purposes. The cutoff is set to the ceiling height, out of reach of every bead.

> [!TIP]
> This Morse-wall identity is not just elegance — it is a 3× speedup. The obvious alternative (a Python-side custom force) would evaluate per-bead Python code every step; embedding the exponential in a native C++ HOOMD wall keeps charged-surface runs in compiled code. `check_physics.py` verifies the trick numerically: the measured lysine energy matches the analytic A·exp(−κh) to better than 1e−9 kcal/mol, and the measured force matches −dU/dh.

Sources: [forcefield.py](src/forcefield.py#L221-L255), [physics.yaml](physics.yaml#L85-L93), [REFERENCE.md](REFERENCE.md#L151-L158), [check_physics.py](src/check_physics.py#L159-L172)

## Integration: Langevin Dynamics at the Set Temperature

`simulate.add_forces` attaches a **Langevin thermostat** with kT = `thermal_energy(temperature_K)` and HOOMD's default friction γ = 1 for every residue — a velocity relaxation time m/γ of roughly 100 time units (~50 ps) for a typical residue. The time step comes from `dt` (0.02 in the baseline sets, ≈ 9.8 fs — the original HPS value, verified to give the same temperature and energies as 0.01), under which chain bonds vibrate over ~40 steps. The thermostat's random kicks are seeded from the task's seed, so every replicate is an independent trajectory by construction.

One subtlety in the integrator filter: in grafted geometries, anchor beads are excluded from the integrator via `hoomd.filter.SetDifference` — **they feel forces but never move**, providing a fixed tether while their bonded neighbours pull on them. A further evaluation-side choice: the neighbour list is a *tree* for single chains (efficient in a big, mostly empty box) and a *cell* list for brushes (whose box is filled; ~1.3× faster there, measured), with a 0.2 nm buffer so rebuilds trigger only when a bead moves more than 0.1 nm.

A conceptual boundary advanced users must internalize, stated plainly in the reference: the friction γ = 1 is a *numerical* choice, not water's viscosity — **times in this model compare tasks with each other; they are not real times.** Only relative dynamics (relaxation-time ratios, N-scaling) carry physical meaning.

Sources: [simulate.py](src/simulate.py#L197-L216), [physics.yaml](physics.yaml#L33-L35), [REFERENCE.md](REFERENCE.md#L120-L125), [REFERENCE.md](REFERENCE.md#L209-L217)

## Verifying the Physics: check_physics.py

The implementation is guarded by an acceptance suite run by `setup.sh` (~1 minute) that treats `forcefield.py` as the unit under test. Its method is differential: `hps_formula` writes out the HPS pair energy analytically, and tiny 1–2 bead HOOMD systems measure what the real force objects produce, for comparison.

| Check group | Method | Tolerance |
|---|---|---|
| Pair energies | 8 residue pairs (charged/neutral/mixed) × 6 distances vs `hps_formula` | max diff < 1e−9 kcal/mol |
| Cutoff semantics | neutral pair (K–A) at 2.5 nm exactly 0; charged pair (K–E) still attracts | exact |
| Electrostatics constants | l_B at 298 K; Debye length at 150 mM | 0.69–0.73 nm; 0.76–0.81 nm |
| Repulsive surface | zero energy & force beyond contact; energy monotonically rises; escaped bead pushed back | exact / monotonicity |
| Attractive surface | well depth at contact vs ε·λᵢ for both scales; zero force at the bottom | ±2% |
| Hydropathy selectivity | arginine (λ = 0) feels no attraction on a hydropathy-scaled wall | exact |
| Charged surface | lysine energy vs A·e^(−κh); force vs finite-difference −dU/dh; K attracted, E repelled | < 1e−9 / < 1e−5 |
| End-to-end runs | all geometries (bulk, grafted ± attraction/charge, brushes, C-terminal graft) complete; positions finite; anchors never move; beads stay between surface and ceiling | behavioural |

The final group is the strongest guarantee: it executes `simulate.py` as a subprocess over every geometry with real (if tiny) physics, then confirms the structural invariants — anchor immobility proves the integrator filter works, and containment proves the ceiling does its job. If anything fails, the script prints PASS/FAIL per check and exits non-zero, blocking setup.

Sources: [check_physics.py](src/check_physics.py#L1-L6), [check_physics.py](src/check_physics.py#L73-L104), [check_physics.py](src/check_physics.py#L122-L172), [check_physics.py](src/check_physics.py#L174-L218)

## Force-Field Settings in physics.yaml

The force field is parameterized entirely through named physics sets in `physics.yaml`. A set declared with `extends: <other>` inherits every setting and overrides only what it lists; when a run launches, the sets it uses are **copied fully written out** into `runs/<name>/physics.yaml` — editing the repository file afterwards never changes an existing run. The settings consumed by `forcefield.py`:

| Setting | Role | Default in shipped sets |
|---|---|---|
| `temperature_K` | sets kT, water dielectric, l_B | 298 |
| `ionic_concentration_M` | sets κ and the Debye length (~0.79 nm at 150 mM) | 0.150 |
| `epsilon_lj` | LJ well depth ε between residues | 0.1 kcal/mol |
| `lj_r_cut` | range of the attractive tail | 2.0 nm |
| `yukawa_r_cut` | range of residue electrostatics (~4.4 Debye lengths) | 3.5 nm |
| `harmonic_k` / `harmonic_r0` | bond stiffness / length | 1920 kcal/mol/nm² / 0.38 nm |
| `dt` | integration time step (unit: 0.489 ps) | 0.02 (~9.8 fs) |
| `wall_potential` | `lj93` (smooth surface) or `lj126` | lj93 |
| `wall_sigma` / `wall_epsilon` | wall bead diameter / well depth | 0.5 nm / 0.1 kcal/mol |
| `wall_attraction` | λ-like wall attraction; 0 = purely repulsive | 0.0 |
| `wall_attraction_scale` | `hydropathy` or `uniform` well scaling | hydropathy |
| `wall_r_cut` | range of the attractive wall tail | 3.5 nm |
| `wall_charge_density` | surface charge (e/nm²); 0 = neutral | 0.0 |

The shipped hierarchy demonstrates the pattern: `baseline` (free chain in bulk) → `grafted` (adds all wall settings) → `grafted_charged` (flips only `wall_charge_density` to −0.1) and `grafted_reversed` (only `graft_terminus: C`); `brush` extends `grafted` with lattice settings. Geometry-specific keys (`grafting_density`, `chains`, `box_size`) configure system construction rather than forces, and run-length keys are documented on the [Run Length Scaling and Statistics page](8-run-length-scaling-and-statistics).

Sources: [physics.yaml](physics.yaml#L1-L12), [physics.yaml](physics.yaml#L14-L47), [physics.yaml](physics.yaml#L49-L116)

## Where to Go Next

With the force definitions established, the natural progression through the *Simulation Physics* section is to see **where** those forces act: [Simulation Geometries: Bulk, Grafted, Brush](7-simulation-geometries-bulk-grafted-brush) covers the box construction, surface placement, anchoring, and brush lattices that position the walls documented here, and [Run Length Scaling and Statistics](8-run-length-scaling-and-statistics) explains how the N^2.2 relaxation scaling sets equilibration and production lengths. For the complete configuration surface of every physics set including validation rules, continue to [Physics Sets Configuration Reference](17-physics-sets-configuration-reference); for how `add_forces` fits into the execution pipeline, see [Architecture and Pipeline Overview](5-architecture-and-pipeline-overview); and for guidance on adding new force terms while respecting the module's purity contract, see [Extending and Developing the Code](18-extending-and-developing-the-code).