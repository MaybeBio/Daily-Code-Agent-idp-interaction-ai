

This page documents the force field engine of HyresBuilder — the machinery that **replaces the standard CHARMM/OpenMM force terms** on a freshly created `System` with the custom interactions that define the HyRes protein and iConRNA coarse-grained models. The entire engine lives in a single module, `HyresBuilder/FFs.py`, which exposes a family of *system builders* that mutate an OpenMM `System` in place. Here you will learn the substitution architecture, the anatomy of each custom force, the differences between the builder variants, and the extension hooks that let you inject your own forces without touching the module.

The design principle is deliberate and consistent across every builder: start from `CharmmPsfFile.createSystem()`, harvest the topology metadata and parameter tables that OpenMM has already parsed, construct HyRes-specific `Custom*Force` objects from that data, then surgically remove the forces that are no longer wanted. No files are re-parsed; everything is derived from the PSF and the initial `System`.

Sources: [FFs.py](HyresBuilder/FFs.py#L1-L87), [FFs.py](HyresBuilder/FFs.py#L90-L157)

## The Force-Substitution Architecture

Every builder in `FFs.py` follows the same nine-stage lifecycle. Understanding this shared skeleton is the key to reading the module: the builders differ only in which force terms they construct and with which parameter sets.

```mermaid
flowchart TD
    A["CharmmPsfFile.createSystem()<br/>standard CHARMM forces"] --> B["1. Validate DH_params keys<br/>(dh, lmd, er)"]
    B --> C["2. Discover source forces<br/>NonbondedForce / HarmonicAngleForce<br/>PeriodicTorsionForce / CustomNonbondedForce"]
    C --> D["3. Build bondlist + atom/residue<br/>name arrays from topology"]
    D --> E["4. ReB CustomAngleForce<br/>replaces HarmonicAngleForce"]
    E --> F["5. Debye-Hückel CustomNonbondedForce"]
    F --> G["6. 1-4 corrections CustomBondForce<br/>from NonbondedForce exceptions"]
    G --> H["7. Backbone H-bond CustomHbondForce<br/>(protein only, skips PRO)"]
    H --> I["8. RNA stacking CustomCentroidBondForce<br/>+ base pairing CustomHbondForce"]
    I --> J["modification(system) hook<br/>user forces injected here"]
    J --> K["9. Remove NonbondedForce +<br/>HarmonicAngleForce by index"]
    K --> L["Assign unique ForceGroup 0..N<br/>for per-force energy decomposition"]
```

Three details of this lifecycle deserve anchoring in memory. First, the builder **renames** the pre-existing `CustomNonbondedForce` (which `createSystem` populated with NBFIX Lennard-Jones parameters) to `'LJ Force w/ NBFIX'` and keeps it — only electrostatics and angles are replaced. Second, the original `NonbondedForce` and `HarmonicAngleForce` are removed **after** the modification hook runs, by descending index (`sorted([...], reverse=True)`) so earlier deletions do not shift later indices. Third, all remaining forces are re-indexed into unique force groups, enabling per-term energy decomposition via `Context.getState(getEnergy=True, groups={i})`.

Sources: [FFs.py](HyresBuilder/FFs.py#L159-L193), [FFs.py](HyresBuilder/FFs.py#L441-L454), [run_latest.py](scripts/run_latest.py#L70-L72)

## The Builder Family at a Glance

`FFs.py` has grown beyond the three builders advertised in its module docstring — the current code ships five, each targeting a different molecular context. All share the signature `(psf, system, DH_params, modification=None)`.

| Builder | Line range | Molecular context | Distinctive forces | Force groups |
|---|---|---|---|---|
| `buildSystem` | L90–L454 | HyRes protein + iConRNA RNA (mixed) | ReB angles, DH, 1-4, backbone H-bonds, stacking (12,10), A-U/C-G pairing | Reindexed 0..N |
| `iConRNASystem` | L458–L758 | Legacy iConRNA-only RNA (PNAS 2025) | Uniform sine² ReB, stacking (10,6), global r₀ = 0.34 nm | Reindexed 0..N |
| `rG4sSystem` | L762–L1133 | RNA G-quadruplex | + dual G-G Hoogsteen `CustomHbondForce`, ion-dependent well depth | OpenMM defaults |
| `buildMgSystem` | L1137–~L1540 | Mg²⁺/Ca²⁺–RNA interactions | Three-label DH dielectric selection (`la`/`lb`), P1/P2/P3 phosphates | — |
| DNA builder (unnamed in your reading path) | ~L1540–L1820 | DNA (DA/DG/DC/DT) | Anisotropic multi-site stacking with 5 weighted centroids per base | Reindexed 0..N |

Import all builders through the conventional namespace used throughout the examples and docstrings: `from HyresBuilder import HyresFF`, then call e.g. `HyresFF.buildSystem(psf, system, DH_params)`.

Sources: [FFs.py](HyresBuilder/FFs.py#L12-L18), [FFs.py](HyresBuilder/FFs.py#L90-L91), [FFs.py](HyresBuilder/FFs.py#L458-L459), [FFs.py](HyresBuilder/FFs.py#L762-L763), [FFs.py](HyresBuilder/FFs.py#L1136-L1137)

## Anatomy of `buildSystem`: Term by Term

`buildSystem` is the canonical builder and the best template for understanding the whole engine. Its first act is **defensive validation**: the `DH_params` dictionary must contain the keys `'dh'` (Debye length as a unit Quantity, e.g. `1.2*unit.nanometer`), `'lmd'` (lambda scaling for protein–RNA charge cross-interactions), and `'er'` (relative dielectric constant); missing keys raise a `ValueError` listing exactly what is absent. It then walks `system.getForces()` to capture references *and* indices to the forces it will later need or delete, and flattens the topology into parallel arrays of atom names and residue names — the atom-name lookup tables that drive every subsequent conditional.

Sources: [FFs.py](HyresBuilder/FFs.py#L115-L166), [FFs.py](HyresBuilder/FFs.py#L168-L193)

### ReB Angle Substitution

The Restricted Bending force is built as `CustomAngleForce("0.5*kt*(theta-theta0)^2/(sin(theta)^kReB)")` with per-angle parameters `theta0`, `kt`, and `kReB`. Every angle is migrated from the original `HarmonicAngleForce`, and the exponent is chosen by inspecting atom names: angles whose three beads are **none** of the protein backbone names `N, H, C, O` receive `kReB = 2` — this covers RNA backbone atoms (P, C1, C2, NA–ND) and CA–CB angles, whose equilibrium geometries approach planarity and would suffer numerical collapse near the `sin(θ) → 0` singularity without the sine damping. All other angles receive `kReB = 0`, which reduces the expression to the ordinary harmonic form since `sin(θ)^0 = 1`.

Sources: [FFs.py](HyresBuilder/FFs.py#L195-L209), [FFs.py](HyresBuilder/FFs.py#L24-L28)

### Debye–Hückel Electrostatics

Electrostatics are reconstructed as a `CustomNonbondedForce` with energy expression `138.935456/{er}*charge1*charge2/r*exp(-r/dh)*kpmg`, where `kpmg=select(lb1+lb2, 1, {lmd})` implements the protein–RNA cross-interaction scaling. Charges are copied per-particle from the original `NonbondedForce`; a second per-particle parameter `lb` acts as a chain-class label (`lb=1` for RNA phosphates `P`, `lb=-1` for `MG`, `lb=2` otherwise), so `lmd` only applies between unlike classes. The force inherits the nonbonded method of the original force, uses a 1.8 nm cutoff with a 1.6 nm switching function, and creates exclusions to bond-separation depth 3 via `createExclusionsFromBonds(bondlist, 3)`. The full physics of the screening parameters and their dependence on ionic strength is covered in [Debye-Hückel Electrostatics & Solution Conditions](15-debye-huckel-electrostatics-and-solution-conditions).

Sources: [FFs.py](HyresBuilder/FFs.py#L211-L240)

### 1–4 Nonbonded Corrections

Because the DH force excludes pairs up to depth 3, the scaled 1–4 interactions that CHARMM keeps must be re-added by hand. The builder reads the **exception list** of the original `NonbondedForce` and converts every exception with non-zero energy into a bond of a `CustomBondForce` whose expression combines the LJ form `4.0*epsilon*six*(six-1.0)` (with `six=(sigma/r)^6`) and a DH-screened Coulomb term `(138.935456/er*charge)/r*exp(-r/dh)`. Per-bond parameters `charge`, `sigma`, `epsilon` are taken directly from the exception parameters — meaning your bundled CHARMM `.inp` files remain the single source of truth for these values (see [Bundled Topology & Parameter Files](18-bundled-topology-and-parameter-files)).

Sources: [FFs.py](HyresBuilder/FFs.py#L242-L255)

### Backbone Hydrogen Bonds

The protein backbone H-bond term is a `CustomHbondForce` with the 12-10 potential `epsilon*(5*(sigma/r)^12-6*(sigma/r)^10)*step(cos3)*cos3`, where the angular gate `cos3 = -cos(phi)^3` is derived from the angle `phi = angle(a1, d2, d1)` subtended at the donor. Geometry constants are hard-coded: `sigma = 0.29 nm`, `epsilon = 2.2 kcal/mol`, cutoff `0.45 nm`. Donors are every backbone `N` **except proline** (which lacks an amide H), paired with its `H`; acceptors are every `O`. An `assert` guards the N/H count parity before force construction, and the force is only added if both donor and acceptor lists are non-empty — a pure-RNA system silently skips this term.

Sources: [FFs.py](HyresBuilder/FFs.py#L257-L287)

## RNA-Specific Forces: Stacking and Pairing

The RNA terms in `buildSystem` are the most data-driven part of the module: they are parametrized by two residue-pair lookup tables baked into the function body, and they exploit the fixed atom-ordering convention of the iConRNA topology (bases carry `NA, NB, NC, ND` beads consecutively).

**Stacking** uses a `CustomCentroidBondForce(2, ...)` over *two-bead centroids*. Building the group list is an exercise in index arithmetic: for purines (A, G) the code emits two 2-atom groups starting at the `NA` index (`[i, i+1]` and `[i+2, i+3]`); for pyrimidines (C, U) it emits two 3-atom groups. Stacking bonds connect group *i+1* to group *i+2* for consecutive bases **on the same chain** (enforced by comparing `residue.chain.id`), with per-bond parameters pulled from the tables:

| Pair class | Well-depth scale | Optimal r₀ (nm) | Pair class | Scale | r₀ (nm) |
|---|---|---|---|---|---|
| AA / AG / GA / GG | 1.0–1.1 | 0.35 | CA / CG | 0.6 | 0.40 |
| AU / GU / GC / AC | 0.8 | 0.38 | CC | 0.5 | 0.43 |
| UA / UG | 0.5 | 0.40 | CU / UC | 0.4 | 0.43 |
| — | — | — | UU | 0.1 | 0.43 |

The potential is `eps_stack*(5*(r0/r)^12 - 6*(r0/r)^10)` with global `eps_base = 3.4 kcal/mol`.

Sources: [FFs.py](HyresBuilder/FFs.py#L289-L325)

**Base pairing** collects donor/acceptor bead indices per nucleotide (A: NC/NB/ND; G: NC/NB/ND/NA; U: NA/NB/NC; C: NA/NB/NC) and then constructs one `CustomHbondForce` per Watson-Crick geometry. The A-U force is representative of the pattern: a **double-well** expression `eps*(5*(r_au/r)^12-6*(r_au/r)^10 + 5*(r_au2/r2)^12-6*(r_au2/r2)^10)` gates two simultaneous contacts — the primary H-bond distance (`r = distance(a1,d1)`, r₀ = 0.35 nm) and a secondary base-geometry distance (`r2 = distance(a3,d2)`, r₀ = 0.40 nm) — behind a planarity gate `step(cos_phi)*cos_phi` with `cos_phi = -cos(phi)^5` measured over `phi = angle(d1, a1, a2)`. The acceptor site carries three reference atoms (`addAcceptor(a_c, a_b, a_d)`) and the donor likewise, so OpenMM can evaluate both distances and the angle within a single donor–acceptor pair. C-G follows identically with r₀ = 0.35/0.38 nm and scale 1.14.

```mermaid
graph LR
    subgraph Adenine["A acceptor site"]
        a1["NC — primary contact atom"] --- a2["NB"] --- a3["ND — r2 reference"]
    end
    subgraph Uracil["U donor site"]
        d1["NB — H-bond donor"] --- d2["NC — r2 reference"] --- d3["NA"]
    end
    a1 == "r = distance(a1,d1), r0=0.35nm" ==> d1
    a3 -. "r2 = distance(a3,d2), r0=0.40nm" .- d2
    a2 -. "phi = angle(d1,a1,a2)" .- a1
```

> [!TIP]
> A subtle but critical fact: although the `buildSystem` docstring advertises G-U wobble pairing, the entire G-U block in the current code is **commented out** (L419–L439). Only A-U and C-G pairing forces are actually registered. If your system requires wobble pairs, this is the block to re-enable or re-implement via the modification hook.

Sources: [FFs.py](HyresBuilder/FFs.py#L327-L395), [FFs.py](HyresBuilder/FFs.py#L397-L417), [FFs.py](HyresBuilder/FFs.py#L419-L439)

## The Extended Builders: Legacy, G-Quadruplex, Mg²⁺, and DNA

### `iConRNASystem` — the PNAS 2025 reference implementation

The legacy RNA-only builder exists for reproducing the original iConRNA publication. Its differences from `buildSystem` are systematic and worth a comparison table before you choose between them:

| Dimension | `buildSystem` (current) | `iConRNASystem` (legacy) |
|---|---|---|
| ReB form | `0.5*kt*(θ-θ0)²/sin(θ)^kReB`, per-angle exponent | `kt*(θ-θ0)²/sin(θ)²`, uniform exponent, no 0.5 |
| Stacking potential | (12, 10) powers, per-pair `r0` table | (10, 6) powers, single global `r0 = 0.34 nm` |
| Base energy scale | `eps_base = 3.4 kcal/mol` | `eps_base = 2.05 kcal/mol` |
| Pairing scales | A-U 0.89, C-G 1.14 | A-U 0.395, C-G 0.545 |
| Pairing gate | `-cos(phi)^5` | `-2*cos(phi)^3` |
| Wobble G-U | Present in scales (code commented) | Not included |
| DH force name | `DH_ElecForce` | `LJ_ElecForce` |
| DH exclusions | depth 3 | depth 3 |

> [!TIP]
> Note a documentation/code divergence here: the `iConRNASystem` docstring claims exclusion depth 2 and no force-group reindexing, but the code performs `createExclusionsFromBonds(bondlist, 3)` at L599 and reassigns force groups at L753–L756. When precision matters (e.g., reproducing published energies), trust the source lines, not the docstrings.

Sources: [FFs.py](HyresBuilder/FFs.py#L458-L535), [FFs.py](HyresBuilder/FFs.py#L536-L599), [FFs.py](HyresBuilder/FFs.py#L617-L651), [FFs.py](HyresBuilder/FFs.py#L701-L743), [FFs.py](HyresBuilder/FFs.py#L745-L758)

### `rG4sSystem` — G-quadruplex Hoogsteen pairing

The G-quad builder extends the RNA machinery with **two complementary `CustomHbondForce` objects** that jointly capture the G-G Hoogsteen contact of a G-tetrad, because the contact geometry cannot be expressed as a single donor–acceptor distance+angle pair:

- **`GGpairForce1`** governs the NB–ND contact (`r_gg1 = 0.40 nm`) with *both* a dihedral gate `psi = dihedral(a2, a1, d1, d2)` (as `cos(psi)^1`) and an angular gate `phi = angle(a3, a1, d3)` (as `-cos(phi)^1`).
- **`GGpairForce2`** governs the NC–NC contact (`r_gg2 = 0.42 nm`) with mirrored gating over `dihedral(a1, a2, d2, d1)` and `angle(d3, d1, a1)`.

Each G residue registers as both a donor and an acceptor in the same force (`addDonor(g_c, g_b, g_d)` plus `addAcceptor(g_c, g_d, g_b)` at the same index), so `addExclusion(idx, idx)` suppresses self-interaction, and sequential residues sharing a chain are mutually excluded to prevent intra-strand false pairing. The well depth `eps_GG` is **ion-dependent**: it is read from `DH_params['GG']` in kcal/mol, letting you tune tetrad stability for K⁺ vs Na⁺ (the docstring example uses 5.0 for K⁺). Two further specializations distinguish this builder: the DH expression selects the dielectric per pair (`ker=select(la1+la2, er, 20.0)` — RNA phosphates `P` get the low dielectric 20.0, everything else gets `er`), and — uniquely among the builders — it does **not** reindex force groups, returning the system with OpenMM default group assignments.

Sources: [FFs.py](HyresBuilder/FFs.py#L762-L844), [FFs.py](HyresBuilder/FFs.py#L897-L922), [FFs.py](HyresBuilder/FFs.py#L1074-L1124), [FFs.py](HyresBuilder/FFs.py#L1126-L1133)

### `buildMgSystem` and the DNA builder

`buildMgSystem` mirrors `buildSystem` but re-labels electrostatic participants for divalent-ion workflows: its DH force carries two label parameters (`la`, `lb`), the same `ker=select(...)` dielectric trick as `rG4sSystem`, and assigns metabolite phosphates `P1/P2/P3` the label pair `(la=2, lb=1)` so that Mg²⁺ (`lb=-1`) interacts with them under the `lmd` scaling rule. The DNA builder at the end of the module (residues DA/DG/DC/DT) goes furthest in sophistication: rather than simple centroids, each base contributes **five weighted centroid groups** (e.g., purines: full center, BC midpoint, D, B, AD midpoint; pyrimidines: COM, AB, B, C, BC) via `addGroup(atoms, weights)`, and stacking between consecutive bases is expressed as *two* pair-specific contacts each carrying half of `eps_base`, with 16-entry `r0s` and `r1s` distance tables selected by stepwise pattern-matching on the purine/pyrimidine class of the pair. Pairing (A-T, C-G) uses a `min()`-based gate — `phi = min(phi1, phi2)` combining two angular constraints — with a wider 0.7 nm cutoff. This builder reindexes force groups like `buildSystem`.

Sources: [FFs.py](HyresBuilder/FFs.py#L1137-L1149), [FFs.py](HyresBuilder/FFs.py#L1199-L1226), [FFs.py](HyresBuilder/FFs.py#L1650-L1708), [FFs.py](HyresBuilder/FFs.py#L1758-L1818)

## The Modification Hook and System Lifecycle

Every builder accepts an optional `modification` callable, invoked at a precisely defined point: **after all built-in forces are registered, but before the original `NonbondedForce`/`HarmonicAngleForce` are removed**. This ordering matters — your hook can inspect or harvest data from the original forces (e.g., read particle charges or exception lists) before they vanish, and any forces you add will participate in the subsequent force-group reindexing (in builders that perform one). The canonical usage is documented in the production runner: define all system mutations as a single function and pass it through `utils.setup`:

```python
def mod(system):
    system.addForce(my_custom_force)      # positional restraints, flat-bottom potentials, ...
system, sim = utils.setup(params, modification=mod)
# if you modified AFTER setup instead:
sim.context.reinitialize(preserveState=True)
```

This hook is the sanctioned extension point for positional restraints ([Positional & Domain Restraints](22-positional-and-domain-restraints)), metabolite-specific interactions ([Metabolites, Ions & Cofactors](23-metabolites-ions-and-cofactors)), or experimental potentials — the module docstring explicitly directs extensibility here rather than to editing `FFs.py` itself (see also [Extensibility & Modification Hooks](29-extensibility-and-modification-hooks)).

Sources: [FFs.py](HyresBuilder/FFs.py#L60-L66), [FFs.py](HyresBuilder/FFs.py#L441-L447), [run_latest.py](scripts/run_latest.py#L48-L64)

### Force groups as a decomposition API

Builders that reindex groups assign group *i* to the *i*-th force in `system.getForces()`, producing a stable, inspectable mapping. The production script prints this table at startup — a quick sanity check that all expected forces registered (you should see, for a mixed protein-RNA system: `ReBAngleForce`, `DH_ElecForce`, `1-4 interaction`, `N-H--O HBForce`, `StackingForce`, `AUpairForce`, `CGpairForce`, plus the retained `LJ Force w/ NBFIX` and `PeriodicTorsionForce`). During analysis, decompose energies per term with `context.getState(getEnergy=True, groups={i})` — invaluable for diagnosing whether an instability originates in, say, stacking versus electrostatics.

Sources: [FFs.py](HyresBuilder/FFs.py#L449-L454), [run_latest.py](scripts/run_latest.py#L70-L72)

## Calling the Engine: A Typical Integration

In production usage you rarely call `FFs.py` directly; `utils.setup(params)` orchestrates PSF creation, system creation, builder dispatch, integrator assembly, and returns the finished `(system, simulation)` pair. The runner then serializes the fully constructed system to XML — a reproducible artifact of exactly which forces and parameters were built:

```python
system, sim = utils.setup(params)
with open(f'{out}.xml', 'w') as output:
    output.write(XmlSerializer.serialize(system))
```

The `DH_params` dictionary you pass (or that `utils.setup` assembles from simulation parameters such as salt concentration) is the single tuning surface for solution conditions across all builders:

| Key | Type | Meaning | Example |
|---|---|---|---|
| `dh` | `openmm.unit.Quantity` (length) | Debye–Hückel screening length | `1.2*unit.nanometer` |
| `er` | float | Relative dielectric constant | `80.0` (water), `20.0` (RNA interior) |
| `lmd` | float | Charge-scaling for protein–RNA cross-interactions | `0.0` (off), `1.0` (full) |
| `GG` | float (kcal/mol, `rG4sSystem` only) | Ion-dependent G-G Hoogsteen well depth | `5.0` |
| `eps_base` | `Quantity` (energy, `iConRNASystem` only, per docstring) | Base stacking/pairing energy scale | `3.0*unit.kilocalorie_per_mole` |

Sources: [run_latest.py](scripts/run_latest.py#L59-L68), [FFs.py](HyresBuilder/FFs.py#L115-L157), [FFs.py](HyresBuilder/FFs.py#L528-L534), [FFs.py](HyresBuilder/FFs.py#L837-L843)

## Where to Go Next

The force terms documented here are consumed by the rest of the pipeline. To understand the *physics* behind the DH expression you just saw constructed, continue to [Debye-Hückel Electrostatics & Solution Conditions](15-debye-huckel-electrostatics-and-solution-conditions); for a deeper treatment of the stacking and pairing potentials parametrized by the `scales`/`r0s` tables, see [RNA Stacking & Base Pairing Potentials](16-rna-stacking-and-base-pairing-potentials). The G-G Hoogsteen machinery introduced in `rG4sSystem` is elaborated in [G-Quadruplex Force Field Extension](17-g-quadruplex-force-field-extension), and the CHARMM files that feed the 1-4 corrections and NBFIX Lennard-Jones terms are catalogued in [Bundled Topology & Parameter Files](18-bundled-topology-and-parameter-files). To see how these builders slot into end-to-end simulation setup, proceed to [System Setup Pipeline](19-system-setup-pipeline).
