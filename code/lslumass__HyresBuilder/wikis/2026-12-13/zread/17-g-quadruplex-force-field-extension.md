

This page documents the RNA G-quadruplex (rG4) force field extension of the iConRNA model, implemented in `HyresBuilder/rG4sFF.py` and parameterized by `forcefield/param_rG4s.inp`. The extension preserves the complete iConRNA force skeleton — Restricted Bending angles, Debye–Hückel electrostatics, 1–4 corrections, and base stacking — and substitutes the standard **G–U wobble pair** with **two dedicated G–G Hoogsteen pairing forces** that reproduce the hydrogen-bond geometry of G-quartet planes. The tunable quartet hydrogen-bond strength (`ion_type`) is exposed as a first-class simulation parameter. This is an advanced-level page: it assumes familiarity with the iConRNA bead model and OpenMM custom force classes covered in [RNA Stacking & Base Pairing Potentials](16-rna-stacking-and-base-pairing-potentials) and [Custom OpenMM Force Construction](14-custom-openmm-force-construction).

Sources: [rG4sFF.py](HyresBuilder/rG4sFF.py#L1-L55), [FFs.py](HyresBuilder/FFs.py#L12-L18)

## Position in the Force Field Architecture

The repository ships three force-field builders, and `rG4sSystem` is the G-quadruplex-specialized member of that family. It shares the same backbone electrostatic, angle, and stacking architecture as `FFs.buildSystem` (HyRes protein + iConRNA mixed) and `FFs.iConRNASystem` (legacy PNAS-era iConRNA), but its base-pairing set is deliberately different: A–U and C–G Watson-Crick pairs are retained, the G–U wobble pair is omitted, and two complementary `CustomHbondForce` terms (`GGpairForce1`, `GGpairForce2`) are added for the Hoogsteen-edge contacts that stitch guanines into quartets.

```mermaid
graph TB
    subgraph BUILDERS["Force Field Builders"]
        B1["FFs.buildSystem<br/>(protein + RNA mixed)"]
        B2["FFs.iConRNASystem<br/>(legacy iConRNA)"]
        B3["rG4sFF.rG4sSystem<br/>(G-quadruplex extension)"]
    end
    subgraph SHARED["Shared force skeleton"]
        S1["ReBAngleForce"]
        S2["DH_ElecForce"]
        S3["1-4 interaction"]
        S4["StackingForce"]
        S5["AUpairForce"]
        S6["CGpairForce"]
    end
    subgraph G4ONLY["rG4-only terms"]
        G1["GGpairForce1"]
        G2["GGpairForce2"]
    end
    W["GUwobble (CustomHbondForce)<br/>standard builders only"]
    B1 --> SHARED
    B2 --> SHARED
    B3 --> SHARED
    B1 -.includes.-> W
    B2 -.includes.-> W
    B3 ==adds==> G4ONLY
    B3 -.omits.-> W
```

The module header makes the design contract explicit: the G–U wobble pair is omitted and replaced by the two G–G pair forces, and the G–G interaction strength is controlled by `ffs['ion_type']` — a `Quantity` in energy units — so quartet hydrogen bonding can be tuned independently of the other base-pairing terms.

Sources: [FFs.py](HyresBuilder/FFs.py#L12-L18), [rG4sFF.py](HyresBuilder/rG4sFF.py#L40-L46)

## Coarse-Grained Guanine: Bead Inventory for Quartet Geometry

The rG4 model reuses the iConRNA topology (`top_RNA_mix.inp`), in which each guanine is a planar ring of four pseudo-atoms (`RG1`–`RG4` in the parameter file; atom names `NA`, `NB`, `NC`, `ND` in the PSF/topology). The parameter file flattens this ring with dedicated bonds (`RG1-RG2` at 1.63 Å with k=200, `RG1-RG4`/`RG2-RG3` at 3.05 Å with k=130, `RG3-RG4` at 2.90 Å), internal angles, and improper dihedrals (`RG1 RS2 RG2 RG4 40.0 0 0.0`) that lock the guanine into a planar conformation — a precondition for the Hoogsteen pairing forces to register correctly.

During force construction, `rG4sSystem` classifies every guanine bead into four index lists: `g_a` (NA), `g_b` (NB), `g_c` (NC), `g_d` (ND), which become the donor/acceptor anchor points of the G–G forces. Each guanine therefore acts as **both donor and acceptor** toward every other guanine — the signature of a homo-tetrameric G-quartet, in contrast to the direction-specific Watson-Crick donor/acceptor assignment used for A–U and C–G.

| Bead (PSF name) | Parameter-file type | Role in the rG4 extension |
|---|---|---|
| NA (`g_a`) | RG1 | Glycosidic anchor; dihedral-gate atom in `GGpairForce2` |
| NB (`g_b`) | RG2 | Hoogsteen-edge donor-group atom; dihedral/angle gate |
| NC (`g_c`) | RG3 | Primary Hoogsteen contact bead (distance term) |
| ND (`g_d`) | RG4 | Secondary Hoogsteen contact bead; angle gate |

Sources: [param_rG4s.inp](HyresBuilder/forcefield/param_rG4s.inp#L20-L24), [param_rG4s.inp](HyresBuilder/forcefield/param_rG4s.inp#L55-L58), [param_rG4s.inp](HyresBuilder/forcefield/param_rG4s.inp#L97-L98), [rG4sFF.py](HyresBuilder/rG4sFF.py#L232-L241)

## Force Inventory of `rG4sSystem`

The function follows the replace-don't-augment pattern used across the HyresBuilder force engine: it harvests the stock `NonbondedForce` and `HarmonicAngleForce` from the PSF-derived OpenMM `System`, registers custom replacements in a fixed order, and then **removes** the original two forces. The construction order — and therefore the force registry your production script will print — is:

| # | Force name (OpenMM class) | Purpose | Origin |
|---|---|---|---|
| 1 | `ReBAngleForce` (`CustomAngleForce`) | Sine-restricted bending for RNA backbone/base angles | Shared with iConRNA |
| 2 | `DH_ElecForce` (`CustomNonbondedForce`) | Debye–Hückel screened electrostatics | Shared with iConRNA |
| 3 | `1-4 interaction` (`CustomBondForce`) | LJ + screened charge corrections for 1–4 exceptions | Shared with iConRNA |
| 4 | `StackingForce` (`CustomCentroidBondForce`) | Sequential intra-chain base stacking | Shared with iConRNA |
| 5 | `AUpairForce` (`CustomHbondForce`) | A–U Watson-Crick pair | Shared with iConRNA |
| 6 | `CGpairForce` (`CustomHbondForce`) | C–G Watson-Crick pair | Shared with iConRNA |
| 7 | `GGpairForce1` (`CustomHbondForce`) | G–G Hoogsteen contact, geometry 1 | **rG4-only** |
| 8 | `GGpairForce2` (`CustomHbondForce`) | G–G Hoogsteen contact, geometry 2 | **rG4-only** |
| — | `NonbondedForce`, `HarmonicAngleForce` | Stock CHARMM terms | **Removed** after construction |

Note one structural difference from the general builder: `rG4sSystem(psf, system, ffs)` accepts no `modification` callable — the extensibility hook documented in [Extensibility & Modification Hooks](29-extensibility-and-modification-hooks) exists in `FFs.buildSystem` and the setup wrappers, so late-stage force injection into an rG4 system must happen after `rG4sSystem` returns (e.g., via `sim.context.reinitialize(preserveState=True)` as suggested in the run script).

Sources: [rG4sFF.py](HyresBuilder/rG4sFF.py#L87-L99), [rG4sFF.py](HyresBuilder/rG4sFF.py#L360-L363), [rG4sFF.py](HyresBuilder/rG4sFF.py#L62-L63), [run_latest_rG4s.py](scripts/run_latest_rG4s.py#L72-L77)

## The G–G Hoogsteen Pairing Forces

This is the core of the extension. Both forces are `CustomHbondForce` instances with a 0.65 nm cutoff, built entirely from guanine beads, and scaled by a single shared well depth `eps_GG = ffs['ion_type']` (serialized into the force expression in kJ/mol). The functional form of the distance term is the same 12-10 LJ-like well used for stacking and Watson-Crick pairing, `5(r₀/r)¹² − 6(r₀/r)¹⁰`, but each force attaches **two geometric gates**: a dihedral gate `psi3 = cos(psi)` (attraction requires |psi| < 90°, i.e., a near-zero torsion) and an angle gate `phi3 = −cos(phi)` (attraction requires phi > 90°, i.e., a near-linear gate angle). The product `step(psi3)·psi3·step(phi3)·phi3` makes the quartet hydrogen bond attractive **only** when the two guanines are in-register on a shared plane — exactly the selectivity needed so that G-runs pair into stacked quartets rather than collapsing onto arbitrary nearest-neighbor contacts.

| Property | `GGpairForce1` | `GGpairForce2` |
|---|---|---|
| Well depth | `eps_GG` (`ffs['ion_type']`) | `eps_GG` (same) |
| Optimal distance | `r_gg1 = 0.40 nm` | `r_gg2 = 0.42 nm` |
| Donor group `(d1,d2,d3)` | `(NC, NB, ND)` | `(NB, NC, NA)` |
| Acceptor group `(a1,a2,a3)` | `(NC, ND, NB)` | `(ND, NC, −1)` |
| Distance metric | `r1 = distance(d1, a1)` | `r2 = distance(d1, a1)` |
| Dihedral gate | `psi = dihedral(a2, a1, d1, d2)` | `psi = dihedral(a1, a2, d2, d1)` |
| Angle gate | `phi = angle(a3, a1, d3)` | `phi = angle(d3, d1, a1)` |
| Cutoff | 0.65 nm | 0.65 nm |

The module header describes the two terms as capturing the **NB–ND and NC–NC Hoogsteen contacts** of the G-quartet plane; the table above records the exact atom tuples registered with `addDonor`/`addAcceptor`, so you can trace precisely which bead pairs each distance term measures. Because the registration loop iterates over the global `g_a` list, every guanine appears on both the donor and acceptor side of both forces — the homo-pairing symmetry of a quartet.

**Exclusion strategy.** Two exclusion rules are applied to both forces: (1) a self-pair exclusion `addExclusion(idx, idx)` that suppresses intra-residue interaction, and (2) a sequential-neighbor exclusion applied whenever `ress[g_a[idx]] + 1 == ress[g_a[idx+1]]` — i.e., guanines adjacent in sequence within the same chain are excluded from pairing with each other. This encodes the structural fact that quartet hydrogen bonds connect non-sequential guanines (Gᵢ with Gᵢ₊₁, Gᵢ₊₂, … across the quartet), and prevents the in-register gate from being satisfied by spurious i/i+1 contacts.

Sources: [rG4sFF.py](HyresBuilder/rG4sFF.py#L308-L319), [rG4sFF.py](HyresBuilder/rG4sFF.py#L320-L334), [rG4sFF.py](HyresBuilder/rG4sFF.py#L336-L356), [rG4sFF.py](HyresBuilder/rG4sFF.py#L40-L46)

> [!TIP]
> `ffs['ion_type']` must be an OpenMM `Quantity` in energy units (the run script passes `3.0*unit.kilocalorie_per_mole` via the `-g/--GG` flag); the value is serialized into the force expression as kJ/mol, so passing a bare float will break unit conversion at force construction.

## Inherited iConRNA Terms

### Restricted Bending (ReB) angles

All `HarmonicAngleForce` entries are ported into a `CustomAngleForce` with potential `0.5·kt·(θ−θ0)²/sin(θ)^kReB`. Angles whose **first atom** is one of the RNA beads `P, C1, C2, NA, NB, NC, ND` receive `kReB = 2`, which regularizes the potential's planar singularity and keeps the flattened guanine ring and phosphate backbone from numerical collapse; all remaining angles use `kReB = 0`, which recovers the ordinary harmonic form. Per-angle parameters `theta0` and `kt` are copied verbatim from the harvested `HarmonicAngleForce`.

Sources: [rG4sFF.py](HyresBuilder/rG4sFF.py#L112-L125), [FFs.py](HyresBuilder/FFs.py#L24-L28)

### Debye–Hückel electrostatics with Mg²⁺ gating

The electrostatics term is a `CustomNonbondedForce` evaluating `138.935456/er · q₁q₂/r · exp(−r/dh) · kpmg`, with cutoff 1.8 nm and switching between 1.6–1.8 nm. Each particle is tagged with a label `lb` during registration: phosphate beads (`P`) get `lb = 1`, magnesium ions (`MG`) get `lb = −1`, everything else gets `lb = 2`. The gate `kpmg = select(lb1+lb2, 1, lmd)` therefore applies the charge-scaling factor `lmd` **only** when `lb1+lb2 = 0` — arithmetically, only P–MG pairs — which is how Mg²⁺–phosphate attraction strength is modulated by the solution-condition parameter described in [Debye-Hückel Electrostatics & Solution Conditions](15-debye-huckel-electrostatics-and-solution-conditions). The 1–4 correction force reconstructs LJ + screened-charge terms directly from the stock `NonbondedForce` exception list via a `CustomBondForce`.

Sources: [rG4sFF.py](HyresBuilder/rG4sFF.py#L127-L157), [rG4sFF.py](HyresBuilder/rG4sFF.py#L159-L172)

### Base stacking

Stacking is a `CustomCentroidBondForce` over two bead groups per residue with potential `eps_stack·(5(r0/r)¹² − 6(r0/r)¹⁰)`. Group bookkeeping is a detail worth knowing when reading the pairing loop: purines (A, G) contribute two 2-atom centroid groups (`[NA,NB]` and `[NC,ND]`), while pyrimidines (C, U) contribute one 3-atom group registered **twice**, so every residue occupies exactly two slots in the group list. Stacking bonds are then added in a single stride-2 loop between slots `i+1` and `i+2` whenever the residues share a chain id — i.e., consecutive residues stack through their inner centroid groups. Well depths and equilibria are residue-pair specific (`eps_base = 3.2 kcal/mol` scaled by `scales`, optima from `r0s`); the guanine-relevant entries are `GG: eps = 1.1×3.2 kcal/mol, r0 = 0.35 nm` — the intra-helical stacking that holds the quartet column together, complementing the inter-strand G–G hydrogen bonds.

| Pair | eps factor (`scales`) | r0 (nm) |
|---|---|---|
| GG | 1.1 | 0.35 |
| AA / AG / GA | 1.0–1.1 | 0.35 |
| A–U (pairing scale) | 0.89 | — |
| C–G (pairing scale) | 1.14 | — |
| CC / CU / UC / UU | 0.4–0.5 | 0.43 |

Sources: [rG4sFF.py](HyresBuilder/rG4sFF.py#L174-L212), [rG4sFF.py](HyresBuilder/rG4sFF.py#L177-L183)

### Watson-Crick A–U and C–G pairs

The A–U and C–G forces each use two distance terms plus one angular gate: for A–U, `r = distance(NC_A, NB_U)` at 0.35 nm and `r2 = distance(ND_A, NC_U)` at 0.40 nm, gated by `phi = angle(d1, a1, a2)` through `step(−cos⁵φ)·(−cos⁵φ)`; for C–G, `r = distance(NC_G, NB_C)` at 0.35 nm and `r2 = distance(ND_G, NC_C)` at 0.38 nm. Well depths are `eps_base × 0.89` (A–U) and `eps_base × 1.14` (C–G). Both forces are only constructed if the relevant residue types exist in the topology (`num_A/num_U`, `num_C/num_G` guards); the G–G forces are guarded only by `num_G != 0`.

Sources: [rG4sFF.py](HyresBuilder/rG4sFF.py#L263-L283), [rG4sFF.py](HyresBuilder/rG4sFF.py#L285-L305), [rG4sFF.py](HyresBuilder/rG4sFF.py#L313)

## The Bundled Parameter File: `param_rG4s.inp`

The rG4 model pairs the **shared RNA topology** (`top_RNA_mix.inp`) with a **dedicated parameter file**: `load_ff('rG4s')` returns exactly that pair, resolved from inside the installed package via `importlib.resources`. The parameter file carries the standard CHARMM sections — `BOND`, `THETAS`, `PHI`, `IMPHI`, `NONBONDED` — for the RNA beads plus `MG`, and a `NBFIX` section whose pair-specific corrections do much of the heavy lifting for rG4-relevant chemistry:

| NBFIX group | Representative pairs | Physical role |
|---|---|---|
| Base pairing corrections | `RA3-RU2`, `RG3-RC2`, `RG4-RC3`, `RA4-RU3` | Extra edge attraction under Watson-Crick/wobble contacts |
| Cation–π / π–π with protein | `RA1/RG1/RC1/RU1` vs `QdR`, `QdK`, `A1F`, `A1Y` | Arg/Lys-base and Phe/Tyr-base cross interactions |
| Backbone H-bond acceptors | `RP-H`, `RS2-H`, `RA3-H` … `RU3-H` | Protein-NH to RNA acceptor contacts |
| Ion coordination | `RP-MG (−1.30, 5.0 Å)` | Mg²⁺–phosphate attraction (works with the `lmd` gate) |
| Structural guard | `RS1-RS1 (−0.09922, 4.5652 Å)` | Annotated "necessary, do not delete" |

Because this file is loaded as raw CHARMM parameters by `CharmmParameterSet`, it is the right place to adjust bonded geometry, LJ radii, and NBFIX pairs — anything that should live in the serialized `System` XML rather than in Python force-construction code. A full inventory of bundled files is maintained in [Bundled Topology & Parameter Files](18-bundled-topology-and-parameter-files).

Sources: [utils.py](HyresBuilder/utils.py#L77-L143), [param_rG4s.inp](HyresBuilder/forcefield/param_rG4s.inp#L1-L5), [param_rG4s.inp](HyresBuilder/forcefield/param_rG4s.inp#L136-L177)

## End-to-End Wiring: From Script to Constructed System

The reference workflow lives in `scripts/run_latest_rG4s.py`, which calls `utils.rG4s_setup(params, GG=params.GG)`. Per the `utils` module documentation, `rG4s_setup` is the specialized entry point that loads the rG4s parameter file and passes an additional `ion_type` energy parameter into `rG4sFF.rG4sSystem`; the `-g/--GG` command-line flag (default 3.0 kcal/mol) is the user-facing control for that parameter. The script also carries the Mg²⁺ workflow hooks (`lmd = 0.0` by default, with `utils.nMg2lmd` / `utils.estimate_lmd` offered as converters from Mg²⁺ concentration to `lmd` in the embedded guidance block).

```mermaid
flowchart TD
    A["run_latest_rG4s.py<br/>-g GG (3.0 kcal/mol), -s salt, -m Mg, -e ens"] --> B["utils.rG4s_setup(params, GG=GG)"]
    B --> C["cal_er(T), cal_dh(c_ion, T)<br/>er scaled by er_ref (default 60)"]
    C --> D["load_ff('rG4s')<br/>top_RNA_mix.inp + param_rG4s.inp"]
    D --> E["CharmmParameterSet + CharmmPsfFile<br/>psf.createSystem"]
    E --> F["rG4sFF.rG4sSystem(psf, system, ffs)<br/>ffs = {dh, lmd, er, ion_type}"]
    F --> G["Register: ReB → DH → 1-4 →<br/>Stacking → AU → CG → GG1 → GG2"]
    G --> H["remove NonbondedForce,<br/>HarmonicAngleForce"]
    H --> I["LangevinMiddleIntegrator + CUDA mixed<br/>(+ MonteCarloBarostat if NPT)"]
    I --> J["(system, sim)<br/>minimize → equilibrate → produce"]
```

Operationally, the script splits dynamics into a soft equilibration phase (dt = 0.0001 ps, 10 000 steps, energy minimization with `maxIterations=500000` and tolerance 0.01) and a production phase (dt = 0.004 ps, DCD/checkpoint reporters), defaults to NVT at 303 K with 150 mM salt, and writes the fully serialized `System` to `{out}.xml` before running — a useful audit artifact that lets you verify every force name, force group, and parameter value that `rG4sSystem` registered.

Sources: [run_latest_rG4s.py](scripts/run_latest_rG4s.py#L18-L46), [run_latest_rG4s.py](scripts/run_latest_rG4s.py#L48-L72), [run_latest_rG4s.py](scripts/run_latest_rG4s.py#L79-L107), [utils.py](HyresBuilder/utils.py#L53-L56)

## Comparison with the Standard iConRNA Builders

For orientation when choosing a builder — full context for the mixed-model column is in [Architecture Overview](6-architecture-overview) and [Custom OpenMM Force Construction](14-custom-openmm-force-construction):

| Dimension | `FFs.buildSystem` | `FFs.iConRNASystem` | `rG4sFF.rG4sSystem` |
|---|---|---|---|
| Target system | HyRes protein + iConRNA mixed | Legacy iConRNA-only (PNAS model) | RNA G-quadruplex systems |
| A–U, C–G pairs | Yes | Yes | Yes |
| G–U wobble pair | Yes | Yes | **No — replaced by G–G terms** |
| G–G Hoogsteen pairs | No | No | **Yes (2 forces)** |
| Quartet strength control | — | — | `ffs['ion_type']` (script flag `-g`) |
| `modification` hook | Yes | Yes | No (inject after setup) |
| Setup wrapper | `utils.setup` | `utils.iConRNA_setup` | `utils.rG4s_setup` |
| Parameter files | `top/param_hyres_mix` + `top/param_RNA_mix` | `top_RNA.inp` + `param_RNA.inp` (+AGs, Protein) | `top_RNA_mix.inp` + `param_rG4s.inp` |

Sources: [FFs.py](HyresBuilder/FFs.py#L12-L18), [FFs.py](HyresBuilder/FFs.py#L109-L110), [rG4sFF.py](HyresBuilder/rG4sFF.py#L62-L63), [utils.py](HyresBuilder/utils.py#L745-L752), [utils.py](HyresBuilder/utils.py#L125-L127)

## Tuning Guidance and Operational Notes

Three knobs dominate rG4 behavior. First, **quartet cohesion**: `-g/--GG` sets `eps_GG` for both G–G forces simultaneously; the default of 3.0 kcal/mol places a quartet hydrogen bond well above the strongest stacking term (`GG` stacking at 1.1 × 3.2 = 3.52 kcal/mol split over centroid contacts), so quartets form before helices collapse. Second, **ionic screening**: `salt` feeds `cal_dh`, and `er_ref = 60.0` rescales the temperature-dependent dielectric in this workflow. Third, **Mg²⁺**: with `-m` nonzero, the script guidance block instructs computing `lmd` via `utils.nMg2lmd(Mg_concentration, temp, RNA=...)` for well-characterized contexts or `utils.estimate_lmd(...)` for rough estimates, since the `lmd` gate scales only P–MG electrostatics.

> [!TIP]
> The stride-2 stacking loop works because every residue contributes exactly two centroid groups (C/U groups are registered twice). If you extend the model with new residue types or refactor the group construction, preserve that two-slots-per-residue invariant or sequential stacking bonds will silently misalign.

Sources: [run_latest_rG4s.py](scripts/run_latest_rG4s.py#L27-L34), [run_latest_rG4s.py](scripts/run_latest_rG4s.py#L48-L60), [rG4sFF.py](HyresBuilder/rG4sFF.py#L177-L183), [utils.py](HyresBuilder/utils.py#L145-L181)

## Where to Go Next

The G–G forces are the delta; everything else on this page is inherited machinery. For the potential-form mathematics shared with the standard model, continue to [RNA Stacking & Base Pairing Potentials](16-rna-stacking-and-base-pairing-potentials) and [Debye-Hückel Electrostatics & Solution Conditions](15-debye-huckel-electrostatics-and-solution-conditions). For the full contents of every bundled `.inp` file including `param_rG4s.inp`, see [Bundled Topology & Parameter Files](18-bundled-topology-and-parameter-files). To place rG4 setup inside the broader workflow — box setup, restraints, production — follow [System Setup Pipeline](19-system-setup-pipeline), [Positional & Domain Restraints](22-positional-and-domain-restraints), and [Running Production MD](20-running-production-md); ion/cofactor handling around the `lmd` gate continues in [Metabolites, Ions & Cofactors](23-metabolites-ions-and-cofactors).
