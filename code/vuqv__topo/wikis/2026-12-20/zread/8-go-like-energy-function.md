

This page dissects the potential energy function of TOPO — a unified, structure-based (Gō-like) coarse-grained Cα model — at the level an advanced developer needs: every functional form, every hard-coded constant, the OpenMM force object that implements each term, and the module boundaries where parameters are produced versus consumed. It focuses on the *energy function itself*; how contact pairs are discovered is covered in [Contact Matrix Construction](9-contact-matrix-construction), and per-residue masses/charges in [Per-Residue Parameters](10-per-residue-parameters).

Sources: [model_theory.rst](docs/usage/model_theory.rst#L1-L30), [models.py](topo/core/models.py#L17-L65)

## What "Gō-like" Means in TOPO

TOPO is *structure-based*: the native fold encoded in your input PDB/CIF **is** the global energy minimum by construction. Residue pairs in contact in the input structure receive attractive wells centred at their measured Cα–Cα distances; every other pair receives a near-zero, purely repulsive excluded-volume interaction. This is the defining property that makes TOPO efficient for folding, unfolding, and stability studies — the thermodynamic reference state is known without parameter fitting. The model is also *unified*: one Cα force field covers folded proteins, multi-domain proteins with intrinsically disordered regions (IDRs), and fully disordered chains (IDPs). No term switches on or off between regimes — a residue's regime is decided entirely by the *parameter values* it receives in the tabulated matrices.

Sources: [model_theory.rst](docs/usage/model_theory.rst#L17-L78)

Three structural choices frame everything below. First, **coarse-graining**: TOPO reads an all-atom structure and keeps only each residue's alpha-carbon (`system.getCAlphaOnly`), so a 106-residue protein becomes 106 beads, each carrying its amino-acid type's mass and charge. Second, **structure-based energetics**: the energy function is built *from* the input structure, not from a transferable parameter set. Third, **implicit solvent and implicit ions**: no explicit water — solvent enters through the Langevin thermostat and through Debye–Hückel screened electrostatics.

Sources: [model_theory.rst](docs/usage/model_theory.rst#L52-L78), [models.py](topo/core/models.py#L75-L79)

## Energy Function Assembly Pipeline

The energy function is assembled once, at build time, by the orchestrator `models.buildCoarseGrainModel`. The architectural separation is deliberate: `topo/core/models.py` sequences the build, `topo/core/system.py` owns the OpenMM force objects, `topo/utils/nonbonded.py` produces the per-pair parameter matrices, and `topo/parameters/` supplies the per-type knowledge-based tables. The following diagram shows the data flow; the two matrices produced by the nonbonded builder are the sole contract between the contact-energy subsystem and the force-object subsystem.

```mermaid
flowchart TB
    IN["Inputs<br/>structure PDB/CIF<br/>STRIDE H-bond output<br/>domain.yaml (optional)"]
    IN --> B["models.buildCoarseGrainModel<br/>topo/core/models.py"]
    B --> S["system<br/>topo/core/system.py"]
    B --> NB["build_nonbonded_interaction<br/>topo/utils/nonbonded.py"]
    B --> P["dihedral_params.csv / model_parameters<br/>topo/parameters"]
    NB -- "rmin_matrix (R_ij)<br/>energy_matrix (eps_ij)" --> S
    S --> F1["Constraints or<br/>HarmonicBondForce"]
    S --> F2["CustomAngleForce<br/>bimodal Gaussian"]
    S --> F3["PeriodicTorsionForce<br/>sequence-dependent"]
    S --> F4["CustomNonbondedForce<br/>Yukawa electrostatics"]
    S --> F5["CustomNonbondedForce<br/>12-10-6 Gō contacts"]
    S -.-> F6["CustomNonbondedForce<br/>Ashbaugh-Hatch (IDR only)"]
```

Sources: [models.py](topo/core/models.py#L73-L198), [nonbonded.py](topo/utils/nonbonded.py#L8-L30)

The build sequence in `buildCoarseGrainModel` is strictly ordered: Cα topology extraction → per-residue mass/charge assignment → bond constraint resolution → angle forces → torsion forces → optional periodic box → Yukawa electrostatics → contact forces. Two details matter at this level. The contact-matrix build is wrapped in a fatal-error policy: a failure there aborts the build rather than silently producing an incomplete force field, because without it there are *no* native contacts at all. And when a `disordered:` section is present, the folded×folded pairs are partitioned into the 12-10-6 force via an `interaction_group`, while every pair touching an IDR bead is routed to a sibling Ashbaugh–Hatch force (covered in [Intrinsically Disordered Regions](15-intrinsically-disordered-regions)).

Sources: [models.py](topo/core/models.py#L75-L198), [models.py](topo/core/models.py#L152-L169)

## The Total Potential

The total potential energy decomposes into three bonded terms governing local chain geometry, plus two non-bonded pairwise terms acting between beads more than two bonds apart:

$$U_\mathrm{total} = \sum_\mathrm{bonds} U_\mathrm{bond} + \sum_\mathrm{angles} U_\mathrm{angle} + \sum_\mathrm{torsions} U_\mathrm{torsion} + \sum_{i<j} U^\mathrm{el}_{ij} + \sum_{i<j} U^\mathrm{nb}_{ij}$$

Each term maps to exactly one OpenMM force object, and each appears as its own column in the run log via force groups, so the energetic decomposition is directly observable during a simulation:

Sources: [model_theory.rst](docs/usage/model_theory.rst#L80-L127)

| Term | Functional form | OpenMM force object | Log column |
|---|---|---|---|
| Bonds (flexible mode only) | harmonic | `HarmonicBondForce` | Harmonic Bond Energy |
| Angles | bimodal Gaussian | `CustomAngleForce` | Gaussian Angle Energy |
| Torsions | 4-term periodic | `PeriodicTorsionForce` | Periodic Torsion Energy |
| Electrostatics | Debye–Hückel (Yukawa) | `CustomNonbondedForce` | Yukawa Energy |
| Structure-based contacts | 12-10-6 (Gō) | `CustomNonbondedForce` | Custom Non-Bonded Energy |

Sources: [model_theory.rst](docs/usage/model_theory.rst#L98-L119), [system.py](topo/core/system.py#L64-L94)

All internal computation uses OpenMM's MD unit system — nm, kJ/mol, ps, K, and elementary charge e. Several parameters were originally expressed in kcal/mol and Å; both value systems appear in the tables below (1 kcal/mol = 4.184 kJ/mol).

Sources: [model_theory.rst](docs/usage/model_theory.rst#L121-L127)

## Bonded Terms: Local Chain Geometry

### Bonds — Rigid Constraints by Default

Adjacent Cα beads are held at the canonical virtual-bond length $r_0 = 0.381$ nm. TOPO offers two mutually exclusive treatments selected by `constraints`, and the default choice is a deliberate performance trade: with `constraints = AllBonds` (default), every bond becomes a holonomic distance constraint at its equilibrium length and **no harmonic bond force is created at all**. Removing the stiff bond-stretch vibration is precisely what permits the large 15 fs time step. With `constraints = None`, bonds become harmonic springs, $U_\mathrm{bond}(r) = \tfrac{1}{2}k_b(r-r_0)^2$ with $k_b = 20920$ kJ·mol⁻¹·nm⁻² (= 50 kcal·mol⁻¹·Å⁻²), and a smaller time step is required.

Sources: [models.py](topo/core/models.py#L47-L65), [model_theory.rst](docs/usage/model_theory.rst#L137-L160), [models.py](topo/core/models.py#L98-L120)

The implementation enforces this mutual exclusivity strictly: constraint resolution happens at build time in `buildCoarseGrainModel`, and `addHarmonicBondForces()` is called only inside the `not use_constraints` branch — a bond is never both constrained and harmonic. The code comments note this also prevents a misleading non-zero bond energy being reported on the unconstrained input geometry during the build-time force check.

Sources: [models.py](topo/core/models.py#L81-L120)

### Angles — A Bimodal Gaussian Potential

Every triplet of consecutive bonded beads gets a backbone-angle term. Real Cα backbones populate **two** angle basins — a tighter one typical of helices and a wider one typical of extended/β geometry — so a single harmonic well is inadequate. TOPO uses a double-Gaussian log-sum-exp potential that interpolates smoothly between the two basins:

$$U_\mathrm{angle}(\theta) = -\frac{1}{\gamma}\ln\Big[e^{-\gamma[k_\alpha(\theta-\theta_\alpha)^2+\varepsilon_\alpha]} + e^{-\gamma k_\beta(\theta-\theta_\beta)^2}\Big]$$

The parameters are uniform across every angle in the chain (sequence specificity enters through torsions and contacts instead). ε_α offsets the relative depth of the two wells and γ controls how sharply the lower well dominates:

Sources: [model_theory.rst](docs/usage/model_theory.rst#L162-L213)

| Parameter | Value (MD units) | Value (original) | Meaning |
|---|---|---|---|
| θ_α | 1.60047 rad | 91.7° | helical basin position |
| θ_β | 2.26893 rad | 130.0° | extended basin position |
| k_α | 445.18 kJ·mol⁻¹·rad⁻² | 106.4 kcal·mol⁻¹·rad⁻² | helical well stiffness |
| k_β | 110.04 kJ·mol⁻¹·rad⁻² | 26.3 kcal·mol⁻¹·rad⁻² | extended well stiffness |
| ε_α | 17.99 kJ·mol⁻¹ | 4.3 kcal·mol⁻¹ | relative basin depth |
| γ | 0.023901 mol·kJ⁻¹ | 0.1 mol·kcal⁻¹ | log-sum-exp sharpness |

Sources: [model_theory.rst](docs/usage/model_theory.rst#L185-L213)

### Torsions — Sequence-Dependent Periodic Dihedrals

Every quadruplet of consecutive bonded beads gets a backbone dihedral term with four periodicities: $U_\mathrm{torsion}(\varphi) = \sum_{n=1}^{4} k_{D,n}[1+\cos(n\varphi-\delta_n)]$. This is the only bonded term that is **sequence-dependent**: the force constants and phases are looked up by the two *central* residues of the dihedral (beads *j* and *k*) from `topo/parameters/data/dihedral_params.csv`, so an Ala–Gly junction torsions differently from a Val–Ile junction. These are Karanicolas–Brooks-style knowledge-based parameters with a global 0.756 calibration factor applied to every tabulated $k_{D,n}$.

Sources: [model_theory.rst](docs/usage/model_theory.rst#L215-L233)

The implementation loops over each torsion and adds four OpenMM torsion entries, indexing the parameter table by the `(res1, res2, periodicity)` triple read from the two middle residues:

```python
res1 = torsion[1].residue.name
res2 = torsion[2].residue.name
for j in range(1, 5):
    _, delta_j, k_D_j = dihedral_params[(res1, res2, j)]
    self.periodicTorsionForce.addTorsion(torsion[0].index, torsion[1].index,
                                         torsion[2].index, torsion[3].index,
                                         j, delta_j, k_D_j)
```

Sources: [system.py](topo/core/system.py#L600-L610)

## Non-Bonded Terms

### Electrostatics — Debye–Hückel (Yukawa)

Charged residues interact through a screened Coulomb potential $U^\mathrm{el}_{ij}(r) = f\,\frac{q_i q_j}{\varepsilon_r\, r}\,e^{-r/l_D}$, which models monovalent-salt screening implicitly. The OpenMM expression is the literal string `'factor*charge1*charge2/epsilon_r/r*exp(-r/lD)'`, with `factor`, `epsilon_r`, and `lD` registered as global parameters and per-residue charges as per-particle parameters:

Sources: [system.py](topo/core/system.py#L613-L663), [model_theory.rst](docs/usage/model_theory.rst#L242-L275)

| Symbol | Value | Meaning |
|---|---|---|
| f | 138.935458 kJ·nm·mol⁻¹·e⁻² | Coulomb constant 1/4πε₀ in MD units |
| ε_r | 78.5 | relative dielectric of water (~25 °C) |
| l_D | 1.0 nm | Debye length (≈ 100 mM monovalent salt) |
| cutoff | 2.0 nm | interactions beyond this are ignored |
| switching | 1.8 nm | smooth switch to zero, 1.8–2.0 nm |

Sources: [model_theory.rst](docs/usage/model_theory.rst#L253-L274), [system.py](topo/core/system.py#L640-L648)

Only four residue types carry charge: ASP and GLU at −1 e, ARG and LYS at +1 e, everything else (HIS included) at 0. The term therefore only matters between acidic/basic pairs, and at physiological salt it is weak and short-ranged because of the 1 nm screening length.

Sources: [model_theory.rst](docs/usage/model_theory.rst#L276-L283)

### The 12-10-6 Gō Contact Potential

The heart of the model. Every residue pair that is not excluded receives a pairwise potential with the Gō-type 12-10-6 form:

$$U^\mathrm{nb}_{ij}(r) = \varepsilon_{ij}\left[13\Big(\frac{R_{ij}}{r}\Big)^{12} - 18\Big(\frac{R_{ij}}{r}\Big)^{10} + 4\Big(\frac{R_{ij}}{r}\Big)^{6}\right]$$

This well has its minimum exactly at $r = R_{ij}$, where $U = -\varepsilon_{ij}$: so $R_{ij}$ is the preferred distance and $\varepsilon_{ij}$ is the well depth. Both the cutoff (2.0 nm) and the switching distance (1.8 nm) match the electrostatics force, and both non-bonded forces skip 1–2 (bonded) and 1–3 (angle) neighbours via `createExclusionsFromBonds` with `bonded_exclusions_index = 2`. Pairs 1–4 and beyond *do* feel the term.

Sources: [model_theory.rst](docs/usage/model_theory.rst#L285-L305), [model_theory.rst](docs/usage/model_theory.rst#L549-L557), [system.py](topo/core/system.py#L764-L775)

> [!TIP]
> The same symbol $R_{ij}$ denotes two physically different quantities depending on pair class: for a native contact it is the **measured** Cα–Cα distance in your input structure (the well sits exactly at the native geometry), while for every non-native class it is a **collision radius** built from the sum rule $R_{ij} = (R_\mathrm{min}/2)_i + (R_\mathrm{min}/2)_j$. Also note the well minimum sits at $r = R_{ij}$ — at Rmin, *not* at the potential's zero-crossing — so any "σ" in this model denotes the collision diameter at the minimum, not the 12-6 σ where U = 0.

Sources: [model_theory.rst](docs/usage/model_theory.rst#L323-L334), [model_theory.rst](docs/usage/model_theory.rst#L501-L515)

Ordered–ordered pairs split into two classes with contrasting character:

| Pair class | Well position $R_{ij}$ | Well depth $\varepsilon_{ij}$ | Physical role |
|---|---|---|---|
| Native (ordered–ordered, in contact) | measured Cα–Cα distance | $E_\mathrm{HB}+E_\mathrm{BS}+n_\mathrm{scale}E_\mathrm{SS}$ | encodes the fold |
| Non-native (ordered–ordered, not in contact) | $(R_\mathrm{min}/2)_i+(R_\mathrm{min}/2)_j$, Karanicolas–Brooks | 1.32×10⁻⁴ kcal/mol | soft excluded volume only |

Sources: [model_theory.rst](docs/usage/model_theory.rst#L335-L347), [model_theory.rst](docs/usage/model_theory.rst#L479-L499)

A pair qualifies as **native** if it has at least one of: a backbone hydrogen bond (from STRIDE), a backbone–sidechain (BS) heavy-atom contact within 4.5 Å, or a sidechain–sidechain (SS) heavy-atom contact within 4.5 Å — *and* the residues are more than two apart in sequence (`LOCAL_SEPARATION = 2`, applied per chain; inter-chain contacts are always kept). **Non-native** pairs — everything else non-excluded — get a negligible well depth placed at a collision distance built from per-residue Karanicolas–Brooks radii $(R_\mathrm{min}/2)_i = \tfrac{2^{1/6}}{2}\times$(nearest non-contact Cα distance). In effect they provide chain self-avoidance without biasing toward any non-native fold.

Sources: [model_theory.rst](docs/usage/model_theory.rst#L387-L399), [nonbonded.py](topo/utils/nonbonded.py#L50-L57), [model_theory.rst](docs/usage/model_theory.rst#L479-L499)

### Contact Well-Depth Decomposition

For a native contact, the well depth is the sum of three physically distinct contributions:

$$\varepsilon_{ij} = \underbrace{E_\mathrm{HB}}_\text{H-bonds} + \underbrace{E_\mathrm{BS}}_\text{backbone–sidechain} + \underbrace{n^{ij}_\mathrm{scale}\,E_\mathrm{SS}}_\text{scaled sidechain–sidechain}$$

Sources: [model_theory.rst](docs/usage/model_theory.rst#L402-L411)

| Contribution | Value | Source |
|---|---|---|
| $E_\mathrm{HB}$ | 0.75 kcal/mol per H-bond, capped at 1.5 (i.e. 0 / 0.75 / 1.5) | STRIDE backbone H-bond count |
| $E_\mathrm{BS}$ | 0.37 kcal/mol × (directional BS contacts: 0, 1, or 2) | heavy-atom distances ≤ 4.5 Å |
| $E_\mathrm{SS}$ | \|BT(t_i, t_j) − 0.6\| kcal/mol, only if the pair has an SS contact | Betancourt–Thirumalai pair potential by residue types |
| $n^{ij}_\mathrm{scale}$ | 1.0 default; set per domain/interface | `domain.yaml` |

Sources: [model_theory.rst](docs/usage/model_theory.rst#L412-L430), [nonbonded.py](topo/utils/nonbonded.py#L59-L67)

$E_\mathrm{BS}$ deserves attention because its 0/0.37/0.74 quantization is *directional*: unlike an SS contact (one symmetric fact about the pair), a BS contact has a donor and an acceptor role, so a pair admits two independent contacts — backbone of *i* touching sidechain of *j*, and vice versa. Mechanically the two directions are stored in an asymmetric matrix whose symmetrized count $M_{ij}+M_{ji}\in\{0,1,2\}$ sets the energy; a count of 2 marks tighter, mutually interdigitated packing and earns twice the depth. Glycine, lacking a sidechain, can only be the backbone partner, capping at 1. Contrast this with $E_\mathrm{HB}$, which is also capped at two units but for the unrelated reason that STRIDE simply reported two H-bonds.

Sources: [model_theory.rst](docs/usage/model_theory.rst#L432-L476)

STRIDE's role is confined to $E_\mathrm{HB}$: if no `stride_output_file` is given, TOPO runs `stride -h` automatically and caches the result to `<pdb_prefix>_stride.dat`; each physical H-bond is counted once, with the 2+ H-bond cap enforcing $E_\mathrm{HB} \le 1.5$ kcal/mol.

Sources: [model_theory.rst](docs/usage/model_theory.rst#L528-L545), [nonbonded.py](topo/utils/nonbonded.py#L10-L11)

## Implementation: How Matrices Become Forces

The decisive implementation choice: **all pair classes share one functional form and one force object**, with every distinction living in tabulated parameter values. Both matrices — `rmin_matrix` (well positions, nm) and `energy_matrix` (well depths, kJ/mol), each symmetric and n_atoms × n_atoms — are flattened and registered as `Discrete2DFunction` tabulated functions. Each particle carries a per-particle parameter `id` (its index), and the per-pair lookup is a function evaluation, not a neighbor-list data structure:

```python
energy_function = 'eps*(13*(R/r)^12 - 18*(R/r)^10 + 4*(R/r)^6);'
energy_function += 'eps = eps_table(id1, id2);'
energy_function += 'R = R_table(id1, id2);'
```

Sources: [system.py](topo/core/system.py#L752-L766), [model_theory.rst](docs/usage/model_theory.rst#L381-L385)

The class-level interaction looks like this — one builder producing matrices, one `system` method per force object, and the orchestrator wiring them together:

```mermaid
classDiagram
    class models {
        +buildCoarseGrainModel(structure_file, constraints, ...)
    }
    class system {
        +bonds / angles / torsions
        +bonded_exclusions_index = 2
        +addHarmonicBondForces()
        +addGaussianAngleForces()
        +addPeriodicTorsionForce()
        +addYukawaForces(use_pbc)
        +addCustomNonBondedForce(rmin_matrix, energy_matrix)
        +addIDRNonBondedForce(...)
        +custom_non_bonded_force
        +yukawaForce
    }
    class nonbonded {
        +build_nonbonded_interaction()
        +calculate_rmin_2_values()
    }
    class parameters {
        +dihedral_params.csv
        +model_parameters per-AA table
    }
    models --> system : sequences build
    models --> nonbonded : requests matrices
    nonbonded ..> system : rmin_matrix, energy_matrix
    system --> parameters : torsion + per-type lookup
```

Sources: [models.py](topo/core/models.py#L17-L65), [system.py](topo/core/system.py#L18-L104), [nonbonded.py](topo/utils/nonbonded.py#L24-L29)

Three runtime settings apply identically to the contact force (and, except for exclusions handling, to the Yukawa force): `CutoffPeriodic` vs `CutoffNonPeriodic` depending on the `box_dimension` argument; `setUseSwitchingFunction(True)` with `setSwitchingDistance(1.8 nm)`; and `setCutoffDistance(2.0 nm)`. The contact force additionally accepts an `interaction_group` argument that restricts which pairs it evaluates — `None` leaves it unrestricted (the only correct setting for a fully folded build), while a disorder build passes `(folded, folded)` and delegates IDR-involving pairs to the sibling Ashbaugh–Hatch force.

Sources: [system.py](topo/core/system.py#L764-L780), [system.py](topo/core/system.py#L726-L746), [models.py](topo/core/models.py#L188-L198)

> [!TIP]
> OpenMM takes the **union** of a force's interaction groups, and ownership is set exactly once, in `addCustomNonBondedForce`. Any downstream code that later adds a broader group to this force silently re-admits pairs it no longer owns — and those pairs are then evaluated by *both* contact forces at once, with no error raised. The ribosome-append and multichain-replicator code paths therefore touch the groups only when nobody has claimed them yet. If you extend the model, preserve this single-writer discipline.

Sources: [system.py](topo/core/system.py#L728-L746), [system.py](topo/core/system.py#L777-L780)

## Design Rationale

**Why split the well depth at all?** The decomposition $\varepsilon_{ij} = E_\mathrm{HB} + E_\mathrm{BS} + n_\mathrm{scale}E_\mathrm{SS}$ is what makes per-domain stability tuning possible: the `n_scale` factor from `domain.yaml` multiplies *only* the sidechain–sidechain part, leaving backbone hydrogen-bond and backbone–sidechain energies untouched. You can therefore destabilize or stabilize one domain or one interface without distorting backbone-driven structure — the foundation for the nscale optimizer and Q-based stability scoring ([nscale Ladder Optimizer](17-nscale-ladder-optimizer), [Q-Based Stability Scoring](18-q-based-stability-scoring)).

Sources: [model_theory.rst](docs/usage/model_theory.rst#L517-L527), [nonbonded.py](topo/utils/nonbonded.py#L15-L19)

**Why one unified matrix?** Merging native, non-native, and IDR classes into a single `rmin_matrix`/`energy_matrix` pair evaluated by one `CustomNonbondedForce` is an exact computational convenience, not an approximation — "no term switches on or off; the regime lives in the parameter values." The one exception is the IDR split, which exists because the coupled 12-10-6 could not decouple attraction from excluded volume: IDR pairs move to a second force with an Ashbaugh–Hatch form whose repulsive core (`eps_ev_kj`) and well depth (`idr_scale`) are independent knobs. The 12-10-6 keeps folded×folded pairs, "a native contact, desolvation barrier and all."

Sources: [model_theory.rst](docs/usage/model_theory.rst#L20-L51), [model_theory.rst](docs/usage/model_theory.rst#L314-L321), [models.py](topo/core/models.py#L182-L198)

**Why structure-derived radii override the per-type table?** The per-AA `Rmin_2` values in the parameter table are transferable, but for folded residues they are *not what is used*: every radius and every native $R_{ij}$ comes from your input structure, which is precisely what makes the model structure-based rather than transferable. The table values serve only where no native structure exists to measure — IDR beads, ribosome scenery beads, and nascent-chain fallbacks (detailed in [Per-Residue Parameters](10-per-residue-parameters) and [Explicit CG Ribosome Runner](21-explicit-cg-ribosome-runner)).

Sources: [model_theory.rst](docs/usage/model_theory.rst#L560-L578), [model_theory.rst](docs/usage/model_theory.rst#L677-L714)

## Verification and Next Steps

You can inspect the exact numbers a build produced: the `system` class provides `dumpForceFieldData()`, which writes particles, bonds, angles, torsions, and contacts to a text file, and per-particle radii are kept consistent with the actual contact matrices via `setParticlesRadii(list(rmin_2))` at build time. The `rmin_matrix` shape is printed during the build (`contact matrices: (n, n)`), giving a quick sanity check that the contact subsystem resolved as many beads as the topology did.

Sources: [system.py](topo/core/system.py#L100-L104), [system.py](topo/core/system.py#L43-L47), [models.py](topo/core/models.py#L171-L180)

To continue through the force field layer in reading order: [Contact Matrix Construction](9-contact-matrix-construction) covers how native pairs are discovered and the matrices populated; [Per-Residue Parameters](10-per-residue-parameters) covers masses, charges, and the transferable radius table; for how these energetics are tuned at runtime see [md.ini Configuration Reference](11-md-ini-configuration-reference), and for the disordered-regime variant of the contact term see [Intrinsically Disordered Regions](15-intrinsically-disordered-regions).
