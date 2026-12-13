

This page documents how HyresBuilder represents small molecules — metabolites, monovalent salt, Mg²⁺, and cofactors such as ATP — inside coarse-grained HyRes/iConRNA simulation systems. It covers the metabolome bead vocabulary, the two-layer parameter architecture (CHARMM files + Python-side parameter refinement), the `modify_metabolite` override engine, and the concentration-calibrated Mg²⁺ electrostatics scheme, all at the level of detail needed to extend the framework with new compounds.

## Architectural Overview: Four Channels for Small Molecules

Small molecules enter a HyresBuilder system through four distinct mechanisms, each with a different representation strategy. Metabolites are **explicit bead particles** with their own CHARMM topology, monovalent ions are **purely implicit** (they only reshape the Debye–Hückel screening length), Mg²⁺ combines an **explicit bead with concentration-calibrated charge scaling**, and ATP ships as a **standalone force field model**. The `setup()` pipeline in `utils.py` loads the metabolome topology/parameter pair unconditionally alongside Protein, RNA, DNA, and AGs, so metabolite residues can coexist with any biomolecular component in a single PSF.

```mermaid
flowchart TD
    PSF["conf.psf / conf.pdb"] --> CS["psf.createSystem(ffparams)"]
    subgraph FFLOAD ["Stage 4 of utils.setup — CharmmParameterSet"]
        PRO["top/param_hyres_mix.inp"]
        RNA["top/param_RNA_mix.inp"]
        DNA["top/param_DNA_mix.inp"]
        AGS["top/param_AGs.inp"]
        MET["top/param_metabolome.inp"]
    end
    FFLOAD --> CS
    CS --> BS["FFs.buildSystem<br/>(ReB angles, DH electrostatics, 1-4, HB, stacking, pairing)"]
    BS --> HOOK["modification hook"]
    HOOK --> MM["Metabolome.modify_metabolite(psf, system)"]
    MM --> SIM["Simulation — CUDA / Langevin"]
    SALT["-s salt (mM)"] --> DH["cal_dh → screening length"]
    MG["-m Mg (mM)"] --> LMD["nMg2lmd / estimate_lmd → params.lmd"]
    LMD --> BS
    DH --> BS
```

| Channel | Representation | Files / entry points | Injected by `setup()`? |
|---|---|---|---|
| Metabolites | Explicit CG beads (own residues) | `top_metabolome.inp` / `param_metabolome.inp` + `modify_metabolite` | Yes, always |
| Monovalent ions (NaCl) | Implicit — screening length only | `cal_dh(c_ion, T)` from `-s` flag | N/A (parameter only) |
| Mg²⁺ | Explicit `SMG` bead + λ charge scaling | `SMG` residue; `nMg2lmd` / `estimate_lmd` | Bead via topology; λ via `params.lmd` |
| ATP | Standalone force field model | `load_ff('ATP')` → `top_ATP.inp` / `param_ATP.inp` | No — loaded explicitly |

Sources: [utils.py](HyresBuilder/utils.py#L84-L118), [utils.py](HyresBuilder/utils.py#L268-L399), [FFs.py](HyresBuilder/FFs.py#L1-L80), [Metabolome.py](HyresBuilder/Metabolome.py#L1-L6)

## The Metabolome Bead Vocabulary

The metabolome model does not assign one bead per metabolite; instead it defines a reusable **functional-group vocabulary** of ~17 `MASS` bead types, and composes metabolites from them. This is the same design philosophy as HyRes amino acids (e.g., the carboxyl bead `M02` literally reuses the Asp `QaD` type, and the amide `M03` reuses Asn), which lets metabolites inherit validated nonbonded chemistry from the protein force field without new parameter fitting. Note the entry `SMG` — a 90-atomic-mass-unit "partially hydrated Mg²⁺" bead — which is the particle basis for explicit magnesium.

| Bead type | Mass | Chemical meaning | Provenance |
|---|---|---|---|
| `SMG` | 90.00 | Partially hydrated Mg²⁺ | New type |
| `M01` | 70.00 | −PO₄⁽⁻²⁾− | New type |
| `M02` | 40.00 | −C(=O)O− carboxyl | Reuses Asp `QaD` |
| `M03` | 50.00 | −C(=O)−NH−C− amide | Reuses Asn |
| `M04` | 50.00 | −C(=O)−NH₂ | 0.5 × Asn |
| `M05` | 50.00 | OH–C–C–OH sugar-ring unit | New type |
| `M06` | 50.00 | −N⁺(C₃), −S⁺(C₃) quaternary | New type |
| `M07` | 50.00 | Ester −C(=O)−O−C− / −C(=O)−N−C− | New type |
| `M08` | 59.00 | −NH–C(=O)−NH₂ ureido | 0.5 × ASN |
| `MS1`, `MS2` | 48.00 / 51.00 | Ribose ring carbons C1′, C2′ | RNA-derived |
| `MCI`, `MCL`, `MCF`, `MBR` | 150/50/50/50 | C–I, C–Cl, C–F, C–Br (unquantified) | Placeholder types |
| `MSO`, `MSS` | 80.00 / 60.00 | −SO₄⁻/−SO₃⁻; −S−S−, −S=O | New types |

Residues are assembled from these beads with `DECL` statements (`-M1`, `-M2`, `-M3`, `+C1`, `+C2`, +C3`) enabling polymer-style linkage between fragments — visible in the nucleotide-derived cofactors where `UP1` declares a leading `-M1` bond slot so it can concatenate into `UD1`, `UPG`, or `UGA` sugar-nucleotide assemblies. Verified examples in the topology span central-carbon metabolites (`G3P`, `DCM`, `D5M`), modified amino acids (`ORN`, `ALY`), nucleobases (`XAN`, `2ND`, `CTN`), and the bare ion (`RESI SMG 2.00` with a single `ATOM MG SMG 2.00` line).

Sources: [top_metabolome.inp](HyresBuilder/forcefield/top_metabolome.inp#L3-L33), [top_metabolome.inp](HyresBuilder/forcefield/top_metabolome.inp#L57-L106), [top_metabolome.inp](HyresBuilder/forcefield/top_metabolome.inp#L1265-L1367)

## Two-Layer Parameter Architecture

Metabolite bonded parameters follow a deliberate **generate-then-modulate** design. Layer 1 is the CHARMM parameter file (`param_metabolome.inp`), which supplies the initial connectivity-driven terms that `psf.createSystem` converts into OpenMM `HarmonicBondForce`, angle, and torsion forces. Layer 2 is the `metabolome` dictionary in `Metabolome.py` — approximately 1,600 lines of hand-tuned reference parameters covering dozens of residues (`NCA`, `2HG`, `2PG`, `3PG`, `AKG`, `PEP`, `G6P`, `GSH`, `MCT`, `XAN`, `HPA`, `ORN`, `ALY`, `2ND`, and more) — which **overwrites** the Layer-1 values after system construction. The module docstring states this contract explicitly: bonded parameters are first generated from the parameter file, then modulated.

```mermaid
flowchart LR
    A["param_metabolome.inp<br/>(CHARMM Layer 1)"] --> B["psf.createSystem<br/>generates default bonded forces"]
    B --> C["OpenMM System"]
    D["metabolome dict<br/>(hand-tuned Layer 2, kcal/mol units)"] --> E["modify_metabolite<br/>unit conversion + in-place override"]
    C --> E
    E --> F["Final System<br/>(kJ/mol, nm, rad)"]
```

Each dictionary entry is keyed by residue name and holds four sub-dictionaries with a fixed schema:

| Sub-dict | Key | Value tuple | Units |
|---|---|---|---|
| `bonds` | `(atom_i, atom_j)` | `(k, b0)` | kcal/mol/Å², Å |
| `angles` | `(atom_i, atom_j, atom_k)` | `(k, θ₀)` | kcal/mol/rad², degrees |
| `dihedrals` | `(atom_i, atom_j, atom_k, atom_l)` | `(k, n, phase)` | kcal/mol, integer, degrees |
| `impropers` | `(atom_i, atom_j, atom_k, atom_l)` | `(k, _, θ₀)` | kcal/mol/rad², ignored, degrees |

Sources: [Metabolome.py](HyresBuilder/Metabolome.py#L1-L33), [Metabolome.py](HyresBuilder/Metabolome.py#L36-L60), [Metabolome.py](HyresBuilder/Metabolome.py#L1562-L1660)

## Inside `modify_metabolite`: The Bonded-Parameter Override Engine

`modify_metabolite(psf, system)` is a pure post-processing pass over the finished OpenMM `System`. It builds an atom-index → (residue-name, atom-name) map from the PSF topology, then walks every registered force and rewrites parameters for any interaction whose atoms all belong to the **same residue** listed in the `metabolome` dictionary. Identification is a hybrid of type checks and string matching, because the HyRes force field replaces stock CHARMM angle and improper forces with custom expressions whose per-parameter layouts differ from the standard forces.

| Force | Identification | Dict→OpenMM conversion | Per-parameter index layout |
|---|---|---|---|
| `HarmonicBondForce` | `isinstance` only | k × 836.8 (4.184 × 100 × 2, absorbing ½); b₀ × 0.1 | stock positional args |
| `CustomAngleForce` | `isinstance` **and** name == `"ReBAngleForce"` | kₜ × 8.368; θ₀ × π/180 | idx 0 = θ₀, idx 1 = kₜ |
| `PeriodicTorsionForce` | `isinstance` only | k × 4.184 (no ½ in `k(1+cos(nφ−φ₀))`); phase × π/180 | stock positional args |
| `CustomTorsionForce` | `isinstance` **and** name == `"CustomTorsionForce"` | k × 8.368; θ₀ × π/180 | idx 0 = k, idx 1 = θ₀ |

Two matching semantics matter when authoring new dictionary entries. Bonds, angles, and proper dihedrals are matched against keys in **both forward and reverse atom order**, so orientation of the term in the PSF is irrelevant. Improper torsions are matched in **forward order only** — reversing an improper quartet moves the out-of-plane center atom and therefore describes a physically different interaction. The function also maintains a `matched_keys` bookkeeping structure and prints a per-force-type modification summary at the end, which is your primary validation signal that every expected dictionary term actually landed on a force term.

The engine can be invoked two ways: through the `modification` hook during `utils.setup` (the production path, shown below), or standalone on an already-built system, provided the two custom forces carry the expected names.

```python
# Production path (scripts/run_latest_Metabolite.py)
def mod(system):
    modify_metabolite(CharmmPsfFile(params.psf), system)
system, sim = utils.setup(params, modification=mod)
```

> [!TIP]
> `modify_metabolite` rewrites only indices 0 and 1 of the `ReBAngleForce` parameter tuple (θ₀, kₜ), leaving index 2 — the `kReB` exponent set by `FFs.buildSystem` — untouched. Metabolite angles therefore automatically inherit the restricted-bending regularization (kReB = 2 for non-backbone atoms) that prevents numerical collapse near θ = 0, without any special handling in the metabolome dictionary.

Sources: [Metabolome.py](HyresBuilder/Metabolome.py#L1663-L1748), [Metabolome.py](HyresBuilder/Metabolome.py#L1749-L1920), [run_latest_Metabolite.py](scripts/run_latest_Metabolite.py#L52-L66)

## Monovalent Ions: Implicit Debye–Hückel Screening

There are no Na⁺ or Cl⁻ particles anywhere in the HyresBuilder system topology — monovalent salt is represented **exclusively** through the screening length of the Debye–Hückel electrostatics term. The `-s/--salt` flag (default 150 mM) is converted to molar concentration in `setup()`, and `cal_dh` computes the screening length from the Bjerrum length at the simulation dielectric: l_B = 16710/(ε_r·T) nm, then κ⁻¹ = √(1/(8π·l_B·N_A·10⁻²⁴·c_ion)) nm. The dielectric itself comes from `cal_er`, a cubic fit to water's temperature dependence (ε_r = 87.74 − 0.4008·T_d + 9.398×10⁻⁴·T_d² − 1.41×10⁻⁶·T_d³, with T_d = T − 273), scaled by the user's reference dielectric: ε = ε_r(T) · er_ref/77.6 (scripts set `er_ref = 60.0`).

These two numbers, together with the Mg²⁺ λ factor, form the `DH_params` dictionary consumed by `buildSystem`, which implements the electrostatics as a `CustomNonbondedForce` with 1.8 nm cutoff and 1.6 nm switch distance. This design means changing salt concentration never requires rebuilding the PSF — only re-running `setup()` with a new `-s` value. For the underlying electrostatic model, see [Debye-Hückel Electrostatics & Solution Conditions](15-debye-huckel-electrostatics-and-solution-conditions).

Sources: [utils.py](HyresBuilder/utils.py#L163-L174), [utils.py](HyresBuilder/utils.py#L268-L343), [FFs.py](HyresBuilder/FFs.py#L211-L240)

## Mg²⁺: Explicit Beads with Concentration-Calibrated Charge Scaling

Mg²⁺ is the one ion treated with a dual mechanism. Structurally, it can appear as an explicit particle: the single-bead `SMG` residue (atom name `MG`, formal charge +2.00). Electrostatically, its interaction with RNA phosphates is **not** taken at face value — it is scaled by a concentration-dependent factor λ, reflecting the known picture that Mg²⁺ condensation around RNA effectively renormalizes phosphate–magnesium attraction. In `buildSystem`, every particle receives a tagging parameter `lb`: backbone phosphate `P → lb = 1`, `MG → lb = −1`, everything else `lb = 2`. The Debye–Hückel formula then multiplies each pair by `kpmg = select(lb1+lb2, 1, lmd)` — pairs with a positive tag sum (all protein–protein, protein–phosphate, Mg–non-phosphate contacts) run at full strength, while the P–MG combination sums to 0 and is scaled by λ.

```mermaid
flowchart LR
    MG["c(Mg²⁺) in mM"] --> Q{"System class?"}
    Q -->|"well-defined<br/>(PNAS-calibrated RNA)"| A["nMg2lmd(cMg, T, RNA)"]
    Q -->|"rough estimate"| B["estimate_lmd(cNa, cMg, N, Rg, T)"]
    A --> L["params.lmd"]
    B --> L
    T1["buildSystem atom tags<br/>P → lb=1 · MG → lb=−1 · other → lb=2"] --> F["DH_ElecForce:<br/>kpmg = select(lb1+lb2, 1, lmd)"]
    L --> F
    F --> O["P–Mg pairs × lmd<br/>all other pairs unscaled"]
```

The λ conversion comes in two flavors. `nMg2lmd` uses a Hill function n_Mg = F·(c_Mg/M)ⁿ/(1+(c_Mg/M)ⁿ) with residue-context-specific coefficients, plus a linear temperature correction (+0.0012 per K above 303 K), then maps n_Mg through a saturating curve; the calibration constant 1.265 is tagged "for er = 20.0" with a commented-out 1.480 alternative "for er = 60.0". For non-standard RNA, you must supply `F`, `M`, `n` yourself or the function exits with an error. `estimate_lmd` instead estimates bound Mg from chain length N, radius of gyration R_g, and Na⁺ competition (empirical relations from doi 10.1016/j.bpj.2010.06.029), then applies the same λ mapping (conversion per doi 10.1073/pnas.2504583122) — appropriate when no calibrated coefficients exist for your sequence.

| RNA context | F | M (mM) | n |
|---|---|---|---|
| `rA` | 0.54 | 0.94 | 0.59 |
| `rU` | 0.48 | 1.31 | 0.85 |
| `CAG` | 0.53 | 0.68 | 0.28 |
| custom | user-supplied | user-supplied | user-supplied |

Operationally, the λ workflow is: compute λ → assign `params.lmd` → call `utils.setup(params)`, which validates it against the ensemble (λ ≠ 0 with `--ens non` aborts with "Mg ion cannot be run in non-periodic system") and prints the value alongside ε and κ⁻¹ during stage 3.

> [!TIP]
> λ scaling is keyed on the atom **name** `MG`, not the residue name — so the mechanism works for any system containing `MG`-named beads (e.g., `SMG` from the metabolome set), while Mg²⁺ concentration in mM alone, without explicit beads in the PSF, has no effect on the electrostatics: `params.lmd` only modulates interactions that involve a tagged particle.

Sources: [top_metabolome.inp](HyresBuilder/forcefield/top_metabolome.inp#L1361-L1364), [FFs.py](HyresBuilder/FFs.py#L211-L240), [utils.py](HyresBuilder/utils.py#L120-L161), [utils.py](HyresBuilder/utils.py#L288-L343), [run_latest_Mg.py](scripts/run_latest_Mg.py#L50-L73)

## ATP and Nucleotide-Derived Cofactors

ATP is packaged as a fifth force field model with its own topology/parameter pair, selectable through `load_ff('ATP')` → `top_ATP.inp` / `param_ATP.inp`. Unlike the metabolome set, the ATP files are **not** injected by the standard `setup()` pipeline — its `CharmmParameterSet` call includes Protein, RNA, DNA, AGs, and Metabolite only — so ATP-containing systems combine the ATP set explicitly with the others when constructing their parameter collection. The metabolome topology itself also carries a family of nucleotide-derived cofactor fragments built from the ribose beads `MS1`/`MS2` and nucleobase types shared with the RNA force field: monophosphate connectors (`UP1`, `C5P`, `U5P`, `CTN`), diphosphate forms (`UDP`, `UDPH`), and sugar-nucleotide assemblies (`UD1`, `UPG`, `UGA`) that use the `+C1` DECL slot to polymerize onto their `UP1` stub. For the general file-resolution mechanism, see [Bundled Topology & Parameter Files](18-bundled-topology-and-parameter-files).

Sources: [utils.py](HyresBuilder/utils.py#L84-L118), [utils.py](HyresBuilder/utils.py#L329-L336), [top_metabolome.inp](HyresBuilder/forcefield/top_metabolome.inp#L1265-L1359)

## End-to-End Workflow

The complete metabolite simulation flow, as exercised by `scripts/run_latest_Metabolite.py`, is: build a CG PDB/PSF containing metabolite residues (see [PSF Generation & Segment IDs](12-psf-generation-and-segment-ids)) → run `utils.setup` with a modification closure that applies `modify_metabolite` → serialize the system XML and dump the force inventory for sanity checking → minimize (500k iterations, tol 0.01) with the deliberately small 0.1 fs equilibration step → switch to the 8 fs production step and run with PDB/DCD/log/checkpoint reporters. The Mg²⁺ variant (`scripts/run_latest_Mg.py`) differs only in computing `params.lmd` before setup and using `utils.setup(params)` without a modification hook.

```mermaid
flowchart TD
    S1["Build CG PDB/PSF with metabolite residues<br/>(residue names must match metabolome/top_metabolome keys)"] --> S2["utils.setup(params, modification=mod)"]
    S2 --> S3["Stage 3: cal_er → cal_dh → lmd<br/>Stage 4: CharmmParameterSet(+metabolome)"]
    S3 --> S4["Stage 5/6: psf.createSystem → buildSystem"]
    S4 --> S5["Hook fires mid-buildSystem:<br/>modify_metabolite rewrites bonded terms (kcal→kJ)"]
    S5 --> S6["NonbondedForce removed · force groups assigned"]
    S6 --> S7["Serialize system.xml · print force list"]
    S7 --> S8["Minimize → 0.1 fs equilibration → 8 fs production"]
    S8 --> S9{"Check modification summary counts<br/>vs expected dictionary entries"}
    S9 -->|mismatch| S1
    S9 -->|match| S10["Analysis"]
```

Both scripts print every registered force with its force group after setup — for a metabolite system you should see `ReBAngleForce`, `DH_ElecForce`, `1-4 interaction`, `N-H--O HBForce`, and the stock bond/torsion forces, with RNA forces appearing only when RNA is present. Since the hook executes inside `buildSystem` after all built-in forces are registered but before the stock `NonbondedForce` is removed, `modify_metabolite` sees the fully assembled bonded-force landscape at exactly the right moment; see [System Setup Pipeline](19-system-setup-pipeline) and [Extensibility & Modification Hooks](29-extensibility-and-modification-hooks) for the hook contract.

Sources: [run_latest_Metabolite.py](scripts/run_latest_Metabolite.py#L61-L99), [run_latest_Mg.py](scripts/run_latest_Mg.py#L50-L108), [FFs.py](HyresBuilder/FFs.py#L60-L70)

## Constraints, Validation & Troubleshooting

| Symptom / constraint | Cause | Resolution |
|---|---|---|
| Bonded terms unchanged after setup | Custom force missing expected name (`"ReBAngleForce"` / `"CustomTorsionForce"`) — forces are silently skipped | Build through `utils.setup` (names assigned by `FFs.buildSystem`), or set names manually before standalone use |
| Modification summary counts below expectations | Dictionary keys not matching PSF atom names (matching is name-exact, reverse-order allowed for bonds/angles/proper dihedrals only) | Compare residue/atom names in PSF against `top_metabolome.inp`; remember impropers match forward order only |
| "Mg ion cannot be run in non-periodic system" | λ ≠ 0 requested with `--ens non` | Use `NPT`/`NVT` (PBC) for any Mg²⁺-scaled system |
| `exit(1)` from `nMg2lmd` | Non-standard RNA context without `F`, `M`, `n` supplied | Pass the Hill coefficients explicitly, or switch to `estimate_lmd` |
| Interactions between two metabolite residues missing | `modify_metabolite` only rewrites terms whose atoms all belong to one target residue | Model inter-molecular contacts through nonbonded terms, not bonded overrides |
| λ calibration uncertainty | Two calibration constants exist (1.265 for ε = 20, 1.480 for ε = 60) selected by commented lines | Align your `er_ref` choice with the active constant; document the pairing |

Sources: [Metabolome.py](HyresBuilder/Metabolome.py#L1663-L1748), [Metabolome.py](HyresBuilder/Metabolome.py#L1906-L1920), [utils.py](HyresBuilder/utils.py#L139-L161), [utils.py](HyresBuilder/utils.py#L288-L291)

## Where to Go Next

To build the PDB/PSF inputs these workflows consume, start with [Peptide Building from Sequence](9-peptide-building-from-sequence) and [PSF Generation & Segment IDs](12-psf-generation-and-segment-ids). For the electrostatic physics behind `DH_ElecForce`, read [Debye-Hückel Electrostatics & Solution Conditions](15-debye-huckel-electrostatics-and-solution-conditions); the mechanics of how `buildSystem` assembles each custom force are covered in [Custom OpenMM Force Construction](14-custom-openmm-force-construction), and the complete force-field file inventory in [Bundled Topology & Parameter Files](18-bundled-topology-and-parameter-files). To place this module in the full setup pipeline, continue to [System Setup Pipeline](19-system-setup-pipeline) and [Running Production MD](20-running-production-md), and for extending the framework with your own compound types, see [Extensibility & Modification Hooks](29-extensibility-and-modification-hooks).