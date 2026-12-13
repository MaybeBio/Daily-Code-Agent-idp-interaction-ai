

This page documents the **iConRNA/iConDNA** coarse-grained nucleic-acid model shipped inside HyresBuilder: the 6–7 bead-per-nucleotide representation, the sequence-driven structure builder, the bundled RNA/DNA topology and parameter files, and the two force-field assembly paths that turn a PSF/PDB pair into a running OpenMM system. It covers the model itself; step-by-step CLI workflows belong to [RNA & DNA De Novo Builder](10-rna-and-dna-de-novo-builder), and the full mathematical form of the pairwise terms is decomposed in [RNA Stacking & Base Pairing Potentials](16-rna-stacking-and-base-pairing-potentials).

The model originates from S. Li and J. Chen, *Proc. Natl. Acad. Sci. USA*, 2025, **122**, e2504583122, and this citation is embedded in every generated PDB header.
Sources: [iConBuilder.py](HyresBuilder/iConBuilder.py#L1-L41), [run_iConRNA.py](scripts/run_iConRNA.py#L1-L7)

## The 6/7-Bead Nucleotide Representation

Each nucleotide is projected onto a fixed set of coarse-grained beads: a phosphate bead **P**, two sugar beads **C1** and **C2**, and a base cluster of up to four beads **NA, NB, NC, ND**. Purines (A, G) carry all seven beads; pyrimidines (C, U/T) carry six, omitting ND. The reference geometry for every nucleotide type is stored as a hard-coded table of Cartesian coordinates in the `maps` dictionary — there is no internal-coordinate sampling during placement.
Sources: [iConBuilder.py](HyresBuilder/iConBuilder.py#L43-L77)

The connectivity mirrors a real nucleotide: `P—C1—C2` forms the backbone chain, `C1` connects to the base cluster, and a `C1—+P` bond stitches consecutive residues together. Base-cluster internal bonds and an improper (`NA C2 NB ND`) keep each base planar and rigid.
Sources: [top_RNA.inp](HyresBuilder/forcefield/top_RNA.inp#L27-L48)

```mermaid
graph TD
    subgraph Purine["Purine (A / G) — 7 beads"]
        Pm[P phosphate] --> C1[C1 sugar]
        C1 --> C2[C2 sugar]
        C1 --> Pnext["+P of next residue"]
        C1 --> NA[NA base]
        NA --> NB[NB base]
        NA --> ND[ND base]
        NB --> NC[NC base]
        NC --> ND
    end
```

| Bead | Chemical group mapped | Purine (A, G) | Pyrimidine (C, U, T) |
|------|----------------------|:---:|:---:|
| `P`   | Phosphate            | ✔ | ✔ |
| `C1`  | Ribose C1′           | ✔ | ✔ |
| `C2`  | Ribose C2′/C3′       | ✔ | ✔ |
| `NA`  | Base –C–N–           | ✔ | ✔ |
| `NB`  | Base –C=N–C–         | ✔ | ✔ |
| `NC`  | Base –C(NH₂)=N–      | ✔ | ✔ |
| `ND`  | Extra base bead      | ✔ | ✘ |

Sources: [iConBuilder.py](HyresBuilder/iConBuilder.py#L43-L77), [top_RNA.inp](HyresBuilder/forcefield/top_RNA.inp#L3-L22)

Residue naming is molecule-specific and consistent between the builder and the bundled CHARMM topology files: RNA uses `ADE/GUA/CYT/URA`, while the DNA builder writes `DA/DG/DC/DT`, matching the `RESI DA/DG/DC/DT` definitions in `top_DNA_mix.inp` (the module documentation refers to the longer iConRNA convention names DAD/DGU/DCY/DTH).

| Code | RNA residue | DNA residue | Base class |
|------|-------------|-------------|------------|
| `A` | `ADE` | `DA` | Purine |
| `G` | `GUA` | `DG` | Purine |
| `C` | `CYT` | `DC` | Pyrimidine |
| `U`/`T` | `URA` | `DT` | Pyrimidine |

Sources: [iConBuilder.py](HyresBuilder/iConBuilder.py#L94-L110), [top_DNA_mix.inp](HyresBuilder/forcefield/top_DNA_mix.inp#L28-L53)

## De Novo Construction from Sequence

`HyresBuilder.iConBuilder` turns a single-letter sequence into a simulation-ready CG PDB without any all-atom input. Four public builders share one validated pipeline: `build_rna`, `build_dna`, and two auxiliary chain generators for inorganic cofactors and polymers (`build_polyP` for polyphosphate, `build_peg` for polyethylene glycol), both of which use self-avoiding random walks with fixed virtual bond lengths (2.7 Å for P–P, 3.5 Å for EO–EO at a 123° angle).
Sources: [iConBuilder.py](HyresBuilder/iConBuilder.py#L155-L208), [iConBuilder.py](HyresBuilder/iConBuilder.py#L211-L241), [iConBuilder.py](HyresBuilder/iConBuilder.py#L244-L366), [iConBuilder.py](HyresBuilder/iConBuilder.py#L369-L503)

| Function | Output residues | Geometry |
|----------|----------------|----------|
| `build_rna(name, seq)` | `ADE/GUA/CYT/URA` | A-form stack, 3.63 Å rise/residue |
| `build_dna(name, seq)` | `DA/DG/DC/DT` | A-form stack, 3.63 Å rise/residue |
| `build_polyP(name, n, seed)` | `PHO` (single P bead) | Self-avoiding walk, P–P = 2.7 Å |
| `build_peg(name, n, seed)` | `PEG` (single EO bead) | FRC chain, 3.5 Å bonds, 123° angles |

Sources: [iConBuilder.py](HyresBuilder/iConBuilder.py#L156-L208), [iConBuilder.py](HyresBuilder/iConBuilder.py#L244-L278), [iConBuilder.py](HyresBuilder/iConBuilder.py#L369-L407)

The build core (`_build`) is deliberately mechanical: validate, map, translate, stack, write. Each residue is loaded from the reference map and then rigidly translated by `transform()` so that its **P bead coincides with the current anchor point**; after each residue the anchor advances to the previous residue's C1 coordinates **plus 3.63 Å along z**. The chain is seeded at (9000, 9000, 9000) — far from the coordinate origin — and sequences are validated against `frozenset('AUCG')` (RNA) or `frozenset('ATCG')` (DNA) *before* any file is written, raising a `ValueError` that lists the offending bases.
Sources: [iConBuilder.py](HyresBuilder/iConBuilder.py#L112-L154), [iConBuilder.py](HyresBuilder/iConBuilder.py#L78-L91)

> [!TIP]
> Because the anchor advances from the **C1 bead** (not P), consecutive residues overlap slightly in z — this compressed starting stack is intentional: it relaxes into the canonical rise during the soft-core pre-equilibration, so never skip the short equilibration stage after building.

```mermaid
flowchart TD
    A[Input: name + sequence] --> B{Uppercase and validate}
    B -- invalid base --> C[ValueError listing supported bases]
    B -- valid --> D[For each nucleotide: load reference bead map]
    D --> E[Shift atom indices and residue numbers]
    E --> F[transform: align P bead to anchor]
    F --> G[Advance anchor = previous C1 + 3.63 A in z]
    G --> H{More residues?}
    H -- yes --> D
    H -- no --> I[Write name.pdb with iConRNA REMARK headers]
```

The same logic is exposed as the `iconbuilder` console script (registered in `pyproject.toml`), with a compact grammar for repeats and molecule types.
Sources: [pyproject.toml](pyproject.toml#L43-L50), [iConBuilder.py](HyresBuilder/iConBuilder.py#L506-L570)

| CLI input | Meaning | Dispatches to |
|-----------|---------|---------------|
| `iconbuilder out.pdb AUCGAUCG` | Plain RNA sequence | `build_rna` |
| `iconbuilder out.pdb A100` | Repeat shorthand (motif × count) | `build_rna` |
| `iconbuilder out.pdb dATCGATCG` | Lowercase `d` prefix = DNA | `build_dna` |
| `iconbuilder out.pdb dA100` | DNA repeat shorthand | `build_dna` |
| `iconbuilder out.pdb P10` | Polyphosphate, 10 residues | `build_polyP` |
| `iconbuilder out.pdb EO20` | PEG, 20 repeat units | `build_peg` |

Sources: [iConBuilder.py](HyresBuilder/iConBuilder.py#L506-L570)

## DNA Topology and Bundled Parameters

DNA support is delivered through a parallel set of CHARMM files. `top_DNA_mix.inp` defines the same 6/7-bead residue graph with DNA-specific atom types: `DP/DS1/DS2` for phosphate and sugar, `DA1–4/DG1–4/DC1–3/DT1–3` for the four bases, plus fully-hydrated `MG` and `CAL` ion types. The thymine bead `DT2` (mass 55.054) explicitly absorbs the methyl group — a chemical distinction RNA does not have.
Sources: [top_DNA_mix.inp](HyresBuilder/forcefield/top_DNA_mix.inp#L4-L24)

Relative to `top_RNA.inp`, the DNA topology adds backbone conformational restraints tailored to deoxyribose: an extra angle `C1 +P C2` and dihedral `P C1 +P +C1`. It also uses a *non-hydrated* Mg²⁺ mass (24.305) where the RNA topology carries a fully-hydrated 90.0 mass Mg — an important detail when mixing ions from both files.
Sources: [top_DNA_mix.inp](HyresBuilder/forcefield/top_DNA_mix.inp#L31-L53), [top_RNA.inp](HyresBuilder/forcefield/top_RNA.inp#L18-L22)

| Aspect | `top_RNA.inp` | `top_DNA_mix.inp` |
|--------|---------------|-------------------|
| Backbone types | `RP`, `RS1`, `RS2` | `DP`, `DS1`, `DS2` |
| Base types | `RA/RG/RC/RU` series | `DA/DG/DC/DT` series |
| Thymine methyl | — (U instead) | `DT2`, 55.054 g/mol |
| Mg²⁺ mass | 90.0 (fully hydrated) | 24.305 (non-hydrated) |
| Extra backbone terms | — | Angle `C1 +P C2`, dihedral `P C1 +P +C1` |

Sources: [top_RNA.inp](HyresBuilder/forcefield/top_RNA.inp#L3-L22), [top_DNA_mix.inp](HyresBuilder/forcefield/top_DNA_mix.inp#L4-L24)

At runtime, `load_ff('DNA')` resolves these files from inside the installed package via `importlib.resources` (no path management needed), returning the `(top_DNA_mix.inp, param_DNA_mix.inp)` pair; the `'RNA'` model likewise maps to the `_mix` variants. For the pure-RNA production path (below), the non-mix `top_RNA.inp/param_RNA.inp` pair is loaded directly.
Sources: [utils.py](HyresBuilder/utils.py#L88-L160), [utils.py](HyresBuilder/utils.py#L746-L752)

## Force-Field Assembly: Two Setup Paths

`utils.py` exposes two entry points that share a seven-stage pipeline (parse parameters → configure PBC → compute solution-condition parameters → load CHARMM files → import PSF/PDB → build custom forces → attach integrator/barostat), but they target different physics and different force-field engines.
Sources: [utils.py](HyresBuilder/utils.py#L201-L267), [utils.py](HyresBuilder/utils.py#L622-L688)

| Aspect | `iConRNA_setup` (pure iConRNA) | `setup` (mixed HyRes + iConRNA + DNA) |
|--------|-------------------------------|----------------------------------------|
| Topology/params | `top_RNA.inp` + `param_RNA.inp` + Protein + AGs | `top_RNA_mix`, `top_DNA_mix`, `top_hyres_mix`, `top_AGs`, `top_metabolome` |
| Force builder | `iConRNASystem` | `buildSystem` |
| Nonbonded cutoff | **1.8 nm**, switch 1.6 nm | 1.2 nm, switch 1.1 nm |
| Integrator | `LangevinMiddleIntegrator` | `LangevinIntegrator` |
| Purpose | Original PNAS-2025 RNA benchmark setup | Protein–RNA/DNA mixed systems (LLPS, RNP granules) |

Sources: [utils.py](HyresBuilder/utils.py#L727-L752), [utils.py](HyresBuilder/utils.py#L770-L794), [utils.py](HyresBuilder/utils.py#L306-L356)

`FFs.py` is the force-field engine. Its module docstring identifies three top-level builders — `buildSystem` (general HyRes/iConRNA mixed system), `iConRNASystem` (iConRNA-only), and `rG4sSystem` (G-quadruplex, implemented in the separate `rG4sFF.py` module) — and the code additionally contains a dedicated `iConDNASystem` builder for HyRes/iConDNA systems, which inherits the same six-bead DNA layout from `top_DNA_mix.inp`.
Sources: [FFs.py](HyresBuilder/FFs.py#L32-L66), [FFs.py](HyresBuilder/FFs.py#L1443-L1449)

```mermaid
flowchart TD
    PSF[conf.psf + conf.pdb] --> CHOICE{setup or iConRNA_setup?}
    CHOICE -- pure RNA --> P1[Load top_RNA.inp / param_RNA.inp]
    P1 --> F1[iConRNASystem: ReB + DH + stacking + pairing]
    CHOICE -- mixed --> P2[Load Protein + RNA_mix + DNA_mix + AGs + metabolome]
    P2 --> F2[buildSystem: ReB + DH + 1-4 + HBond + stacking + pairing]
    F1 --> MOD[modification hook, optional]
    F2 --> MOD
    MOD --> CLEAN[Remove NonbondedForce + HarmonicAngleForce]
    CLEAN --> FG[Assign unique ForceGroup per force]
    FG --> SIM[Langevin integrator + CUDA, mixed precision]
```

Sources: [FFs.py](HyresBuilder/FFs.py#L1427-L1440), [utils.py](HyresBuilder/utils.py#L778-L799)

## Interaction-Term Catalog

All builders follow the same substitution strategy: keep the bonded skeleton that `CharmmPsfFile.createSystem` produces, then **replace** `NonbondedForce` and `HarmonicAngleForce` with custom OpenMM forces that encode the iConRNA physics.
Sources: [RNAFF.py](HyresBuilder/RNAFF.py#L204-L207), [FFs.py](HyresBuilder/FFs.py#L1431-L1440)

| Term | OpenMM class | Key features | Reference |
|------|--------------|--------------|-----------|
| Restricted Bending (ReB) angles | `CustomAngleForce` | `kt·(θ−θ₀)²/sin²θ` for RNA beads (kReB=2); plain harmonic (kReB=0) elsewhere | [FFs.py](HyresBuilder/FFs.py#L875-L890) |
| Debye–Hückel electrostatics | `CustomNonbondedForce` | `138.935/eᵣ·q₁q₂/r·exp(−r/dₕ)`, λ-scaled P–Mg term | [RNAFF.py](HyresBuilder/RNAFF.py#L46-L74), [FFs.py](HyresBuilder/FFs.py#L892-L922) |
| Base stacking | `CustomCentroidBondForce` | Attractive well between adjacent-base centroids; pair-specific ε and r₀ | [RNAFF.py](HyresBuilder/RNAFF.py#L76-L100), [FFs.py](HyresBuilder/FFs.py#L940-L978) |
| Base pairing A-U / C-G | `CustomHbondForce` | Dual-well attraction with angular gating (`cos(φ)` powers) | [RNAFF.py](HyresBuilder/RNAFF.py#L103-L202), [FFs.py](HyresBuilder/FFs.py#L1361-L1403) |
| 1–4 corrections | `CustomBondForce` | LJ + DH terms rebuilt from Nonbonded exceptions | [FFs.py](HyresBuilder/FFs.py#L924-L938) |
| Backbone H-bonds (protein part of mixed systems) | `CustomHbondForce` | N–H···O, σ=0.29 nm, ε=2.2 kcal/mol | [FFs.py](HyresBuilder/FFs.py#L1250-L1273) |

The published-parameter implementation in `RNAFF.py` uses a 10-6 stacking well (r₀ = 0.34 nm) with pairing strengths scaled at `A-U = 0.395`, `C-G = 0.545` of the base ε. The mixed-model path in `FFs.py` switches to a stiffer 12-10 form with per-pair optimal distances (0.35–0.43 nm), stronger canonical pairing (`A-U = 0.89`, `C-G = 1.14`), chain-ID-aware stacking bookkeeping, and a `'general'` pairing strength (0.76) reserved for non-Watson-Crick contacts. A G-U wobble term exists but is currently commented out in the code path.
Sources: [RNAFF.py](HyresBuilder/RNAFF.py#L76-L100), [FFs.py](HyresBuilder/FFs.py#L940-L946), [FFs.py](HyresBuilder/FFs.py#L1275-L1311), [FFs.py](HyresBuilder/FFs.py#L1405-L1425)

> [!TIP]
> In the mixed-system electrostatics, the dielectric constant entering the DH term is selected **per interaction pair**: phosphate- and ion-involved pairs (flag `la=0`) always see the calibration value **er = 20.0**, while all other pairs use the temperature-scaled dielectric. This means tuning `er_ref` changes protein–protein and protein–RNA screening but leaves RNA backbone electrostatics pinned to the PNAS calibration.

Every builder also accepts a `modification(system)` callable that runs *after* all built-in terms are registered but before the legacy forces are removed — the sanctioned extension point for positional restraints or custom biases (see [Positional & Domain Restraints](22-positional-and-domain-restraints)). After assembly, each force receives a unique `ForceGroup` index so per-term energies can be decomposed during analysis.
Sources: [FFs.py](HyresBuilder/FFs.py#L1427-L1440), [FFs.py](HyresBuilder/FFs.py#L114-L190)

## Mg²⁺ Coupling and Solution Conditions

Magnesium enters the model not as an explicit diffusing cation but as a **charge-scaling factor λ** multiplying the P–Mg electrostatic branch of the DH force (the `kpmg = select(lb1+lb2, 1, lmd)` term). λ is derived from bulk Mg²⁺ concentration via Hill functions whose parameters are RNA-context specific.
Sources: [RNAFF.py](HyresBuilder/RNAFF.py#L60-L74), [FFs.py](HyresBuilder/FFs.py#L897-L922)

| RNA context | F | M (mM) | n |
|-------------|------|--------|------|
| `rA` | 0.54 | 0.94 | 0.59 |
| `rU` | 0.48 | 1.31 | 0.85 |
| `CAG` | 0.53 | 0.68 | 0.28 |
| custom | user-supplied | user-supplied | user-supplied |

Sources: [utils.py](HyresBuilder/utils.py#L178-L197)

The remaining solution-condition plumbing is shared: `cal_er(T)` fits the temperature-dependent dielectric of water with a cubic polynomial, `cal_dh(c_ion, T)` computes the Debye length from the Bjerrum length, and `estimate_lmd` offers an empirical λ estimate that folds ionic competition between Na⁺ and Mg²⁺ (calibrated against the published PNAS conversion). Note that both setup functions **hard-fail when Mg²⁺ is requested for a non-periodic system** — λ-based Mg coupling assumes PBC electrostatics.
Sources: [utils.py](HyresBuilder/utils.py#L162-L209), [utils.py](HyresBuilder/utils.py#L284-L287)

The electrostatics themselves are documented in depth in [Debye-Hückel Electrostatics & Solution Conditions](15-debye-huckel-electrostatics-and-solution-conditions); the explicit-ion chelated Mg types (`SMG`, mass 24.305) present in `top_RNA.inp` bridge to the cofactor workflows described in [Metabolites, Ions & Cofactors](23-metabolites-ions-and-cofactors).
Sources: [top_RNA.inp](HyresBuilder/forcefield/top_RNA.inp#L18-L19)

## Running a Production Simulation

`scripts/run_iConRNA.py` is the reference end-to-end driver: it parses CLI parameters, delegates assembly to `utils.iConRNA_setup(params)`, serializes the system XML for inspection, then runs minimization → equilibration → production with a two-timestep scheme.
Sources: [run_iConRNA.py](scripts/run_iConRNA.py#L1-L93)

| Parameter | Value | Role |
|-----------|-------|------|
| `dt_equil` | 0.0001 ps (0.1 fs) | Relaxation of built stacks; safe for bad geometry |
| `dt_prod` | **0.008 ps (8 fs)** | Production step enabled by heavy CG beads |
| `equil_step` / `prod_step` | 10 000 / 250 000 000 | Equilibration and production lengths |
| `er_ref` | 20.0 | Reference dielectric rescaling |
| `salt` / `Mg` | 150 mM / 0 mM | Feed `cal_dh` and λ computation |
| `ens` | `NVT` / `NPT` / `non` | Ensemble; `non` forbids Mg²⁺ |

Sources: [run_iConRNA.py](scripts/run_iConRNA.py#L20-L42)

```mermaid
flowchart LR
    SEQ[iconbuilder conf A100] --> PDB[conf.pdb]
    PDB --> PSF[GenPsf: conf.psf]
    PSF --> S[iConRNA_setup params]
    S --> X[Serialize system.xml]
    X --> MIN[Minimize energy]
    MIN --> EQ[Equilibrate at 0.1 fs]
    EQ --> PR[Production at 8 fs: dcd + pdb + log + chk]
```

Sources: [run_iConRNA.py](scripts/run_iConRNA.py#L66-L93)

The docstring inside the driver also demonstrates the intended customization pattern: pass `RNA='rU'` to select the phosphate-interaction Hill context, or supply a `modification` function that appends custom forces, followed by `sim.context.reinitialize(preserveState=True)`.
Sources: [run_iConRNA.py](scripts/run_iConRNA.py#L45-L58)

## Where to Go Next

| Topic | Page |
|-------|------|
| Hands-on sequence → PDB → PSF workflow | [RNA & DNA De Novo Builder](10-rna-and-dna-de-novo-builder) |
| Mathematical form of stacking/pairing wells | [RNA Stacking & Base Pairing Potentials](16-rna-stacking-and-base-pairing-potentials) |
| Electrostatics parameter derivations | [Debye-Hückel Electrostatics & Solution Conditions](15-debye-huckel-electrostatics-and-solution-conditions) |
| Custom OpenMM force internals | [Custom OpenMM Force Construction](14-custom-openmm-force-construction) |
| Full inventory of bundled `.inp` files | [Bundled Topology & Parameter Files](18-bundled-topology-and-parameter-files) |
| Extending to G-quadruplexes | [G-Quadruplex Force Field Extension](17-g-quadruplex-force-field-extension) |
| Mixed protein–RNA condensate packing | [LLPS Condensate Packing](28-llps-condensate-packing) |