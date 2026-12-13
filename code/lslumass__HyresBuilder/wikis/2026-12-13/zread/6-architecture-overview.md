

HyresBuilder is a Python toolkit that prepares coarse-grained (CG) molecular dynamics simulations in [OpenMM](https://openmm.org) using two in-house force fields: the **HyRes protein model** and the **iConRNA/iConDNA RNA & DNA models**. Its package docstring distills the entire codebase into three capabilities: *build the HyRes and/or iConRNA force field*, *convert all-atom structures to CG ones*, and *construct CG models from sequence* — all sharing a common CHARMM-style PDB/PSF interchange format [Sources: [\_\_init\_\_.py](HyresBuilder/__init__.py#L1-L8)].

This page maps the repository's architecture: how its ~20 modules layer on top of each other, how data flows from a bare sequence string to a running CUDA-accelerated simulation, and which cross-cutting patterns make the system extensible. It is the launch point for the Deep Dive section — each subsequent page zooms into one region of the map presented here.

## Design at a Glance: Four Functional Layers

The codebase follows a deliberate **layered architecture** where each layer consumes the artifacts of the one below it and knows nothing about the layers above. This separation means you can, for example, hand-build a CG PDB and skip Layer 1 entirely, or take a PSF from an external tool straight into Layer 3.

| Layer | Responsibility | Core Modules | Input → Output |
|---|---|---|---|
| **1. Structure Building** | Generate CG coordinates from sequence or all-atom input | `PeptideBuilder`, `iConBuilder`, `Convert2CG`, `Mutator` | Sequence / all-atom PDB → **CG PDB** |
| **2. Topology Assembly** | Detect molecule types, assign segment IDs, build CHARMM topology | `GenPsf` (+ bundled `forcefield/*.inp`) | CG PDB → **CHARMM PSF** |
| **3. Force Field Engine** | Replace stock OpenMM forces with HyRes/iCon custom potentials and assemble a runnable system | `FFs`, `rG4sFF`, `RNAFF`, `utils.load_ff`, `utils.setup` | PSF + PDB → **(System, Simulation)** |
| **4. Simulation Utilities** | Relax, restrain, sample, and analyze | `Relax`, `Restraints`, `addRestraints`, `Rigid`, `Aging`, `USampling`, `Metabolome` | System → **trajectories & PMFs** |

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L22-L38), [GenPsf.py](HyresBuilder/GenPsf.py#L1-L48), [FFs.py](HyresBuilder/FFs.py#L1-L21), [utils.py](HyresBuilder/utils.py#L1-L67), [USampling.py](HyresBuilder/USampling.py#L1-L31)

**Prerequisite for the diagram below:** Mermaid flowcharts read top-to-bottom; rounded nodes are processes, bracketed pairs `[("...")]` are data artifacts. The diagram shows the *canonical* path; in practice Layers 1 and 2 are often fused — `Convert2CG` writes the PSF itself as part of its pipeline [Sources: [Convert2CG.py](HyresBuilder/Convert2CG.py#L26-L42)].

```mermaid
flowchart TD
    subgraph L1["Layer 1 · Structure Building"]
        SEQ["Amino-acid sequence"] --> PB["PeptideBuilder.build_peptide<br/>(Kabsch superposition)"]
        NSEQ["Nucleotide sequence"] --> IB["iConBuilder.build_rna / build_dna<br/>(A-form stacking)"]
        AA["All-atom PDB"] --> C2C["Convert2CG.at2cg<br/>(bead mapping)"]
        WT["CG PDB"] --> MUT["Mutator.mutate<br/>(psfgen rebuild)"]
    end

    subgraph L2["Layer 2 · Topology Assembly"]
        PB --> CGPDB[("CG PDB")]
        IB --> CGPDB
        C2C --> CGPDB
        MUT --> CGPDB
        CGPDB --> GP["GenPsf.genpsf<br/>(segment IDs + psfgen)"]
        GP --> PSF[("CHARMM PSF")]
    end

    subgraph L3["Layer 3 · Force Field Engine"]
        INP[("forcefield/*.inp")] --> LF["utils.load_ff"]
        PSF --> SU["utils.setup / rG4s_setup"]
        LF --> SU
        SU --> BS["FFs.buildSystem<br/>(ReB + Debye–Hückel +<br/>stacking/base-pairing)"]
        BS --> SIM[("(System, Simulation)")]
    end

    subgraph L4["Layer 4 · Simulation Utilities"]
        SIM --> RLX["Relax.relax_simulation<br/>(soft-core pre-relaxation)"]
        SIM --> RST["Restraints · Rigid · Aging<br/>(custom force injection)"]
        RLX --> PROD["Production MD"]
        PROD --> US["USampling + WHAM → PMF"]
    end
```

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L1-L38), [iConBuilder.py](HyresBuilder/iConBuilder.py#L1-L37), [Convert2CG.py](HyresBuilder/Convert2CG.py#L1-L56), [GenPsf.py](HyresBuilder/GenPsf.py#L11-L19), [utils.py](HyresBuilder/utils.py#L42-L60)

## Repository Structure: An Annotated Map

Every Python file in the package maps to exactly one architectural role — there is no utility grab-bag. The `forcefield/` subdirectory is pure data (CHARMM `.inp` topology/parameter files, PMF tables) packaged into the wheel via `package-data` so that runtime paths resolve through `importlib.resources` rather than filesystem assumptions [Sources: [pyproject.toml](pyproject.toml#L51-L59)].

```
HyresBuilder/
├── __init__.py          # version metadata + psfgen dependency guard
│
│  ## Layer 1 · Structure Building
├── PeptideBuilder.py    # sequence → CG protein (Kabsch, rotamer sampling)
├── iConBuilder.py       # sequence → CG RNA/DNA (A-form helix)
├── Convert2CG.py        # all-atom PDB → CG PDB + PSF
├── Mutator.py           # in-place point mutations via psfgen
│
│  ## Layer 2 · Topology Assembly
├── GenPsf.py            # CG PDB(s) → CHARMM PSF, segment IDs
│
│  ## Layer 3 · Force Field Engine
├── FFs.py               # buildSystem / iConRNASystem / rG4sSystem
├── rG4sFF.py            # G-quadruplex extension (G–G Hoogsteen)
├── RNAFF.py             # legacy RNA-only force field
├── utils.py             # load_ff · cal_er · cal_dh · setup pipelines
├── forcefield/          # 20 bundled .inp/.dat parameter files
│
│  ## Layer 4 · Simulation Utilities
├── Relax.py             # soft-core pre-relaxation
├── Restraints.py        # positional / COM / domain restraints
├── addRestraints.py     # CA, amyloid-aware, COM restraints
├── Rigid.py             # rigid bodies via virtual sites
├── Aging.py             # in-register β-sheet H-bond locking
├── USampling.py         # umbrella sampling + Grossfield WHAM
└── Metabolome.py        # CG metabolite bonded parameters
```

Sources: [\_\_init\_\_.py](HyresBuilder/__init__.py#L1-L34), [pyproject.toml](pyproject.toml#L51-L59), [GenPsf.py](HyresBuilder/GenPsf.py#L1-L48)

## Module Inventory

For orientation, here is the complete module inventory with approximate sizes and their console entry points (six commands are auto-registered on install) [Sources: [pyproject.toml](pyproject.toml#L43-L49)]:

| Module | ~Lines | Role | CLI Entry Point |
|---|---|---|---|
| `PeptideBuilder.py` | 800 | De novo CG protein from sequence; Kabsch alignment, rotamer variants every 4th residue, clash retry loop | `pepbuilder` |
| `iConBuilder.py` | 570 | De novo CG RNA/DNA from sequence; canonical A-form, 3.63 Å rise/step | `iconbuilder` |
| `Convert2CG.py` | 1470 | All-atom → CG mapping (HyRes protein, iConRNA, iConDNA); hybrid-36 serial encoding | `convert2cg` |
| `GenPsf.py` | 760 | PSF generation; chain-type detection; 7-prefix segment-ID scheme | `genpsf` |
| `Mutator.py` | 260 | Point mutations on CG PDBs via psfgen `mutate` tables | `mutate` |
| `FFs.py` | 1820 | The force-field engine: replaces `NonbondedForce`/`HarmonicAngleForce` with custom HyRes/iCon terms | — |
| `rG4sFF.py` | 370 | rG4 extension: two G–G Hoogsteen pair forces replace G–U wobble | — |
| `RNAFF.py` | 210 | Legacy PNAS-2025 iConRNA builder (superseded by `FFs.buildSystem`) | — |
| `utils.py` | 1100 | `load_ff`, solution-condition physics (`cal_er`, `cal_dh`, `nMg2lmd`, `estimate_lmd`), three setup pipelines | — |
| `Relax.py` | 240 | Soft-core pre-relaxation: swaps divergent nonbonded forces for `k(σ−r)²` repulsion | — |
| `Restraints.py` | 550 | DSSP-aware positional/COM/domain restraints; MDTraj selections | — |
| `addRestraints.py` | 360 | CA restraints, amyloid-core freeze, 2D/3D COM restraints | — |
| `Rigid.py` | 320 | Rigid bodies: 4 real atoms + `OutOfPlaneSite` virtual sites per body | — |
| `Aging.py` | 130 | In-register β-sheet `CustomHbondForce` with `age` strength scaling | — |
| `USampling.py` | 700 | Umbrella windows, SMD steering, CV collection, Grossfield WHAM PMF | `gfwham` |
| `Metabolome.py` | 1940 | Reference bonded-parameter dictionaries for CG metabolites | — |

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L22-L38), [iConBuilder.py](HyresBuilder/iConBuilder.py#L22-L37), [Convert2CG.py](HyresBuilder/Convert2CG.py#L26-L49), [GenPsf.py](HyresBuilder/GenPsf.py#L11-L42), [Mutator.py](HyresBuilder/Mutator.py#L16-L26), [FFs.py](HyresBuilder/FFs.py#L12-L18), [rG4sFF.py](HyresBuilder/rG4sFF.py#L11-L46), [RNAFF.py](HyresBuilder/RNAFF.py#L8-L20), [utils.py](HyresBuilder/utils.py#L29-L60), [Relax.py](HyresBuilder/Relax.py#L1-L21), [Restraints.py](HyresBuilder/Restraints.py#L21-L45), [addRestraints.py](HyresBuilder/addRestraints.py#L10-L23), [Rigid.py](HyresBuilder/Rigid.py#L33-L43), [Aging.py](HyresBuilder/Aging.py#L15-L29), [USampling.py](HyresBuilder/USampling.py#L14-L31), [Metabolome.py](HyresBuilder/Metabolome.py#L1-L12)

## The Central Setup Pipeline

`utils.setup()` is the single funnel through which every production simulation passes. Its docstring describes a **seven-stage pipeline**, and all three setup variants (`setup`, `iConRNA_setup`, `rG4s_setup`) share it, differing only in which force field they target [Sources: [utils.py](HyresBuilder/utils.py#L42-L60)]:

1. **Parse parameters** from the caller's `params` namespace (temperature, salt, ensemble, box, integrator settings).
2. **Configure PBC** — box vectors set only for NPT/NVT; `non` selects a non-periodic cutoff system.
3. **Compute force-field parameters** — dielectric constant (`cal_er`), Debye length (`cal_dh`), and charge-scaling `lmd` from solution conditions.
4. **Load bundled topology** via `load_ff`, which resolves `forcefield/*.inp` inside the installed package.
5. **Import PSF/PDB** and call `CharmmPsfFile.createSystem()` (verified at stages 5–7 in source).
6. **Build the custom force field** — `buildSystem()` swaps in ReB angles, Debye–Hückel electrostatics, hydrogen bonds, stacking, and base pairing.
7. **Attach integrator & barostat** — a `LangevinMiddleIntegrator` on the CUDA platform (mixed precision), returning the `(system, sim)` tuple ready for production.

Sources: [utils.py](HyresBuilder/utils.py#L42-L60), [utils.py](HyresBuilder/utils.py#L460-L500), [utils.py](HyresBuilder/utils.py#L503-L508)

## Cross-Cutting Design Patterns

Four patterns recur across all layers and explain most of the codebase's flexibility:

- **The `modification` hook.** Every force-field builder (`buildSystem`, `iConRNASystem`, `rG4sSystem`) and every setup function accepts an optional `modification` callable invoked *after* built-in forces register but *before* `NonbondedForce` removal. This is the sanctioned extension point used by `Restraints`, `Aging`, and user scripts to inject forces without forking the engine [Sources: [FFs.py](HyresBuilder/FFs.py#L60-L66), [utils.py](HyresBuilder/utils.py#L49-L55)].

- **Replace, don't patch.** The engine never mutates stock forces in place — it constructs parallel `Custom*Force` objects, then deletes `NonbondedForce` and `HarmonicAngleForce` entirely. `Relax.py` applies the same philosophy inversely for stability: it *copies* the System and swaps divergent nonbonded terms for a bounded soft repulsion [Sources: [FFs.py](HyresBuilder/FFs.py#L6-L10), [Relax.py](HyresBuilder/Relax.py#L4-L21)].

- **Structured identity via segment IDs.** Every chain receives a four-character ID — a type prefix (`P` protein, `R` RNA, `D` DNA, `I` Mg²⁺/Ca²⁺, `S` PolyP/PEG, `AGs` antibiotics, `M` metabolites) plus a hybrid-36 counter supporting 68,391 chains per type. Downstream tools (mutations, restraints, rigid bodies) key off these prefixes [Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L21-L42)].

- **Packaged force-field assets.** All topology/parameter files live inside the wheel and resolve through `importlib.resources` (`files("HyresBuilder") / "forcefield"`), so `load_ff('Protein')` works identically from any install location [Sources: [utils.py](HyresBuilder/utils.py#L108-L143)].

> [!TIP]
> When injecting forces through the `modification` hook, note the ordering contract: your callable runs while `NonbondedForce` still exists, so you may read its exception list (as `buildSystem` does for 1–4 corrections), but your added forces persist after the original is removed — rely on the hook, not on references to stock force objects.

> [!TIP]
> Each registered force gets a unique `ForceGroup` index in registration order, enabling per-term energy decomposition via `Context.getState(getEnergy=True, groups={i})` — a free diagnostic for attributing energy changes to stacking, electrostatics, or hydrogen bonds during equilibration.

Sources: [FFs.py](HyresBuilder/FFs.py#L53-L66), [GenPsf.py](HyresBuilder/GenPsf.py#L21-L42), [utils.py](HyresBuilder/utils.py#L114-L143)

## Scale & Performance Context

The architecture targets biomolecular condensate-scale systems (LLPS, amyloid fibrils, RNA granules). The repository ships a benchmark image covering monomer-to-condensate regimes under `examples/benchmark_system/`, which the maintainers use to track GPU throughput across system sizes:

![Performance benchmark across LLPS systems](https://github.com/lslumass/HyresBuilder/blob/main/examples/benchmark_system/benchmark.png?raw=true)

Sources: [README.md](README.md#L1-L10), [GenPsf.py](HyresBuilder/GenPsf.py#L38-L39)

## Where to Go Next

This map is your coordinate system for the Deep Dive section. The natural progression:

1. **Understand the physics** behind Layer 3, starting with [HyRes Protein Model](7-hyres-protein-model) and [iConRNA & DNA Model](8-iconrna-and-dna-model) — the two CG representations every other module manipulates.
2. **Trace Layer 1 in depth** with [Peptide Building from Sequence](9-peptide-building-from-sequence), [RNA & DNA De Novo Builder](10-rna-and-dna-de-novo-builder), and [All-Atom to CG Conversion](11-all-atom-to-cg-conversion).
3. **Dissect the force-field engine** in [Custom OpenMM Force Construction](14-custom-openmm-force-construction) and its electrostatics core in [Debye-Hückel Electrostatics & Solution Conditions](15-debye-huckel-electrostatics-and-solution-conditions).
4. **Follow the runtime path** through [System Setup Pipeline](19-system-setup-pipeline) and [Running Production MD](20-running-production-md), which expand stages 1–7 above into executable workflows.

If you arrived here from the Getting Started section ([Quick Start](2-quick-start)), the recommended first code reading is `utils.setup()` — it touches every layer and makes the architecture concrete in under 50 lines [Sources: [utils.py](HyresBuilder/utils.py#L460-L500)].