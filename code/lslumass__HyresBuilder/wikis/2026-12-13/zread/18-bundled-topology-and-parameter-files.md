

This page is the reference for everything shipped inside `HyresBuilder/forcefield/`: the CHARMM-style topology (`top_*.inp`) and parameter (`param_*.inp`) files that define the HyRes protein, iConRNA/iConDNA nucleic-acid, rG4, ATP, antibiotic (AGs), and metabolite coarse-grained models. You will learn how these files are resolved at runtime, how they flow through two distinct consumption pathways (psfgen build-time and OpenMM run-time), what each file variant is for, and how to extend the bundle with your own molecule classes. This page sits at the intersection of the Force Field Engine and Structure Building chapters — read it alongside [Custom OpenMM Force Construction](14-custom-openmm-force-construction) and [PSF Generation & Segment IDs](12-psf-generation-and-segment-ids).

Sources: [utils.py](HyresBuilder/utils.py#L10-L25), [GenPsf.py](HyresBuilder/GenPsf.py#L44-L48)

## The Force Field Bundle at a Glance

The package bundles **ten topology/parameter pairs plus two companion data files**, following a strict naming convention: `top_<model>.inp` declares residue templates (RESI/PRES), atom types (MASS), and terminal declarations (DECL), while `param_<model>.inp` carries the numeric bonded and nonbonded parameters for those types. The `_mix` suffix marks files designed for **heterogeneous systems** (protein + RNA + ligands in one PSF), whereas unsuffixed base files serve single-model contexts. The module docstring in `utils.py` documents the five core models (Protein, RNA, DNA, rG4s, ATP), and the code additionally resolves AGs and Metabolite — seven model keys in total.

| File pair / file | Category | Scope | Primary consumers |
|---|---|---|---|
| `top_hyres_mix.inp` + `param_hyres_mix.inp` | Topology + parameters | HyRes protein (incl. pSer/pThr, PEG types) | `load_ff('Protein')`; GenPsf, all setup functions |
| `top_RNA_mix.inp` + `param_RNA_mix.inp` | Topology + parameters | iConRNA (mix model) | `load_ff('RNA')` |
| `top_DNA_mix.inp` + `param_DNA_mix.inp` | Topology + parameters | iConDNA | `load_ff('DNA')` |
| `top_RNA.inp` + `param_RNA.inp` | Topology + parameters | iConRNA, current base variant | `iConRNA_setup()`; `genpsf(RNA='icon')` |
| `top_RNA.inp.pnas` + `param_RNA.inp.pnas` | Archived variant | PNAS 2025 iConRNA parameterization | Explicit-path consumption only |
| `param_rG4s.inp` | Parameters | G-quadruplex extension (pairs with `top_RNA_mix.inp`) | `load_ff('rG4s')`; `rG4s_setup()` |
| `top_atp.inp` + `param_atp.inp` | Topology + parameters | ATP cofactor | `load_ff('ATP')` (see case-sensitivity tip below) |
| `top_AGs.inp` + `param_AGs.inp` | Topology + parameters | Antibiotics (segment prefix `AGs`) | `load_ff('AGs')`; GenPsf, setup functions |
| `top_metabolome.inp` + `param_metabolome.inp` | Topology + parameters | CG metabolites | `load_ff('Metabolite')`; `Metabolome.py` |
| `top_hyres_GPU.inp` + `param_hyres_GPU.inp` | Variant pair | GPU-oriented protein variant | Explicit-path consumption only |
| `PMF_table.dat`, `metabolites.dat` | Companion data | Tabulated PMF data; metabolite dataset | Not routed through `load_ff` |

Sources: [utils.py](HyresBuilder/utils.py#L14-L25), [GenPsf.py](HyresBuilder/GenPsf.py#L26-L36), [top_hyres_mix.inp](HyresBuilder/forcefield/top_hyres_mix.inp#L44-L52)

## Runtime Resolution: `load_ff()`

The single resolution entry point is `utils.load_ff(model)`, which builds paths via `importlib.resources.files("HyresBuilder") / "forcefield"` — meaning the files are located **inside the installed package**, not relative to the working directory, so no environment variables or manual path management is required regardless of install location. Each supported model key maps deterministically to a `(topology, parameter)` tuple of POSIX path strings; the `rG4s` key is the notable exception that **mixes and matches**: it borrows the mix RNA topology but substitutes `param_rG4s.inp` for the RNA parameters.

| `model` key | Topology returned | Parameters returned |
|---|---|---|
| `'Protein'` | `top_hyres_mix.inp` | `param_hyres_mix.inp` |
| `'RNA'` | `top_RNA_mix.inp` | `param_RNA_mix.inp` |
| `'DNA'` | `top_DNA_mix.inp` | `param_DNA_mix.inp` |
| `'rG4s'` | `top_RNA_mix.inp` | `param_rG4s.inp` |
| `'ATP'` | `top_ATP.inp` | `param_ATP.inp` |
| `'AGs'` | `top_AGs.inp` | `param_AGs.inp` |
| `'Metabolite'` | `top_metabolome.inp` | `param_metabolome.inp` |

An unsupported key prints an error listing the supported models and calls `exit(1)`, so typos fail fast rather than producing a confusing file-not-found deep inside OpenMM.

> [!TIP]
> The `ATP` branch requests `top_ATP.inp`/`param_ATP.inp` (uppercase), while the bundled files on disk are lowercase `top_atp.inp`/`param_atp.inp`. On case-sensitive filesystems (typical Linux HPC clusters), `load_ff('ATP')` will raise `FileNotFoundError` — on macOS's case-insensitive defaults it silently works. If you consume the ATP pair programmatically, prefer explicit lowercase paths or verify your target filesystem's case behavior.

Sources: [utils.py](HyresBuilder/utils.py#L77-L143)

## Dual Consumption Pathways

To understand why every file is read **twice by two different parsers**, you need one prerequisite: a CHARMM PSF stores only connectivity (bond/angle/dihedral lists) and per-atom data, while the numeric force constants live in the parameter files. HyResBuilder therefore splits the bundle's work across a **build-time pathway** and a **run-time pathway**, as shown below.

```mermaid
flowchart LR
    subgraph bundle["HyresBuilder/forcefield/"]
        TOP["top_*.inp<br/>RESI / PRES / MASS / DECL"]
        PAR["param_*.inp<br/>bonds / angles / dihedrals / NB"]
    end
    GP["GenPsf.genpsf()"] -->|"read_topology()<br/>topology files only"| PSFGEN["psfgen"]
    PSFGEN --> PSF["system.psf<br/>(connectivity only)"]
    PSF --> U["utils.setup()"]
    U -->|"load_ff() → both files"| CPS["CharmmParameterSet<br/>(multi-pair merge)"]
    TOP -.-> CPS
    PAR -.-> CPS
    CPS --> CS["psf.createSystem()"]
    CS --> SYS["OpenMM System<br/>(standard forces)"]
    SYS --> CB["FFs.buildSystem() / rG4sSystem()<br/>custom force substitution"]
```

**Build-time (topology only).** `GenPsf.genpsf()` loads five topologies — RNA (mix or base depending on the `RNA='mix'|'icon'` argument), protein, DNA, AGs, and metabolome — into psfgen via `gen.read_topology(...)`. The parameter files are deliberately discarded (`load_ff` returns are unpacked with `_`), because psfgen only needs RESI definitions to enumerate bonds, angles, and dihedrals into the PSF across all chains, assigning type-prefixed segment IDs (P/R/D/I/S/AGs/M) along the way.

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L413-L452), [GenPsf.py](HyresBuilder/GenPsf.py#L21-L42)

**Run-time (topology + parameters).** The `utils.setup()` family loads topology/parameter pairs and passes them positionally into a **single merged `CharmmParameterSet`**, which `psf.createSystem(ffparams, ...)` consumes to produce standard OpenMM forces (harmonic bonds, harmonic angles, Lennard-Jones/nonbonded, torsions) for the CG system. Crucially, this standard force set is only a scaffold: `FFs.buildSystem()` then **replaces** the `NonbondedForce` and `HarmonicAngleForce` in place with the HyRes/iConRNA custom terms (ReB angles, Debye-Hückel electrostatics, backbone H-bonds, stacking, base pairing), as stated in the module contract and implemented by force-name lookup.

> [!TIP]
> Parameter edits only propagate to dynamics for force categories *not* replaced by the custom builders. Bonded terms persist as `HarmonicBondForce`/`PeriodicTorsionForce`, but anything you change under ANGLES or NONBONDED in a `param_*.inp` is **discarded** when `buildSystem`/`rG4sSystem` swap in their custom forces — tune those physics through the builder dictionaries (e.g., the stacking `scales` table) instead.

Sources: [utils.py](HyresBuilder/utils.py#L323-L348), [FFs.py](HyresBuilder/FFs.py#L4-L18), [FFs.py](HyresBuilder/FFs.py#L24-L28), [RNAFF.py](HyresBuilder/RNAFF.py#L44-L57)

## Parameter Composition per Setup Entry Point

Each setup entry point assembles a different subset of the bundle, reflecting the physics of its target model. The table below is the definitive mapping of *which bundled files end up in the merged `CharmmParameterSet`* for each entry point, together with the nonbonded cutoff/switch distances and the custom force builder each one invokes.

| Entry point | Files merged into `CharmmParameterSet` | Cutoff / switch | Custom builder |
|---|---|---|---|
| `utils.setup()` | RNA_mix, Protein, AGs, Metabolite (DNA loaded but *not* merged) | 1.2 nm / 1.1 nm | `FFs.buildSystem` |
| `utils.setup2()` | RNA_mix, Protein | 1.2 nm / 1.1 nm | `FFs.buildSystem` |
| `utils.iConRNA_setup()` | `top_RNA.inp`/`param_RNA.inp` (direct path, bypassing `load_ff`), AGs, Protein | 1.8 nm / 1.6 nm | `FFs.buildSystem` |
| `utils.rG4s_setup()` | RNA_mix, Protein, AGs — plus `'GG'` Hoogsteen strength injected into `DH_params` | per-function defaults | `rG4sFF.rG4sSystem` |

Two structural details deserve attention. First, `setup()` calls `load_ff('DNA')` and stores the paths, but the DNA pair is absent from the `CharmmParameterSet(...)` argument list — DNA parameters are loaded for availability (e.g., psfgen workflows sharing the same resolution logic) rather than runtime force construction. Second, the legacy `iConRNA_setup` hard-codes `files("HyresBuilder") / "forcefield" / "top_RNA.inp"` instead of calling `load_ff`, selecting the **base RNA parameterization** with the wider 1.8/1.6 nm cutoffs that match the original PNAS-model electrostatics, where the phosphate beads (`P`) and Mg (`MG`) receive special short-range `lb` flags in the custom nonbonded force.

Sources: [utils.py](HyresBuilder/utils.py#L323-L329), [utils.py](HyresBuilder/utils.py#L453-L458), [utils.py](HyresBuilder/utils.py#L560-L570), [utils.py](HyresBuilder/utils.py#L728-L752), [RNAFF.py](HyresBuilder/RNAFF.py#L48-L72)

## Anatomy of the CHARMM-Style Files

Despite powering a fully custom coarse-grained engine, the bundled files are **genuinely CHARMM-format** and parseable by standard tooling. The topology header of `top_hyres_mix.inp` opens with a title block and a molecule-count line, then declares every CG atom type with a unique integer index, name, and mass — backbone types (`H`, `N`, `NH1`, `C`, `O`, `C1E`, `C2E`, `C3E`, `CT`) first, followed by the numbered side-chain types 209–238. Beyond the 20 standard residues, the file's MASS section already encodes the model's chemical extensibility: phosphorylated serine/threonine types (`P2S`/`P3S`, `P2T`/`P3T`) and a `PEG` unit type, with `DECL` statements reserving terminal atom names (`-C`, `-O`, `+N`, `+H`, `+CA`, `+EO`) for N/C-terminal patch handling by psfgen.

Sources: [top_hyres_mix.inp](HyresBuilder/forcefield/top_hyres_mix.inp#L1-L60)

On the parameter side, the metabolome pair illustrates the parsing contract. `Metabolome.py` states its purpose as "parsing the bonded parameter file for CG metabolites," where bonded parameters are first generated from the file and then **modulated** against a reference dictionary (`metabolome`) keyed by three-letter residue code (`NCA`, `2HG`, `2PG`, `3PG`, `UN1`, `AYA`, `NLG`, `AKG`, …). Each entry stores four sub-dictionaries — `bonds` `(k [kcal/mol/Å²], b0 [Å])`, `angles` `(k, theta0 [deg])`, `dihedrals` `(k, n, phase)`, `impropers` — and the module carries an explicit `KCAL_TO_KJ = 4.184` conversion constant, confirming that file values are in CHARMM's native kcal/mol units and are converted to OpenMM's kJ/mol on load.

Sources: [Metabolome.py](HyresBuilder/Metabolome.py#L1-L26)

## Variant and Legacy Parameterizations

The bundle deliberately ships **competing parameterizations of the same physics**, and selecting between them is a code-level decision rather than a configuration flag. The `_mix` pair (`top_RNA_mix.inp`/`param_RNA_mix.inp`) is the default RNA route through `load_ff('RNA')`, while the unsuffixed `top_RNA.inp`/`param_RNA.inp` pair serves the legacy iConRNA-only model — selectable in psfgen via `genpsf(RNA='icon')` and in simulation via `iConRNA_setup()`. The `.inp.pnas`-suffixed files preserve the parameterization accompanying the original iConRNA publication (S. Li and J. Chen, *PNAS* 2025, 122, e2504583122 — the same reference cited by `iConBuilder.py`); because both psfgen and `CharmmParameterSet` accept arbitrary paths, they can be activated by pointing any loader at them explicitly. The `param_rG4s.inp` file follows the same overlay philosophy — it contains only the G-quadruplex-specific additions, layered on top of the RNA mix topology at load time.

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L413-L418), [utils.py](HyresBuilder/utils.py#L745-L752), [iConBuilder.py](HyresBuilder/iConBuilder.py#L39-L41), [rG4sFF.py](HyresBuilder/rG4sFF.py#L40-L46)

The GPU pair (`top_hyres_GPU.inp` + `param_hyres_GPU.inp`) is a packaged variant of the protein model that `load_ff` does **not** address — its branch table contains no GPU key. Consuming it requires explicit-path usage: pass the topology into psfgen's `read_topology` and the pair into a `CharmmParameterSet` yourself, mirroring the patterns shown in `GenPsf.genpsf()` and `utils.setup()`. This makes the GPU files a ready-made template for how alternative parameterizations can coexist with the defaults. For the rG4 extension's physics — the G–G Hoogsteen terms these parameters enable — see [G-Quadruplex Force Field Extension](17-g-quadruplex-force-field-extension).

Sources: [utils.py](HyresBuilder/utils.py#L116-L139), [GenPsf.py](HyresBuilder/GenPsf.py#L424-L429)

## Companion Data Files

Two non-`.inp` datasets ship alongside the parameter pairs. `PMF_table.dat` holds tabulated potential-of-mean-force data co-located with the force field — note that it, like the GPU and `.pnas` files, sits outside `load_ff`'s resolution table, so downstream access is by explicit path. `metabolites.dat` is the metabolome pair's companion dataset, supporting the metabolite identity work handled by `Metabolome.py`'s parse-and-modulate pipeline (the runtime mechanics of metabolite systems are covered in [Metabolites, Ions & Cofactors](23-metabolites-ions-and-cofactors)). Treat both as part of the force field's data contract: they belong to the package resource tree and will be installed wherever `pip` places `HyresBuilder`, so always access them through `importlib.resources` rather than relative paths.

Sources: [utils.py](HyresBuilder/utils.py#L114-L143), [Metabolome.py](HyresBuilder/Metabolome.py#L1-L4)

## Extending the Bundle with New Molecule Classes

Adding a new molecule class follows a **four-point integration contract**, each point corresponding to one consumer of the bundle: (1) add a `top_<name>.inp`/`param_<name>.inp` pair to `forcefield/`; (2) register a branch in `load_ff()` so the pair is resource-resolvable; (3) append the pair to the `CharmmParameterSet(...)` merge call in the relevant setup function so `createSystem` sees its parameters; and (4) call `gen.read_topology(...)` on the new topology in `GenPsf` so psfgen can generate PSFs for it — plus a residue-name classification entry in `get_type` and a segment prefix in the counts table if your class forms its own segments. The AGs and Metabolite models demonstrate the completed pattern end-to-end: they appear in `load_ff`, in `setup()`'s merged parameter set, in `genpsf()`'s topology stack, and in the segment-ID conventions table.

The architecture's `modification` hook (accepted by every top-level builder and forwarded through `setup()`) is the sanctioned escape hatch when your extension needs forces beyond what parameter files can express — it receives the `System` after built-in forces are registered but before the scaffold `NonbondedForce` is removed. For a worked treatment of that hook, continue to [Extensibility & Modification Hooks](29-extensibility-and-modification-hooks).

Sources: [utils.py](HyresBuilder/utils.py#L323-L329), [GenPsf.py](HyresBuilder/GenPsf.py#L424-L444), [FFs.py](HyresBuilder/FFs.py#L60-L66)

## Where to Go Next

A logical progression from here: see these files in action during [PSF Generation & Segment IDs](12-psf-generation-and-segment-ids), then study how their numeric content is consumed and partially replaced in [Custom OpenMM Force Construction](14-custom-openmm-force-construction) and [System Setup Pipeline](19-system-setup-pipeline). For model-specific parameter physics, continue with [RNA Stacking & Base Pairing Potentials](16-rna-stacking-and-base-pairing-potentials), [G-Quadruplex Force Field Extension](17-g-quadruplex-force-field-extension), and the electrostatics treatment in [Debye-Hückel Electrostatics & Solution Conditions](15-debye-huckel-electrostatics-and-solution-conditions).
