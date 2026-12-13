

This page dissects the execution layer of `pygamd_v_me_50_meal`: how a coarse-grained system, once serialized to XML, is loaded into the PYGAMD (gala) engine, wired with neighbor lists and force fields, integrated under a Langevin thermostat, and driven to produce trajectory dumps. The repo exposes three convergent execution paths — a programmatic API (`SingleProteinSimulation`), code-generated run scripts, and hand-written scripts (e.g., `Protein_RNA_run.py`) — all targeting the same GPU runtime.

## Three Execution Paths into the gala Runtime

Every simulation in this repository ultimately reduces to the same gala call chain: `XMLReader → PerformConfig → AllInfo → Application → (add methods) → app.run(n)`. What differs is *who* assembles that chain. The repo ships three assembly strategies: the `SingleProteinSimulation` class encapsulating a single-protein AHDH protocol; `XMLGenerator.generate_pygamd_run_file()`, which emits a standalone Python script at build time; and hand-authored scripts like `Protein_RNA_run.py` for protein–RNA systems using the WF+DH potential. All three import the engine from the `poetry` namespace (`cu_gala`, `force_field_gala`, `_options`), which is the installed PYGAMD distribution declared in `pyproject.toml`.

```mermaid
flowchart TB
    subgraph Inputs["Pre-built artifacts"]
        XML["*.xml system file<br/>(from PDB-to-XML pipeline)"]
        FF["force field file<br/>(ahdh / new.force_field)"]
    end

    subgraph Path1["Path 1 — API"]
        SPS["SingleProteinSimulation<br/>(simulation_runner/single_protein.py)"]
    end
    subgraph Path2["Path 2 — Generated script"]
        GEN["run_&lt;name&gt;.py<br/>(XMLGenerator code emission)"]
    end
    subgraph Path3["Path 3 — Hand-written"]
        RAW["Protein_RNA_run.py<br/>(WF-DH protein-RNA)"]
    end

    subgraph Gala["poetry namespace (PYGAMD runtime)"]
        XR["XMLReader"]
        PC["PerformConfig(_options.gpu)"]
        AI["AllInfo"]
        APP["Application"]
        FG["force_field_gala<br/>(AHDHForce / WFDHForce)"]
    end

    XML --> XR
    SPS --> XR & PC
    GEN --> XR & PC
    RAW --> XR & PC
    XR --> AI --> APP
    PC --> AI
    FF --> FG --> APP
    APP --> OUT["data.log + particles.*.xml trajectory"]
```

| Path | Entry point | Non-bonded potential | Best for |
|---|---|---|---|
| Programmatic API | `SingleProteinSimulation(protein_name, ..., _gpu_id=0).run_simulation()` | `AHDHForce` (Ashbaugh–Hatch + Debye–Hückel) | Repeatable single-protein runs inside Python workflows |
| Generated script | `run_<pdb_stem>.py` emitted next to the XML | `AHDHForce` (with `dna=True` when DNA present) | Self-contained, user-editable run artifacts after PDB conversion |
| Hand-written script | `Protein_RNA_run.py` | `WFDHForce` with pairwise matrix `new.force_field` | Protein–RNA / custom multi-component systems |

Sources: [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L1-L99), [Protein_RNA_run.py](pygamd_v_me_50_meal/Protein_RNA_run.py#L5-L11), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L981-L1158), [pyproject.toml](pyproject.toml#L20-L24)

## SingleProteinSimulation: The Programmatic Runner API

The constructor of `SingleProteinSimulation` performs all setup eagerly; `run_simulation()` only mounts the dynamics. If a `protein_pdb_file` is supplied, the constructor instantiates `XMLGenerator(self.path, protein_pdb_file, gen_run_file=False)` — reusing the system builder *without* triggering script emission — captures the XML output name via `get_output_file_name()`, and latches the builder's `add_rigid_body` decision into `self.add_rigid_body`. The working directory is derived deterministically as `f"1{protein_name}"`. When no PDB is given, the runner falls back to `{protein_name}.xml` in that directory, meaning you can point the class at any pre-built XML. Independently of the system source, `gen_force_field_file()` writes the AHDH parameter file into the working directory, and the constructor caches `gala.XMLReader` and `gala.PerformConfig(_options.gpu)` handles for later use.

```mermaid
sequenceDiagram
    participant U as Caller
    participant SPS as SingleProteinSimulation
    participant XG as XMLGenerator
    participant FS as Filesystem
    participant G as gala (poetry)

    U->>SPS: __init__(protein_name, protein_pdb_file)
    SPS->>XG: XMLGenerator(path, pdb, gen_run_file=False)
    XG-->>SPS: output XML name + add_rigid_body flag
    SPS->>FS: gen_force_field_file() → ahdh.force_field
    SPS->>G: XMLReader(filename), PerformConfig(_options.gpu)
    U->>SPS: run_simulation(dt=0.02, T=310, r_cut=4.0)
    SPS->>G: AllInfo, Application, NeighborList
    SPS->>G: AHDHForce + BondForceHarmonic
    SPS->>G: LangevinNVT / LangevinNVTRigid (rigid-body branch)
    SPS->>G: Sort, ZeroMomentum, DumpInfo, XMLDump
    SPS->>G: app.run(500,000)
    G-->>FS: data.log + particles.*.xml
```

Note the division of responsibilities: `__init__` owns I/O and system resolution; `run_simulation` owns physics and output cadence. This makes the class safe to instantiate once and run multiple times with different `dt`, `temperature`, or `r_cut` — although each call re-enters `os.chdir(self.path)`, so all relative paths inside the run resolve into the numbered working directory.

Sources: [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L15-L36), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L1161-L1162)

## Runtime Assembly: Neighbor Lists, Forces, and Integrators

`run_simulation()` builds the engine graph in a strict order that mirrors gala's dependency requirements. First, a `NeighborList(all_info, r_cut, r_cut/10)` is created with a buffer equal to one-tenth the cutoff, then decorated with exclusions: bonded pairs are excluded globally (`exclusion(["bond"]`), followed by `addExclusionsFromBonds()`, `addExclusionsFromAngles()`, and `addExclusionsFromDihedrals()` — critical because the AHDH non-bonded interaction would otherwise double-count 1–2, 1–3, and 1–4 intra-chain contacts already handled by bonds, angles, and dihedrals. Next, the two force terms are attached: `AHDHForce` (short-range hydrophobic/repulsive + electrostatics via `ShortRangeEpsilon=0.8368`, `debye_length=0.794`, reading `ahdh.force_field`) and `BondForceHarmonic` with parameters `('B-B', 8033.28, 0.38)` — a stiff harmonic bond, k≈8033 kJ/mol/nm² at equilibrium 0.38 nm.

| Component | gala class | Key parameters | Purpose |
|---|---|---|---|
| Neighbor search | `NeighborList` | `r_cut=4.0`, buffer `r_cut/10` | Pair enumeration with 1–2/1–3/1–4 exclusions |
| Non-bonded | `AHDHForce` | ε_short=0.8368, λ_D=0.794, `ahdh.force_field` | Ashbaugh–Hatch + Debye–Hückel electrostatics |
| Bonded | `BondForceHarmonic` | type `B-B`, k=8033.28, r₀=0.38 | Backbone bonds for the 1-bead-per-residue chain |
| Thermostat (default) | `LangevinNVT` | T (reduced), seed 12345, group `all` | NVT Langevin dynamics on all particles |
| Thermostat (rigid branch) | `LangevinNVTRigid` + `LangevinNVT` | groups `body` / `non_body` | Separate integration of rigid domains vs. free beads |
| Bookkeeping | `Sort` (500), `ZeroMomentum` (2000) | periods in steps | Memory coalescing; net-momentum removal |
| Diagnostics | `DumpInfo` → `data.log` | period 1000 | Thermo logging via `ComputeInfo` |
| Trajectory | `XMLDump` → `particles` | period 500 | Full dump: bonds, angles, dihedrals, velocities, mass, charge, body |

The rigid-body branch deserves attention: when `self.add_rigid_body` is true (decided upstream by the XML builder), integration splits into two thermostats — `LangevinNVTRigid` over the `body` group and `LangevinNVT` over `non_body` — both seeded identically (12345) for reproducibility. These group names are particle *types* embedded in the XML by the rigid-body construction stage; the runner assumes they exist and will fail to integrate correctly if the XML was built without rigid types.

> [!TIP]
> The rigid/non-rigid group split is a runtime contract, not a runner feature: `ParticleSet(all_info, 'body')` only works because the XML builder stamped `body`/`non_body` particle types into the system. When combining this runner with custom XMLs, verify the type names match before changing the branching logic.

Sources: [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L37-L99), [Elastic Network and Rigid Bodies](8-elastic-network-and-rigid-bodies)

## The poetry Binding Layer and GPU Selection

All three execution paths import the engine as `from poetry import cu_gala as gala`, `from poetry import force_field_gala`, and `from poetry import _options`. The local `pygamd_analysis/poetry/` directory ships only `.pyi` type stubs (`cu_gala.pyi`, `molgen.pyi`) for IDE support; the actual runtime comes from the `pygamd` dependency declared in `pyproject.toml`, whose modules are installed under the `poetry` package name. GPU selection is centralized: `PerformConfig(_options.gpu)` reads the device index from PYGAMD's `_options` module at configuration time, so there is exactly one place where the CUDA device is pinned for a run. Note that `SingleProteinSimulation.__init__` accepts a `_gpu_id` parameter but the cached `PerformConfig` uses `_options.gpu` — the constructor argument is currently declarative rather than functional, so device control flows through the `_options` mechanism (see also [GPU-Accelerated Parallel Computing with PyTorch](15-gpu-accelerated-parallel-computing-with-pytorch) for how the same device strategy underpins the analysis stack).

The import block also encodes a hard platform constraint: a missing `poetry` import raises `"Please run this script on Linux system with PYGAMD installed."` — the runner is not portable to hosts lacking the gala CUDA build, unlike the pure-Python analysis modules.

Sources: [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L3-L8), [Protein_RNA_run.py](pygamd_v_me_50_meal/Protein_RNA_run.py#L5-L7), [cu_gala.pyi](pygamd_v_me_50_meal/pygamd_analysis/poetry/cu_gala.pyi#L1-L4), [pyproject.toml](pyproject.toml#L20-L24)

## Force Field Parameter Files at Runtime

Both potentials consume text parameter files resolved at force-construction time, not Python dicts — the file path is a constructor argument. The single-protein path generates `ahdh.force_field` on the fly via `SingleProteinSimulation.gen_force_field_file()`: a hardcoded `ahdh_params` dictionary (20 standard amino acids, plus `*D` domain variants and `Ph/Su/Ab/Gb/Cb/Tb` DNA bead entries) is serialized as an `<ah_params>` block of `type sigma lambda` rows, writing only the first 20 (standard amino acid) rows. The protein–RNA path instead points `WFDHForce` at the committed `new.force_field`, a full pairwise matrix (`<wf_params>` header) enumerating interactions across ~40+ bead types with per-pair strength and size parameters — including the `*0`-suffixed second-chain variants that distinguish interacting chain copies.

| Aspect | `ahdh.force_field` (generated) | `new.force_field` (committed) |
|---|---|---|
| Potential | `AHDHForce` | `WFDHForce` |
| Scope | One-body σ/λ per amino acid type | Full i×j pairwise matrix |
| Source | Hardcoded dict in `gen_force_field_file()` | Repository file, hand-maintained |
| Extra entries present | `*D` domains, DNA beads (truncated out) | `*0` chain-copy variants |
| Electrostatics | Debye length passed in code (0.794) | Debye length passed in code (`kappaD`) |
| Closing tag | `<ah_params>` only (no `</ah_params>`) | `<wf_params>` header |

> [!TIP]
> The parameter table is duplicated between `SingleProteinSimulation.gen_force_field_file()` and `XMLGenerator.generate_pygamd_run_file()` (which pulls σ/λ from `constants.py` instead of a literal dict). If you recalibrate amino-acid parameters, update `constants.py` and the hardcoded dict in sync — the runner silently writes stale λ values otherwise.

Sources: [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L101-L132), [new.force_field](pygamd_v_me_50_meal/new.force_field#L1-L10), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L1042-L1091), [Protein_RNA_run.py](pygamd_v_me_50_meal/Protein_RNA_run.py#L35-L37)

## Reduced Units and Thermodynamic Conversion

The runner performs its unit bookkeeping explicitly in code, and each path encodes the same reduced-unit convention: length in nm (Å/10), energy in kJ/mol. Temperature enters as `T_reduced = T[K] × R / 1000` — `SingleProteinSimulation` uses `scipy.constants.R` while the scripts inline `8.3143` — yielding ≈2.577 at 310 K. The Debye screening parameter is computed from salt concentration as `kappaD = 13.603 × √((50/c) × (T/300))`, anchored so that κ_D = 13.603 nm⁻¹ corresponds to 50 mM NaCl at 300 K; the short-range hydrophobic strength derives from ε = 0.26 kcal/mol = 1088.6 J/mol, normalized by the 1000 J/mol energy unit.

| Quantity | Code expression | Physical anchor |
|---|---|---|
| Reduced temperature | `T * gas_constant / 1000.0` | k_BT at 310 K ≈ 2.577 kJ/mol |
| Inverse Debye length | `13.603 * sqrt((50.0/concent) * (Temperature/300.0))` | 13.603 nm⁻¹ ↔ 50 mM NaCl, 300 K |
| Interaction ε | `0.26 * 4184.0 / 1000.0` | 0.26 kcal/mol in reduced units |
| Bond stiffness | `8033.28` (reduced) | kJ/mol/nm² harmonic constant |
| Length scale | `lenscale = 10.0 Å` | defines nm-length unit |

Because `run_simulation()` converts temperature internally, callers pass Kelvin (e.g., `temperature=310`) — but if you bypass the class and write scripts directly (Path 2/3), you must apply the `× R / 1000` conversion yourself, as `generate_pygamd_run_file()` and `Protein_RNA_run.py` both do.

Sources: [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L57-L60), [Protein_RNA_run.py](pygamd_v_me_50_meal/Protein_RNA_run.py#L15-L27), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L1004-L1026)

## Staged Run Protocols: Time-Step Relaxation Strategies

None of the three paths integrate at a single time step from t=0. Coarse-grained chains with stiff bonds (k=8033) and freshly placed coordinates need gradual `dt` escalation to survive initialization. The protocols differ by system complexity: `SingleProteinSimulation` runs a fixed 500,000 steps at `dt=0.02` (assuming the input structure is already equilibrated); `Protein_RNA_run.py` demonstrates the classic three-stage warm-up — 10⁶ steps at dt=10⁻⁴, 10⁶ at dt=10⁻³, then 10⁸ at dt=0.02 via `app.setDt()`; and the generated script switches to a three-stage *structural relaxation* protocol only when elastic-network bonds are present (10⁵ steps at dt=2×10⁻⁴, 10⁵ at dt=10⁻³, 1.5×10⁷ at dt=0.02), otherwise running a single 10⁹-step production leg.

| Path | Stages | Production length | Trigger |
|---|---|---|---|
| `SingleProteinSimulation.run_simulation()` | 1 (dt=0.02) | 5×10⁵ steps | Always |
| Generated script, no ENM | 1 (dt=0.02) | 10⁹ steps | Default |
| Generated script, ENM bonds | 3 (dt: 2×10⁻⁴ → 10⁻³ → 0.02) | 1.5×10⁷ steps | `add_enm_bond` domains present |
| `Protein_RNA_run.py` | 3 (dt: 10⁻⁴ → 10⁻³ → 0.02) | 10⁸ steps | Hand-written warm-up |

The `app.setDt()` call mid-run is the gala-native mechanism for stage transitions — `Application` remains alive across `run()` calls, so neighbor lists, forces, and integrators persist while only the integrator step size changes. When ENM bonds exist, the generated script additionally re-executes the ENM bond definitions by reading `{name}_enm_bond.py` and `eval()`-ing each line, re-attaching the network before dynamics proceed.

Sources: [Protein_RNA_run.py](pygamd_v_me_50_meal/Protein_RNA_run.py#L86-L95), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L1151-L1158), [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L99)

## CLI Integration: Script Generation as a First-Class Output

The runner connects to the CLI through the `-gen_run_file` flag: `vssk50 -pdb2xml protein.pdb -gen_run_file` converts the PDB and emits `run_protein.py` into the system directory, while omitting the flag triggers an interactive y/n prompt (skipped gracefully on `EOFError` for non-interactive contexts). The generated script is system-aware in ways the fixed API class is not: it appends `addExclusionsFromAngles()`/`addExclusionsFromDihedrals()` and a `setRCutPair("Ph", "Ph", kappaD × 4.0 / lenscale)` override only when DNA is detected, raises the neighbor-list exclusion coverage for DNA topology, writes `ahdh_DNA.force_field` with the correct row window (40 rows with ENM, 20 without, plus DNA bead rows), applies per-residue Langevin friction coefficients γ from a 20-residue dictionary in the rigid-body branch, and emits `dna=True` into the `AHDHForce` constructor. This makes the generated script the most complete reference implementation of the runner logic in the repository — worth reading even if you drive simulations through the API class.

Sources: [__main__.py](pygamd_v_me_50_meal/__main__.py#L318-L324), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L1031-L1040), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L1080-L1123)

## Customizing the Runner: What Each Path Lets You Touch

Modifications fall into three tiers of invasiveness. Parameters you can change through the public API: `dt`, `temperature` (Kelvin), `r_cut` in `run_simulation()`, and the target XML via `protein_name`/`protein_pdb_file`. Parameters requiring source edits but shared semantics: output periods (`XMLDump` at 500 steps is dense — raise it for long production runs), the rigid-body seed, and `ShortRangeEpsilon`/`debye_length`. Parameters requiring the generated-script path: salt concentration (only the code-emission and hand-written paths parameterize `concent` into κ_D), DNA-aware neighbor-list exclusions, and per-residue friction γ. For post-run consumption of the `particles.*.xml` dumps, the natural continuation is the analysis stack — begin with [System Naming and Topology Convention](10-system-naming-and-topology-convention) to understand how output directories map to molecule identities before running any calculator.

Sources: [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L36-L95), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L1116-L1121)

## Where to Go Next

The runner sits at the pivot of the pipeline: upstream, [PDB-to-XML System Builder](6-pdb-to-xml-system-builder) produces the XML contract this page's `XMLReader` consumes, while [Elastic Network and Rigid Bodies](8-elastic-network-and-rigid-bodies) explains the `body`/`non_body` typing that drives the integrator branching. The physical content of AHDH/WF potentials is expanded in [Coarse-Grained Force Field Models](7-coarse-grained-force-field-models), and the PyTorch device strategy shared with the runtime is covered in [GPU-Accelerated Parallel Computing with PyTorch](15-gpu-accelerated-parallel-computing-with-pytorch). Downstream, trajectory dumps feed directly into [Coordinate Extraction and PBC Handling](11-coordinate-extraction-and-pbc-handlining) and the metric suites in [Rg, RMSD, RMSF Metrics](12-rg-rmsd-rmsf-metrics).
