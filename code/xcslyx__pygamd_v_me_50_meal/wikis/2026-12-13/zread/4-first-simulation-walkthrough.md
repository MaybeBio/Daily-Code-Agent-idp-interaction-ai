

This walkthrough takes you from a single PDB structure to a completed coarse-grained molecular dynamics trajectory — and your first quantitative analysis — in three stages. By the end, you will have (1) converted an all-atom PDB into a PYGAMD-ready XML system, (2) run a Langevin NVT simulation on the GPU, and (3) computed the radius of gyration (Rg) from your trajectory. Every command shown here is backed by the actual code in this repository, so what you read is exactly what executes.

```mermaid
flowchart LR
    A["PDB file"] --> B["XMLGenerator<br/>PDB to XML conversion"]
    B --> C["system.xml"]
    B --> D["ahdh.force_field"]
    B --> E["generated run script"]
    C --> F["PYGAMD simulation<br/>Langevin NVT on GPU"]
    D --> F
    E --> F
    F --> G["particles.*.xml<br/>trajectory snapshots"]
    G --> H["CoordinatesProcessor<br/>flag -xyz"]
    H --> I["chain_xyz_unwrapping/"]
    I --> J["Rg / RMSD / RMSF<br/>flags -rg -rmsd -rmsf"]
    J --> K["draw_log/<br/>plots and data"]
```

Sources: [__main__.py](/pygamd_v_me_50_meal/__main__.py#L318-L324), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L16-L110), [single_protein.py](/pygamd_v_me_50_meal/simulation_runner/single_protein.py#L29-L99)

## Prerequisites and Launching the CLI

The package is operated through a command-line interface defined in `__main__.py`. The Chinese entry point is command `v50` and the English entry point is `v50_en`; both print a version banner and run a background update check before parsing arguments. You can verify your installation at any time with the `-v/--version` flag, which reports the package version from `pygamd_v_me_50_meal.__version__`.

Sources: [__main__.py](/pygamd_v_me_50_meal/__main__.py#L41-L69), [__main__.py](/pygamd_v_me_50_meal/__main__.py#L91-L97)

Before starting, prepare a **system directory** (a folder that will hold everything the simulation produces) and an **all-atom PDB file** placed inside it. Stage 2 requires Linux with PYGAMD installed, because the simulation core is imported from the `poetry` module (`cu_gala`) and will raise a descriptive `ImportError` on other platforms. For a full enumeration of every CLI flag, see [CLI Command Reference](3-cli-command-reference); the table below covers only what you need for your first run.

| CLI flag | Purpose | Default |
|---|---|---|
| `-p` | System directory path | inferred or required by tools |
| `-pdb2xml` | PDB file to convert (path or filename combined with `-p`) | none |
| `-box_size` | Simulation box edge for PDB→XML conversion | 100.0 nm |
| `-add_enm_bond` | Elastic network domain list, e.g. `159-522,523-600` | none |
| `-add_rigid_body` | Rigid body domain list, same format | none |
| `-gen_run_file` | Also generate a ready-to-run PYGAMD script | off (interactive prompt) |
| `-xyz` | Extract coordinates after a simulation | off |

Sources: [__main__.py](/pygamd_v_me_50_meal/__main__.py#L126-L199), [single_protein.py](/pygamd_v_me_50_meal/simulation_runner/single_protein.py#L8-L10)

## Stage 1: Build Your System from a PDB File

Run the conversion with a single command. The `XMLGenerator` class is instantiated directly from the CLI dispatch block, receiving your path, the PDB filename, the box size, and any optional structural flags you set:

```bash
v50_en -p /path/to/system -pdb2xml my_protein.pdb -box_size 100 -gen_run_file
```

Sources: [__main__.py](/pygamd_v_me_50_meal/__main__.py#L318-L324)

Construction begins with validation: the input filename **must end in `.pdb`**, otherwise a `ValueError` stops everything immediately. The parser then reads the PDB line by line, splitting molecules at `TER` records, and deliberately strips hydrogens plus terminal oxygen atoms (`OC2`, `OXT`) — these are irrelevant once each residue collapses into a single coarse-grained bead. The generator classifies each molecule as protein, DNA, or RNA by scanning residue names against known dictionaries (`ALA→A`, `DA/DT/DC/DG` for DNA, `A/C/G/U` for RNA).

Sources: [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L21-L56), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L112-L145)

### What Happens: From All-Atom to One-Bead-per-Residue

The heart of Stage 1 is `pro_log2xml`, which reduces every residue to one particle using a **mass-weighted center of mass**, then writes a complete `galamost_xml` configuration containing position, image, mass, type, bond, charge, molecule, and body sections. The comparison below shows exactly what transforms:

| Before: PDB (all-atom) | After: XML (coarse-grained) |
|---|---|
| 11 `ATOM` lines for one ARG residue | One bead of type `R` |
| Atomic coordinates in Ångströms | Mass-weighted center of mass in nm (÷10) |
| Element masses scattered across atoms | Total residue mass in a single `<mass>` entry |
| Covalent geometry implicit in residue | Explicit `B-B` harmonic bond to the previous bead |
| Charge distribution over atoms | Model-based charge: ±q (HPS) or ±0.75q (Mpipi) |

Sources: [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L460-L545)

Because a first build involves modeling choices, the generator asks a short series of **interactive questions** when the corresponding CLI flags were not supplied. Supplying flags like `-add_rigid_body` pre-answers these prompts, which is essential for scripted workflows:

| Prompt | Trigger | Valid answers | Effect |
|---|---|---|---|
| Protein model: 1. HPS / 2. Mpipi | protein detected, no model given | `1` or `2` | Sets charge magnitudes (HPS full ±q; Mpipi scaled) |
| DNA model: 1. 3SPN / 2. Mittal 2 Beads | DNA detected | `1` or `2` | 3 phosphate/sugar/base beads vs 2 beads per nucleotide |
| RNA model | RNA detected | `1` or `2` | 3SPN (CAVADOS-RNA listed as not provided) |
| Rigid body? y/n | protein, no `-add_rigid_body` | `y` + domain range `159-522` | Domain becomes one rigid unit (`<body>` IDs) |
| Elastic network? y/n | protein, no rigid body | `y` + domain ranges | ENM bonds created for distances 0.4–0.9 nm |
| Generate run file? | `gen_run_file` unset | `y`/`n` | Writes a complete PYGAMD script |

Sources: [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L104-L107), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L224-L260)

### Output Files You Will See

When conversion finishes, `merge_xml` consolidates per-molecule XMLs into one file, rounding the box size up to the nearest multiple of 5 nm based on the largest coordinate extent. If an elastic network was added, the output is named `my_protein_enm.xml` instead of `my_protein.xml`; the final name is retrievable programmatically via `get_output_file_name()`. The force-field file `ahdh.force_field` is written alongside, containing per-residue sigma and hydrophobicity (lambda) parameters for the standard 20 amino acids.

Sources: [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L238-L252), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L1162-L1163), [single_protein.py](/pygamd_v_me_50_meal/simulation_runner/single_protein.py#L101-L133)

> [!TIP]
> The generated run script embeds a **staged timestep ramp**: 100,000 steps at the initial small dt, 100,000 at dt=0.001, then 15,000,000 steps at dt=0.02 for ENM systems (plain chains instead get one `app.run(int(1e9))` call). This ramp relaxes the initial structure gently before production dynamics — do not "optimize" it away on your first run.

## Stage 2: Run the Simulation

You have three paths to launch dynamics, and understanding their relationship is the key insight of this section. The **generated run script** (from `-gen_run_file`), the **`SingleProteinSimulation` class**, and the **reference script** `Protein_RNA_run.py` all follow the identical PYGAMD pattern: read XML → build `AllInfo` → add forces and methods to an `Application` → run. The reference script is the best teaching artifact because it is fully explicit.

Sources: [Protein_RNA_run.py](/pygamd_v_me_50_meal/Protein_RNA_run.py#L7-L13), [single_protein.py](/pygamd_v_me_50_meal/simulation_runner/single_protein.py#L29-L32)

### Annotated Reference Script

`Protein_RNA_run.py` loads a trajectory snapshot (`particles.0102000000.xml` — the number encodes the output timestep), then assembles the physical model. The salt-dependent Debye length `kappaD` is computed from concentration and temperature, and energies are expressed in reduced units where the length scale is 1 nm and the energy scale is 1 kJ/mol:

```python
filename = "particles.0102000000.xml"
build_method = gala.XMLReader(filename)          # load system
app = gala.Application(all_info, dt)             # dt = 0.0001 initially

rcut = 4.0
neighbor_list = gala.NeighborList(all_info, rcut, 0.4)   # rcut, buffer
neighbor_list.addExclusionsFromBonds()                    # bonded pairs excluded

ahdh = force_field_gala.WFDHForce(all_info, neighbor_list, rcut,
                  debye_length, "new.force_field")        # electrostatics + short-range

bondforce_pro = gala.BondForceHarmonic(all_info)
bondforce_pro.setParams(i, 8033.28, 0.38)                 # k, r0 for every bond type

bd = gala.LangevinNVT(all_info, nbgroup, T, 12345)        # NVT thermostat, seed 12345
xml = gala.XMLDump(all_info, 'particles')
xml.setPeriod(int(1e6))                                   # snapshot every 1e6 steps
```

Sources: [Protein_RNA_run.py](/pygamd_v_me_50_meal/Protein_RNA_run.py#L7-L48), [Protein_RNA_run.py](/pygamd_v_me_50_meal/Protein_RNA_run.py#L65-L88)

### The Simulation Recipe, Component by Component

Every force and integrator method must be registered with `app.add(...)` — forgetting one is the most common beginner error. This table decodes each component in `SingleProteinSimulation.run_simulation`, which uses the same physics as the generated script:

| Component | Code call | Parameters | Physical role |
|---|---|---|---|
| System load | `gala.AllInfo(XMLReader, PerformConfig)` | XML file, GPU id | Topology + initial coordinates |
| Neighbor list | `gala.NeighborList` | rcut=4.0, buffer=rcut/10 | Pair search with bonded/angle/dihedral exclusions |
| Nonbonded force | `force_field_gala.AHDHForce` | ShortRangeEpsilon=0.8368, debye_length=0.794 | Ashbaugh–Hatch + Debye–Hückel interactions |
| Connectivity | `gala.BondForceHarmonic` | type `B-B`, k=8033.28, r0=0.38 | Harmonic backbone bonds |
| Thermostat | `gala.LangevinNVT` | T × R/1000 (310 K → reduced), seed 12345 | Constant-temperature dynamics |
| Rigid domains | `gala.LangevinNVTRigid` | `body` particle group | Folded domains move as rigid units |
| Housekeeping | `Sort`(500), `ZeroMomentum`(2000), `DumpInfo`(1000) | periods in steps | Performance, momentum control, `data.log` |
| Trajectory | `gala.XMLDump` | period 5e5 (generated) / 5e2 (class API) | Snapshots with bond/velocity/mass/charge/body |

Sources: [single_protein.py](/pygamd_v_me_50_meal/simulation_runner/single_protein.py#L34-L96), [Protein_RNA_run.py](/pygamd_v_me_50_meal/Protein_RNA_run.py#L15-L40)

Note the branching inside `run_simulation`: if `add_rigid_body` is true (propagated automatically from your Stage 1 choices through `get_output_file_name()` and the `add_rigid_body` attribute), the script creates **two** particle groups — `body` integrated by `LangevinNVTRigid` and `non_body` by `LangevinNVT` — instead of a single `all` group. This is why rigid-body decisions must be made at build time, not run time.

Sources: [single_protein.py](/pygamd_v_me_50_meal/simulation_runner/single_protein.py#L12-L19), [single_protein.py](/pygamd_v_me_50_meal/simulation_runner/single_protein.py#L58-L70)

The reference script then executes its signature three-stage schedule. Each `app.run` continues from where the previous one stopped, so the system experiences gradually increasing integration steps — a numerical stability strategy for starting from a possibly strained PDB-derived structure:

| Stage | dt | Steps | Purpose |
|---|---|---|---|
| 1 | 0.0001 | 1,000,000 | Gentle relaxation of initial structure |
| 2 | 0.001 | 1,000,000 | Intermediate equilibration |
| 3 | 0.02 | 100,000,000 | Production dynamics |

Sources: [Protein_RNA_run.py](/pygamd_v_me_50_meal/Protein_RNA_run.py#L96-L105)

> [!TIP]
> The canonical model here is the **AHDH (Ashbaugh–Hatch + Debye–Hückel) protein model** — a standard for biomolecular condensate simulations. The per-residue lambda parameters written into `ahdh.force_field` encode amino-acid hydrophobicity, and you can inspect them in [Amino Acid Constants and Parameter Reference](18-amino-acid-constants-and-parameter-reference).

## Stage 3: Your First Analysis

After the run finishes, your system directory contains trajectory snapshots (`particles.*.xml`) and a `data.log` thermodynamics file. Before any metric calculation, one prerequisite step is mandatory: **coordinate extraction** with `-xyz`, which unwraps periodic boundary conditions and writes per-chain data into `chain_xyz_unwrapping/`. The Rg calculator reads exclusively from that directory, so skipping `-xyz` makes every downstream tool fail.

Sources: [__main__.py](/pygamd_v_me_50_meal/__main__.py#L326-L337), [rg_calculator.py](/pygamd_v_me_50_meal/pygamd_analysis/rg_calculator.py#L17-L24)

### The Naming Convention That Drives Everything

Here is the one rule that surprises most newcomers: **your system directory name is parsed as topology metadata**. The `Data` singleton splits the folder name on `+`, then applies the regex `(\d+)([a-zA-Z\d]+)(?:-(\d+))?` to each segment, reading `40A-256+20B-512` as "40 molecules of type A with 256 residues, plus 20 molecules of type B with 512 residues." A folder named simply `simulation1` will crash with `Path name is not valid.`

Sources: [data.py](/pygamd_v_me_50_meal/data.py#L31-L47), [data.py](/pygamd_v_me_50_meal/data.py#L60)

This convention extends to known molecule types: `Data` maintains a built-in `length_dict` (cGAS: 522, MED1: 627, fuslcd: 162, Na/Cl: 1, and so on), so `40cGAS` works even without an explicit length — but an unknown type triggers an interactive prompt asking for the length. Total particle count is then computed as Σ(count × length) and reported at startup.

Sources: [data.py](/pygamd_v_me_50_meal/data.py#L6-L14), [data.py](/pygamd_v_me_50_meal/data.py#L41-L53)

### Computing Rg: The Interactive Flow

With coordinates extracted, launch Rg analysis. The calculator is deliberately interactive for beginners — three prompts guide you through equilibration cutoff, molecule selection, and optional domain restriction:

```mermaid
flowchart TD
    A["v50_en -p 1myProtein-100 -xyz"] --> B["Data parses folder name<br/>1 molecule, type myProtein, length 100"]
    B --> C["CoordinatesProcessor<br/>unwraps PBC to chain_xyz_unwrapping/"]
    C --> D["v50_en -p 1myProtein-100 -rg"]
    D --> E["Prompt 1: equilibration cutoff<br/>e.g. 1000,2000 or Enter for all"]
    E --> F["Prompt 2: molecule numbers<br/>e.g. 1"]
    F --> G["Prompt 3: optional domain<br/>e.g. 159-522 or Enter for full chain"]
    G --> H["RgCalculator<br/>mass-weighted gyration radius"]
    H --> I["draw_log/ outputs<br/>plots and time series"]
```

Sources: [rg_calculator.py](/pygamd_v_me_50_meal/pygamd_analysis/rg_calculator.py#L26-L47), [__main__.py](/pygamd_v_me_50_meal/__main__.py#L358-L360)

The Rg formula is mass-weighted: it computes the center of mass, then the root-mean-square distance of all beads from it, weighted by per-residue mass read from the system's sequence file. Setting `-rg_mass False` switches every bead to uniform mass, and a domain range like `159-522` restricts the calculation to a folded core — a powerful way to separate domain stability from chain-level expansion.

Sources: [rg_calculator.py](/pygamd_v_me_50_meal/pygamd_analysis/rg_calculator.py#L49-L73), [__main__.py](/pygamd_v_me_50_meal/__main__.py#L172-L174)

RMSD and RMSF follow the same pattern but require a reference structure via `-ref /path/to/reference.xml` (typically your Stage 1 output XML). All three metrics write their plots and data into the `draw_log/` subdirectory.

Sources: [__main__.py](/pygamd_v_me_50_meal/__main__.py#L361-L366), [rg_calculator.py](/pygamd_v_me_50_meal/pygamd_analysis/rg_calculator.py#L17-L21)

## Troubleshooting Your First Run

| Symptom | Root cause | Fix |
|---|---|---|
| `ValueError: 文件格式错误，请提供 PDB 文件！` | Filename does not end in `.pdb` | Point `-pdb2xml` at a valid `.pdb` file |
| `PDB 文件中未找到分子结构` | No `ATOM`/`TER` records parsed | Re-export the PDB with `TER` separators between chains |
| `Please run this script on Linux system with PYGAMD installed` | `poetry.cu_gala` import failed | Stage 2 needs Linux + PYGAMD + GPU; Stage 1 and 3 work elsewhere |
| `Path name is not valid.` | Directory name violates `NType-Length` convention | Rename folder, e.g. `1myProtein-100` |
| Rg error: length of domain_sequence ≠ chain_xyz | Domain range mismatches actual chain length | Check residue count, or run `-get_seq` to inspect the sequence file |
| Missing force field file at runtime | Skipped `-gen_run_file` / force-field generation | Re-run Stage 1 with `-gen_run_file`, or use `SingleProteinSimulation` |
| Box overlaps for large systems | `-box_size` default of 100 nm too small | Increase `-box_size` for multi-chain condensates |

Sources: [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L21-L56), [single_protein.py](/pygamd_v_me_50_meal/simulation_runner/single_protein.py#L1-L10), [data.py](/pygamd_v_me_50_meal/data.py#L60), [rg_calculator.py](/pygamd_v_me_50_meal/pygamd_analysis/rg_calculator.py#L55-L57)

## Where to Go Next

You have now completed the full build → simulate → analyze loop. The natural progression deepens each stage you just touched:

- Understand the machinery behind Stage 1 in [PDB-to-XML System Builder](6-pdb-to-xml-system-builder) and the physics you just ran in [Coarse-Grained Force Field Models](7-coarse-grained-force-field-models)
- Exploit Stage 1's structural options in [Elastic Network and Rigid Bodies](8-elastic-network-and-rigid-bodies), then master Stage 2's integration details in [PYGAMD Simulation Runner](9-pygamd-simulation-runner)
- Go deeper on Stage 3 with [Coordinate Extraction and PBC Handling](11-coordinate-extraction-and-pbc-handling) and [Rg, RMSD, RMSF Metrics](12-rg-rmsd-rmsf-metrics)
- Prefer conversation over commands? Launch `v50_en -agent` to drive the entire pipeline through a natural-language LLM agent, covered in [LLM Agent with Semantic Kernel](16-llm-agent-with-semantic-kernel)

For a map of how all these modules fit together at the code level, continue to [Architecture Overview](5-architecture-overview).