

The PDB-to-XML System Builder is the entry stage of the pre-simulation pipeline: it transforms raw all-atom PDB structures into the coarse-grained `galamost_xml` format that the PYGAMD engine consumes. The entire conversion is orchestrated by a single class — `XMLGenerator` in `pygamd_v_me_50_meal/simulate_creation/xml_generator.py` — which performs parsing, per-molecule classification, model-specific coarse-graining, optional domain decoration (elastic networks, rigid bodies, typed domains), multi-molecule merging, and even code generation of a ready-to-run simulation script. This page explains the builder's architecture, the intermediate-file strategy, the coarse-graining models, and the XML topology schema, so you can extend the converter or debug a failed conversion.

Sources: [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L13-L121), [\_\_main\_\_.py](/pygamd_v_me_50_meal/__main__.py#L318-L324)

## Pipeline at a Glance

The builder follows a two-phase "staging" architecture rather than converting each molecule in one pass. Phase 1 (`pdb2xml`) parses the PDB and writes a lightweight *intermediate log file* per molecule. Phase 2 dispatches each log file to a model-specific coarse-grainer that produces a per-molecule XML in a staging directory, and a final merge step (`merge_xml`) reindexes all topology indices into one system file. This separation means the class-detection heuristics run on complete residue lists, and per-molecule topology writers never need to know global atom offsets.

```mermaid
flowchart TD
    A[Input: system.pdb] --> B{.pdb extension valid?}
    B -- no --> B2[ValueError]
    B -- yes --> C[pdb2xml: parse ATOM records<br/>strip H, OC2, OXT<br/>split molecules on TER]
    C --> D[log/molXX_log.xml<br/>intermediate per molecule]
    D --> E{Classify by residue names}
    E -- standard AA --> F[pro_log2xml<br/>1 bead/residue]
    E -- DA/DT/DC/DG --> G{dna_model}
    G -- 3SPN --> H[dna_log2xml_3SPN<br/>3 beads/nt]
    G -- 2BeadMittal --> I[dna_log2xml_2BeadMittal<br/>2 beads/nt]
    E -- A/C/G/U --> J[rna_log2xml_3SPN<br/>3 beads/nt]
    F --> K[xml/ staging dir<br/>per-molecule XML]
    H --> K
    I --> K
    J --> K
    K --> L[merge_xml<br/>reindex bonds/angles/dihedrals<br/>auto-size box]
    L --> M[system.xml<br/>galamost_xml v1.3]
    L --> N[optional: generate_pygamd_run_file<br/>run_system.py]
```

Sources: [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L124-L291), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L294-L391)

## Triggering the Builder from the CLI

The builder is exposed through the `vssk50` command line interface via the `-pdb2xml` flag. The CLI collects all conversion options — box size, elastic-network domains, rigid-body domains, domain typing, DNA model, and run-file generation — and passes them straight into the `XMLGenerator` constructor before exiting, since conversion and simulation are deliberately separate pipeline stages.

| CLI Flag | Type | Default | Role in the builder |
|---|---|---|---|
| `-pdb2xml` | path/file | required | PDB file to convert; if `-p` omitted, the parent directory is inferred |
| `-box_size` | float | 100.0 | Initial box edge (nm); final box is recomputed during merge |
| `-add_enm_bond` | str | None | Domain list like `159-522,523-600` for elastic-network bonds |
| `-add_rigid_body` | str | None | Domain list for rigid-body `body` assignments |
| `-add_domain` | flag | False | Append `D` suffix to particle types inside domains |
| `-dna_model` | str | "unset" | `"1"` → 3SPN, `"2"` → 2BeadMittal |
| `-gen_run_file` | flag | False | Emit a runnable PYGAMD script `run_<system>.py` |

Sources: [\_\_main\_\_.py](/pygamd_v_me_50_meal/__main__.py#L97-L113), [\_\_main\_\_.py](/pygamd_v_me_50_meal/__main__.py#L318-L324)

## Constructor Contract and Configuration Injection

The `XMLGenerator.__init__` method acts as a configuration hub. It validates the `.pdb` extension, normalizes the `path`/`filename` pair (inferring the working directory if `-p` was omitted), and builds the two lookup tables that govern all coarse-graining: `pro_res_map`, which maps three-letter residue codes to their one-letter particle type plus the expected heavy-atom count, and `mass_dict_atom`, which maps element symbols to atomic masses for mass-weighted bead placement. Boolean flags for ENM bonds, rigid bodies, and domain typing are parsed from comma-separated `"start-end"` strings here, so the downstream methods only ever see ready-to-use domain lists.

Sources: [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L13-L108), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L53-L58)

> [!TIP]
> The constructor calls `pdb2xml()` and `merge_xml()` *inside* `__init__` — instantiating `XMLGenerator` is the whole conversion, there is no separate `.convert()` step. When embedding the builder in scripts, remember that interactive `input()` prompts (model selection, run-file question) can raise `EOFError` in non-interactive shells; pass `gen_run_file=True/False` explicitly and pre-select `-dna_model` to make conversions fully headless.

## Phase 1: PDB Parsing and Molecule Classification

Parsing uses fixed-column PDB slicing (`line[6:11]`, `line[12:16]`, `line[30:38]`, ...) per the PDB specification rather than whitespace splitting, which correctly handles fixed-width coordinate fields. Hydrogens and terminal oxygen atoms (`OC2`, `OXT`) are filtered out at parse time because they will not exist in the coarse-grained representation. Molecules are delimited by `TER` records; if none are found, the constructor raises `ValueError`. Each molecule's sequence (unique residue names in order) and its atoms' per-residue positions are serialized into `log/molXX_log.xml`, an intentionally minimal intermediate that decouples parsing from coarse-graining.

Molecule class detection then runs a priority-ordered keyword scan over each molecule's sequence: standard amino acids mark `pro`, `DA/DT/DC/DG/DU` mark `dna`, and bare `A/C/G/U` mark `rna`. The detected class of the *first* protein or DNA molecule triggers a one-time interactive prompt for the force-field model (HPS vs. Mpipi for proteins, 3SPN vs. Mittal 2-bead for DNA), which is then reused for all subsequent molecules of that class.

| Detection keyword | Assigned class | Model prompt | Dispatcher |
|---|---|---|---|
| Any of `pro_res_map` keys (ALA, ARG, ...) | `pro` | HPS (1) / Mpipi (2) | `pro_log2xml` |
| `DA`, `DT`, `DC`, `DG`, `DU` | `dna` | 3SPN (1) / 2BeadMittal (2) | `dna_log2xml_3SPN` / `dna_log2xml_2BeadMittal` |
| `A`, `C`, `G`, `U` | `rna` | 3SPN (1) / CAVADOS-RNA (2, not provided) | `rna_log2xml_3SPN` |

Sources: [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L129-L149), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L163-L226), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L181-L207)

## Phase 2: Coarse-Graining Models

All four coarse-grainers share one geometric principle: each bead is the **mass-weighted center of mass** of the atoms it aggregates, computed from `mass_dict_atom`, then scaled by `/10` to convert Ångströms to the nanometer unit system PYGAMD expects. What differs between models is the bead *granularity* — how many beads per residue or nucleotide — and the topology elements (bonds, angles, dihedrals) generated to enforce structure.

| Model | Granularity | Bead types | Topology emitted | Line evidence |
|---|---|---|---|---|
| Protein (HPS/Mpipi) | 1 bead per residue | 20 one-letter codes (+`D`-suffixed domain types) | `B-B` chain bonds; charges | L463–L576 |
| DNA 3SPN | 3 beads per nucleotide | `Ph`, `Su`, `Ab/Tb/Gb/Cb` | `S-*`, `S5-P`, `S3-P` bonds; 3 angle types; 4 dihedral types | L579–L718 |
| DNA 2BeadMittal | 2 beads per nucleotide | `PhSu` backbone, base | `PhSu-*`, `PhSu-PhSu` bonds; `P-P-P` angles | L721–L830 |
| RNA 3SPN | 3 beads per nucleotide | `Ph`, `Su`, `Arb/Urb/Grb/Crb` | Same bond family as DNA 3SPN | L833–L978 |

The protein charge block is where the HPS/Mpipi distinction becomes physical: both models carry unit charge `q = sqrt(138.935 / 74.19)` in reduced units, but Mpipi scales all formal charges by 0.75, and histidine is treated differently — HPS applies a Henderson–Hasselbalch fraction `1/(1 + 10^(7.4−6))` (pH 7.4, pKa 6) while Mpipi assigns a fixed 0.375. Uncharged residues receive zero. DNA and RNA models place `-q` on every phosphate bead and zero elsewhere.

```mermaid
classDiagram
    class XMLGenerator {
        +path, filename, box_size
        +pro_res_map, mass_dict_atom
        +protein_model, dna_model, rna_model
        +pdb2xml()
        +merge_xml()
        +pro_log2xml(file)
        +dna_log2xml_3SPN(file)
        +dna_log2xml_2BeadMittal(file)
        +rna_log2xml_3SPN(file)
        +add_enm_bond(file, start, end)
        +pro_add_domain(file, start, end)
        +generate_pygamd_run_file()
    }
    class XMLConverter {
        +residue_name_mapping
        +xml2pdb()
        +extract_position_and_type()
    }
    class XMLFile["galamost_xml v1.3"] {
        +configuration[box, position, image, mass, type, bond, angle, dihedral, charge, molecule, body]
    }
    XMLGenerator --> XMLFile : writes
    XMLConverter --> XMLFile : reads back
```

Sources: [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L479-L490), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L533-L556), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L648-L659), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L655)

## Domain Decoration: ENM Bonds, Rigid Bodies, and Typed Domains

For protein molecules, three optional decorations can be applied after the base conversion, all addressed by 1-based residue ranges. **Elastic network bonds** (`add_enm_bond`) scan all residue pairs `i, j` with `j ≥ i + 3` within the domain and create a bond wherever the native distance falls in `[0.4, 0.9]` nm; each bond gets a harmonic parameter written not into the XML but into a side-car script `<system>_enm_bond.py` containing `bondforce_pro.setParams('C12-C15', 500, 0.61)` lines that the generated run file later `eval`s. **Rigid bodies** rewrite the `<body>` column, assigning sequential integer body IDs to domain residues and `-1` to free particles. **Domain typing** (`pro_add_domain`) appends a `D` character to the `<type>` of residues in the range (e.g., `A` → `AD`), letting the force field treat folded domains as a chemically distinct species.

These decorations are chained file-wise: the ENM method reads `molXX_log.xml` (or `molXX_log_enm.xml` for the second domain onward) and writes the `_enm.xml` variant, then domain typing consumes that file, so the staging directory acts as an explicit transformation chain you can inspect mid-pipeline if a conversion misbehaves.

Sources: [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L394-L443), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L445-L460), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L228-L277), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L565-L574)

## Phase 3: Merging and Box Auto-Sizing

`merge_xml` promotes staged per-molecule files into one system file. For a single molecule it simply relocates the file (renaming to `_enm.xml` if elastic bonds were added). For multi-molecule systems it constructs the `galamost_xml` skeleton, accumulates `natoms`, and — critically — **reindexes every bond, angle, and dihedral** by adding the running atom offset `cur_natoms`, so molecule 2's bond `(0, 1)` becomes a global bond. Duplicate tags from successive molecules are appended and their `num` attributes summed. The simulation box is not taken from the user's `-box_size` at this stage: the merge recomputes it as `max(x_max, y_max, z_max)` rounded up to the nearest multiple of 5, guaranteeing the initially-constructed system always fits inside the periodic box regardless of the PDB's original coordinates.

Sources: [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L294-L391), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L334-L345)

> [!TIP]
> The output `<molecule>` column is hardcoded to all zeros per molecule during per-molecule writing (xml_generator.py L559-L562), meaning molecule identity in multi-molecule systems is currently conveyed by atom-ordering conventions rather than distinct molecule IDs — downstream analysis instead recovers molecule boundaries from the `Data` singleton's `mol_class_dict` (path-derived counts and lengths). If you modify the builder to support heterogeneous chain lengths, this is the coupling point to check first.

## Output Schema: The galamost_xml Format

Every converted system is a `galamost_xml version="1.3"` document whose `<configuration>` carries eleven typed columns, each with a `num` attribute. Column ordering matters because the per-molecule writers and the merge step both rely on tag names rather than positions.

| Tag | Content | Written by |
|---|---|---|
| `box` | `lx/ly/lz` in nm, auto-sized at merge | `merge_xml` |
| `position` | Bead COM coordinates (nm), `%17.10f` format | all `*_log2xml_*` |
| `image` | PBC image counters, initialized to `0 0 0` | all `*_log2xml_*` |
| `mass` | Bead mass (sum of constituent atomic masses) | all `*_log2xml_*` |
| `type` | Particle type string (amino-acid letter, `Ph`/`Su`/bases, `D`-suffixed) | all `*_log2xml_*` |
| `bond` / `angle` / `dihedral` | Typed connectivity with global indices | per-model topology blocks |
| `charge` | Reduced-unit partial charges | per-model charge block |
| `molecule` | Molecule grouping (zeros) | all `*_log2xml_*` |
| `body` | Rigid-body ID or `-1` | `pro_log2xml` only |

Sources: [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L492-L576), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L683-L716)

## Code Generation: The Companion Run File

Beyond the XML, the builder can emit `run_<system>.py` — a complete, executable PYGAMD script tailored to the system just built. The generator writes line-by-line Python source that: reads the XML via `gala.XMLReader`, configures a neighbor list (with angle/dihedral exclusions and a `Ph`-`Ph` pair cutoff extension when DNA is present), loads the AHDH force field from a generated `ahdh_DNA.force_field` file (assembling σ and λ parameters from the constants module, including the 20 `D`-suffixed domain variants), sets up `BondForceHarmonic` with `B-B` (k=8033.28, r₀=0.38) plus the eval'd ENM parameter script, chooses `LangevinNVTRigid`/`LangevinNVT` splitting based on rigid bodies, applies per-residue γ friction coefficients, and schedules the run. Notably, the presence of ENM bonds switches the schedule into a *relaxation protocol*: 100k steps at dt=0.0002, 100k at dt=0.001, then 15M at dt=0.02 — a gentle annealing to equilibrate the newly added network without exploding bonded forces.

Sources: [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L981-L1001), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L1042-L1101), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L1116-L1158)

## The Reverse Path: XML Back to PDB

The sibling class `XMLConverter` in the same package closes the loop: it parses a `galamost_xml` file's `position` and `type` columns and writes standards-compliant PDB `ATOM` records, converting nm back to Å (×10). It exists to feed coarse-grained snapshots into all-atom tools — e.g., as reference structures for the GROMACS bridge — and chunks output at 26 chains per file (the PDB chain-ID alphabet), looping chain letters `A`–`Z` and resetting serial numbers past PDB field limits (99,999 atoms, 9,999 residues). Phosphate/sugar/base beads keep their symbolic names; protein beads are renamed `CA` with their one-letter type mapped back to three-letter residue codes.

Sources: [xml_converter.py](/pygamd_v_me_50_meal/simulate_creation/xml_converter.py#L8-L31), [xml_converter.py](/pygamd_v_me_50_meal/simulate_creation/xml_converter.py#L57-L131)

## Design Patterns Worth Noting

Three structural choices define the builder's character, and each carries a trade-off you should weigh when extending it.

| Pattern | Where | Benefit | Cost |
|---|---|---|---|
| Staging directories (`log/`, `xml/`) | `pdb2xml` → converters → `merge_xml` | Decouples parsing from coarse-graining; each stage debuggable | Transient disk I/O; directories are `rmtree`d on re-run |
| Side-car parameter script (`*_enm_bond.py`) | `add_enm_bond` | ENM bond list can be huge without bloating XML; params versioned with system | Run file must `eval` generated code at runtime |
| Constructor-driven execution | `XMLGenerator.__init__` | Single call performs everything; CLI maps 1:1 to constructor args | Not resumable; interactive `input()` blocks headless use unless flags pre-supplied |

Sources: [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L153-L161), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L419-L437), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L111-L121)

## Where This Fits in the Pipeline

The XML produced here is the contract between system building and everything downstream: the generated run script consumes it directly through `XMLReader`, the PYGAMD runner executes it, and the entire post-simulation analysis suite recovers system structure from path-naming conventions that mirror the builder's input. To continue through the pipeline in order, study how the force fields interpret the bead types you just emitted in [Coarse-Grained Force Field Models](7-coarse-grained-force-field-models), then how domain decoration is exploited at runtime in [Elastic Network and Rigid Bodies](8-elastic-network-and-rigid-bodies), and finally how the generated `run_*.py` is executed in [PYGAMD Simulation Runner](9-pygamd-simulation-runner). For a hands-on end-to-end example including a PDB conversion step, see [First Simulation Walkthrough](4-first-simulation-walkthrough), and for the all-atom counterpart that accepts the round-tripped PDB output, see [GROMACS All-Atom Simulation Bridge](17-gromacs-all-atom-simulation-bridge).
