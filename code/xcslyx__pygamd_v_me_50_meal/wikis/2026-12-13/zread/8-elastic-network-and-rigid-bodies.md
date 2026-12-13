

This page documents the two internal structural-constraint mechanisms of the `XMLGenerator` system builder: the **elastic network model (ENM)**, which stabilizes folded protein domains with native-contact harmonic bonds, and **rigid bodies**, which freeze designated domains as single integratable units. Both are decided during PDB-to-XML conversion and are encoded as XML fields that downstream PYGAMD runtime integrators consume. This page sits between the general conversion machinery described in [PDB-to-XML System Builder](6-pdb-to-xml-system-builder) and the force field context in [Coarse-Grained Force Field Models](7-coarse-grained-force-field-models); the execution side of what is generated here is covered in [PYGAMD Simulation Runner](9-pygamd-simulation-runner).

Sources: [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L13-L26), [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L13-L27)

## Architectural Position in the System-Building Pipeline

Both mechanisms originate as constructor parameters of `XMLGenerator` — `add_enm_bond` and `add_rigid_body` — which accept domain ranges in `"start-end,start-end"` residue-index format (1-based). The orchestration loop in `pdb2xml()` branches per protein molecule: if `add_rigid_body` is active the molecule follows the rigid-body path, otherwise it can follow the ENM path (with interactive prompts as fallback when flags were not supplied programmatically). The two strategies are therefore **mutually exclusive per molecule**: the `else` branch that applies `add_enm_bond` is only reached when `add_rigid_body` is false.

```mermaid
flowchart TD
    A["PDB structure file"] --> B["XMLGenerator.__init__"]
    B --> C{"Domain strategy?"}
    C -->|add_rigid_body| D["pro_log2xml writes<br/>&lt;body&gt; index per domain"]
    C -->|add_enm_bond| E["add_enm_bond<br/>native-contact harmonic bonds"]
    C -->|neither| F["plain flexible chain<br/>B-B bonds only"]
    D --> G["pro_add_domain<br/>'D'-suffix particle types"]
    E --> H["*_enm_bond.py<br/>setParams command script"]
    E --> G
    D --> I["name.xml"]
    E --> J["name_enm.xml"]
    F --> I
    I --> K["generate_pygamd_run_file /<br/>SingleProteinSimulation"]
    J --> K
    H -->|eval at runtime| K
    K --> L["BondForceHarmonic +<br/>LangevinNVT / LangevinNVTRigid"]
```

Sources: [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L64-L85), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L228-L291)

## Elastic Network Model: Construction Algorithm

The core algorithm in `add_enm_bond()` performs an all-pairs scan over residues within a domain `[start, end]` using a double loop where `j` starts at `i + 3`. A bond is emitted only when the Euclidean distance between the mass-weighted residue centers satisfies `0.4 ≤ distance ≤ 0.9` (coordinates are stored in nm after the Å→nm division during residue COM computation). This criterion is the classic ENM heuristic: skipping sequence separations of 1–2 avoids re-constraining pairs already covered by chain bonds and angles, while the 4–9 Å window captures native tertiary contacts. Each qualifying pair is written into the `<bond>` element with a unique type name `C{i+1}-C{j+1}`, and the bond counter attribute is updated in place.

| Parameter | Value | Meaning |
|---|---|---|
| Sequence separation | `j ≥ i + 3` | Excludes pairs already constrained by chain bonds/angles |
| Distance window | 0.4 – 0.9 nm | Native-contact detection range on coarse-grained centers |
| Bond type naming | `C{i+1}-C{j+1}` | Unique harmonic bond type per pair |
| Spring constant | `k = 500` | Hardcoded reduced-unit stiffness |
| Rest length `r0` | Measured distance | Bonds are at equilibrium in the input conformation |

Sources: [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L394-L442), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L479-L490)

## Generated Artifacts: Side Script and Relaxation Schedule

ENM force parameters deliberately live **outside the XML**: for every ENM bond, a line `bondforce_pro.setParams('C..-C..', 500, r0)` is appended to a companion script named `{pdb}_enm_bond.py` in the system directory (appended across multiple domains, created fresh per system). When `generate_pygamd_run_file()` builds the runnable script, it inlines this file by emitting a loop that `eval`s each line, registering all ENM bond types on a single `BondForceHarmonic` instance alongside the uniform backbone `B-B` bond (`k=8033.28, r0=0.38`). Because stiff ENM springs make large timesteps unstable, the generated script also switches to a staged relaxation schedule instead of the default single 1e9-step run.

| Phase | Timestep | Steps | Purpose |
|---|---|---|---|
| Initial | 0.0002 | 100,000 | Relax stiff ENM network from PDB geometry |
| Intermediate | 0.001 | 100,000 | Gradual equilibration |
| Production | 0.02 | 15,000,000 | Standard coarse-grained dynamics |

> [!TIP]
> The ENM parameter script is a real coupling point between build-time and run-time: the auto-generated `run_*.py` evals `{name}_enm_bond.py` automatically, but `SingleProteinSimulation` only registers the backbone `B-B` bond type. If you consume an `*_enm.xml` through the programmatic runner, you must execute the `setParams` lines from the side script yourself, or every ENM bond type will lack force parameters at runtime.

Sources: [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L419-L441), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L997-L1001), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L1093-L1101), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L1151-L1158)

## Rigid Bodies: XML Encoding

Rigid bodies require no extra bonds at all — they are encoded purely in the `<body>` field of the protein XML written by `pro_log2xml()`. Every particle defaults to body id `-1` (fully flexible); each domain listed in `rigid_domain_list` is stamped with a sequential 0-based body index (`rigid_body_index` increments per domain), so a configuration like `"159-522,523-600"` yields body `0` for residues 159–522 and body `1` for residues 523–600, with everything else remaining `-1`. Nucleic acid writers (`dna_log2xml_3SPN`, `2BeadMittal`, RNA) always emit `-1` for all particles, so rigid bodies are a protein-only feature in this codebase.

| Residue range | `<body>` value | Dynamical treatment |
|---|---|---|
| 1–158 | -1 | Flexible, LangevinNVT |
| 159–522 | 0 | Rigid unit #0 |
| 523–600 | 1 | Rigid unit #1 |
| 601–N | -1 | Flexible, LangevinNVT |

Sources: [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L564-L574), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L677-L681)

## Rigid Body Integration at Runtime

At runtime the body index field drives a **thermostat split**: all particles belonging to a body (id ≥ 0) are grouped into a `ParticleSet(all_info, "body")` integrated by `LangevinNVTRigid`, which propagates them as rigid units, while all remaining particles form a `"non_body"` group integrated by a standard `LangevinNVT`. The non-rigid thermostat additionally applies per-residue translational friction coefficients (`setGamma`) drawn from a hardcoded 20-residue table, so flexible-tail damping is sequence-specific. This split is implemented identically in both consumption paths — the code generated by `generate_pygamd_run_file()` and the hand-written `SingleProteinSimulation.run_simulation()`, which reads the `add_rigid_body` attribute off its `XMLGenerator` instance to select the branch.

```mermaid
flowchart LR
    XML["galamost_xml<br/>&lt;body&gt; field"] -->|"id ≥ 0"| R1["ParticleSet 'body'"]
    XML -->|"id = -1"| R2["ParticleSet 'non_body'"]
    R1 --> T1["LangevinNVTRigid"]
    R2 --> T2["LangevinNVT<br/>+ per-residue gamma"]
    T1 --> APP["gala.Application"]
    T2 --> APP
    APP --> D["XMLDump setOutputBody(True)"]
```

Sources: [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L1105-L1123), [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L45-L62), [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L74-L82)

## Domain Particle Typing: The 'D' Suffix Bridge

An orthogonal feature available under both strategies is `pro_add_domain()`, which rewrites the `<type>` field by appending a `D` suffix to every amino acid letter inside a domain (e.g. `A` → `AD`). This gives each domain its own particle species, and the force-field writer responds by emitting the full 40-parameter table — 20 standard residues plus 20 `*D` domain variants — into `ahdh_DNA.force_field` when ENM is active (versus only the first 20 standard entries otherwise). This mechanism is what allows short-range interaction parameters (σ, λ) to differ between domain-internal and solvent-exposed residues.

Sources: [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L445-L460), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L1082-L1091)

## ENM vs Rigid Bodies: Choosing a Strategy

Both mechanisms constrain folded domains, but they encode fundamentally different physics and produce different artifacts. ENM preserves internal fluctuations via thousands of harmonic restraints and is the correct choice when domain breathing matters; rigid bodies eliminate internal degrees of freedom entirely, which is cheaper and appropriate when a domain's internal structure is irrelevant. The mutual exclusivity at the orchestration level means the choice is per-molecule, not per-system.

| Dimension | Elastic Network (`add_enm_bond`) | Rigid Body (`add_rigid_body`) |
|---|---|---|
| XML encoding | Extra `<bond>` entries, typed `C_i-C_j` | `<body>` integer field only |
| Parameters | Side script `{name}_enm_bond.py`, k=500 | None (geometry-frozen) |
| Internal fluctuations | Preserved (harmonic) | Eliminated |
| Integrator impact | Single LangevinNVT, staged dt ramp | Split LangevinNVTRigid + LangevinNVT |
| Output filename | `{name}_enm.xml` | `{name}.xml` |
| Pair criterion | Distance 0.4–0.9 nm, sep ≥ 3 | Residue range declaration |
| DNA/RNA support | Protein molecules only | All `-1` (not supported) |

Sources: [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L228-L277), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L305-L313)

## Usage Reference

The programmatic interface is the `XMLGenerator` constructor; omitting `add_enm_bond`/`add_rigid_body` triggers interactive prompts instead. Note that the flags are **consumed after the first protein molecule is processed** (reset to `False` inside the loop), so constructor-supplied domain lists apply to the first protein encountered in a multi-molecule PDB; subsequent protein molecules re-prompt. For the ENM path the first domain is applied to `mol00_log.xml` and each subsequent domain chains onto the accumulated `mol00_log_enm.xml`, so ordering of the comma-separated ranges is meaningful.

```python
# ENM path — generates {name}_enm.xml plus {name}_enm_bond.py
xml = XMLGenerator(path="sysdir", filename="protein.pdb",
                   add_enm_bond="159-522,523-600",
                   add_domain=True, gen_run_file=True)

# Rigid-body path via the simulation runner
sim = SingleProteinSimulation(protein_name="FUS",
                              protein_pdb_file="FUS.pdb")
sim.run_simulation(dt=0.02, temperature=310, r_cut=4.0)
```

| Constructor parameter | Type | Effect |
|---|---|---|
| `add_enm_bond` | `"start-end,..."` | Build elastic network on listed domains |
| `add_rigid_body` | `"start-end,..."` | Stamp sequential body indices on listed domains |
| `add_domain` | bool | Append `D` suffix to domain particle types |
| `box_size` | float | Cubic simulation box edge (default 100) |
| `gen_run_file` | bool | Emit ready-to-run `run_{name}.py` without prompting |
| (return) `get_output_file_name()` | method | Final XML filename (`*_enm.xml` if ENM was applied) |

Sources: [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L13-L88), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L254-L277), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L1161-L1163), [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L13-L27)

## Suggested Reading Progression

For the full conversion context that surrounds these two mechanisms, continue with [PDB-to-XML System Builder](6-pdb-to-xml-system-builder) and the interaction models these constraints feed into in [Coarse-Grained Force Field Models](7-coarse-grained-force-field-models). To understand how the generated run scripts execute on GPU, proceed to [PYGAMD Simulation Runner](9-pygamd-simulation-runner), and for the parameters referenced by the `*D` domain types see [Amino Acid Constants and Parameter Reference](18-amino-acid-constants-and-parameter-reference).