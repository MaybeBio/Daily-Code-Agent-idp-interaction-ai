

Every analysis tool in this repository — from MSD to contact maps to bond-length statistics — decodes your simulation system the same way: by reading a name. The **system naming convention** is a compact grammar embedded in your working directory's name that tells the toolkit how many molecules of each type exist and how long each one is. The **topology convention** defines how bonds, angles, and dihedrals are recorded inside XML trajectory files and how they are grouped by type name. This page explains both conventions end-to-end so that you can name systems correctly, predict how particles will be indexed, and interpret topology analysis outputs.

The single source of truth for all of this is a small singleton class called `Data`. Understanding it first makes everything else fall into place.

Sources: [data.py](pygamd_v_me_50_meal/data.py#L1-L70), [agent/agent.py](pygamd_v_me_50_meal/agent/agent.py#L66-L73)

## The `Data` Singleton: One Name, One Registry

`Data` is implemented as a **singleton** — no matter how many times you construct it during a session, every module receives the *same* registry object, parsed once from the path. This guarantees that `MSDCalculator`, `ContactMapCalculator`, and `BondAnalysys` all agree on molecule counts, lengths, and index ranges without re-parsing anything.

```python
class Data:
    _instance = None
    mol_class_dict = {}
    length_dict = {...}
    system_name = ""

    def __new__(cls, *args, **kwargs):
        if cls._instance is None:
            cls._instance = super(Data, cls).__new__(cls)
        return cls._instance
```

When you instantiate `Data(path)`, the system name is extracted as the **last segment of the directory path**. That name is then parsed into the registry. If the name cannot be parsed, construction fails immediately with a `ValueError` — a deliberate fail-fast design so bad names never reach the calculators.

Sources: [data.py](pygamd_v_me_50_meal/data.py#L18-L34), [data.py](pygamd_v_me_50_meal/data.py#L66-L70)

> [!TIP]
> Because `Data` is a singleton, if you rename a directory (e.g., change molecule counts) *during* a long interactive session, old `Data` instances will still hold the previous registry. Restart the session so the singleton re-parses the new name.

## The System Name Grammar

The system name follows the pattern **`Count-Type_Length`**, with multiple molecule species joined by `+`. The analysis agent enforces this rule and rejects non-conforming names, giving `40A-256+20B-512` as its canonical example. Concretely:

| Component | Meaning | Example (`20MED1-627+50Na-1`) |
|---|---|---|
| `Count` | Number of copies of this molecule | `20` |
| `Type` | Molecule type name (letters/digits) | `MED1` |
| `Length` | Chain length in coarse-grained beads (optional) | `627` |
| `+` | Separator between molecule species | joins `MED1` and `Na` entries |

Parsing is done with one regular expression applied after splitting on `+`:

```python
name = name.split("_")[0]                       # drop the label suffix
match = re.findall(r'(\d+)([a-zA-Z\d]+)(?:-(\d+))?', name)
```

Each match yields `(count, type, optional_length)`. The text before the first underscore acts as a human-readable label and is discarded; everything after must match the grammar. This is why `Data` can reconstruct the entire molecular composition of a system from a directory name alone — no configuration file is needed.

Sources: [data.py](pygamd_v_me_50_meal/data.py#L36-L38), [agent/agent.py](pygamd_v_me_50_meal/agent/agent.py#L70-L73)

## The Molecule Registry: `mol_class_dict` and `length_dict`

The parsed name populates two structures. The primary one is `mol_class_dict`, whose format is documented in the source as:

> `{分子类型: [分子个数, 分子长度, [起始索引, 终止索引]]}` — i.e., `{type: [count, length, [start_index, end_index]]}`

The index range spans the global particle positions occupied by that species (explained in the next section). When a species' length is omitted from the name, `Data` consults a **built-in length table** of well-known systems; unknown types trigger an interactive prompt asking you to supply the length:

| Known Type | Predefined Length | Known Type | Predefined Length |
|---|---|---|---|
| `cGAS` / `hcGAS` | 522 | `fuslcd` | 162 |
| `mcGAS` | 507 | `MED1` | 627 |
| `Ga` / `Gb` / `Gaw` / `Gbw` | 466 | `Na` | 1 |
| `FC` | 528 | `Cl` | 1 |

Two convenience views are generated for interactive use: `mol_class_list` (types in declaration order) and `molecules` (a numbered menu string like `1: MED1`). Calculators that ask you to "select molecules 1,2" map those numbers through `mol_class_list` — so **the numbering follows the order species appear in the system name**, starting from 1. The total particle count is then printed as `Σ (count × length)` per species.

Sources: [data.py](pygamd_v_me_50_meal/data.py#L9-L15), [data.py](pygamd_v_me_50_meal/data.py#L40-L51), [data.py](pygamd_v_me_50_meal/data.py#L53-L64), [msd_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/msd_calculator.py#L41-L51)

## Global Particle Indexing: Sequential Blocks

The naming convention implies a strict **particle ordering convention** used everywhere downstream: particles are stored as consecutive blocks, one block per molecule copy, species in the order they appear in the name.

```mermaid
block-beta
  columns 1
  block:legend["System: 20MED1-627+50Na-1"]
    columns 3
    A["MED1 chain #1\nindices 0–626"]:3
    B["MED1 chain #20\nindices 12,513–13,139"]:3
    C["50 Na ions\nindices 13,140–13,189"]:3
  end
```

This block structure is what `mol_class_dict[type][2] = [start, end]` records. Two important consumers rely on it:

- **Ion removal** scans the stored `[start, end)` ranges of ion species (`Na`, `K`, `Cl`, `Li`) and blanks those rows from every XML element (`position`, `type`, `mass`, …).
- **Chain slicing** during coordinate extraction repeatedly pops the first `length` particles off the flat position list to build per-chain arrays, keyed by molecule type name — producing the nested `{type: [chain_0, chain_1, ...]}` layout saved in `chain_xyz/` files.

If your system name misstates a count or length, the block boundaries shift and every downstream analysis silently misaligns — except the built-in safety check that compares the XML `position num` attribute against the computed `particle_num` and raises an error on mismatch.

Sources: [data.py](pygamd_v_me_50_meal/data.py#L46-L49), [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L116-L145), [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L236-L258), [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L132-L133)

## Derived File and Directory Naming Conventions

The system name doesn't just describe the system — it **names the artifacts** the analysis pipeline produces and consumes. All generated content lives in fixed subdirectories under the system folder:

| Path | Contents | Naming Rule |
|---|---|---|
| `xml/` | Original trajectory frames | moved from system root; valid frames end in `0.xml` |
| `xml_unwrapping/` | PBC-unwrapped frames | `<file>` renamed with `"0.xml" → "0.reimage.xml"` |
| `chain_xyz/` | Per-chain coordinates | dict `{type: [chain, ...]}` serialized per frame |
| `chain_xyz_unwrapping/` | Same, unwrapped | same dict layout |
| `chain_xyz_remove_pbc_condensate/` | Condensate-PBC-corrected chains | same dict layout |
| `xml_unwrapping_remove_ions/` | Unwrapped frames without ions | reimage naming preserved |
| `{system_name}_sequence.txt` | Per-species bead sequences | name = system name + `_sequence.txt` |
| `sys_topol/bond/`, `angle/`, `dihedral/` | Topology statistics per frame | output files keep source frame names |
| `sys_topol/bond_length.txt`, `angle_degree.txt`, `dihedral_degree.txt` | Merged statistics | dict keyed by topology type name |
| `draw_log/` | Plots and MSD outputs | e.g., `draw_msd_{mol_name}.png`, labels `{mol_name}_{mol_idx}` |

Three independent calculators all open the same `{system_name}_sequence.txt` file, confirming this name is a stable contract across the analysis layer.

Sources: [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L262-L267), [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L161-L165), [msd_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/msd_calculator.py#L57-L62), [contact_map_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator.py#L89-L92), [bond_analysys.py](pygamd_v_me_50_meal/pygamd_analysis/molecule_topology_analysys/bond_analysys.py#L14-L20)

## The Sequence File: Bead Types and One-Letter Codes

The sequence file records, per species, the ordered list of bead type names — using the **standard one-letter amino acid code**. Both the builder and the analysis-side extractor share the same 3-letter → 1-letter mapping (`ALA→A`, `ARG→R`, …), including the non-standard protonated histidine `HIE→H`. Nucleic acids use their own tokens: DNA residues `DA/DT/DC/DG/DU`, RNA residues `A/C/G/U`.

The sequence file itself is a Python-dict serialization keyed by molecule type, where each entry is a list of `[bead_type, mass]` pairs. It is produced by slicing the XML `<type>` and `<mass>` elements using — once again — the block convention from `mol_class_dict`:

```python
cur_sequence = [[i, j] for i, j in zip(sequence[:length], mass_list[:length])]
seq_dict[mol] = cur_sequence
sequence = sequence[count * length:]   # consume the block, advance to next species
```

A FASTA-style variant (`>{mol_name}` header + space-separated one-letter codes) exists for the PDB extraction path, used when sequences are captured directly from structure files rather than from generated XML.

Sources: [sequence_extractor.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_extractor.py#L29-L50), [sequence_extractor.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_extractor.py#L53-L68), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L51-L55)

## XML Topology Records: Bond, Angle, Dihedral

Topology data lives inside the `galamost_xml` format produced by the builder (see [PDB-to-XML System Builder](6-pdb-to-xml-system-builder)). Each topology element contains one record per line, and every record begins with a **type name** followed by particle indices:

| Element | Record Format | Example Line |
|---|---|---|
| `<bond>` | `type_name i j` | `bondHC 0 1` |
| `<angle>` | `type_name i j k` | `angleA 0 1 2` |
| `<dihedral>` | `type_name i j k l` | `dihedralB 0 1 2 3` |

`XMLDataExtractor` parses these into dictionaries **keyed by the type name**, merging all records sharing a name into one list — this keyed grouping is exactly what the topology analyzers iterate over. Note that position/topology parsers skip the first line of each element's text block (a header line convention), and the multi-molecule merge step re-indexes particle IDs by adding each prior molecule's atom count, keeping indices globally consistent.

Sources: [xml_data_extractor.py](pygamd_v_me_50_meal/file_processor/xml_data_extractor.py#L23-L35), [xml_data_extractor.py](pygamd_v_me_50_meal/file_processor/xml_data_extractor.py#L37-L60), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L337-L370), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L98)

## Special Type-Name Conventions: ENM Bonds and Domains

Two naming conventions carry structural meaning beyond mere labels:

**Elastic Network bonds** are auto-named `C{residue_i+1}-C{residue_j+1}` — each bond's type name *encodes the two residue numbers it connects*:

```python
bond_type = f'C{i + 1}-C{j + 1}'
bond_elem.text += f"{bond_type} {i} {j}\n"
```

Because the analysis side knows this pattern, `CoordinatesProcessor.remove_enm_bonds_from_xml()` can strip the entire elastic network from trajectories by filtering lines matching the regex `C\d+-C\d+` — a round-trip contract between the builder's naming and the analyzer's parsing.

**Domain particles** get a `D` suffix appended to their bead type when a rigid/domain region is declared (e.g., a bead typed `H` inside a domain becomes `HD`), letting force-field setup and analysis distinguish domain beads from regular ones. The contact-map calculator accepts the same `start-end` residue-range syntax (`159-522,463-600`) to restrict computations to such domains.

Sources: [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L425-L439), [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L76-L86), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L453-L459), [agent/pygamd_analysis.py](pygamd_v_me_50_meal/agent/pygamd_analysis.py#L27-L48)

## How Topology Analysis Consumes the Convention

The `molecule_topology_analysys` package contains three parallel analyzers — `BondAnalysys`, `AngleAnalysys`, `DihedralAnalysys` — all following an identical template, exposed as a single agent tool `analysis_molecular_topology`:

```mermaid
flowchart LR
    A["xml_unwrapping/*.reimage.xml"] --> B["XMLDataExtractor\nextract position + bond/angle/dihedral"]
    B --> C["Group records by\ntype name"]
    C --> D["Per-frame computation\nlength / degree"]
    D --> E["sys_topol/bond|angle|dihedral/\nper-frame results"]
    E --> F["Merge across frames\nkeyed by type name"]
    F --> G["sys_topol/bond_length.txt\nangle_degree.txt\ndihedral_degree.txt"]
```

Each analyzer reads unwrapped XML frames, extracts positions and one topology dictionary, computes a physical quantity per record (Euclidean distance for bonds, the angle for triples, the dihedral for quadruples), writes per-frame results into `sys_topol/<kind>/`, then merges everything into a single `{type_name: [values...]}` text file. Because unwrapped coordinates are required (bond partners may straddle periodic images in wrapped frames), these analyzers read exclusively from `xml_unwrapping/` — the reimage-named directory produced during [Coordinate Extraction and PBC Handling](11-coordinate-extraction-and-pbc-handling). An interactive `START-END` balance-cut prompt lets you exclude pre-equilibration frames by index.

Sources: [bond_analysys.py](pygamd_v_me_50_meal/pygamd_analysis/molecule_topology_analysys/bond_analysys.py#L22-L34), [bond_analysys.py](pygamd_v_me_50_meal/pygamd_analysis/molecule_topology_analysys/bond_analysys.py#L36-L65), [angle_analysys.py](pygamd_v_me_50_meal/pygamd_analysis/molecule_topology_analysys/angle_analysys.py#L20-L69), [dihedral_analysys.py](pygamd_v_me_50_meal/pygamd_analysis/molecule_topology_analysys/dihedral_analysys.py#L20-L69), [agent/pygamd_analysis.py](pygamd_v_me_50_meal/agent/pygamd_analysis.py#L104-L124)

## Concept Map: How Everything Connects

```mermaid
flowchart TD
    DN["Directory name\n'20MED1-627+50Na-1'"] --> D["Data singleton"]
    D --> MCD["mol_class_dict\n{type: [count, length, [start, end]]}"]
    D --> LD["length_dict\npredefined lengths"]
    D --> SN["system_name"]
    MCD --> IDX["Sequential particle blocks"]
    MCD --> SEQ["{system_name}_sequence.txt\n[type, mass] pairs"]
    MCD --> CH["chain_xyz*/ dicts\n{type: [chain, ...]}"]
    MCD --> ION["Ion removal ranges\nNa/K/Cl/Li"]
    XML["XML topology records\ntype_name + indices"] --> XDE["XMLDataExtractor"]
    XDE --> TOPO["Topology analyzers\nbond / angle / dihedral"]
    ENM["ENM bonds\n'C{i+1}-C{j+1}'"] --> RENM["ENM removal\nregex C\\d+-C\\d+"]
    DOM["Domain beads\nsuffix 'D'"] --> CM["Contact map / Rg / RMSD\ndomain='start-end'"]
    SEQ --> MSD["MSD / Contact Map\nsequence lookup"]
```

## Practical Checklist for Correct System Naming

Before running any analysis, verify:

1. **Directory name parses**: `Count-Type_Length+...` per species, `+`-separated, optional label before the first `_`. The LLM agent will reject names like `system1` outright.
2. **Lengths are known**: use the built-in table (`cGAS=522`, `Ga=466`, `MED1=627`, `Na=1`, `Cl=1`, …) or append `-length` explicitly to avoid interactive prompts.
3. **Counts match the trajectory**: the computed `particle_num` must equal the XML `position num` attribute or processing aborts.
4. **Species order is intentional**: it determines molecule numbering (`1:`, `2:`, …) used in every interactive selector and in plot labels.
5. **Topology types are as expected**: ENM bonds follow `C{res_i}-C{res_j}`; domain beads end with `D`; merged `sys_topol/*.txt` files key statistics by these names.

> [!TIP]
> Keep ion species (`Na`, `Cl`) in the system name with `-1` lengths even when you plan to remove them — their index ranges are what makes `remove_ions` able to find and strip them cleanly from every XML element.

## Where to Go Next

With naming and topology conventions in hand, you are ready to see them applied: coordinate extraction and periodic-boundary unwrapping builds directly on the chain-block layout in [Coordinate Extraction and PBC Handling](11-coordinate-extraction-and-pbc-handling); shape metrics per numbered molecule chain are covered in [Rg, RMSD, RMSF Metrics](12-rg-rmsd-rmsf-metrics); condensate-level analyses keyed by molecule combinations (`"1-1,1-3,2-2"`) appear in [Condensate Analyses: Contact Map, Density, Clustering](13-condensate-analyses-contact-map-density-clustering); and the upstream builder that creates these names and topology records is detailed in [PDB-to-XML System Builder](6-pdb-to-xml-system-builder).