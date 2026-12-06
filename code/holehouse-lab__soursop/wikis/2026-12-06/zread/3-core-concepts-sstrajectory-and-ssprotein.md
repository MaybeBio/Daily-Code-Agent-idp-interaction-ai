

Every SOURSOP analysis — from radii of gyration to NMR chemical shifts — flows through two fundamental objects: **SSTrajectory**, the system-level container that loads your simulation data, and **SSProtein**, the chain-level object on which all per-protein science happens. This page explains what each object is, how they relate, and how a typical analysis session uses both. By the end you will know which object owns which job, how protein chains are automatically discovered in your trajectory files, and the single most important indexing convention you must understand before writing any analysis code.

Sources: [sstrajectory.py](soursop/sstrajectory.py#L187-L204), [ssprotein.py](soursop/ssprotein.py#L95-L107)

## The Two-Object Architecture

SOURSOP wraps the well-established [MDTraj](https://mdtraj.org) library rather than reimplementing trajectory I/O. An `SSTrajectory` object holds the *complete* system — protein, solvent, ions, ligands — inside an underlying `mdtraj.Trajectory` accessible as `.traj`. At load time, SOURSOP scans the topology, identifies every protein chain, slices out each chain's atoms, and wraps each slice in its own `SSProtein` object. These live in a list called `proteinTrajectoryList`. The division of labor is strict: `SSTrajectory` answers *system-level* questions (anything spanning multiple chains), while each `SSProtein` answers *chain-level* questions (a single protein in isolation).

Sources: [sstrajectory.py](soursop/sstrajectory.py#L253-L260), [docs/modules/sstrajectory.rst](docs/modules/sstrajectory.rst#L3-L15)

```mermaid
flowchart TB
    subgraph Disk
        XTC["traj.xtc / traj.dcd<br/>(coordinates)"]
        PDB["start.pdb / top.gro<br/>(topology)"]
    end
    subgraph SSTrajectory["SSTrajectory (system level)"]
        TRAJ[".traj : mdtraj.Trajectory<br/>(all atoms, all frames)"]
        LIST["proteinTrajectoryList"]
        SYS["System-level functions<br/>get_overall_radius_of_gyration()<br/>get_interchain_distance_map() ..."]
    end
    subgraph SSProtein["SSProtein (one per protein chain)"]
        P1["proteinTrajectoryList[0]<br/>get_radius_of_gyration()<br/>get_distance_map() ..."]
        P2["proteinTrajectoryList[1]<br/>(second chain, if present)"]
    end
    MD["mdtraj library<br/>(I/O, geometry primitives)"]
    XTC --> MD
    PDB --> MD
    MD --> TRAJ
    TRAJ -->|atom_slice per chain| LIST
    LIST --> P1
    LIST --> P2
    TRAJ --> SYS
```

Because every `SSProtein` is constructed from an atom slice of the same parent trajectory, the two layers stay perfectly synchronized in frame count and time axis — a design that lets SSTrajectory-level inter-chain methods and SSProtein-level single-chain methods be combined freely in one script.

Sources: [sstrajectory.py](soursop/sstrajectory.py#L902-L938), [docs/modules/sstrajectory.rst](docs/modules/sstrajectory.rst#L16-L21)

## Building an SSTrajectory: Two Construction Paths

There are exactly two ways to create an `SSTrajectory`, and the constructor decides between them based on which arguments you supply. Passing both a `trajectory_filename` and a `pdb_filename` reads from disk via MDTraj — the topology file supplies atom connectivity while the trajectory file supplies coordinates for every frame. Alternatively, if you already have a live `mdtraj.Trajectory` in memory (perhaps you applied your own filtering or alignment), pass it as `TRJ=` and SOURSOP uses a *copy* of it directly, avoiding a slow write-to-disk-then-reread round trip.

Sources: [sstrajectory.py](soursop/sstrajectory.py#L229-L235), [sstrajectory.py](soursop/sstrajectory.py#L413-L431)

| Construction path | Arguments | When to use |
|---|---|---|
| Read from disk | `SSTrajectory('traj.xtc', 'start.pdb')` | Standard case — files on disk |
| From existing MDTraj object | `SSTrajectory(TRJ=md_traj_object)` | You already loaded/modified the trajectory in Python |
| Manual protein definition | add `protein_grouping=[[0,1,2],[3,4]]` | Multiple proteins share one chain ID (e.g., >26 chains in CAMPARI output) |
| Custom polymer residues | add `extra_valid_residue_names=['XXX']` | Non-standard residue names in polymer simulations |
| Force whole-molecule failure | add `check_whole_molecules='raise'` | You want an exception instead of a warning on wrapped chains |

Sources: [sstrajectory.py](soursop/sstrajectory.py#L272-L309), [sstrajectory.py](soursop/sstrajectory.py#L315-L345), [sstrajectory.py](soursop/sstrajectory.py#L363-L371)

XTC handling includes a pragmatic convenience for active simulations: if the final frame of an XTC file was only half-written (because the run is still going or died mid-write), SOURSOP reads all complete frames, drops the incomplete one, and emits a `SoursopWarning` — instead of the hard failure plain `md.load` would produce.

Sources: [sstrajectory.py](soursop/sstrajectory.py#L73-L137), [sstrajectory.py](soursop/sstrajectory.py#L274-L280)

## How Proteins Are Discovered Automatically

At construction, SOURSOP cycles through every chain in the topology and checks whether its *first residue* name appears in a built-in list of ~40 recognized protein residue names (all standard amino acids plus common protonation states like `HIE`/`HID`, caps like `ACE`/`NME`, and modified residues). If the first residue qualifies, the entire chain is treated as protein; every qualifying chain's atoms are collected and each chain is cut out with an MDTraj `atom_slice`, producing one self-contained sub-trajectory per protein. Each sub-trajectory is then handed to the `SSProtein` constructor, and the resulting objects populate `proteinTrajectoryList`.

Sources: [sstrajectory.py](soursop/sstrajectory.py#L316-L326), [sstrajectory.py](soursop/sstrajectory.py#L795-L819), [sstrajectory.py](soursop/sstrajectory.py#L824-L938)

```mermaid
flowchart LR
    A["mdtraj.Trajectory<br/>(full system)"] --> B{"Iterate chains"}
    B -->|"first residue in<br/>valid_residue_names"| C["Collect all atoms<br/>of this chain"]
    B -->|"not a protein"| D["Skip chain<br/>(ions, water, ligands)"]
    C --> E["atom_slice →<br/>protein-only sub-trajectory"]
    E --> F["SSProtein(sub-trajectory)"]
    F --> G["Append to<br/>proteinTrajectoryList"]
```

Two refinements control this process. The `explicit_residue_checking=True` flag changes the heuristic from *first-residue-represents-chain* to *check every residue individually* — essential for `.gro` topologies that lump solvent into one giant chain, since otherwise tens of thousands of water molecules would be swept into your protein. Meanwhile, `protein_grouping` bypasses chain detection entirely: you supply a list of lists of (0-indexed) residue indices, one inner list per protein, and SOURSOP validates each group (strictly increasing indices, no overlaps) before slicing.

Sources: [sstrajectory.py](soursop/sstrajectory.py#L334-L345), [sstrajectory.py](soursop/sstrajectory.py#L880-L900), [sstrajectory.py](soursop/sstrajectory.py#L294-L303), [sstrajectory.py](soursop/sstrajectory.py#L943-L979)

> [!TIP]
> Performance note buried in the source: the `SSProtein` construction loop inside `__get_proteins` is explicitly annotated as "the source of most of the slowness for trajectory loading." For large ensembles of replicate trajectories, use the module-level `parallel_load_trjs()` helper, which spreads parsing across CPU processes and returns a list of ready-made `SSTrajectory` objects.

Sources: [sstrajectory.py](soursop/sstrajectory.py#L926-L929), [sstrajectory.py](soursop/sstrajectory.py#L2127-L2149), [docs/modules/sstrajectory.rst](docs/modules/sstrajectory.rst#L96-L122)

## Lazy Loading: The Hidden Third Object

A third, invisible object exists: the *all-proteins-combined* `SSProtein`. SSTrajectory's system-level observables (e.g., `get_overall_radius_of_gyration()`) need one protein-only trajectory containing every chain's atoms. Rather than always paying the cost of building it, SOURSOP attaches a `@lazy_loading_single_protein_trajectory` decorator to those methods — the combined object is constructed on first use and cached, and it is guaranteed to use exactly the same atom set as the individual proteins in `proteinTrajectoryList`.

Sources: [sstrajectory.py](soursop/sstrajectory.py#L33-L63), [sstrajectory.py](soursop/sstrajectory.py#L445-L470), [sstrajectory.py](soursop/sstrajectory.py#L780-L788)

## SSProtein: The Chain-Level Analysis Object

An `SSProtein` is initialized with a trajectory subset containing only one protein's atoms, and it is where virtually all single-chain science lives: dimensions (`get_radius_of_gyration`, `get_hydrodynamic_radius`), maps (`get_distance_map`, `get_contact_map`), per-residue geometry (`get_residue_COM`, `get_CA_index`), and secondary structure. You never construct one manually in normal use — you retrieve it from the list: `protein = TrajOb.proteinTrajectoryList[0]`.

Sources: [sstrajectory.py](soursop/ssprotein.py#L111-L150), [docs/modules/sstrajectory.rst](docs/modules/sstrajectory.rst#L124-L144)

| Access point | What it gives you |
|---|---|
| `TrajOb.proteinTrajectoryList[i]` | The `SSProtein` for chain *i* |
| `TrajOb.traj` | The raw `mdtraj.Trajectory` — any MDTraj analysis works on it directly |
| `TrajOb.n_proteins` / `TrajOb.n_frames` | Protein count / frame count |
| `TrajOb.length` | Convenience `(n_proteins, n_frames)` tuple |
| `len(TrajOb)` | Frame count only (matches MDTraj `len()` semantics) |
| `protein.print_residues()` | Index ↔ name ↔ PDB-number mapping table |

Sources: [sstrajectory.py](soursop/sstrajectory.py#L486-L549), [sstrajectory.py](soursop/sstrajectory.py#L253-L260), [ssprotein.py](soursop/ssprotein.py#L127-L128)

### The Critical Indexing Rule: Residue *Index* vs. Residue *Number*

This is the single most important concept for beginners, and the class docstring flags it in bold: **SSProtein residue indices always start at 0 and count through the protein as stored in the file — including peptide caps (ACE/NME) if present.** They do *not* necessarily match the residue *numbers* written in the source PDB file, which may start at 1, skip values, or reflect constructs with tags. All SOURSOP residue arguments (`R1`, `R2`, resid selections) use the 0-based index; to find which index corresponds to the residue you care about, call `protein.print_residues()` and read the mapping.

Sources: [ssprotein.py](soursop/ssprotein.py#L99-L136)

| Concept | Definition | Example |
|---|---|---|
| Residue **number** (resSeq) | Numbering as written in the PDB file | May be 1…58, or arbitrary |
| Residue **index** | 0-based position within the extracted protein, caps included | Always 0…n−1 |
| `resid_with_CA` | Indices of residues possessing a CA atom (caps excluded) | Used to size distance/contact maps |

Sources: [ssprotein.py](soursop/ssprotein.py#L119-L136), [sstrajectory.py](soursop/sstrajectory.py#L1497-L1523)

SOURSOP enforces this convention as a hard invariant: if, after slicing, a protein's first residue index is not 0, loading fails with an `SSException` — so you can trust that index 0 is always your first residue.

Sources: [sstrajectory.py](soursop/sstrajectory.py#L916-L924)

## The Input Contract: Whole Molecules, No PBC Corrections

SOURSOP computes every distance, size, and contact *directly from the coordinates you give it*. It never applies the minimum-image convention (the one exception being the opt-in `periodic=True` flag on inter-chain methods) and never unwraps or re-images coordinates. Consequently, a chain that your simulation engine wrapped back into the primary periodic box will yield silently wrong Rg values, distance maps, and contact maps — with no error. Because a wrapped chain is easy to miss by eye, SSTrajectory checks for its tell-tale signature at load time: two bonded atoms (or, without bond records, consecutive CAs) separated by more than half the shortest box vector. The default behavior warns and names the offending chain, residue pair, and frame; `check_whole_molecules='raise'` turns this into an exception, and the same diagnostic is always available via `check_molecules_whole()`. Make molecules whole *before* loading (e.g., `gmx trjconv -pbc mol -center`, or `traj.image_molecules()` in MDTraj).

Sources: [sstrajectory.py](soursop/sstrajectory.py#L209-L227), [sstrajectory.py](soursop/sstrajectory.py#L363-L371), [sstrajectory.py](soursop/sstrajectory.py#L1100-L1130), [docs/modules/sstrajectory.rst](docs/modules/sstrajectory.rst#L9-L33)

## API at a Glance

**SSTrajectory — system level** (multiple proteins, inter-chain questions):

| Method | Returns |
|---|---|
| `get_overall_radius_of_gyration()` | Per-frame Rg across *all* protein atoms |
| `get_overall_hydrodynamic_radius()` | Per-frame (or weighted scalar) R<sub>h</sub> |
| `get_overall_asphericity()` | Per-frame asphericity of the full protein set |
| `get_interchain_distance_map(P1, P2, mode='CA'/'COM')` | Mean + std residue-pair distance matrices between two chains |
| `get_interchain_contact_map(P1, P2, threshold=…)` | Mean + std contact-frequency matrices between two chains |
| `get_interchain_distance(P1, P2, R1, R2, mode=…, stride=…)` | Per-frame distance between two specific residues |
| `check_molecules_whole()` | Per-chain report dict diagnosing periodic-boundary splitting |

Sources: [docs/modules/sstrajectory.rst](docs/modules/sstrajectory.rst#L62-L86), [sstrajectory.py](soursop/sstrajectory.py#L1423-L1481), [sstrajectory.py](soursop/sstrajectory.py#L1982-L1984)

Note the deliberate asymmetry documented for beginners: `get_interchain_distance_map` accepts `mode='CA'/'COM'`, while `get_interchain_contact_map` uses the six MDTraj-style modes (`'atom'`, `'ca'`, `'closest'`, …) and names its cutoff `threshold`, whereas single-chain `SSProtein.get_contact_map` calls the equivalent cutoff `distance_thresh`. As of v2.0.6 all inter-chain maps index rows/columns by CA-bearing residues, so capped chains exclude cap rows and the maps are directly comparable element-by-element.

Sources: [docs/modules/sstrajectory.rst](docs/modules/sstrajectory.rst#L69-L94)

**SSProtein — chain level** (single protein in isolation): dimension observables (`get_radius_of_gyration`, `get_hydrodynamic_radius`), maps (`get_distance_map`, `get_contact_map`), per-residue quantities (`get_residue_COM`, `get_inter_residue_atomic_distance`, `get_CA_index`, `resid_with_CA`), plus structure access via `protein.traj` and `protein.topology`. Coarse-grained trajectories are handled transparently: one-bead (CA-only) and two-bead (CA/CB "swan") models are auto-detected per chain, and the two-bead definitions are substituted into sidechain-vector and secondary-structure analyses.

Sources: [sstrajectory.py](soursop/sstrajectory.py#L262-L269), [docs/modules/sstrajectory.rst](docs/modules/sstrajectory.rst#L37-L40)

## A Complete First Session

The canonical workflow loads a trajectory, grabs the first protein, and mixes system-level and chain-level calls in a handful of lines:

```python
from soursop.sstrajectory import SSTrajectory
import numpy as np

# 1. Load from disk — the entry point for everything
TrajOb = SSTrajectory('traj.xtc', 'start.pdb')

# 2. SSProtein objects appear automatically, one per detected protein chain
protein = TrajOb.proteinTrajectoryList[0]

# 3. System-level observable (all chains combined)
rg_overall = TrajOb.get_overall_radius_of_gyration()
print(f"Mean overall Rg = {np.mean(rg_overall):.2f} Å")

# 4. Chain-level observable via SSProtein
print(f"Mean chain Rg   = {np.mean(protein.get_radius_of_gyration()):.2f} Å")
```

Sources: [docs/modules/sstrajectory.rst](docs/modules/sstrajectory.rst#L44-L58)

Where this code lives in the project, and which files you will touch as you progress:

```
soursop/
├── sstrajectory.py    ← SSTrajectory: loading, protein extraction, system-level API
├── ssprotein.py       ← SSProtein: the large chain-level analysis surface (~7,500 lines)
├── sspolymer.py       ← polymer-physics methods layered onto SSProtein
├── ssdata.py          ← valid residue names, atom maps, force-field constants
├── ssio.py / ssutils.py  ← I/O helpers, validation utilities
└── data/test_data/    ← sample XTC/DCD trajectories used by the test suite
```

Sources: [sstrajectory.py](soursop/sstrajectory.py#L13-L22), [ssprotein.py](soursop/ssprotein.py#L13-L40), [soursop/data/test_data](soursop/data/test_data)

## Reading Progression

You now understand the two-object foundation everything else stands on. Recommended next steps, in order:

1. **[Overview](1-overview)** — if you skipped it, for project-level context on what SOURSOP targets (IDP/IDR ensemble analysis).
2. **[Quick Start](2-quick-start)** — a runnable end-to-end session before deeper theory.
3. **[Worked Examples and Notebooks](4-worked-examples-and-notebooks)** — real notebooks (ACTR Rg analysis, SAXS reweighting, PED downloads) that exercise both objects on real data.
4. **[Architecture Overview: Layering on MDTraj](5-architecture-overview-layering-on-mdtraj)** — for a deeper look at exactly how the MDTraj wrapping shown above is organized internally.
5. **[Trajectory I/O and Format Handling](18-trajectory-i-o-and-format-handling)** — for format specifics, XTC edge cases, and parallel loading.

From there, branch by interest into Polymer Physics Analysis ([Global Dimensions and Gyration Tensor](6-global-dimensions-and-gyration-tensor)), Experimental Forward Models ([NMR Observables and Chemical Shifts](10-nmr-observables-and-chemical-shifts)), or Ensemble Reweighting ([Frame Weights System](14-frame-weights-system)) — every one of those pages assumes the SSTrajectory → `proteinTrajectoryList` → SSProtein pattern you just learned.
