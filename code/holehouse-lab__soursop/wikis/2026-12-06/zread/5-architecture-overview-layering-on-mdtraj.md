

SOURSOP is deliberately not a trajectory engine. It is an *analysis layer* stacked on top of MDTraj, which owns everything below the analysis boundary: file parsing, atomic representation, topology graphs, and format I/O. Understanding this layering is the fastest way to become productive with the codebase, because it tells you where any piece of behavior lives — file reading is MDTraj, orchestration and chain detection is `SSTrajectory`, per-chain computation is `SSProtein`, and forward models (NMR, PRE, HDX, reweighting) are free-standing modules that consume `SSProtein` objects. This page walks through each layer, the construction pipeline that binds them together, and the two performance patterns (lazy loading and memoization) that shape the runtime behavior. Everything documented here is verified directly against the source on `master`.

Sources: [overview.rst](/docs/usage/overview.rst#L13-L17), [sstools.py](/soursop/sstools.py#L13-L21)

## The Three-Layer Architecture

The repository enforces a clean vertical separation. At the bottom sits MDTraj's `Trajectory` — the single source of truth for coordinates and topology. In the middle, two SOURSOP wrapper classes (`SSTrajectory` and `SSProtein`) hold references *to* MDTraj objects rather than copying or subclassing them. At the top, the analysis modules operate purely as functions/methods over those wrappers, returning NumPy arrays.

```mermaid
graph TB
    subgraph L3["Layer 3 · Analysis modules (stateless functions over wrappers)"]
        SSNMR["ssnmr<br/>(chemical shifts, J-couplings, NOE)"]
        SSPRE["sspre<br/>(PRE profiles)"]
        SSHDX["sshdx<br/>(HDX protection factors)"]
        SSBME["ssbme / sscoper<br/>(reweighting → weights)"]
    end

    subgraph L2["Layer 2 · SOURSOP wrappers (hold, never own)"]
        SST["SSTrajectory<br/>system-level orchestration"]
        SSP["SSProtein × N<br/>one per protein chain"]
    end

    subgraph L1["Layer 1 · MDTraj (delegated foundation)"]
        TRAJ["mdtraj.Trajectory<br/>= SSTrajectory.traj"]
        SLICE["atom_slice() sub-trajectories<br/>= SSProtein.traj"]
        IO["md.load / md.load_pdb / XTC reader"]
    end

    USER(["User code"]) --> SST
    SST -- ".proteinTrajectoryList" --> SSP
    SST -- "reads via" --> IO
    IO --> TRAJ
    SST -- "chain detection + slice" --> SLICE
    SSP -- "holds .traj / .topology" --> SLICE
    SSNMR --> SSP
    SSPRE --> SSP
    SSHDX --> SSP
    SSBME --> SSP
    SSNMR -.-> NUMPY["NumPy arrays out"]
```

The division of responsibility is explicit in the code: `SSTrajectory.__init__` stores the loaded MDTraj trajectory as `self.traj` (documented in the class docstring as *"The underlying mdtraj.trajectory object enables any/all mdtraj analyses to be performed as one might want normally"*), while each `SSProtein` is documented as being *"initialized with a trajectory subset that contains only the atoms a specific, single protein."* SOURSOP's own overview states the contract plainly: MDTraj *"handles trajectory I/O and the low-level atomic representation"* while SOURSOP *"focuses on the analysis layer."*

| Layer | Owner | Responsibility | Key entry point |
|---|---|---|---|
| I/O + representation | MDTraj | Parse XTC/DCD/PDB, `Topology`, coordinates, format readers | `md.load`, `md.load_pdb`, `Trajectory.atom_slice` |
| Orchestration | `SSTrajectory` | Load pipeline, protein-chain detection, inter-chain analysis, "all-protein" pseudo-chain | `SSTrajectory('traj.xtc', 'start.pdb')` |
| Per-chain analysis | `SSProtein` | Dimensions, maps, secondary structure, SASA, dihedrals, with memoization | `TO.proteinTrajectoryList[0]` |
| Forward models | `ssnmr`, `sspre`, `sshdx`, `ssbme`, `sscoper` | Experimental observables and reweighting, consuming `SSProtein`/weights | e.g. `compute_J3_HN_HA(P)` |
| Shared support | `sstools`, `ssutils`, `ssdata`, `ssio`, `ssexceptions` | Stateless numerics, validation, reference tables, messaging, exceptions | — |

Sources: [sstrajectory.py](/soursop/sstrajectory.py#L253-L260), [ssprotein.py](/soursop/ssprotein.py#L114-L117), [overview.rst](/docs/usage/overview.rst#L13-L17), [overview.rst](/docs/usage/overview.rst#L54-L86)

## Layer 1: What SOURSOP Delegates to MDTraj

File loading is entirely delegated. `SSTrajectory.__readTrajectory` calls `md.load(trajectory_filename, top=pdb_filename)` through a thin safety wrapper named `_load_trajectory_file`, and calls `md.load_pdb()` directly for the special case where a multi-model PDB serves as both topology and trajectory. The code comments are unusually candid about *why*: `md.load` pre-parses topologies via `load_frame(top, 0)`, and MDTraj's PDB reader has no random access — so it *"reads EVERY model and then discards all but the first"*, then the file is parsed a second time for coordinates. For a 520 MB, 1000-model file this doubled an already-expensive pure-Python parse (~59 s → ~31 s by bypassing it). This is the layering philosophy in miniature: don't reimplement MDTraj, route around its inefficiencies.

The one place SOURSOP touches file content itself is a resilience shim, not a reimplementation. If `md.load` raises on an XTC whose *final* frame was truncated (a simulation killed mid-write), `_load_xtc_dropping_incomplete_final_frame` reads the frame count from the XTC header via `md.formats.XTCTrajectoryFile`, re-reads the complete frames, rebuilds a `md.Trajectory` from the original topology, and emits a `SoursopWarning`. Damage anywhere other than the final frame re-raises the original error — the shim recovers exactly one failure mode and refuses to guess further.

| Concern | Handled by | Mechanism |
|---|---|---|
| XTC/DCD/PDB parsing | MDTraj | `md.load(..., top=...)`, `md.load_pdb` |
| Multi-model PDB fast path | SOURSOP wrapper | Direct `md.load_pdb` call, skipping topology re-parse |
| Incomplete final XTC frame | SOURSOP wrapper | Header-counted re-read of complete frames + warning |
| Topology/atom graph | MDTraj | `Topology`, `topology.select(...)` |
| Coordinate storage | MDTraj | `Trajectory.xyz` (NumPy), sliced by `atom_slice` |

Sources: [sstrajectory.py](/soursop/sstrajectory.py#L66-L70), [sstrajectory.py](/soursop/sstrajectory.py#L73-L137), [sstrajectory.py](/soursop/sstrajectory.py#L666-L692), [sstrajectory.py](/soursop/sstrajectory.py#L140-L184)

## Layer 2: The Wrapper Pair — Construction Pipeline

`SSTrajectory` and `SSProtein` form a strict whole-to-part relationship established once, at load time. The full pipeline from constructor call to usable objects looks like this:

```mermaid
flowchart TD
    A["SSTrajectory('traj.xtc', 'start.pdb')"] --> B{"TRJ=<br/>mdtraj.Trajectory<br/>passed?"}
    B -- "yes" --> C["self.traj = TRJ[:]  (defensive copy)"]
    B -- "no" --> D["__readTrajectory()"]
    D --> E{"PDB is also<br/>the trajectory file?"}
    E -- "yes" --> F["md.load_pdb() — single parse"]
    E -- "no" --> G["md.load() via _load_trajectory_file"]
    G -- "truncated XTC?" --> H["drop incomplete final frame + warn"]
    F --> I["unit-cell sanity check"]
    H --> I
    I --> J["__get_proteins(): scan chains<br/>against ALL_VALID_RESIDUE_NAMES"]
    J --> K["topology.select('resid ...') per chain"]
    K --> L["trajectory.atom_slice(atoms)"]
    L --> M["SSProtein wraps each sub-trajectory"]
    M --> N["proteinTrajectoryList"]
    N --> O["check_molecules_whole(): PBC split-molecule scan"]
```

Chain detection works by iterating `topology.chains` and testing whether a chain's residues are protein using the `valid_residue_names` set from `ssdata` (extendable at load time via `extra_valid_residue_names`). For each protein chain, SOURSOP builds a selection string, asks MDTraj's topology for the matching atom indices, and produces a new *sub-trajectory* with `trajectory.atom_slice(local_group_atoms)` — each slice carries its own fully consistent `Topology`. The slice is then handed to the `SSProtein` constructor (`proteinTrajectoryList.append(SSProtein(PT, ...))`), and the atom indices are remembered in `__protein_atom_indices` so the "overall" observables later use *exactly* the same atom set. A residue-grouping alternative (`protein_grouping=`) follows the identical slice-and-wrap path but with user-supplied residue index groups, validated for emptiness, ordering, duplicates, and overlap before any selection runs.

Two architectural conventions are baked in at this boundary and worth internalizing:

- **Zero-based per-protein residue indexing.** The class-level note in `ssprotein.py` records that since v0.1.3 the first residue of every `SSProtein` is always `resid 0`, explicitly verified after slicing (`if resid_offset != 0: raise SSException(...)`). This became possible because MDTraj 1.9.5+ renumbers residues after `atom_slice`, and the codebase comment notes it *"allowing the codebase to become substantially simpler"* by deleting an old offset-shimming layer.
- **Whole molecules in, no PBC corrections.** The `SSTrajectory` docstring states the input contract outright: SOURSOP *"computes every distance, size and contact directly from the coordinates it is given. It never applies the minimum-image convention"* (the only exception being an opt-in `periodic=True` on inter-chain methods). Because wrapped chains would otherwise fail *silently*, the load pipeline ends with `check_molecules_whole()` — scanning for bonded atoms separated by more than half the shortest box vector — and warns or raises depending on `check_whole_molecules`.

Sources: [sstrajectory.py](/soursop/sstrajectory.py#L384-L470), [sstrajectory.py](/soursop/sstrajectory.py#L209-L227), [sstrajectory.py](/soursop/sstrajectory.py#L286-L292), [sstrajectory.py](/soursop/sstrajectory.py#L760-L819), [sstrajectory.py](/soursop/sstrajectory.py#L1051-L1090), [sstrajectory.py](/soursop/sstrajectory.py#L99-L106), [overview.rst](/docs/usage/overview.rst#L92-L104)

> [!TIP]
> `SSProtein.__init__` accepts either an `mdtraj.Trajectory` or an `SSTrajectory`, but dispatches on the *string* of `type(traj)` rather than `isinstance()` — the comment explains this dodges a circular import, since `sstrajectory` imports `ssprotein`. If you ever extend `SSProtein` construction paths, preserve this pattern or break the cycle explicitly.

Sources: [ssprotein.py](/soursop/ssprotein.py#L171-L187)

## Layer 2.5: Lazy Construction of the "All-Protein" Pseudo-Chain

A second object exists in the same layer but is deliberately *not* built during `__init__`: a single `SSProtein` containing the atoms of **all** protein chains merged into one pseudo-chain, used by the `get_overall_*` methods. It starts life as `self.__single_protein_traj = None` and is materialized on first demand by the `lazy_loading_single_protein_trajectory` decorator, which calls `__get_all_proteins` — itself reusing the stored `__protein_atom_indices` so the pseudo-chain is exactly the union of the per-chain slices (a guarantee added in 2.0.6; earlier code re-ran chain detection and could silently diverge under `protein_grouping`).

```mermaid
flowchart LR
    A["call get_overall_radius_of_gyration()"] --> B{"__single_protein_traj<br/>is None?"}
    B -- "yes" --> C["__get_all_proteins()<br/>sorted union of __protein_atom_indices<br/>→ atom_slice → SSProtein"]
    C --> D["delegate to pseudo-chain<br/>get_radius_of_gyration()"]
    B -- "no (cached)" --> D
```

This is the same one-time-load-on-demand pattern applied at a coarser granularity than per-chain extraction, and it keeps multi-chain users from paying the `atom_slice` cost when they only want inter-chain maps.

Sources: [sstrajectory.py](/soursop/sstrajectory.py#L33-L63), [sstrajectory.py](/soursop/sstrajectory.py#L470), [sstrajectory.py](/soursop/sstrajectory.py#L760-L819), [sstrajectory.py](/soursop/sstrajectory.py#L1305-L1341)

## Layer 3: Analysis Modules as Consumers

The forward-model modules are wired to the wrappers through narrow interfaces. `ssnmr` is representative: its structure-based routines — Karplus ³J(HN,Hα) couplings, NOE distances — are documented as *"operating on an SSProtein"*, and their `(n_frames, n_residues)` outputs are *"the natural input for BME / COPER reweighting."* That closes the architectural loop: analysis modules read coordinates through `SSProtein`, emit NumPy arrays, and the reweighting modules (`ssbme`, `sscoper`, sharing a common `ExperimentalObservable` interface in `ssutils`) turn those arrays into per-frame `weights` that flow back into any weight-aware `SSProtein`/`SSTrajectory` method via the standardized `weights` keyword.

The supporting modules are small and deliberately dependency-light. Two are easy to misjudge by name alone: `ssio.py` contains **no file I/O whatsoever** — it is message formatting only (`warning_message`, `exception_message`, `debug_message`, `status_message`) — while `sstools.py` is explicitly *"small, dependency-light utility routines... None of these functions hold state; they operate purely on their arguments."*

| Module | Role in the architecture | Depends on |
|---|---|---|
| `ssprotein` | Single-chain analysis engine + memoization | `ssdata`, `sstools`, `ssutils`, `ssio`, `ssexceptions`, `_internal_data` |
| `sstrajectory` | System orchestration, chain detection, I/O shims | `ssprotein`, `ssdata`, `ssio`, `ssexceptions`, `ssutils` |
| `ssnmr` / `sspre` / `sshdx` | Experimental forward models over `SSProtein` | `ssutils` (weights/stride validation), `ssexceptions` |
| `ssbme` / `sscoper` | Reweighting; shared `ExperimentalObservable` interface | `ssutils` reweighting primitives |
| `ssutils` | Package-wide `weights` validator/reducers, BLAS thread control | `ssexceptions` |
| `sstools` | Stateless numerics (chunking, power law, nearest-value) | NumPy only |
| `ssdata` / `_internal_data` | Residue-name tables, CG bead sigmas, BBSEG reference data | — |
| `ssio` | Console messaging only — *not* file I/O | — |
| `ssexceptions` | `SSException` / `SSWarning`, the single user-facing error type | — |

Sources: [ssnmr.py](/soursop/ssnmr.py#L28-L43), [overview.rst](/docs/usage/overview.rst#L153-L164), [sstools.py](/soursop/sstools.py#L13-L21), [ssio.py](/soursop/ssio.py#L14-L17), [overview.rst](/docs/usage/overview.rst#L110-L177)

## Performance Patterns Baked into the Architecture

Two patterns recur at the wrapper boundary and explain most of SOURSOP's runtime behavior.

**Memoization inside `SSProtein`.** Constructor state that can be cheaply re-derived from topology is funneled through a single method, `__initialize_memoization_and_topology`, which empties a fixed set of caches: sequence tables (`__amino_acids_3LTR/1LTR`), per-residue atom/COM lookups (`__CA_residue_atom`, `__residue_atom_table`, `__residue_COM`), SASA results, dihedral angles, and mdtraj selection strings. Routing both `__init__` and `reset_cache()` through this one method guarantees *"a freshly-constructed object and a reset object are in an identical state"* — a bug fixed in 2.0.6 where reset silently flipped a coarse-grained flag. Cached arrays handed back by reference are additionally marked read-only via `_readonly`, converting in-place caller mutations that once corrupted every later analysis into immediate `ValueError`s.

**Lazy loading at the `SSTrajectory` boundary.** Covered above: the merged pseudo-chain exists only if an `overall_*` method is ever called.

| Cache field | Content | Invalidated by |
|---|---|---|
| `__amino_acids_3LTR` / `__amino_acids_1LTR` | Sequence strings (histidine variants normalized) | `reset_cache()` |
| `__CA_residue_atom`, `__resid_with_CA` | Residue→CA atom index maps; also drives cap detection | `reset_cache()` |
| `__residue_COM`, `__residue_atom_COM` | Per-residue centers of mass | `reset_cache()` |
| `__SASA_saved`, `__cg_sasa_topology` | SASA results + per-forcefield CG topologies | `reset_cache()` |
| `__all_angles`, `__selection_cache` | Dihedrals; atom-index selections keyed by `(R1,R2,backbone,heavy)` | `reset_cache()` |
| `__single_protein_traj` (SSTrajectory) | Merged all-protein `SSProtein` | Never (built once) |

Sources: [ssprotein.py](/soursop/ssprotein.py#L224-L227), [ssprotein.py](/soursop/ssprotein.py#L241-L263), [ssprotein.py](/soursop/ssprotein.py#L267-L312), [ssprotein.py](/soursop/ssprotein.py#L65-L74), [sstrajectory.py](/soursop/sstrajectory.py#L445-L470)

> [!TIP]
> A subtle but load-bearing detail of the layering: the coarse-grained SASA calculation gives each residue type its own bead radius by reassigning every bead a *placeholder element* (lanthanides and other symbols that cannot occur in CG biomolecules) in a throwaway topology copy — because mdtraj's `shrake_rupley()` looks radii up by `element.symbol`, and a name-keyed `change_radii` dict is *silently ignored* rather than raising. When reading `ssprotein.py`, treat seemingly exotic element tables as API workarounds, not physics.

Sources: [ssprotein.py](/soursop/ssprotein.py#L43-L62)

## The Escape Hatch: Native MDTraj Access

The layering is intentionally porous in one direction — outward. Because `SSTrajectory.traj` *is* a live `mdtraj.Trajectory` and each `SSProtein.traj` is a live sliced one, any MDTraj-native operation (RMSD fitting, custom selections, `make_molecules_whole()` for the whole-molecule contract) remains one attribute away. This is documented as a feature, not an accident: the class variables section advertises `traj` precisely so *"any/all mdtraj analyses [can] be performed as one might want normally."* The practical workflow is: fix PBC issues with native MDTraj first, then rebuild the wrappers — `SSTrajectory(TRJ=fixed_traj)` accepts an in-memory trajectory and takes a copy (`TRJ[:]`) rather than re-reading disk.

Sources: [sstrajectory.py](/soursop/sstrajectory.py#L253-L260), [sstrajectory.py](/soursop/sstrajectory.py#L286-L292), [sstrajectory.py](/soursop/sstrajectory.py#L413-L421)

## Where to Go Next

From this architectural baseline, the catalog branches naturally. To understand the two central wrapper objects from the user's perspective, read [Core Concepts: SSTrajectory and SSProtein](3-core-concepts-sstrajectory-and-ssprotein); for hands-on usage, [Quick Start](2-quick-start) and [Worked Examples and Notebooks](4-worked-examples-and-notebooks). The performance patterns introduced here are expanded in [Lazy Loading and Performance Design](22-lazy-loading-and-performance-design), and the extensibility story (the `soursop/plugins` mechanism) continues in [Plugin System](21-plugin-system). For how trajectories reach and leave disk — including the incomplete-XTC handling — see [Trajectory I/O and Format Handling](18-trajectory-i-o-and-format-handling).
