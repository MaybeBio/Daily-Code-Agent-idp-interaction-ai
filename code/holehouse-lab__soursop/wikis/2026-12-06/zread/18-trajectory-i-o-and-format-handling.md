

Every SOURSOP analysis begins with a file read, so trajectory I/O is the package's front door. This page documents how `SSTrajectory` turns files on disk (or in-memory arrays) into validated, protein-extracted trajectory objects: which formats are accepted, how format-specific edge cases are handled — notably multi-model PDB files and partially-written XTC files — how protein chains are identified during load, and how the library detects periodic-boundary damage. The emphasis throughout is on *behavioral contracts*: what the loader guarantees, what it warns about, and what it refuses to do silently.

Sources: [sstrajectory.py](soursop/sstrajectory.py#L205-L239), [sstrajectory.rst](docs/modules/sstrajectory.rst#L2-L14)

## The I/O Layer at a Glance

Architecturally, trajectory I/O is a thin validation-heavy layer stacked on MDTraj. `SSTrajectory` never parses binary trajectory formats itself; it delegates to `md.load()` and concentrates its own code on *decision-making*: which fast path to take, whether to recover from a truncated file, whether the system is in a state SOURSOP can analyze correctly. A naming subtlety worth knowing up front: despite its name, `ssio.py` contains no file I/O at all — it is a messaging utility module (`warning_message`, `exception_message`, `debug_message`, `status_message`) that the loading pipeline uses to report diagnostics. All actual format handling lives in `sstrajectory.py`, both at module level (private helper functions) and inside the `SSTrajectory` class.

```mermaid
flowchart TB
    subgraph User["User entry points"]
        CTOR["SSTrajectory(traj, pdb, ...)"]
        PAR["parallel_load_trjs()"]
        MEM["SSTrajectory(TRJ=mdtraj_obj)"]
    end
    subgraph ModuleLevel["Module-level I/O helpers (sstrajectory.py)"]
        LOADF["_load_trajectory_file()"]
        XTC["_load_xtc_dropping_incomplete_final_frame()"]
        ISXTC["_is_xtc()"]
    end
    subgraph MDTraj["MDTraj layer"]
        MDLOAD["md.load() / md.load_pdb()"]
        XTCF["md.formats.XTCTrajectoryFile"]
    end
    subgraph Validation["Post-load validation pipeline"]
        UC["Unit-cell sanity check"]
        EXTRACT["Protein chain extraction"]
        PBC["Whole-molecule (PBC) check"]
    end
    CTOR --> LOADF
    LOADF --> MDLOAD
    LOADF --> ISXTC
    ISXTC --> XTC
    XTC --> XTCF
    PAR --> CTOR
    MEM --> EXTRACT
    MDLOAD --> UC --> EXTRACT --> PBC
```

The three post-load validation stages — unit-cell check, protein extraction, PBC check — run inside `SSTrajectory.__init__`, meaning every construction path (file, memory, or parallel) passes through the same gauntlet before an object is returned to the caller.

Sources: [ssio.py](soursop/ssio.py#L14-L63), [sstrajectory.py](soursop/sstrajectory.py#L413-L484), [sstrajectory.py](soursop/sstrajectory.py#L1913-L2211)

## Construction Paths: From Disk or From Memory

`SSTrajectory` supports exactly two construction modes, chosen by which arguments are supplied. Pass `trajectory_filename` and `pdb_filename` to read from disk, or pass `TRJ` (an existing `mdtraj.Trajectory`) to build from memory — the latter explicitly exists to avoid the I/O cost of writing an intermediate trajectory back to disk just to re-read it. When the in-memory path is taken, the constructor stores a *copy* (`TRJ[:]`), so downstream `atom_slice` operations cannot corrupt the caller's original object. Supplying neither pair raises an `SSException`; supplying only one of the two filenames also raises, with an explicit message about which file is missing.

| Parameter | Type | Role in I/O |
|---|---|---|
| `trajectory_filename` | `str` / `Path` / list | Trajectory file(s); format auto-detected by MDTraj |
| `pdb_filename` | `str` / `Path` | Topology file (normally `__START.pdb`) |
| `TRJ` | `mdtraj.Trajectory` | In-memory alternative to file I/O; stored as a defensive copy |
| `pdblead` | `bool` | Prepend the PDB's *first model* as frame 0 |
| `protein_grouping` | list of int lists | Manual protein definition; strictly validated on load |
| `explicit_residue_checking` | `bool` | Per-residue (vs. per-chain) protein detection |
| `extra_valid_residue_names` | `str` or list | Extend the set of residue names recognized as protein |
| `check_whole_molecules` | `True` / `'raise'` / `False` | Post-load PBC split detection mode |
| `swan_trajectory` | `bool` / `None` | Force or auto-detect two-bead (CA/CB) coarse-grained models |

Sources: [sstrajectory.py](soursop/sstrajectory.py#L191-L484), [sstrajectory.py](soursop/sstrajectory.py#L274-L313)

The disk-based path flows through a decision tree with three special cases before reaching the generic `md.load()` call:

```mermaid
flowchart TD
    A["trajectory_filename + pdb_filename"] --> B{"Same on-disk<br/>PDB file for both?"}
    B -- "yes" --> C["md.load_pdb()<br/>single-parse fast path"]
    B -- "no" --> D["_load_trajectory_file()"]
    D --> E{"md.load() raises<br/>RuntimeError?"}
    E -- "no" --> F["done"]
    E -- "yes, .xtc file" --> G["drop incomplete final frame<br/>+ SoursopWarning"]
    E -- "yes, list incl. .xtc" --> H["per-file recovery,<br/>then md.join()"]
    E -- "yes, other damage" --> I["re-raise original error"]
    C --> J["unit-cell check"]
    F --> J
    G --> J
    H --> J
    J --> K["protein extraction"] --> L["whole-molecule check"]
```

Sources: [sstrajectory.py](soursop/sstrajectory.py#L668-L691)

## Format Detection and the Multi-Model PDB Fast Path

Format handling is delegated to MDTraj: any trajectory format MDTraj can read — XTC, DCD, TRR, NetCDF and others, paired with PDB, GRO or compatible topologies — is accepted, because the loader's default behavior is simply `md.load(trajectory_filename, top=pdb_filename)`. The one format-specific deviation is a performance optimization for the multi-model PDB case, which is extremely common in intrinsically-disordered-protein work: ensembles produced by IDPConformerGenerator, PED downloads, and NMR-style multi-`MODEL` entries are all single PDB files where the trajectory *is* its own topology. Users signal this by passing the same PDB path as both arguments.

The static helper `__same_pdb_file` detects this case by resolving both paths with `os.path.realpath` (so `./x.pdb` and `x.pdb` — or a symlink — still match) and confirming the extension is `.pdb`. When it matches, the loader calls `md.load_pdb()` directly instead of `md.load()`. The reason is documented in the source: `md.load()` pre-parses the topology via `load_frame(top, 0)`, and MDTraj's PDB reader has no random access — it reads *every* model and discards all but the first, then the file is parsed a second time for coordinates. For a large multi-model PDB this roughly doubles an already-expensive pure-Python text parse: the measured case is 59 s → 31 s for a 520 MB, 1000-model, 6.4M-atom file.

> [!TIP]
> When loading a multi-model PDB ensemble, always pass the same file as *both* arguments — `SSTrajectory('ensemble.pdb', 'ensemble.pdb')`. The resolved-path comparison silently selects the single-parse fast path, halving load time on large PED-style ensembles with identical results.

Sources: [sstrajectory.py](soursop/sstrajectory.py#L576-L614), [sstrajectory.py](soursop/sstrajectory.py#L670-L691), [sstrajectory.rst](docs/modules/sstrajectory.rst#L12-L12)

## Resilient Loading: Incomplete XTC Recovery

The second format-specific behavior addresses a practical annoyance: reading an XTC file while the simulation that produced it is still running (or stopped mid-write). Such a file typically ends part-way through a frame; the XTC header already counts that frame, but its coordinates cannot be decompressed, so `md.load()` raises a `RuntimeError` and *none* of the complete frames can be read. SOURSOP's recovery strategy is deliberately conservative — salvage only what is provably safe.

The module-level function `_load_trajectory_file` wraps `md.load()` in a `try/except RuntimeError`; on failure it consults `_is_xtc` (an extension check on the path) and, for XTC files, hands off to `_load_xtc_dropping_incomplete_final_frame`. That function re-opens the file through `md.formats.XTCTrajectoryFile`, reads the first `n_counted - 1` frames, and then *attempts* to read the final frame. Only a `RuntimeError` on that final read is treated as "incomplete final frame"; the complete frames are assembled into a trajectory exactly as `md.load` would have (coordinates, times, and box vectors, plus topology from the PDB), and a `SoursopWarning` states the final frame was dropped. If the final frame reads fine — meaning the corruption is elsewhere — the original error is re-raised; if an *earlier* frame fails, the error is likewise re-raised. List-of-files inputs (as produced by the sampling workflow) are handled file-by-file with per-file recovery, then concatenated with `md.join()`.

| Scenario | Behavior |
|---|---|
| Final frame truncated, earlier frames intact | Complete frames returned; `SoursopWarning` emitted |
| Damage in any frame before the final one | Original `RuntimeError` re-raised |
| File < 2 frames in header | Original `RuntimeError` re-raised |
| Final frame fully readable but `md.load` failed | Original `RuntimeError` re-raised (corruption elsewhere) |
| List of trajectory files | Each file recovered independently; results joined |
| Non-XTC format | No recovery attempted — `md.load` semantics preserved |

These contracts are pinned by `test_incomplete_xtc.py`, which builds truncated files from the bundled GS6 trajectory byte-for-byte and verifies: raw MDTraj fails where SOURSOP succeeds, recovered coordinates/times/unit-cells equal the full file minus the last frame, downstream observables (Rg) match the intact trajectory's first *n−1* frames, and intact files load warning-free under `warnings.simplefilter("error", SoursopWarning)`.

Sources: [sstrajectory.py](soursop/sstrajectory.py#L66-L184), [sstrajectory.py](soursop/sstrajectory.py#L274-L281), [test_incomplete_xtc.py](soursop/tests/test_incomplete_xtc.py#L44-L89)

## `pdblead` and Unit-Cell Consistency

The `__readTrajectory` method performs the remaining format-hygiene work. First, unit-cell sanity: if the trajectory's box lengths are present, any zero dimension triggers a custom warning explaining a known CAMPARI FRC `__START.pdb` defect (and pointing at GROMACS-based remediation); if box lengths are absent entirely, a softer "assuming everything is OK" warning is issued — both only when `print_warnings=True`, since a missing box is generally benign for IDP analysis.

Second, the `pdblead=True` option loads the PDB's coordinates and prepends them as frame 0, for workflows where the starting structure is a reference (e.g., RMSD or Q calculations) not present in the trajectory file. Two subtle behaviors matter here. When the PDB is also the trajectory file, the already-parsed trajectory is reused (`traj[0]`) rather than paying for a third full parse — and only the *first model* is prepended, matching the documented "the first frame" promise (prior to 2.0.6, every model of a multi-model PDB was prepended, duplicating the whole trajectory). And when the prepend fails with a `ValueError` — the classic case being one file with periodic box information and the other without — the loader raises an `SSException` whose message tells you exactly how to fix it: add a `CRYST1` record to the PDB, remove the box from the trajectory, or load with `pdblead=False`. Post-prepend, PDB and trajectory unit cells are compared with `np.allclose` at 0.001 Å tolerance (PDB `CRYST1` stores 0.001 Å precision while XTC/DCD store float32 nm — an exact comparison warned on every file).

Sources: [sstrajectory.py](soursop/sstrajectory.py#L693-L755)

## Protein Extraction During Load

I/O in SOURSOP is not just deserialization — loading also *restructures* the trajectory into one `SSProtein` per protein chain. The default heuristic cycles through topology chains and treats a chain as protein if its first residue's name appears in `ALL_VALID_RESIDUE_NAMES` (an extended set covering protonation variants, histidine tautomers, caps like ACE/NME/NH2, and noncanonicals like AIB, ORN, DAB). Everything else — ions, solvent, ligands — is sliced away, so analyses see protein-only coordinates.

Two escape hatches refine the heuristic. `explicit_residue_checking=True` tests *every* residue in *every* chain instead of just the first — essential for `.gro` topologies that lack explicit chains, where otherwise thousands of solvent residues in one giant chain would be swept into the "protein" (chains yielding no valid residues are dropped rather than producing an empty, crash-prone subtrajectory). `extra_valid_residue_names` extends the recognized set — the documented use is tricking SOURSOP into treating coarse-grained polymers with nonstandard residue names (e.g., `XXX`) as protein; a bare string is wrapped into a single-element list rather than being exploded character-by-character.

For systems where chain structure doesn't match proteins — e.g., CAMPARI packing more than 26 chains onto the `'Z'` chain — `protein_grouping` accepts explicit lists of 0-indexed residue indices. Since 2.0.4 this input is *strictly validated before any selection happens*: groups must be non-empty, contain only integers, stay in range, be strictly increasing (no duplicates), and not overlap across groups. Previously, malformed groups were silently reordered or duplicated by the topology selector — validation turns plausible-but-wrong output into an immediate `SSException`. The atom indices of every extracted protein are recorded (`__protein_atom_indices`) so the lazy-loaded all-protein trajectory uses exactly the same atom set as the per-chain list.

Sources: [sstrajectory.py](soursop/sstrajectory.py#L237-L346), [sstrajectory.py](soursop/sstrajectory.py#L824-L938), [sstrajectory.py](soursop/sstrajectory.py#L943-L1095)

## The Whole-Molecule Input Contract

SOURSOP's computational philosophy — raw coordinate geometry with no minimum-image convention (the sole exception being the opt-in `periodic=True` on inter-chain methods) — creates a *load-time* obligation: the molecules must already be whole. A chain the simulation engine wrapped back into the primary cell produces silently wrong Rg values, distance maps, and contact maps with no error raised. Because such wrapping is easy to miss by eye, the loader checks for it automatically.

The detection signature is precise: in a whole chain, every covalent bond is 1–2 Å; in a wrapped one, two bonded atoms sit roughly a box vector apart. `check_molecules_whole()` flags any bonded-atom distance exceeding half the shortest box vector of the frame, processing frames in chunks (default 1000) to bound memory on long trajectories. The bond set is restricted to intra-residue bonds and bonds between sequence-adjacent residues of the same chain — the resSeq-adjacency test prevents pairing the end of one chain with the start of the next in `.gro`-style single-chain topologies or cross-chain `protein_grouping` groups. When the topology has no bonds (e.g., one-bead coarse-grained models without CONECT records), consecutive CA atoms passing the same adjacency test are used instead. Trajectories without a usable unit cell (zero-length or non-finite box vectors, as in old CAMPARI files) are reported as *untested*, not as whole.

| Report key | Meaning |
|---|---|
| `'split'` | `True` if any tested pair exceeded half the box in any frame |
| `'n_frames_split'` | How many frames show a split |
| `'worst_frame'` / `'worst_pair'` / `'worst_atoms'` | Location of the most stretched pair (chain-local 0-based resids) |
| `'max_distance'` | Largest tested bonded-atom distance, Å |
| `'half_box'` | Smallest half-box vector over the trajectory, Å |
| `'tested'` | `False` when no usable unit cell or nothing to test |

On load this runs via `check_whole_molecules`: `True` (default) warns naming the chain, residue pair, and affected frame count; `'raise'` converts the finding to an `SSException`; `False` skips the check. The warning message includes the remediation recipe — `gmx trjconv -pbc mol -center`, or `traj.make_molecules_whole()` / `traj.image_molecules()` in MDTraj (both returning new trajectories) — before you re-load.

> [!TIP]
> A whole chain that is simply *larger than the box* is deliberately not flagged — its bonded atoms still sit at bond distances. If you study extended chains under tight confinement, the PBC check will pass even though inter-residue distances spanning the box are being measured raw; re-image explicitly in that regime rather than relying on the loader.

Sources: [sstrajectory.py](soursop/sstrajectory.py#L209-L227), [sstrajectory.py](soursop/sstrajectory.py#L363-L372), [sstrajectory.py](soursop/sstrajectory.py#L1100-L1300)

## Loading Many Trajectories in Parallel

For replicate-heavy workflows, `parallel_load_trjs` distributes whole `SSTrajectory` constructions across a `multiprocessing.Pool`, because reading a large set of trajectories is parse- and I/O-bound rather than CPU-bound. The function is deliberately forgiving on input shape: a single bare path (str or `Path`) is wrapped into a one-element list (previously a bare `str` was iterated character-by-character); a single topology path — or a one-element topology list — is *broadcast* across all trajectories; and trajectory/topology counts must match exactly or an `SSException` names both counts. All extra keyword arguments are passed straight through to the constructor via `functools.partial` + `starmap`, so every parallel load runs the same validation pipeline (including XTC recovery and PBC checks). A worker that fails is converted into a `RuntimeError` whose message echoes the specific trajectory and topology pair — the standard symptom of a mismatched topology file.

```python
from soursop.sstrajectory import parallel_load_trjs

trj_files = ['rep0/traj.xtc', 'rep1/traj.xtc', 'rep2/traj.xtc']
top_files = ['rep0/start.pdb', 'rep1/start.pdb', 'rep2/start.pdb']

trajectories = parallel_load_trjs(trj_files, top_files, n_procs=4)
```

With `n_procs=None` (the default), the pool size defaults to `multiprocessing.cpu_count()`.

Sources: [sstrajectory.py](soursop/sstrajectory.py#L2127-L2211), [sstrajectory.rst](docs/modules/sstrajectory.rst#L121-L142)

## How the Pieces Fit Together

The full load-time sequence below summarizes what happens between `SSTrajectory('traj.xtc', 'start.pdb')` and a usable object — note that only stages 2–3 are format-dependent; everything after file read is format-independent validation that applies equally to in-memory construction.

```mermaid
sequenceDiagram
    participant U as User
    participant ST as SSTrajectory.__init__
    participant L as _load_trajectory_file
    participant M as mdtraj
    U->>ST: constructor(traj, pdb, options)
    ST->>L: dispatch (fast path? XTC recovery?)
    L->>M: md.load / md.load_pdb / XTCTrajectoryFile
    M-->>L: mdtraj.Trajectory (or recovered frames)
    L-->>ST: full-system trajectory
    ST->>ST: unit-cell sanity check (warn only)
    ST->>ST: protein extraction (chains or grouping)
    ST->>ST: whole-molecule PBC check (warn/raise/skip)
    ST-->>U: SSTrajectory with proteinTrajectoryList
```

Sources: [sstrajectory.py](soursop/sstrajectory.py#L413-L484)

## Where to Go Next

Loading is only the first half of the story. To understand what you can do with the resulting objects, continue to:

- [Core Concepts: SSTrajectory and SSProtein](3-core-concepts-sstrajectory-and-ssprotein) — the system-level vs. chain-level division of labor established during extraction
- [Architecture Overview: Layering on MDTraj](5-architecture-overview-layering-on-mdtraj) — why the delegation-to-MDTraj pattern governs the whole package
- [Lazy Loading and Performance Design](22-lazy-loading-and-performance-design) — the deferred `__single_protein_traj` construction seeded at load time
- [Protein Ensemble Database Client](19-protein-ensemble-database-client) — PED downloads produce exactly the multi-model PDB files served by the fast path
- [Sampling Convergence Assessment](20-sampling-convergence-assessment) — the workflow that feeds list-of-files inputs into the loader