

SOURSOP processes molecular trajectories that routinely span gigabytes and ensembles with thousands of conformers, so its performance design is not an afterthought — it is a load-bearing architectural layer. This page explains the verifiable mechanisms the codebase uses to avoid paying costs before they are needed: a **first-touch lazy-loading decorator** that defers construction of the merged "all-proteins" trajectory, **cache-by-reference with immutability guards** inside `SSProtein`, **I/O fast paths** that eliminate redundant file parsing, **deferred imports** that break circular dependencies and keep optional dependencies optional, and a **network-lazy PED client** that fetches metadata first and coordinates only on demand. Everything documented here is drawn directly from the source; nothing is speculative.

Sources: [sstrajectory.py](/soursop/sstrajectory.py#L43-L73), [ssprotein.py](/soursop/ssprotein.py#L65-L74)

## Performance Philosophy: Pay Only for What You Touch

The design distributes laziness across four distinct layers, each addressing a different cost center — object construction, memory safety, disk parsing, and network transfer. Understanding how these layers relate requires seeing them as one coherent system rather than isolated tricks: `SSTrajectory` eagerly builds *per-chain* `SSProtein` objects (needed immediately for chain identification), but defers the *merged* single-protein view until an analysis actually requests it; `SSProtein` caches derived arrays but hands them back read-only; the I/O layer short-circuits redundant parses; and the PED client treats coordinates as the most expensive asset to acquire.

```mermaid
graph TD
    subgraph CONSTRUCTION["Layer 1: Deferred Construction"]
        INIT["SSTrajectory.__init__<br/>__single_protein_traj = None"] -->|"first decorated call"| BUILD["__get_all_proteins()<br/>merged SSProtein built once"]
        BUILD --> CACHE["cached in name-mangled<br/>__single_protein_traj"]
        INIT -->|"eager"| PTL["proteinTrajectoryList<br/>per-chain SSProtein objects"]
    end

    subgraph MEMORY["Layer 2: Memory-Safe Caching"]
        CACHE --> RO["_readonly() guard<br/>cache returned write-protected"]
    end

    subgraph IO["Layer 3: I/O Fast Paths"]
        IO1["same-PDB parse-once path<br/>md.load_pdb()"]
        IO2["pdblead reuse<br/>traj[0] instead of re-parse"]
        IO3["XTC partial-frame recovery"]
    end

    subgraph IMPORTS["Layer 4: Deferred Imports"]
        IMP1["TYPE_CHECKING guards"]
        IMP2["function-local imports"]
        IMP3["optional-dependency try/except"]
    end

    subgraph NET["Layer 5: Network Laziness (PED)"]
        NET1["light metadata dataclasses"] -->|"on-demand .load()"| NET2["coordinates download"]
        NET2 --> NET3["local file reuse<br/>unless overwrite=True"]
    end

    MEMORY ~~~ IO
    IMPORTS ~~~ NET
```

The prerequisite for reading this diagram: `SSTrajectory` is the container class wrapping an MDTraj trajectory (see [Architecture Overview: Layering on MDTraj](5-architecture-overview-layering-on-mdtraj)), and each layer below is examined in the order it executes.

Sources: [sstrajectory.py](/soursop/sstrajectory.py#L462-L466), [sstrajectory.py](/soursop/sstrajectory.py#L768-L815), [ssprotein.py](/soursop/ssprotein.py#L65-L74), [ped/ensemble.py](/soursop/ped/ensemble.py#L151-L167)

## The `lazy_loading_single_protein_trajectory` Decorator

The core mechanism is a stand-alone decorator defined at module scope in `sstrajectory.py`. Its contract is explicit in its docstring: it "means we lazily load the full trajectory (once) only if we needed it," and it "can be used on any function in the SSTrajectory class that needs the hidden `single_protein_traj` object." The wrapper checks the instance attribute `self._SSTrajectory__single_protein_traj` — note the double-underscore **name mangling**, which makes the cache strictly private to the class — and if it is `None`, builds the merged all-proteins `SSProtein` via `__get_all_proteins()` before dispatching to the wrapped function. Every subsequent call finds the cache populated and skips construction entirely, so the expensive build happens exactly once per `SSTrajectory` instance, and only if some code path actually requires it.

```mermaid
sequenceDiagram
    participant C as Caller
    participant D as Decorated Method
    participant S as __single_protein_traj cache
    participant G as __get_all_proteins()

    C->>D: method call
    D->>S: is cache None?
    alt First touch (cache is None)
        D->>G: build merged SSProtein
        G-->>D: SSProtein (all protein atoms)
        D->>S: store once
    else Subsequent calls
        S-->>D: cached object reused
    end
    D-->>C: execute method body
```

Reading the sequence diagram: the branch structure is exactly what the decorator implements — the construction branch runs at most once per object lifetime, and all later invocations collapse to the cache hit path. This pattern gives SOURSOP a desirable property for exploratory analysis: loading a trajectory never pays for the merged view unless an analysis (such as an `overall_*` observable spanning all proteins) actually needs it.

Sources: [sstrajectory.py](/soursop/sstrajectory.py#L43-L73)

> [!TIP]
> The decorator reaches the cache through the mangled name `self._SSTrajectory__single_protein_traj` rather than `self.__single_protein_traj`. This is required because the cache is initialized in `__init__` as `self.__single_protein_traj = None` inside the class body, and the decorator — defined at *module* scope, outside the class — must use the mangled form to address it. If you extend `SSTrajectory` with new decorated methods, this name-mangling contract is the invariant to preserve.

Sources: [sstrajectory.py](/soursop/sstrajectory.py#L43-L73), [sstrajectory.py](/soursop/sstrajectory.py#L462-L466)

## Why the Merged View Is Deferred: the Cost Asymmetry

The codebase is candid about where loading time goes. Inside `__get_proteins()`, immediately before each per-chain `SSProtein` is appended to `proteinTrajectoryList`, a comment states: "NOTE that THIS is the line that is the source of most of the slowness for trajectory loading" — the `atom_slice`-based construction of each per-chain object is the dominant cost, and it is paid eagerly because chain identification is needed up front. The merged single-protein view, by contrast, is a *derived* convenience object: `__get_all_proteins()` must slice the same atoms again into one combined `SSProtein`, which would duplicate that dominant cost at load time for every trajectory, even when the caller only inspects individual chains.

The design mitigates this with an atom-index cache. During the eager per-chain extraction, `SSTrajectory` records `self.__protein_atom_indices` — "atom indices (in self.traj) of each protein, filled in when the proteins are extracted below." When the lazy build finally fires, `__get_all_proteins()` checks this cache first and, if present, reconstructs the merged `SSProtein` from the *exact same atom set* without re-running chain detection — which also guarantees the merged view includes precisely the residues in every group when manual `protein_grouping` was used.

Sources: [sstrajectory.py](/soursop/sstrajectory.py#L916-L930), [sstrajectory.py](/soursop/sstrajectory.py#L445-L448), [sstrajectory.py](/soursop/sstrajectory.py#L788-L796), [sstrajectory.py](/soursop/sstrajectory.py#L933-L935)

## Memory-Safe Caching: the `_readonly` Guard

Laziness and caching share a failure mode: handing out cached mutable state invites corruption. `SSProtein` addresses this with `_readonly()`, whose docstring documents the incident that motivated it: "Several SSProtein caches hand arrays back by reference; a caller that modified one in place (`com -= com.mean(axis=0)`) used to corrupt every later analysis on the object. Read-only arrays turn that into an immediate `ValueError` instead." The implementation is minimal — set `array.flags.writeable = False` and return the array — meaning cached derived arrays are returned by reference (zero-copy, no memory duplication) but write-protected, converting silent data corruption into a loud, immediate error at the offending line.

Sources: [ssprotein.py](/soursop/ssprotein.py#L65-L74)

This is the reason caching is *safe* to combine with by-reference returns in this codebase: the cache never duplicates array memory (performance win), and immutability converts the classic aliasing bug into a fast failure (correctness win). The two properties are inseparable parts of one decision.

Sources: [ssprotein.py](/soursop/ssprotein.py#L65-L74)

## I/O Fast Paths: Eliminating Redundant Parsing

The I/O layer contains three targeted optimizations, each documented with measured or structural justification.

**Parse-once path for self-topology PDB files.** When the trajectory file *is* the topology file — the common case for multi-model PDBs from PED downloads or NMR-style entries — `__readTrajectory()` detects this via `__same_pdb_file()` (which resolves real paths so `./x.pdb` and a symlink match) and calls `md.load_pdb()` directly instead of `md.load(file, top=file)`. The code comment quantifies the win: "~2x wall-clock; e.g. 59 s -> 31 s for a 520 MB, 1000-model, 6.4M-atom file. load_pdb() parses once and returns an identical trajectory."

**`pdblead` reuse.** When `pdblead=True` prepends the PDB's first frame to the trajectory, and the PDB is also the trajectory file, the already-parsed `traj[0]` is reused rather than triggering "a third full parse of the same file."

**XTC partial-frame recovery.** `_load_xtc_dropping_incomplete_final_frame()` handles trajectories still being written to disk: mdtraj counts the truncated final frame from its header but cannot decompress it, which would otherwise make `md.load` fail and lose *all* complete frames. The wrapper `_load_trajectory_file()` re-reads everything except the incomplete final frame — file-by-file for file lists — emitting a warning naming how many complete frames were kept.

| Fast path | Trigger condition | Avoided cost | Behavior if inapplicable |
|---|---|---|---|
| `md.load_pdb()` direct | trajectory file resolves to same PDB as topology | full second parse (~2x wall-clock) | falls back to `md.load(top=...)` |
| `pdblead` frame reuse | `pdblead=True` and PDB is the trajectory | third full parse | `md.load_frame(pdb, 0)` prepended |
| XTC frame recovery | final frame truncated mid-write | total load failure | reads N−1 complete frames, warns |

Sources: [sstrajectory.py](/soursop/sstrajectory.py#L680-L693), [sstrajectory.py](/soursop/sstrajectory.py#L714-L730), [sstrajectory.py](/soursop/sstrajectory.py#L76-L141)

The same-file detection and the unit-cell consistency check around `pdblead` are behavior-preserving by construction — the comments explicitly frame each optimization as producing "exactly the trajectory we just built." Deeper format-handling details belong on [Trajectory I/O and Format Handling](18-trajectory-i-o-and-format-handling); the point here is that each path exists to avoid redundant work, not to change semantics.

Sources: [sstrajectory.py](/soursop/sstrajectory.py#L680-L693), [sstrajectory.py](/soursop/sstrajectory.py#L714-L730)

## Deferred Imports: Breaking Cycles and Keeping Extras Optional

Three distinct deferred-import patterns appear, each solving a different problem.

**`TYPE_CHECKING` guards for type-only dependencies.** `ped/ensemble.py` and `ped/entry.py` both import `SSTrajectory` only under `if TYPE_CHECKING:` — the string annotation `"SSTrajectory"` needs the name for static checkers, but importing the trajectory module at PED-module import time would create a circular dependency (the trajectory layer is the heaviest module in the package) and slow the lightweight PED client's import. Correspondingly, `ssprotein.py` carries a commented-out `# from .sstrajectory import SSTrajectory`, marking the cycle that was deliberately severed.

**Function-local imports for on-demand work.** `PEDEnsembleSummary.load()` performs `from .ensemble import load_ensemble` *inside the method body*, so the ensemble-downloading machinery is imported only when a user actually requests coordinates.

**Optional-dependency guards.** The plugin skeleton in `plugins/sparrow_plugin/__init__.py` documents the policy directly: "we do not want to make plugins hard dependencies for SOURSOP, so if you are providing a plugin that requires additional packages which may or may not be available please ensure that any import statements are wrapped as a try/except block," recommending the `as _<name>` alias so "the imported module cannot be imported from the calling Python code." A version-compatibility variant appears in `ssprotein.py`: `QhullError` is imported from `scipy.spatial`, falling back to the private `scipy.spatial.qhull` module for scipy < 1.8. And in the PED HTTP layer, `_user_agent()` imports `__version__` lazily with a try/except for broken installs.

| Import pattern | Location | Problem solved |
|---|---|---|
| `if TYPE_CHECKING:` | `ped/ensemble.py`, `ped/entry.py` | circular dependency + heavy import cost for type hints |
| function-local import | `PEDEnsembleSummary.load()` | defer downloading machinery until coordinates requested |
| try/except guard | `sparrow_plugin`, `_user_agent()`, scipy compat | optional/missing dependencies degrade gracefully |
| `as _<name>` aliasing | plugin skeleton | preserve modularity; no namespace leakage |

Sources: [ped/ensemble.py](/soursop/ped/ensemble.py#L35-L37), [ped/entry.py](/soursop/ped/entry.py#L27-L29), [ped/entry.py](/soursop/ped/entry.py#L92-L113), [ssprotein.py](/soursop/ssprotein.py#L29-L32), [ssprotein.py](/soursop/ssprotein.py#L44), [plugins/sparrow_plugin/__init__.py](/soursop/plugins/sparrow_plugin/__init__.py#L10-L26), [ped/_http.py](/soursop/ped/_http.py#L64-L70)

> [!TIP]
> The laziness is deliberately *selective*, not dogmatic: `sstrajectory.py` imports `mdtraj`, NumPy, `functools` partial/wraps, and `multiprocessing` `Pool`/`cpu_count` eagerly at module scope, because the trajectory layer's fundamental dependencies are needed on virtually every call. The deferred patterns are reserved for edges of the dependency graph — type-only references, cross-layer cycles, and optional extras. When adding code here, match that rule: defer only what is genuinely conditional.

Sources: [sstrajectory.py](/soursop/sstrajectory.py#L28-L38)

## Network-Level Laziness: the PED Client Architecture

The Protein Ensemble Database client applies the same "pay only when needed" principle to network I/O, and its layering makes that principle structural.

**Metadata-first data model.** `PEDEntry` and its nested frozen dataclasses (`PEDEnsembleSummary`, `PEDChainStats`) are explicitly described as "a light, typed view of the JSON record PED returns for an entry... keeps the full JSON as `raw` for anything else." Search results populate these lightweight objects *without downloading any coordinates*; `PEDEnsembleSummary.ped_statistics` is even documented as empty for search results ("search results never include one"). Coordinates are acquired only through `.load()`, which delegates to `load_ensemble` and returns an `SSTrajectory` with one frame per conformer.

**Single network chokepoint.** Every HTTP request passes through one function, `_request()`, implemented with the Python standard library only ("no extra dependency"), with a deliberately generous `DEFAULT_TIMEOUT = 120.0` seconds because "ensemble downloads can be tens of MB."

**On-demand asset granularity.** `ENSEMBLE_ASSETS` enumerates sixteen per-ensemble assets (`weights`, `dssp-consensus`, `gyration-global`, and so on) that can each be fetched individually — the client never forces a bulk download when one asset is needed.

**Download reuse.** `download_ensemble()` documents file-level caching: "If that file already exists it is reused rather than downloaded again, unless `overwrite=True`" — saved as `<directory>/<PEDxxxxxeNNN>.pdb`, one model per conformer. The payload-parsing helper `_extract_pdb()` also avoids temp-file round-trips by inspecting and decompressing gzip/tar containers in memory via `io.BytesIO`.

```mermaid
sequenceDiagram
    participant U as User code
    participant E as PEDEntry / Summary
    participant H as _http._request()
    participant D as Disk cache

    U->>E: search / get_entry (metadata only)
    Note over E: light dataclasses, no coordinates
    U->>E: summary.load()
    E->>E: local import of load_ensemble
    E->>D: <PEDxxxxxeNNN>.pdb exists?
    alt cached on disk
        D-->>E: reuse file
    else first acquisition
        E->>H: GET ensemble-pdb (timeout 120 s)
        H-->>E: bytes (gzip/tar/plain PDB)
        E->>E: _extract_pdb() in-memory
    end
    E-->>U: SSTrajectory (1 frame per conformer)
```

Sources: [ped/entry.py](/soursop/ped/entry.py#L12-L16), [ped/entry.py](/soursop/ped/entry.py#L79-L113), [ped/_http.py](/soursop/ped/_http.py#L1-L17), [ped/_http.py](/soursop/ped/_http.py#L26-L28), [ped/ensemble.py](/soursop/ped/ensemble.py#L40-L47), [ped/ensemble.py](/soursop/ped/ensemble.py#L151-L167), [ped/ensemble.py](/soursop/ped/ensemble.py#L70-L128)

## Pattern Comparison: Eager vs. Lazy Trade-offs

For an advanced audience evaluating whether to extend these patterns, the honest summary is that every laziness decision here buys startup/memory performance at the price of a first-call cost and a code-comprehension cost:

| Decision | Eager alternative | What laziness saves | Cost incurred |
|---|---|---|---|
| Decorated single-protein view | build merged `SSProtein` in `__init__` | duplicate `atom_slice` cost on every load | first analysis call is slower; cache hidden behind name mangling |
| `__protein_atom_indices` cache | re-run chain detection on lazy build | redundant topology traversal | one list-of-lists held per instance |
| `_readonly` cache return | copy arrays on every access | zero-copy cache reuse | callers cannot mutate returned arrays |
| same-PDB `load_pdb()` path | `md.load(top=...)` | ~2x wall-clock on multi-model PDBs | requires path-resolution check (`__same_pdb_file`) |
| `TYPE_CHECKING` PED imports | import `SSTrajectory` at module load | breaks import cycle; lighter PED import | annotations need string quotes |
| metadata-first PED dataclasses | download coordinates eagerly | tens-of-MB transfers for browsing | `.load()` network round-trip when needed |
| plugin try/except imports | hard dependency on extras | optional installs stay installable | import failure must be handled with a clear message |

Sources: [sstrajectory.py](/soursop/sstrajectory.py#L43-L73), [sstrajectory.py](/soursop/sstrajectory.py#L916-L935), [ssprotein.py](/soursop/ssprotein.py#L65-L74), [sstrajectory.py](/soursop/sstrajectory.py#L680-L693), [ped/entry.py](/soursop/ped/entry.py#L92-L113), [plugins/sparrow_plugin/__init__.py](/soursop/plugins/sparrow_plugin/__init__.py#L10-L26)

## Putting It Together

SOURSOP's performance design follows a single principle applied at five scales: measure what is expensive (per-chain `atom_slice`, full file re-parses, tens-of-MB downloads), make that cost conditional, and when caching it, protect the cache from mutation. The pieces compose — the lazy merged trajectory reuses the eager extraction's atom indices; the read-only guards make by-reference caching safe; the deferred imports keep the lazy PED client from dragging in the trajectory layer until coordinates are actually requested. To extend this system as a contributor, study the decorator contract for new `SSTrajectory` methods, mirror the plugin import policy for new optional integrations (see [Plugin System](21-plugin-system)), and profile with the same candid comments the codebase itself uses.

For the client-side workflow this enables, continue with [Protein Ensemble Database Client](19-protein-ensemble-database-client); for how the loaded objects behave day-to-day, see [Core Concepts: SSTrajectory and SSProtein](3-core-concepts-sstrajectory-and-ssprotein); for how the I/O fast paths interact with file formats, see [Trajectory I/O and Format Handling](18-trajectory-i-o-and-format-handling).
