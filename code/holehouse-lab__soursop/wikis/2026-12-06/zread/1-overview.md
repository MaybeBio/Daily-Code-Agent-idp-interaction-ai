

This page gives you a mental model of SOURSOP before you write any code: what the package is, why it exists, how its pieces fit together, and where to go next. No prior experience with SOURSOP is assumed, but basic familiarity with Python and the idea of a molecular-dynamics trajectory will help.

## What is SOURSOP?

**SOURSOP** — **S**imulation analysis **O**f **U**nfolded **R**egion**S** **O**f **P**roteins — is a Python package for analyzing conformational ensembles of intrinsically disordered proteins (IDPs), unfolded states, and other flexible biopolymers, in both all-atom and coarse-grained representations. It was originally developed by Jared Lalmansingh and Alex Holehouse in the Pappu and Holehouse labs at Washington University in St. Louis, is published under the LGPLv3 license, and supports Python 3.9 through 3.14. The current release is the 2.0.x series.

Sources: [README.md](README.md#L1-L33), [docs/index.rst](docs/index.rst#L4-L13)

The key architectural decision is stated in one sentence: SOURSOP is **built on top of MDTraj**, which handles trajectory reading/writing and the low-level atomic representation, while SOURSOP itself concentrates on the **analysis layer** — routines specifically chosen for characterizing disordered states through the lens of polymer physics. Installation is a single `pip install soursop`, and the docs also cover conda and source installs.

Sources: [docs/usage/overview.rst](docs/usage/overview.rst#L1-L14), [README.md](README.md#L35-L58)

## Why SOURSOP exists

Most molecular-simulation analysis tools are oriented toward **folded proteins**: RMSD to a native state, secondary-structure stability, binding-pocket geometry. Disordered proteins have *no single reference structure*, so the scientifically meaningful questions — and therefore the right observables — are different. SOURSOP instead exposes polymer-physics-aware quantities: global dimensions, internal scaling, distance/contact maps, local structure, solvent exposure, and synthetic experimental observables such as NMR chemical shifts and PRE profiles.

Sources: [docs/index.rst](docs/index.rst#L16-L31), [README.md](README.md#L16-L33)

A second design commitment matters for everything downstream: besides the pre-built routines, SOURSOP gives rapid access to **all** inter-residue and inter-atomic distances, so custom observables are straightforward to build on top of the same objects.

Sources: [docs/index.rst](docs/index.rst#L31-L34)

## Architecture at a glance

To read the diagram below: each box is a layer, arrows show "produces" or "is accessed through", and the dotted arrow is the reweighting data flow. Everything you do starts from an entry point, funnels through `SSTrajectory` → `SSProtein`, and ultimately bottoms out in MDTraj, which touches the trajectory files on disk.

```mermaid
flowchart TB
    subgraph userspace["Your code (scripts and notebooks)"]
        U1["from soursop.sstrajectory import SSTrajectory"]
    end

    subgraph entry["Entry points"]
        ST["SSTrajectory<br/>system-level loader"]
        PED["ped sub-package<br/>Protein Ensemble Database client"]
    end

    subgraph chain["Per-chain analysis"]
        SP["SSProtein<br/>the single-chain analysis engine"]
    end

    subgraph domain["Domain modules"]
        D["ssnmr - sspre - sshdx<br/>sssampling - ssmutualinformation"]
    end

    subgraph reweight["Ensemble reweighting"]
        R["ssbme - sscoper<br/>produce per-frame weights"]
    end

    subgraph support["Shared support"]
        S["ssutils - sstools - ssdata - sspolymer<br/>ssexceptions - plugins/"]
    end

    CORE["MDTraj<br/>trajectory I/O + atomic representation"]
    F["Files on disk<br/>XTC - DCD - PDB"]

    U1 --> ST
    U1 --> PED
    PED -- "load_ensemble() returns an SSTrajectory" --> ST
    ST -- "proteinTrajectoryList" --> SP
    SP --> D
    R -. "weights vector consumed by every observable" .-> D
    SP --> S
    ST --> CORE
    SP --> CORE
    CORE --> F
```

The layering is literal in the code: `SSTrajectory` imports `mdtraj` directly, wraps its trajectory object, and hands out `SSProtein` instances per detected protein chain. Notably, the chain-splitting work is **lazy** — a decorated accessor loads and splits the full protein trajectory only the first time you actually need it.

Sources: [soursop/sstrajectory.py](soursop/sstrajectory.py#L21-L68), [docs/usage/overview.rst](docs/usage/overview.rst#L12-L14)

> [!TIP]
> Every ensemble-averaging observable accepts an optional `weights=...` argument, applied consistently across the whole package. The reweighting modules (`ssbme`, `sscoper`) and the PED client produce exactly this kind of per-frame weight vector, so a reweighted analysis is usually a one-argument change: `protein.get_radius_of_gyration(weights=my_weights)`.

## The two core objects

Two objects underpin almost all analysis in SOURSOP. The canonical pattern is two lines to go from files to analysis-ready objects:

```python
TO = SSTrajectory('traj.xtc', 'start.pdb')   # system-level object
P  = TO.proteinTrajectoryList[0]             # one protein chain
# ... run analyses on P ...
```

| | `SSTrajectory` | `SSProtein` |
|---|---|---|
| **Scope** | The entire simulated system | One protein chain |
| **How you get one** | `SSTrajectory('traj.xtc', 'start.pdb')` | `TO.proteinTrajectoryList[0]` |
| **What it wraps** | The full underlying MDTraj trajectory | A per-chain MDTraj trajectory |
| **Responsibilities** | Loading, chain detection, inter-chain analyses (distance/contact maps for multi-chain systems), parallel loading of many trajectories | Global dimensions, polymer scaling, distance/contact maps, secondary structure, SASA, dihedrals, and experimental forward models |
| **Performance behavior** | Defers chain splitting until first use | Memoizes expensive lookups; repeated queries are fast |

Sources: [docs/usage/overview.rst](docs/usage/overview.rst#L35-L74), [README.md](README.md#L60-L84)

For multi-chain systems (e.g., phase-separating mixtures or protein complexes), you iterate over `proteinTrajectoryList` — one `SSProtein` per chain — and use the `SSTrajectory` inter-chain methods for cross-chain observables.

Sources: [docs/usage/overview.rst](docs/usage/overview.rst#L43-L75)

> [!TIP]
> SOURSOP never re-images coordinates: it applies no periodic-boundary corrections and never uses the minimum-image convention (outside opt-in flags on inter-chain methods). Your trajectory must therefore contain **whole molecules** — re-image wrapped simulation output before loading. `SSTrajectory` checks for the tell-tale signature of a wrapped chain on load (two bonded atoms further apart than half the box) and warns you if it finds one.

## The analysis landscape

SOURSOP is organized into a small number of focused modules, prefixed `ss` at the package root. This table maps what you might want to compute to the module that provides it:

| Capability | Module(s) | Representative entry point |
|---|---|---|
| Global dimensions & shape (Rg, Rh, end-to-end, asphericity, gyration tensor) | `ssprotein` | `protein.get_radius_of_gyration()`, `protein.get_asphericity()` |
| Inter-residue / inter-atomic distances, distance & contact maps | `ssprotein`, `sstrajectory` | `protein.get_distance_map()`, `protein.get_contact_map()` |
| Secondary structure (per-frame DSSP, BBSEG torsion classes) | `ssprotein` | DSSP/BBSEG routines on `SSProtein` |
| Coarse-grained SASA (one-bead-per-residue force fields: Mpipi, HPS, KH) | `ssprotein` + `ssdata` | SASA routines with the force field named, e.g. `forcefield='mpipi-gg'` |
| NMR observables (random-coil shifts, ³J(HN,Hα) couplings, NOE distances) | `ssnmr` | `ssnmr` routines on trajectories |
| PRE intensity ratios & profiles (spin-label cloud model) | `sspre` | `SSPRE` class |
| HDX protection factors (Best–Vendruscolo ln(P)) | `sshdx` | per-residue `(n_frames, n_residues)` output |
| BME / maximum-entropy reweighting | `ssbme`, `sscoper` | `BME`, `iBME`, `BMECustom`, `COPER`, `iCOPER` classes |
| Sampling convergence assessment | `sssampling` | `SamplingQuality` class, PENGUIN support |
| Dihedral mutual information | `ssmutualinformation` | `protein.get_dihedral_mutual_information()` |
| Real ensembles from the Protein Ensemble Database | `ped` | `ped.search()`, `ped.load_ensemble()` |
| Polymer physics of numbers (e.g. overlap concentration) | `sspolymer` | standalone functions |

Sources: [docs/usage/overview.rst](docs/usage/overview.rst#L86-L119), [docs/index.rst](docs/index.rst#L21-L31), [README.md](README.md#L21-L33)

Two resolutions are supported out of the box: all-atom trajectories and one-bead-per-residue coarse-grained trajectories (a single `CA` bead per residue); the coarse-grained case is **auto-detected** on load, and coarse-grained SASA uses each force field's own per-residue bead sizes rather than atomic van der Waals radii.

Sources: [docs/usage/overview.rst](docs/usage/overview.rst#L77-L78), [README.md](README.md#L28-L33)

## Inside the repository

The repository is organized around one module per concern, plus data, plugins, tests, and runnable examples:

```text
soursop/
├── sstrajectory.py            # SSTrajectory — system-level loader
├── ssprotein.py               # SSProtein   — single-chain analysis engine
├── ssnmr.py / sspre.py / sshdx.py      # experimental forward models
├── ssbme.py / sscoper.py               # ensemble reweighting
├── sssampling.py / ssmutualinformation.py  # diagnostics
├── ssutils.py / sstools.py / ssdata.py / sspolymer.py  # shared support
├── ssexceptions.py            # SSException — the one user-facing error type
├── ped/                       # Protein Ensemble Database REST client
├── plugins/sparrow_plugin/    # example user-contributed plugin
├── data/                      # reference tables (bead sizes, BBSEG, excluded volume)
└── tests/                     # extensive pytest suite (bugfix + regression tests)
demo_examples/                 # runnable notebooks: ACTR analysis, PED tutorial series, SAXS reweighting
docs/                          # Sphinx documentation (usage guides + per-module API references)
```

Sources: [docs/usage/overview.rst](docs/usage/overview.rst#L86-L119), [soursop/__init__.py](soursop/__init__.py#L20-L51)

The bundled notebooks double as executable documentation. The `pnt_saxs_reweighting` example — reweighting a PNT ensemble against SAXS data — produces figures like these directly from the repository's example workflows:

![Guinier analysis figure from the bundled PNT SAXS reweighting example](https://github.com/holehouse-lab/soursop/blob/master/demo_examples/pnt_saxs_reweighting/guiner_analysis/pnt_guinier.png?raw=true)

![Maximum-entropy form factor (MFF) fit from the bundled PNT SAXS reweighting example](https://github.com/holehouse-lab/soursop/blob/master/demo_examples/pnt_saxs_reweighting/mff_analysis/pnt_MFF_fit.png?raw=true)

Sources: [demo_examples/pnt_saxs_reweighting](demo_examples/pnt_saxs_reweighting/README.md#L1-L30)

## A second entry point: real ensembles from PED

Beyond local files, the `ped` sub-package wraps the REST API of the Protein Ensemble Database — the main public repository of IDP conformational ensembles — so published ensembles load straight into SOURSOP as ordinary `SSTrajectory` objects:

```python
from soursop import ped

ped.search("alpha-synuclein")            # -> ['PED00024', ...]
traj = ped.load_ensemble("PED00001e001") # one frame per conformer
rg = traj.proteinTrajectoryList[0].get_radius_of_gyration()
```

Sources: [soursop/ped/__init__.py](soursop/ped/__init__.py#L1-L45)

This means the entire `SSProtein` analysis surface you just saw applies unchanged to curated, published ensembles — no file conversion required.

## Design principles you will notice

Three engineering patterns recur as you use the package. First, **lazy loading**: `SSTrajectory` defers building per-chain `SSProtein` objects until you first touch `proteinTrajectoryList`, keeping load time proportional to what you actually use. Second, **defensive caching**: expensive `SSProtein` computations are memoized, and cached arrays are marked read-only so accidental in-place modification raises immediately instead of silently corrupting later analyses. Third, **one error type**: every user-facing error is raised as `SSException`, and every user-facing warning flows through `SSWarning`, so error handling is uniform. Resilience is handled at the boundary too — an XTC whose final frame was only partly written (e.g., a still-running simulation) is read frame-by-frame and salvaged with a warning rather than failing outright.

Sources: [soursop/sstrajectory.py](soursop/sstrajectory.py#L37-L68), [soursop/sstrajectory.py](soursop/sstrajectory.py#L84-L120), [soursop/ssprotein.py](soursop/ssprotein.py#L57-L67), [docs/usage/overview.rst](docs/usage/overview.rst#L117-L119)

The package is also designed to be **extended**: user-contributed plugins live in `soursop/plugins` (a `sparrow_plugin` example is bundled), and the development documentation walks through the contribution workflow.

Sources: [docs/usage/overview.rst](docs/usage/overview.rst#L119-L120), [README.md](README.md#L106-L110)

## Where to go next

The intended reading path from here, in order:

1. **[Quick Start](2-quick-start)** — install SOURSOP and load your first trajectory in minutes.
2. **[Core Concepts: SSTrajectory and SSProtein](3-core-concepts-sstrajectory-and-ssprotein)** — go deeper on the two objects introduced above.
3. **[Worked Examples and Notebooks](4-worked-examples-and-notebooks)** — the bundled notebooks (ACTR analysis, PED tutorials, SAXS reweighting) as guided walkthroughs.
4. **[Architecture Overview: Layering on MDTraj](5-architecture-overview-layering-on-mdtraj)** — how SOURSOP wraps MDTraj internally, including the lazy-loading and caching machinery.

When you need a specific capability, the Deep Dive section has dedicated pages — for example **[Frame Weights System](14-frame-weights-system)** for the `weights` design and **[Protein Ensemble Database Client](19-protein-ensemble-database-client)** for the `ped` sub-package.
