

This page gets you from zero to your first SOURSOP analysis in a few minutes: installing the package, loading a trajectory, computing your first polymer-physics observables, and understanding the two objects every SOURSOP analysis is built on. SOURSOP (Simulation Analysis Of Unfolded Regions Of Proteins) is a Python package for analyzing all-atom and coarse-grained simulations of intrinsically disordered and unfolded proteins, built on top of MDTraj's trajectory I/O with an analysis layer designed specifically for disordered-state science.

Sources: [index.rst](docs/index.rst#L1-L8), [README.md](README.md#L1-L20)

## Step 0: Install SOURSOP

SOURSOP requires **Python 3.9 or newer**; all other dependencies (MDTraj ≥ 1.9.5, NumPy, SciPy, pandas, matplotlib, and a few smaller libraries) are resolved automatically by the installer, so a single command is normally all that is needed.

Sources: [installation.rst](docs/usage/installation.rst#L4-L12), [pyproject.toml](pyproject.toml#L21-L51)

For the stable release from PyPI, use `pip` or `uv`:

```bash
pip install soursop
# or
uv pip install soursop
```

If you want the latest development version directly from the `master` branch on GitHub:

```bash
pip install "git+https://github.com/holehouse-lab/soursop.git"
```

| Install route | Command | When to use |
|---|---|---|
| pip (PyPI) | `pip install soursop` | Most users; stable release |
| uv (PyPI) | `uv pip install soursop` | Faster, drop-in pip replacement |
| pip from GitHub | `pip install "git+https://github.com/holehouse-lab/soursop.git"` | Latest unreleased features |
| conda hybrid | `conda install mdtraj` (from conda-forge), then `pip install soursop` | You manage environments with conda |
| Editable/source | `pip install -e ".[test]"` after cloning | Contributing or modifying SOURSOP |

The conda route is worth knowing about: SOURSOP itself always installs from PyPI with `pip`, but if you prefer conda environments, install MDTraj from `conda-forge` first and then `pip install soursop` into the same environment. For editable/development installs, clone the repository and run `pip install -e ".[test]"` so source-tree changes take effect immediately.

Sources: [README.md](README.md#L43-L59), [installation.rst](docs/usage/installation.rst#L14-L88), [installation.rst](docs/usage/installation.rst#L90-L175)

**Verify the installation** before continuing:

```bash
python -c "import soursop; print(soursop.__version__)"
```

If this prints a version string, you are ready to load your first trajectory.

Sources: [README.md](README.md#L53-L59), [installation.rst](docs/usage/installation.rst#L30-L44)

## Step 1: Your First Analysis

The complete "hello world" of SOURSOP fits in a handful of lines:

```python
import numpy as np
from soursop.sstrajectory import SSTrajectory

# read in a trajectory (trajectory file + topology file)
traj = SSTrajectory('traj.xtc', 'start.pdb')

# extract the first protein chain (an SSProtein object)
protein = traj.proteinTrajectoryList[0]

# ensemble-average radius of gyration and end-to-end distance
rg  = np.mean(protein.get_radius_of_gyration())
ree = np.mean(protein.get_end_to_end_distance())

# ensemble-average inter-residue distance map
dmap = protein.get_distance_map()
```

Sources: [README.md](README.md#L61-L95)

The workflow from install to result is a straight line:

```mermaid
flowchart LR
    A["pip install soursop"] --> B["import SSTrajectory"]
    B --> C["SSTrajectory('traj.xtc', 'start.pdb')"]
    C --> D["protein = traj.proteinTrajectoryList[0]"]
    D --> E["protein.get_radius_of_gyration()"]
    E --> F["np.mean(...) → ensemble average"]
```

Every observable function returns a **per-frame NumPy array** — one value per simulation frame — so any standard NumPy statistic (`.mean()`, `.std()`, `.max()`) applies directly. The map functions differ slightly: `get_distance_map()` returns the mean map plus a standard-deviation map `(dmap, dstd)`, and `get_contact_map()` returns the contact map plus a contact-order array `(cmap, corder)`.

Sources: [examples.rst](docs/usage/examples.rst#L13-L48), [index.rst](docs/index.rst#L53-L62)

> [!TIP]
> **One gotcha before you run anything**: SOURSOP applies *no* periodic-boundary corrections. It never re-images or unwraps coordinates, so your trajectory must already contain whole molecules. If your MD engine wrote wrapped coordinates, re-image first (`gmx trjconv -pbc mol -center`, or `traj.make_molecules_whole()` in mdtraj, which returns a new trajectory). `SSTrajectory` checks for the tell-tale signature of a wrapped chain on load — two bonded atoms further apart than half the box — and warns you if it finds one.

Sources: [overview.rst](docs/usage/overview.rst#L92-L104), [sstrajectory.py](soursop/sstrajectory.py#L363-L372)

## The Two Objects Behind Everything

SOURSOP's API rests on exactly two classes, and understanding their relationship is the single most important concept for a new user:

```mermaid
flowchart TD
    A["SSTrajectory<br/>(system-level object)"] -->|"wraps"| B["mdtraj.Trajectory<br/>(low-level I/O + coordinates)"]
    A -->|"chain detection on load"| C["proteinTrajectoryList"]
    C --> D["SSProtein #0<br/>(chain 1)"]
    C --> E["SSProtein #1<br/>(chain 2)"]
    D --> F["Single-chain analyses:<br/>Rg, Rh, end-to-end, scaling,<br/>maps, DSSP, SASA, dihedrals"]
    A --> G["System-wide analyses:<br/>inter-chain distance & contact maps"]
```

**`SSTrajectory`** is the top-level, *system-level* object. You construct it from a trajectory file plus a topology (PDB) file; it wraps the underlying MDTraj trajectory, automatically identifies the distinct protein chains in the system, and exposes inter-chain analyses (for example, inter-chain distance and contact maps for multi-chain phase-separating systems or protein complexes).

Sources: [overview.rst](docs/usage/overview.rst#L54-L62)

**`SSProtein`** is where the bulk of single-chain analysis lives: global dimensions (Rg, Rh, end-to-end distance, asphericity), polymer scaling, distance and contact maps, secondary structure, solvent accessibility, dihedral angles, and arbitrary inter-residue/inter-atomic distances. You access chains through `SSTrajectory.proteinTrajectoryList` — one `SSProtein` per protein chain — and for multi-chain systems you simply iterate over that list.

Sources: [overview.rst](docs/usage/overview.rst#L64-L86)

| | `SSTrajectory` | `SSProtein` |
|---|---|---|
| Scope | Whole system | One protein chain |
| Created by | `SSTrajectory('traj.xtc', 'start.pdb')` | Automatic, during loading |
| Accessed via | the object itself | `traj.proteinTrajectoryList[i]` |
| Typical analyses | Inter-chain distances/contacts, multi-chain systems | Rg, Rh, end-to-end, scaling exponent ν, distance/contact maps, DSSP/BBSEG, SASA, dihedrals |
| Underlying data | Wraps `mdtraj.Trajectory` (exposed as `.traj`) | Per-chain coordinates and topology |

Sources: [overview.rst](docs/usage/overview.rst#L49-L86), [sstrajectory.py](soursop/sstrajectory.py#L255-L260)

SOURSOP works with both **all-atom** trajectories and **one-bead-per-residue coarse-grained** trajectories (a single `CA` bead per residue); the coarse-grained case is auto-detected on load, so your analysis code does not change between resolutions. Two-bead (CA backbone / CB sidechain) coarse-grained models are also supported and detected per-chain.

Sources: [overview.rst](docs/usage/overview.rst#L88-L90), [sstrajectory.py](soursop/sstrajectory.py#L353-L361)

## Loading Options You Will Actually Use

The constructor is forgiving, with every option having a sensible default. These are the parameters you are most likely to need early on:

| Parameter | Default | What it does |
|---|---|---|
| `trajectory_filename` | required | Trajectory file (`traj.xtc`, `traj.dcd`, ...). An XTC whose *final* frame was incompletely written is read by dropping that frame, with a warning |
| `pdb_filename` | required | Topology file (normally your `START.pdb`) |
| `TRJ` | `None` | Pass a pre-loaded `mdtraj.Trajectory` instead of files — avoids slow disk round-trips in scripted pipelines |
| `pdblead` | `False` | Treat the PDB file as the first frame of the trajectory (useful for RMSD/Q against a reference) |
| `extra_valid_residue_names` | `None` | Recognize additional residue names as protein (e.g. non-standard polymer residues like `XXX`) |
| `explicit_residue_checking` | `False` | Check every residue in every chain — needed for `.gro` topologies that lack explicit chains, so solvent is not swept in |
| `protein_grouping` | `None` | Manually define protein groups as lists of residue indices |
| `check_whole_molecules` | `True` | Warn (`SSWarning`) if a chain appears split across the periodic boundary; `'raise'` turns this into an error, `False` skips the check |

Sources: [sstrajectory.py](soursop/sstrajectory.py#L272-L382), [sstrajectory.py](soursop/sstrajectory.py#L72-L130)

The `TRJ` keyword is particularly handy once you move beyond single-file analysis — SOURSOP accepts in-memory mdtraj objects directly:

```python
import mdtraj as md
mdtraj_traj = md.load('traj.xtc', top='start.pdb')
traj = SSTrajectory(TRJ=mdtraj_traj)
protein = traj.proteinTrajectoryList[0]
```

Sources: [examples.rst](docs/usage/examples.rst#L34-L48), [sstrajectory.py](soursop/sstrajectory.py#L286-L292)

> [!TIP]
> **Performance note for impatient users**: chain detection is deliberately lazy and repeated queries are memoized. Expensive lookups inside an `SSProtein` happen once, so looping over analyses on the same object stays fast — do not worry about calling multiple getter methods on the same chain.

Sources: [sstrajectory.py](soursop/sstrajectory.py#L39-L69), [overview.rst](docs/usage/overview.rst#L73-L74)

## What Your First Commands Return

A quick cheat-sheet for the observables in the minimal example — note that every ensemble-average observable also accepts an optional per-frame `weights` vector, applied consistently across the whole package for reweighted ensembles:

| Call | Returns | Shape / meaning |
|---|---|---|
| `protein.get_radius_of_gyration()` | `ndarray` | Per-frame Rg in Å, shape `(n_frames,)`; use `.mean()` for the ensemble average |
| `protein.get_end_to_end_distance()` | `ndarray` | Per-frame end-to-end distance in Å |
| `protein.get_asphericity()` | `ndarray` | Per-frame shape descriptor: 0 = spherical, 1 = rod-like |
| `protein.get_distance_map()` | `(dmap, dstd)` | Mean + std inter-residue distance maps |
| `protein.get_contact_map()` | `(cmap, corder)` | Contact map + contact-order array |
| `protein.get_inter_residue_COM_distance(10, 20)` | `ndarray` | Per-frame center-of-mass distance between residues 10 and 20 |
| `..._get_radius_of_gyration(weights=w)` | `ndarray` | Same, computed under a reweighted ensemble |

Sources: [examples.rst](docs/usage/examples.rst#L13-L46), [index.rst](docs/index.rst#L53-L62), [index.rst](docs/index.rst#L57-L58)

Everything sits in one flat module layout inside the package — the two classes above, plus focused modules for NMR observables, PRE, HDX, reweighting, sampling quality, and the PED client:

```
soursop/
├── sstrajectory.py   # SSTrajectory — loading, chain detection, inter-chain analysis
├── ssprotein.py      # SSProtein   — the single-chain analysis engine
├── ssnmr.py          # chemical shifts, J-couplings, NOE distances
├── sspre.py          # PRE profiles (spin-label cloud model)
├── sshdx.py          # HDX protection factors
├── ssbme.py          # BME / iBME / BMECustom reweighting
├── sscoper.py        # COPER / iCOPER reweighting
├── sssampling.py     # PENGUIN sampling-quality assessment
├── ped/              # Protein Ensemble Database client
└── plugins/          # extension system
```

Sources: [overview.rst](docs/usage/overview.rst#L107-L115)

## Try It With Real Data — No Simulation Needed

You do not need your own MD trajectories to try SOURSOP. The `soursop.ped` module searches the [Protein Ensemble Database](https://proteinensemble.org) and loads a deposited ensemble straight into an `SSTrajectory`, and the repository ships worked notebooks you can follow end-to-end — e.g. `demo_examples/ped_examples/01_getting_started.ipynb`, which walks from a PED search through loading and analyzing Sic1 ensembles, and `demo_examples/actr_analysis/rg_analysis_of_actr.ipynb`, whose Rg-distribution output is shown below.

![ACTR Rg distribution from the worked example](https://github.com/holehouse-lab/soursop/blob/master/demo_examples/actr_analysis/figures/actr_rg_distribution.pdf?raw=true)

Sources: [01_getting_started.ipynb](demo_examples/ped_examples/01_getting_started.ipynb#L1-L35), [README.md](demo_examples/ped_examples/README.md#L1-L10)

## Where to Go Next

You now have SOURSOP installed, a trajectory loaded, and your first observables computed. The natural reading order from here:

1. **[Core Concepts: SSTrajectory and SSProtein](3-core-concepts-sstrajectory-and-ssprotein)** — go deeper on the object model, multi-chain systems, and what `SSTrajectory` handles behind the scenes.
2. **[Worked Examples and Notebooks](4-worked-examples-and-notebooks)** — copy-pasteable, end-to-end IDP analysis recipes, including the repository's demo notebooks.
3. **[Global Dimensions and Gyration Tensor](6-global-dimensions-and-gyration-tensor)** — your first deep dive into the observables you just computed (Rg and friends).
4. **[Architecture Overview: Layering on MDTraj](5-architecture-overview-layering-on-mdtraj)** — how SOURSOP builds on MDTraj, useful once you want to mix raw mdtraj calls with SOURSOP analyses.

If you plan to compare ensembles against experiment or reweight frames, [Frame Weights System](14-frame-weights-system) explains the `weights=` keyword you saw above; if you want to skip running simulations entirely, [Protein Ensemble Database Client](19-protein-ensemble-database-client) covers downloading ready-made IDP ensembles.
