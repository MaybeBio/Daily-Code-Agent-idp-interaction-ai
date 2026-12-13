

Welcome to **HyresBuilder** — a Python toolkit for preparing and running coarse-grained molecular dynamics (MD) simulations with the **HyRes protein model** and the **iConRNA model**, powered by OpenMM. In roughly ten minutes, this page walks you from a bare amino-acid sequence to a production MD trajectory on a GPU. You will install the package, generate a coarse-grained (CG) structure, build its PSF topology, and launch your first simulation — no prior knowledge of the force field internals required.

HyresBuilder currently ships as **v3.5.0** (MIT license) and exposes three core capabilities: constructing CG structures from sequence, converting all-atom PDBs into CG models, and assembling complete OpenMM force fields for both protein and RNA systems.

Sources: [README.md](README.md#L1-L12), [HyresBuilder/__init__.py](HyresBuilder/__init__.py#L1-L14)

> [!TIP]
> HyresBuilder's submodules are imported directly — e.g. `from HyresBuilder import PeptideBuilder` — rather than through the top-level package object. If an import fails with a message about `psfgen`, the package is telling you its conda-only dependency is missing; see [Installation](#prerequisites--installation) below.

---

## The Workflow at a Glance

Every HyresBuilder simulation follows the same three-stage pipeline. The route you take in Step 1 depends on your starting point: a sequence (fastest) or an existing all-atom PDB structure.

```mermaid
flowchart LR
    A["Your input<br/>sequence or all-atom PDB"] --> B

    subgraph B["Step 1 · Build CG PDB"]
        B1["pepbuilder<br/>(protein from sequence)"]
        B2["rnabuilder<br/>(RNA from sequence)"]
        B3["convert2cg<br/>(all-atom → CG)"]
    end

    B --> C["Step 2 · Build PSF<br/>genpsf — skipped if<br/>convert2cg was used"]
    C --> D["Step 3 · Run MD<br/>scripts/run_latest.py<br/>OpenMM on GPU"]
    D --> E["Outputs<br/>.xml · .pdb · .dcd · .log · .chk"]
```

The design goal is that a beginner can go from sequence to trajectory with exactly three commands and no manual file editing.

Sources: [README.md](README.md#L9-L12), [docs/source/quickstart.rst](docs/source/quickstart.rst#L34-L45)

---

## Prerequisites & Installation

HyresBuilder runs on any Python ≥ 3.7 environment, but its PSF engine (`psfgen`) is distributed only through conda-forge and requires **Python ≤ 3.11** — the project's own Colab demo standardizes on Python 3.9, which is a safe choice. You will also need a CUDA-capable GPU for simulation: the setup pipeline builds the OpenMM context on the CUDA platform with mixed precision throughout.

| Dependency | Role | How to install |
|---|---|---|
| OpenMM | MD engine (CUDA platform) | `pip install "openmm[cuda12]"` |
| psfgen | PSF topology generation | `conda install -c conda-forge psfgen` |
| numpy, numba, MDAnalysis | Numerics, structure I/O | `conda install -c conda-forge numpy numba mdanalysis` |

Install the package itself from the repository (the only declared pip dependency is numpy; the rest come from conda):

```bash
git clone https://github.com/lslumass/HyresBuilder.git
cd HyresBuilder
pip install .
```

After installation, six command-line tools become available on your `PATH`, and you can verify OpenMM sees your GPU with `python -m openmm.testInstallation`.

| Command | Purpose |
|---|---|
| `pepbuilder` | Build a HyRes protein PDB from sequence |
| `rnabuilder` / `iconbuilder` | Build an iConRNA PDB from sequence |
| `convert2cg` | Convert an all-atom PDB to CG (auto-creates PSF) |
| `genpsf` | Generate a PSF from a CG PDB |
| `mutate` | Point mutations on existing structures |
| `gfwham` | WHAM analysis for umbrella-sampling PMFs |

Sources: [README.md](README.md#L16-L24), [pyproject.toml](pyproject.toml#L13-L26), [pyproject.toml](pyproject.toml#L43-L49), [HyRes_Quickstart.ipynb](HyRes_Quickstart.ipynb#L119-L148), [HyresBuilder/utils.py](HyresBuilder/utils.py#L58-L60)

---

## Your First Simulation in 60 Seconds

Here is the complete end-to-end run for a small peptide, using only the documented command-line interface. Copy-paste these three blocks into your terminal:

```bash
# 1. Build a CG protein from sequence → hyres.pdb
pepbuilder myprotein "GSMASNNTASIAQARKLVEQLKMEANIDRIKVSKAAADLMAYCEAHAKEDPLLTPVPASENPFREKKFFCAIL"

# 2. Build the PSF topology → myprotein.psf
genpsf myprotein.pdb myprotein.psf --ter charged

# 3. Run a short non-periodic MD at 298 K, 150 mM NaCl
python scripts/run_demo.py -c myprotein.pdb -p myprotein.psf -o myfirst_run -t 298 -e non -s 150
```

That's it — Step 1 produces the structure, Step 2 produces the topology, Step 3 runs minimization → equilibration → production automatically and writes trajectory, log, and checkpoint files prefixed with `myfirst_run`. The `-e non` ensemble suits a single disordered chain; the box-based ensembles (`NVT`, `NPT`) are covered in the [Running Production MD](20-running-production-md) page.

Sources: [scripts/run_demo.py](scripts/run_demo.py#L19-L40), [HyRes_Quickstart.ipynb](HyRes_Quickstart.ipynb#L262-L283), [README.md](README.md#L142-L148)

---

## Step 1: Prepare Your CG PDB

You have three routes, and the right one depends on what you start with. All routes produce a CG PDB in HyRes/iConRNA bead conventions.

| You start with… | Use | CLI | Python API | Output |
|---|---|---|---|---|
| Amino-acid sequence (protein) | `pepbuilder` | `pepbuilder name ACDEFGHIKLM` | `PeptideBuilder.build_peptide("name", "seq")` | `name.pdb` |
| RNA sequence | `rnabuilder` | `rnabuilder name AUGCAUGC` | `RNABuilder.build("name", "seq")` | `name.pdb` |
| All-atom PDB structure | `convert2cg` | `convert2cg input.pdb output.pdb` | `Convert2CG.at2cg("input.pdb", "output.pdb", terminal="neutral")` | `output.pdb` **+ auto PSF** |

The sequence-based builders are self-contained: `PeptideBuilder` places each residue by Kabsch-superposing its backbone onto the previous residue, samples alternate rotamers every fourth residue to break up extended-chain artifacts, runs a Cα clash check, and translates the finished chain to the center of a typical periodic box (5000, 5000, 5000 Å) — all automatically.

Two details from `convert2cg` matter for beginners:

- If your all-atom PDB lacks backbone amide hydrogens (H–N), add the `--hydrogen` flag.
- Terminal charge state is set with `--terminal` (`neutral`, `charged`, `NT`, `CT`); default is `neutral`.

```bash
# Convert with hydrogens and charged termini
convert2cg input.pdb output.pdb --hydrogen --terminal charged
```

> [!TIP]
> Route C (convert2cg) creates the PSF file automatically — if you used it, you can skip Step 2 entirely and jump straight to running the simulation.

Sources: [README.md](README.md#L27-L47), [README.md](README.md#L49-L67), [README.md](README.md#L69-L95), [HyresBuilder/PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L1-L35), [HyresBuilder/GenPsf.py](HyresBuilder/GenPsf.py#L4-L9)

---

## Step 2: Generate the PSF Topology

The PSF is a CHARMM-style topology file that tells OpenMM which beads exist and how they're bonded. Unless `convert2cg` already made one, generate it with `genpsf`:

```bash
genpsf conf.pdb conf.psf                  # neutral termini (default)
genpsf conf.pdb conf.psf --ter charged    # charged termini
```

```python
from HyresBuilder import GenPsf
GenPsf.genpsf("conf.pdb", "conf.psf", terminal="neutral")
```

The `terminal` option accepts five states: `neutral`, `charged`, `NT`, `CT`, and `positive`. Under the hood, `genpsf` splits your PDB into per-chain files, auto-detects each molecule type (protein, RNA, DNA, Mg²⁺/Ca²⁺, metabolites…) from residue names, assigns systematic four-character segment IDs (`P001`, `R001`, `D001`, `I001`, …), and invokes `psfgen` with the matching bundled topology.

> **Warning:** give adjacent chains *different* chain IDs in your PDB. For multi-chain phase-separation systems, the `changechains` command in packmol handles this — see the [LLPS Condensate Packing](28-llps-condensate-packing) page.

Sources: [README.md](README.md#L97-L122), [HyresBuilder/GenPsf.py](HyresBuilder/GenPsf.py#L12-L39)

---

## Step 3: Run the Simulation

The `scripts/run_latest.py` script is the documented driver for production runs. It accepts a compact flag set, and internally delegates to `utils.setup()` — a seven-stage pipeline that computes temperature-dependent dielectric constants and Debye–Hückel screening lengths from your salt/temperature inputs, loads the bundled CHARMM top/param files, builds the custom force field, and returns a ready-to-step OpenMM `(system, sim)` pair on the CUDA platform.

| Flag | Meaning | Default |
|---|---|---|
| `-c` / `--pdb` | Input CG PDB | `conf.pdb` |
| `-p` / `--psf` | Input PSF | `conf.psf` |
| `-o` / `--out` | Output prefix (xtc, pdb, log, chk) | `system` |
| `-t` / `--temp` | Temperature (K) | 303 |
| `-b` / `--box` | Box size in nm — one value = cubic, three = orthorhombic | — |
| `-s` / `--salt` | NaCl concentration (mM) | 150.0 |
| `-e` / `--ens` | Ensemble: `NPT`, `NVT`, or `non` (non-periodic) | `NVT` |
| `-m` / `--Mg` | Mg²⁺ concentration (mM) | 0.0 |

Three canonical invocations cover most beginner scenarios:

```bash
# Single chain, non-periodic, 298 K, 150 mM NaCl
python run_latest.py -c conf.pdb -p conf.psf -o test -t 298 -e non -s 150

# RNA with 5 mM MgCl2 in a 10 nm cubic box
python run_latest.py -c conf.pdb -p conf.psf -o test -t 298 -e NVT -b 10 -s 150 -m 5

# Condensate slab in a 15×15×50 nm box
python run_latest.py -c conf.pdb -p conf.psf -o test -t 298 -e NVT -b 15 15 50 -s 150
```

Each run executes three phases with no intervention: **minimization** (up to 500k iterations), **equilibration** with a soft 0.1 ps time step for 10,000 steps, then **production** at the full 0.8 fs time step. If you want a genuinely short demo rather than a production run, `scripts/run_demo.py` shares the identical interface but reduces the production length by two orders of magnitude and writes XTC instead of DCD trajectories.

Sources: [README.md](README.md#L124-L148), [scripts/run_latest.py](scripts/run_latest.py#L21-L47), [scripts/run_latest.py](scripts/run_latest.py#L74-L94), [scripts/run_demo.py](scripts/run_demo.py#L33-L40), [HyresBuilder/utils.py](HyresBuilder/utils.py#L201-L216), [HyresBuilder/utils.py](HyresBuilder/utils.py#L248-L257)

---

## What You Should See

A successful run prints the constructed force list (each custom force and its group), the potential energy before and after minimization, then progress from the StateDataReporter. Five output files appear, all prefixed by your `-o` value:

| File | Content | Cadence |
|---|---|---|
| `<out>.xml` | Serialized OpenMM System — inspect/verify your force field | once |
| `<out>.pdb` | PDB trajectory (large intervals) | every 12.5 M steps |
| `<out>.dcd` or `<out>.xtc` | Main trajectory (DCD in `run_latest.py`, XTC in `run_demo.py`) | every 25k–50k steps |
| `<out>.log` | Step, temperature, total energy, speed | every 1,250 steps |
| `<out>.chk` | OpenMM checkpoint — resume interrupted runs | every 125k steps |

To inspect a finished trajectory, load the PDB+DCD pair with MDAnalysis or open it in VMD/PyMOL — no extra conversion needed.

Sources: [scripts/run_latest.py](scripts/run_latest.py#L66-L94), [scripts/run_demo.py](scripts/run_demo.py#L66-L94)

---

## Zero-Install Alternative: the Colab Notebook

If installing locally is a hurdle, the repository ships `HyRes_Quickstart.ipynb`, a Google-Colab notebook that runs the full pipeline — install, build, PSF, simulation, and py3Dmol trajectory visualization — on a free GPU with no local setup. You edit four variables at the top (`NAME`, `SEQUENCE`, `TERMINAL`, plus temperature/salt/output settings) and click *Run all*; the demo chain completes a 200 ns run. Open it directly via the "Open In Colab" badge in the README, select a GPU runtime, and the notebook handles environment creation (Python 3.9 + conda-forge psfgen + `openmm[cuda12]`) for you.

![Benchmark performance across GPU platforms](https://github.com/lslumass/HyresBuilder/blob/main/examples/benchmark_system/benchmark.png?raw=true)

For expectations: on a GTX 2080Ti an 800-bead monomer sustains ~13 µs/day, while a 105k-bead LLPS condensate runs at ~550 ns/day; an L40S pushes a 90k-bead TDP-43 system to ~1.9 µs/day. Even a free Colab T4 is comfortably sufficient for your first 200 ns demo.

Sources: [HyRes_Quickstart.ipynb](HyRes_Quickstart.ipynb#L10-L30), [HyRes_Quickstart.ipynb](HyRes_Quickstart.ipynb#L48-L60), [HyRes_Quickstart.ipynb](HyRes_Quickstart.ipynb#L318-L340), [README.md](README.md#L150-L163)

---

## Project Structure You'll Encounter

Knowing which file does what makes the rest of the documentation easier to navigate. The runtime-critical paths are the builder modules, the bundled `forcefield/` directory, and the driver scripts:

```
HyresBuilder/
├── HyresBuilder/            # ← the installed Python package
│   ├── PeptideBuilder.py    # sequence → HyRes protein PDB   (pepbuilder)
│   ├── iConBuilder.py       # sequence → iConRNA PDB         (rnabuilder/iconbuilder)
│   ├── Convert2CG.py        # all-atom PDB → CG PDB + PSF    (convert2cg)
│   ├── GenPsf.py            # CG PDB → PSF topology          (genpsf)
│   ├── utils.py             # load_ff(), setup() — OpenMM system assembly
│   └── forcefield/          # bundled CHARMM top/param .inp files
│       ├── top_hyres_mix.inp / param_hyres_mix.inp     # protein
│       ├── top_RNA_mix.inp  / param_RNA_mix.inp        # RNA
│       └── ...                                             # DNA, rG4s, ATP, metabolites
├── scripts/
│   ├── run_latest.py        # production simulation driver
│   ├── run_demo.py          # short demo driver (same flags, shorter run)
│   └── ...                  # backmapping, clustering, packing utilities
├── examples/                # minimal scripts: build_peptide.py, build_RNA.py, create_psf.py
└── HyRes_Quickstart.ipynb   # zero-install Colab demo
```

Force-field files are resolved at runtime via `importlib.resources` inside the installed package, so you never need to manage paths manually — five models (`Protein`, `RNA`, `DNA`, `rG4s`, `ATP`) are selected by name through `utils.load_ff()`.

Sources: [HyresBuilder/utils.py](HyresBuilder/utils.py#L10-L25), [HyresBuilder/utils.py](HyresBuilder/utils.py#L77-L143), [pyproject.toml](pyproject.toml#L51-L59)

## Architecture at a Glance

Understanding how the three steps connect to the underlying modules helps you diagnose problems and prepares you for the deep-dive pages:

```mermaid
flowchart TB
    subgraph S1["Step 1 · Structure builders"]
        PB["PeptideBuilder"]
        IB["iConBuilder / RNAFF"]
        C2CG["Convert2CG"]
    end
    S1 -->|"CG PDB"| GP["GenPsf<br/>psfgen wrapper"]
    GP -->|"PDB + PSF"| SETUP["utils.setup(params)"]
    subgraph FF["Bundled force field engine"]
        FF1["forcefield/*.inp<br/>(topology + parameters)"]
        FF2["cal_er · cal_dh<br/>solution-condition solvers"]
    end
    FF --> SETUP
    SETUP -->|"System + Simulation"| MD["run_latest.py / run_demo.py<br/>minimize → equilibrate → produce"]
    MD --> OUT["XML · trajectory · log · checkpoint"]
```

The key insight: **builders produce files, but the force field itself is assembled at simulation time** inside `utils.setup()`. Nothing in Steps 1–2 computes energies; the custom OpenMM forces are constructed only when the run script executes. This separation is why you can regenerate a PSF or tweak termini without touching any parameter files.

Sources: [HyresBuilder/utils.py](HyresBuilder/utils.py#L42-L60), [HyresBuilder/GenPsf.py](HyresBuilder/GenPsf.py#L1-L9), [scripts/run_latest.py](scripts/run_latest.py#L48-L59)

---

## Troubleshooting Your First Run

| Symptom | Cause | Fix |
|---|---|---|
| `ImportError: psfgen is required but not installed` | conda-only dependency missing | `conda install -c conda-forge psfgen` (Python ≤ 3.11) |
| `convert2cg` complains about missing atoms | All-atom PDB lacks backbone amide H | Re-run with `--hydrogen` |
| Wrong net charge in output | Default termini are `neutral` | Pass `--ter charged` (or `NT`/`CT`/`positive`) to `genpsf` |
| Chains bonded incorrectly in PSF | Duplicated chain IDs in adjacent chains | Rename chain IDs; use packmol `changechains` for multi-chain systems |
| Run aborts when `-m` is set with `-e non` | Mg²⁺ requires a periodic box | Use `NVT`/`NPT` with `-b`, or drop `-m` |
| OpenMM can't find CUDA platform | GPU driver / CUDA wheel mismatch | `pip install "openmm[cuda12]"`, then `python -m openmm.testInstallation` |

Sources: [HyresBuilder/__init__.py](HyresBuilder/__init__.py#L25-L32), [README.md](README.md#L83-L99), [README.md](README.md#L16-L19), [HyresBuilder/utils.py](HyresBuilder/utils.py#L248-L257), [HyRes_Quickstart.ipynb](HyRes_Quickstart.ipynb#L119-L148)

---

## Where to Go Next

You now have a working end-to-end pipeline. The recommended progression through this documentation, tuned to what you just did:

1. **If installation gave you trouble**, or you want environment details beyond the quick version: [Installation & Dependencies](3-installation-and-dependencies)
2. **To master the six CLI tools** you just used, including all flags and edge cases: [Command-Line Tools Reference](4-command-line-tools-reference)
3. **To understand what `pepbuilder` actually built** — rotamers, clash checks, Kabsch alignment: [Peptide Building from Sequence](9-peptide-building-from-sequence), and for RNA: [RNA & DNA De Novo Builder](10-rna-and-dna-de-novo-builder)
4. **To go deeper into the run you just launched** — the seven-stage setup, force construction, and ensembles: [System Setup Pipeline](19-system-setup-pipeline) followed by [Running Production MD](20-running-production-md)
5. **To see the big picture** of how all modules relate: [Architecture Overview](6-architecture-overview)
6. **To work through more runnable material** — all example scripts and the Colab notebook: [Example Notebooks & Scripts](5-example-notebooks-and-scripts)
