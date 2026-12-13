

Welcome to **HyresBuilder** — a Python toolkit from ChenLab (UMass Amherst) for preparing and running coarse-grained molecular dynamics simulations of biomolecular systems. This page gives you a high-level mental model of what the project does, how its pieces fit together, and where to go next. No prior knowledge of the codebase is assumed.

Sources: [README.md](README.md#L1-L7), [HyresBuilder/__init__.py](HyresBuilder/__init__.py#L1-L14)

## What Is HyresBuilder?

**HyresBuilder** prepares two complementary coarse-grained (CG) models for OpenMM-based simulation: the **HyRes protein model** and the **iConRNA / iConDNA nucleic-acid model**. Both models collapse all-atom chemistry into a small set of coarse beads, which is what makes very large systems — intrinsically disordered proteins, liquid–liquid phase separation (LLPS) condensates, RNA assemblies — tractable on a single GPU. The package's three main functions are: (1) build HyRes peptide structures from sequence or by converting all-atom structures, (2) build iConRNA structures from sequence or by conversion, and (3) set up the corresponding HyRes/iConRNA force fields for OpenMM.

Sources: [README.md](README.md#L9-L12), [HyresBuilder/Convert2CG.py](HyresBuilder/Convert2CG.py#L13-L24)

![HyRes model](https://github.com/lslumass/HyresBuilder/blob/main/docs/source/_static/hyres.png?raw=true)
![iConRNA model](https://github.com/lslumass/HyresBuilder/blob/main/docs/source/_static/iconrna.jpg?raw=true)

| Model family | Scope | Bead layout (typical) | Key reference |
|---|---|---|---|
| **HyRes** | Proteins, IDPs, condensates | Backbone heavy atoms + 1–5 sidechain beads | Zhang et al., *JACS* 2024 |
| **iConRNA** | RNA | P + C1 + C2 + 2–4 base beads | Li & Chen, *PNAS* 2025 |
| **iConDNA** | DNA | Same topology as iConRNA, deoxyribonucleotides | Li & Chen, *PNAS* 2025 |

Sources: [README.md](README.md#L1-L7), [HyresBuilder/Convert2CG.py](HyresBuilder/Convert2CG.py#L13-L24), [HyresBuilder/iConBuilder.py](HyresBuilder/iConBuilder.py#L15-L24)

The package is at version 3.5.0, MIT-licensed, and classified as Production/Stable, authored by Shanlong Li with contributions from the ChenLab team.

Sources: [HyresBuilder/__init__.py](HyresBuilder/__init__.py#L10-L14), [pyproject.toml](pyproject.toml#L5-L23), [README.md](README.md#L166-L168)

## Repository Layout

The repository is small and flat, organized into four zones: the core `HyresBuilder/` Python package, a bundled `forcefield/` data directory inside it, runnable `examples/` and `scripts/`, and Sphinx `docs/`. A Colab-ready quickstart notebook sits at the repository root.

Sources: [README.md](README.md#L14-L14), [pyproject.toml](pyproject.toml#L51-L56)

```
HyresBuilder/
├── HyRes_Quickstart.ipynb      ← one-click Colab quickstart notebook
├── HyresBuilder/               ← the installable Python package
│   ├── PeptideBuilder.py       ← HyRes protein from sequence
│   ├── iConBuilder.py          ← iConRNA / DNA from sequence
│   ├── Convert2CG.py           ← all-atom → CG conversion
│   ├── GenPsf.py               ← PSF topology generation
│   ├── FFs.py / rG4sFF.py      ← custom CG force field construction
│   ├── utils.py                ← FF loading + OpenMM system setup
│   ├── Relax.py                ← soft-core pre-relaxation
│   ├── Mutator.py / Metabolome.py / USampling.py / ...
│   └── forcefield/             ← bundled .inp topology & parameter files
├── examples/                   ← minimal API examples + benchmark systems
├── scripts/                    ← workflow scripts (run_latest.py, etc.)
├── docs/                       ← Sphinx documentation source
└── pyproject.toml              ← packaging + CLI entry points
```

Sources: [pyproject.toml](pyproject.toml#L51-L56), [README.md](README.md#L14-L14)

## Architecture at a Glance

Everything in HyresBuilder serves one end-to-end pipeline: **input → coarse-grained structure → topology → OpenMM system → molecular dynamics**. You enter the pipeline either with a raw amino-acid/nucleotide sequence (de novo builders) or with an existing all-atom PDB (the converter). Both paths converge on the same downstream machinery.

```mermaid
flowchart LR
    SEQ["Sequence input<br/>(pepbuilder / iconbuilder)"]
    ATOM["All-atom PDB<br/>(convert2cg)"]
    CG["Coarse-grained PDB"]
    PSF["PSF topology<br/>(genpsf, or auto-generated)"]
    SYS["OpenMM System<br/>utils.setup + FFs"]
    PRE["Soft-core pre-relaxation<br/>Relax.relax_simulation"]
    MD["Production MD<br/>scripts/run_latest.py"]

    SEQ --> CG
    ATOM --> CG
    CG --> PSF
    PSF --> SYS
    SYS --> PRE
    PRE --> MD
```

Sources: [HyresBuilder/PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L22-L38), [HyresBuilder/Convert2CG.py](HyresBuilder/Convert2CG.py#L26-L42), [HyresBuilder/GenPsf.py](HyresBuilder/GenPsf.py#L11-L19), [HyresBuilder/utils.py](HyresBuilder/utils.py#L43-L60), [HyresBuilder/Relax.py](HyresBuilder/Relax.py#L14-L20)

Each stage maps to a dedicated module, organized in five functional layers. The force-field engine is the heart of the package: it *replaces* standard OpenMM force terms with custom interactions (restricted bending angles, Debye–Hückel electrostatics, backbone hydrogen bonds, RNA stacking and base pairing) that define the CG physics.

Sources: [HyresBuilder/FFs.py](HyresBuilder/FFs.py#L4-L52), [HyresBuilder/utils.py](HyresBuilder/utils.py#L1-L9)

| Layer | Modules | Role |
|---|---|---|
| Structure building | `PeptideBuilder`, `iConBuilder`, `Convert2CG` | Create CG structures from sequence or all-atom PDB |
| Topology | `GenPsf` | CHARMM-style PSF with typed segment IDs (P/R/D/I/S/AGs/M) |
| Force field engine | `FFs`, `rG4sFF`, `RNAFF` + `forcefield/*.inp` | Custom OpenMM forces defining the CG physics |
| Simulation setup | `utils`, `Relax` | Assemble System/Simulation; soft-core pre-relaxation |
| Workflow extensions | `Mutator`, `Metabolome`, `Restraints`/`addRestraints`/`Rigid`, `Aging`, `USampling` | Mutations, cofactors, restraints, aging, umbrella sampling |

Sources: [HyresBuilder/PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L1-L8), [HyresBuilder/GenPsf.py](HyresBuilder/GenPsf.py#L21-L39), [HyresBuilder/FFs.py](HyresBuilder/FFs.py#L12-L19), [HyresBuilder/utils.py](HyresBuilder/utils.py#L1-L8), [scripts/run_latest.py](scripts/run_latest.py#L11-L12), [pyproject.toml](pyproject.toml#L43-L49)

Two design details are worth noting early. First, every force-field builder accepts an optional `modification` callable — a hook that lets you inject custom forces (restraints, experimental potentials) without editing the engine. Second, `utils.setup()` returns a ready-to-run `(system, sim)` tuple using the CUDA platform with mixed precision, so production scripts stay short.

Sources: [HyresBuilder/FFs.py](HyresBuilder/FFs.py#L60-L66), [HyresBuilder/utils.py](HyresBuilder/utils.py#L43-L60)

> [!TIP]
> The force-field files under `HyresBuilder/forcefield/*.inp` are declared as package data in `pyproject.toml`, so after `pip install .` they resolve at runtime via `importlib.resources` — no manual path configuration is ever needed in your scripts.

Sources: [pyproject.toml](pyproject.toml#L55-L56), [HyresBuilder/utils.py](HyresBuilder/utils.py#L10-L15), [HyresBuilder/GenPsf.py](HyresBuilder/GenPsf.py#L57-L57)

## The End-to-End Workflow

In practice, a HyresBuilder session has three stages. **Stage 1 — build structures:** generate a CG PDB with `pepbuilder`/`iconbuilder` from sequence, or with `convert2cg` from an all-atom PDB (which also emits the PSF automatically for you). **Stage 2 — topology:** if needed, run `genpsf` on the CG PDB to produce the CHARMM-style PSF with per-molecule segment IDs. **Stage 3 — simulate:** hand the PDB/PSF pair to `run_latest.py`, which calls `utils.setup()`, pre-relaxes with soft-core repulsion, minimizes, and launches production Langevin dynamics.

Sources: [README.md](README.md#L27-L148), [HyresBuilder/Convert2CG.py](HyresBuilder/Convert2CG.py#L36-L39), [scripts/run_latest.py](scripts/run_latest.py#L33-L59)

| Stage | Tool | Input | Output |
|---|---|---|---|
| 1a. De novo build | `pepbuilder` / `iconbuilder` | one-letter sequence | `name.pdb` (CG) |
| 1b. Convert | `convert2cg` | all-atom PDB | CG `cg.pdb` + auto PSF |
| 2. Topology | `genpsf` | CG PDB | CHARMM-style `psf` |
| 3. Simulate | `run_latest.py` | PDB + PSF | XTC trajectory, log, checkpoint |

Sources: [README.md](README.md#L27-L122), [scripts/run_latest.py](scripts/run_latest.py#L21-L28)

The simulation script exposes the key physical knobs as flags — temperature (`-t`, default 303 K), salt concentration (`-s`, default 150 mM), Mg²⁺ concentration (`-m`), box dimensions (`-b`), and ensemble (`-e`: NPT, NVT, or non-periodic). These translate directly into the Debye–Hückel screening and dielectric parameters inside the force field.

Sources: [README.md](README.md#L127-L148), [scripts/run_latest.py](scripts/run_latest.py#L20-L46)

## Interfaces at a Glance

Every capability is available both as a Python API and as a command-line tool. The Python surface is deliberately minimal — here is the entire content of two shipped examples:

Sources: [examples/build_peptide.py](examples/build_peptide.py#L1-L3), [examples/create_psf.py](examples/create_psf.py#L1-L4)

```python
# examples/build_peptide.py
from HyresBuilder import HyresBuilder
HyresBuilder.build_peptide("test", "AVILMFYW")
```

```python
# examples/create_psf.py
from HyresBuilder import GenPsf
GenPsf.genpsf("input_pdb", "output_psf", terminal="neutral")
```

Sources: [examples/build_peptide.py](examples/build_peptide.py#L1-L3), [examples/create_psf.py](examples/create_psf.py#L1-L4), [README.md](README.md#L42-L47)

The packaging layer registers six console entry points, giving you the same workflow without writing any Python:

Sources: [pyproject.toml](pyproject.toml#L43-L49)

| Command | Registered module | Purpose |
|---|---|---|
| `pepbuilder` | `PeptideBuilder:main` | Build a HyRes peptide from sequence |
| `iconbuilder` | `iConBuilder:main` | Build iConRNA/DNA from sequence |
| `convert2cg` | `Convert2CG:main` | Convert all-atom PDB → CG (PSF auto-created) |
| `genpsf` | `GenPsf:main` | Generate PSF from CG PDB |
| `mutate` | `Mutator:main` | Apply sequence mutations |
| `gfwham` | `USampling:wham` | WHAM PMF from umbrella-sampling windows |

Sources: [pyproject.toml](pyproject.toml#L43-L49), [README.md](README.md#L49-L67)

> [!TIP]
> Note a naming quirk: the README's RNA-building example refers to a `rnabuilder` command, but `pyproject.toml` registers the entry point as `iconbuilder` — if one spelling isn't found on your PATH after installation, try the other.

Sources: [README.md](README.md#L49-L66), [pyproject.toml](pyproject.toml#L46-L46)

## Bundled Force Field Data

All topology and parameter files ship inside the package in CHARMM `.inp` format. The central `utils.load_ff` function resolves the right `top_*/param_*` pair for five supported model types:

Sources: [HyresBuilder/utils.py](HyresBuilder/utils.py#L10-L25)

| Model | Topology / parameter pair | Use case |
|---|---|---|
| Protein | `top_hyres_mix` / `param_hyres_mix` | HyRes coarse-grained protein |
| RNA | `top_RNA_mix` / `param_RNA_mix` | iConRNA coarse-grained RNA |
| DNA | `top_DNA_mix` / `param_DNA_mix` | iConDNA coarse-grained DNA |
| rG4s | RNA topology + `param_rG4s` | RNA G-quadruplexes |
| ATP | `top_ATP` / `param_ATP` | ATP cofactor |

Sources: [HyresBuilder/utils.py](HyresBuilder/utils.py#L17-L25)

Beyond these five, the `forcefield/` directory also carries specialized extensions — antibiotics/aminoglycosides (`top_AGs`/`param_AGs`), the metabolome set (`top_metabolome`/`param_metabolome`/`metabolites.dat`), a legacy PNAS RNA parameterization (`param_RNA.inp.pnas`), and a GPU-optimized protein set (`param_hyres_GPU`) — each paired with a dedicated module such as `rG4sFF.py` or `Metabolome.py`.

Sources: [HyresBuilder/utils.py](HyresBuilder/utils.py#L49-L56), [pyproject.toml](pyproject.toml#L55-L56)

## Performance Expectations

Because CG models slash the particle count by roughly an order of magnitude versus all-atom representations, HyresBuilder simulations run fast even for condensate-scale systems. The published benchmarks span from an 800-bead monomer at 13 µs/day (GTX 2080Ti) to a 1.37-million-bead nuclear pore complex inner ring at 90 ns/day (L40S) — a useful calibration for sizing your own systems.

Sources: [README.md](README.md#L150-L162)

![Benchmark chart](https://github.com/lslumass/HyresBuilder/blob/main/examples/benchmark_system/benchmark.png?raw=true)

| System (GPU) | Beads | Throughput |
|---|---|---|
| Monomer (2080Ti) | 800 | 13 µs/day |
| GY23 LLPS (2080Ti) | 29K | 1.5 µs/day |
| LAF1-RGG LLPS (2080Ti) | 105K | 550 ns/day |
| 0N4R Tau fibril (2080Ti) | 230K | 230 ns/day |
| TDP-43 (L40S) | 90K | 1.9 µs/day |
| EWSLCD (L40S) | 160K | 1.1 µs/day |
| NPC inner ring (L40S) | 1,369K | 90 ns/day |

Sources: [README.md](README.md#L150-L162)

## Requirements & Installation

The package itself only hard-requires `numpy` (via `pyproject.toml`), but a working simulation stack needs **OpenMM**, **psfgen-python**, and supporting libraries (`numpy`, `numba`, `MDAnalysis`). Installation is a standard clone-and-install: `git clone` the repository, `cd` into it, and `pip install .`

Sources: [pyproject.toml](pyproject.toml#L24-L26), [README.md](README.md#L16-L24)

> [!TIP]
> Critical version constraint: psfgen must be installed through Conda (`conda install -c conda-forge psfgen`) and requires Python ≤ 3.11. The package enforces this at import time — importing `HyresBuilder` raises a helpful ImportError if psfgen is missing, so set up your Conda environment first.

Sources: [README.md](README.md#L17-L18), [HyresBuilder/__init__.py](HyresBuilder/__init__.py#L25-L32)

Full environment setup details, version pinning, and troubleshooting belong on the dedicated installation page — see [Installation & Dependencies](3-installation-and-dependencies).

## Where to Go Next

The natural reading order for a newcomer is hands-on first, theory second. Start with [Quick Start](2-quick-start) to run your first build-and-simulate cycle end to end, then confirm your environment with [Installation & Dependencies](3-installation-and-dependencies). The [Command-Line Tools Reference](4-command-line-tools-reference) expands every flag of the six entry points introduced above, and [Example Notebooks & Scripts](5-example-notebooks-and-scripts) tours the `examples/` directory and the root `HyRes_Quickstart.ipynb` Colab notebook.

Sources: [README.md](README.md#L14-L14), [pyproject.toml](pyproject.toml#L43-L49)

Once you want to understand *why* the code is structured this way, continue to [Architecture Overview](6-architecture-overview), then pick your track based on your science: the [HyRes Protein Model](7-hyres-protein-model) or [iConRNA & DNA Model](8-iconrna-and-dna-model) pages cover the underlying coarse-grained physics; the Structure Building pages ([Peptide Building from Sequence](9-peptide-building-from-sequence), [RNA & DNA De Novo Builder](10-rna-and-dna-de-novo-builder), [All-Atom to CG Conversion](11-all-atom-to-cg-conversion), [PSF Generation & Segment IDs](12-psf-generation-and-segment-ids)) detail each pipeline stage; and the Simulation Workflow pages ([System Setup Pipeline](19-system-setup-pipeline), [Running Production MD](20-running-production-md)) take you from prepared files to production trajectories.
