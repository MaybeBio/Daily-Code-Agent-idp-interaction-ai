

This page covers everything required to get a working **HyresBuilder** environment: the Python version baseline, the scientific dependency stack (OpenMM, psfgen, NumPy, SciPy, MDAnalysis), the external binaries used by optional workflows (Grossfield WHAM, Packmol), and a step-by-step installation procedure. Because this project sits at the intersection of molecular simulation and Python packaging, a naive `pip install` is **not sufficient** — this page explains precisely why, and how to avoid the most common beginner failure modes.

---

## The Dependency Architecture at a Glance

HyresBuilder has a deliberately *thin* declared dependency footprint but a *thick* runtime footprint. The build metadata declares exactly one runtime dependency — `numpy>=1.19.0` — while the code itself imports OpenMM, psfgen, and (in one module) SciPy at runtime [pyproject.toml](pyproject.toml#L24-L26). This means package installation and environment preparation are **two separate responsibilities** that the user must handle. The layers interact as follows:

```mermaid
graph TB
    subgraph L3["Layer 3 — External Simulation Tools (manual install)"]
        WHAM["Grossfield WHAM binary<br/>(must be on PATH)"]
        PMOL["packmol<br/>(LLPS condensate packing)"]
        GPU["NVIDIA GPU + CUDA driver<br/>(OpenMM CUDA platform)"]
    end

    subgraph L2["Layer 2 — Scientific Stack (conda-forge)"]
        PSFGEN["psfgen<br/>conda install -c conda-forge psfgen"]
        OPENMM["OpenMM<br/>engine + unit system"]
        SCIPY["SciPy<br/>spatial.cKDTree"]
        MDA["MDAnalysis >= 2.0<br/>analysis scripts"]
    end

    subgraph L1["Layer 1 — pip install . (auto-resolved)"]
        PKG["HyresBuilder v3.5.0<br/>+ 6 console scripts"]
        NUMPY["numpy >= 1.19.0"]
    end

    PKG -->|"declared, auto"| NUMPY
    PKG ==>|"hard import guard<br/>fails without it"| PSFGEN
    PKG -->|"runtime imports"| OPENMM
    PKG -.->|"only Relax.py"| SCIPY
    MDA -.->|"scripts/ only"| PKG
    OPENMM --> GPU
    WHAM -.->|"subprocess"| PKG
```

**Reading the diagram:** solid arrows are mandatory imports; dashed arrows are conditional (specific modules or scripts only). The critical edge is the bold one — the package's `__init__.py` performs an eager `import psfgen` and raises a descriptive `ImportError` with the exact conda command if it is missing, meaning *every* use of the package requires psfgen, even code paths that never touch a PSF file [HyresBuilder/__init__.py](HyresBuilder/__init__.py#L25-L33).

Sources: [pyproject.toml](pyproject.toml#L24-L26), [HyresBuilder/__init__.py](HyresBuilder/__init__.py#L25-L33), [README.md](README.md#L16-L24)

---

## The Verified Dependency Matrix

The table below cross-references what is *declared* against what is *actually imported*, based on direct code inspection. This is the single most useful reference when diagnosing environment problems.

| Dependency | Declared in `pyproject.toml`? | Actually imported by | Install method | When it's needed |
|---|---|---|---|---|
| **NumPy** ≥ 1.19.0 | ✅ Yes (auto) | `utils.py`, `Convert2CG.py`, `PeptideBuilder.py`, `Relax.py`, `USampling.py`, `Metabolome.py` | automatic via pip | always |
| **psfgen** | ❌ No | `__init__.py` (hard guard), `GenPsf.py`, `Convert2CG.py`, `Mutator.py` | `conda install -c conda-forge psfgen` | always — import fails without it |
| **OpenMM** | ❌ No | `utils.py`, `FFs.py`, `Metabolome.py`, `Relax.py`, `USampling.py` | conda-forge | always (force field + simulation engine) |
| **SciPy** | ❌ No | `Relax.py` (`scipy.spatial.cKDTree`) | pip / conda | soft-core pre-relaxation module |
| **MDAnalysis** ≥ 2.0.0 | ⚠️ test extra only | `scripts/backmap_traj.py`, `scripts/psfgen_latest.py`, `scripts/clustering_mda_v3.py` | pip / conda | analysis & backmapping scripts, test suite |
| **numba** | ❌ No | *not observed* in core package modules | conda-forge | listed in README/docs as "basis"; install for environment parity |
| **Grossfield WHAM binary** | ❌ No | invoked via subprocess in `USampling.py` | manual download | `gfwham` / PMF computation |
| **packmol** | ❌ No | referenced in workflow docs | manual download | LLPS condensate packing |
| **Sphinx** ≥ 7.0 | ❌ No (docs-only) | docs build | `pip install -r docs/requirements.txt` | building documentation |

Sources: [pyproject.toml](pyproject.toml#L24-L37), [HyresBuilder/Relax.py](HyresBuilder/Relax.py#L22-L28), [HyresBuilder/GenPsf.py](HyresBuilder/GenPsf.py#L49-L59), [HyresBuilder/USampling.py](HyresBuilder/USampling.py#L131-L158), [scripts/backmap_traj.py](scripts/backmap_traj.py#L1-L5), [docs/requirements.txt](docs/requirements.txt#L1-L2), [README.md](README.md#L16-L20)

> [!TIP]
> The single most common installation mistake: running `pip install .` on a bare Python and expecting everything to work. pip only pulls NumPy; the **psfgen import guard** in `__init__.py` then rejects the package outright with a clear message telling you to run `conda install -c conda-forge psfgen`. Always prepare the conda environment *first*, then pip-install the package into it.

---

## Python Version Requirements

Two constraints combine to define your practical Python window:

- **Package floor:** `requires-python = ">=3.7"` in the build metadata [pyproject.toml](pyproject.toml#L13)
- **psfgen ceiling:** the conda-forge psfgen build supports **Python ≤ 3.11**, as documented in the README [README.md](README.md#L18)

The intersection gives a recommended target of **Python 3.9–3.11**. Creating your environment with an explicit version pin removes an entire class of resolver failures:

```bash
conda create -n hyres python=3.11 -y
conda activate hyres
```

Sources: [pyproject.toml](pyproject.toml#L13), [README.md](README.md#L16-L24)

---

## Step-by-Step Installation

The installation order matters: conda-managed scientific packages first, then the pip-installable package itself. The complete path from zero to a verified environment:

```mermaid
flowchart TD
    A["1. Create conda env<br/>python=3.11"] --> B["2. conda install -c conda-forge psfgen"]
    B --> C["3. conda install -c conda-forge openmm"]
    C --> D["4. pip install scipy mdanalysis"]
    D --> E["5. git clone repo"]
    E --> F["6. cd HyresBuilder && pip install ."]
    F --> G{"Import smoke test"}
    G -->|"passes"| H["✅ Verify console scripts<br/>pepbuilder --help"]
    G -->|"ImportError"| T["→ Troubleshooting table below"]
```

**Full command sequence:**

```bash
# 1. Environment with the psfgen-compatible Python ceiling
conda create -n hyres python=3.11 -y
conda activate hyres

# 2-3. Scientific stack that pip will NOT install for you
conda install -c conda-forge psfgen -y
conda install -c conda-forge openmm -y

# 4. Conditional dependencies
pip install scipy "mdanalysis>=2.0.0"

# 5-6. The package itself
git clone https://github.com/lslumass/HyresBuilder.git
cd HyresBuilder
pip install .
```

This mirrors the officially documented three-step procedure — clone, enter the folder, `pip install .` — extended with the conda steps that the README lists separately under "Dependencies" [README.md](README.md#L21-L24), [docs/source/quickstart.rst](docs/source/quickstart.rst#L11-L30).

Sources: [README.md](README.md#L16-L24), [docs/source/quickstart.rst](docs/source/quickstart.rst#L11-L32)

---

## What `pip install .` Actually Gives You

Understanding the packaging contract helps you reason about what happens after installation. Four things happen:

**1. Six console commands are registered on your PATH.** These are defined in the `[project.scripts]` table and become available immediately after installation [pyproject.toml](pyproject.toml#L43-L49):

| Command | Entry point | Purpose |
|---|---|---|
| `pepbuilder` | `HyresBuilder.PeptideBuilder:main` | build HyRes peptide from sequence |
| `iconbuilder` | `HyresBuilder.iConBuilder:main` | build iConRNA/DNA strand from sequence |
| `convert2cg` | `HyresBuilder.Convert2CG:main` | all-atom → coarse-grained conversion |
| `genpsf` | `HyresBuilder.GenPsf:main` | generate PSF from CG PDB |
| `mutate` | `HyresBuilder.Mutator:main` | in-silico point mutations |
| `gfwham` | `HyresBuilder.USampling:wham` | WHAM PMF computation *(requires external WHAM binary)* |

**2. All 19 force field data files are bundled inside the installed package.** The `[tool.setuptools.package-data]` directive ships every `forcefield/*.inp` topology/parameter file with the wheel [pyproject.toml](pyproject.toml#L55-L56). The code then resolves these files at runtime through `importlib.resources` rather than filesystem paths, so **no manual path configuration is ever required** [HyresBuilder/utils.py](HyresBuilder/utils.py#L10-L16). This is why you should never copy the `forcefield/` folder around or add it to `PYTHONPATH`.

**3. Only NumPy is auto-resolved.** Repeating the central point of this page: the `dependencies` array contains a single entry, `numpy>=1.19.0` [pyproject.toml](pyproject.toml#L24-L26). Everything else in Layer 2 of the architecture diagram is your responsibility.

**4. Optional test tooling is available via extras.** Running `pip install ".[test]"` additionally pulls pytest, coverage, and MDAnalysis ≥ 2.0.0 for the test suite [pyproject.toml](pyproject.toml#L28-L37).

Sources: [pyproject.toml](pyproject.toml#L43-L56), [HyresBuilder/utils.py](HyresBuilder/utils.py#L10-L16)

---

## Hardware: GPU Requirements for Production Runs

Structure preparation (building peptides, converting models, generating PSFs) runs fine on CPU, since it only exercises psfgen and NumPy. However, **production molecular dynamics requires an NVIDIA GPU**: the simulation setup utilities explicitly select the OpenMM **CUDA platform with mixed precision** throughout [HyresBuilder/utils.py](HyresBuilder/utils.py#L56-L60), and the run scripts expose a `gpu_id` parameter [scripts/run_latest.py](scripts/run_latest.py#L46).

The published benchmarks indicate what kind of GPU pays off — the project was validated on a GTX 2080Ti and an L40S, scaling from ~13 µs/day for an 800-bead monomer to ~90 ns/day for a 1.37M-bead nuclear pore complex [README.md](README.md#L150-L163):

![HyresBuilder performance benchmarks on GTX 2080Ti and L40S](<https://github.com/lslumass/HyresBuilder>/blob/main/examples/benchmark_system/benchmark.png?raw=true)

Sources: [HyresBuilder/utils.py](HyresBuilder/utils.py#L56-L60), [scripts/run_latest.py](scripts/run_latest.py#L46), [README.md](README.md#L150-L163)

---

## Verifying Your Installation

A working environment passes two checks in sequence:

```bash
# Check 1: the package imports (exercises the psfgen guard) and reports its version
python -c "import HyresBuilder; print(HyresBuilder.__version__)"
# Expected output: 3.5.0

# Check 2: a console script runs end-to-end (exercises psfgen + the bundled topologies)
pepbuilder test ACDEFG
# Expected output: test.pdb created
```

Check 1 is meaningful because it executes the eager `import psfgen` in `__init__.py` — the current version is **3.5.0** [HyresBuilder/__init__.py](HyresBuilder/__init__.py#L10-L14). Check 2 is meaningful because the peptide builder then exercises the pure-Python/NumPy construction path end to end. A full OpenMM verification (actual force field loading) belongs to the workflow documentation, not installation.

Sources: [HyresBuilder/__init__.py](HyresBuilder/__init__.py#L10-L33), [README.md](README.md#L28-L47)

---

## Troubleshooting Guide

| Symptom | Root cause | Fix |
|---|---|---|
| `ImportError: psfgen is required but not installed` | package imported before psfgen exists; this is the hard guard in `__init__.py` | `conda install -c conda-forge psfgen` |
| `ModuleNotFoundError: No module named 'openmm'` | OpenMM never installed; pip did not pull it | `conda install -c conda-forge openmm` |
| `ModuleNotFoundError: No module named 'scipy'` | only triggered by `Relax.py` (soft-core pre-relaxation) | `pip install scipy` |
| `ModuleNotFoundError: No module named 'MDAnalysis'` | you are running an analysis/backmapping script; MDAnalysis is not a core dependency | `pip install "mdanalysis>=2.0.0"` or `pip install ".[test]"` |
| psfgen solver conflict / no candidate | environment Python > 3.11 exceeds the conda-forge psfgen ceiling | recreate env with `python=3.11` |
| CUDA / platform errors at simulation setup | no usable NVIDIA GPU or driver mismatch with OpenMM's CUDA build | verify `nvidia-smi`; structure-preparation workflows still work on CPU |
| `gfwham` fails at PMF stage | external Grossfield WHAM binary absent from `PATH` | download from the Grossfield lab page; only affects umbrella-sampling analysis |
| stale entry points (`hyresbuilder`, `rnabuilder` missing modules) | accidentally installed the legacy `examples/setup.py` instead of the root package | always install from the repository root via `pip install .` (the authoritative `pyproject.toml`) |

Two of these deserve elaboration. First, the WHAM dependency is unusual for a Python package: `USampling.wham` shells out to an external Fortran/C binary via subprocess, and the module documentation explicitly states the binary "must be installed and available on `PATH`", with the exact call signature documented for manual verification [HyresBuilder/USampling.py](HyresBuilder/USampling.py#L131-L138). Second, a legacy `examples/setup.py` still exists with an older dependency set (Biopython, MDAnalysis, numpy) and entry points that reference modules not in the current package; it is a historical artifact — the root `pyproject.toml` is the authoritative packaging definition [examples/setup.py](examples/setup.py#L30-L79).

Sources: [HyresBuilder/__init__.py](HyresBuilder/__init__.py#L25-L33), [HyresBuilder/USampling.py](HyresBuilder/USampling.py#L131-L147), [HyresBuilder/Relax.py](HyresBuilder/Relax.py#L22-L28), [examples/setup.py](examples/setup.py#L30-L79), [scripts/backmap_traj.py](scripts/backmap_traj.py#L1-L5)

---

## Installation-Relevant Repository Layout

The files you will touch (or need to know about) during installation form a small subset of the repository:

```
HyresBuilder/                  (repository root)
├── pyproject.toml             ← AUTHORITATIVE package metadata & entry points
├── HyresBuilder/              ← the importable Python package
│   ├── __init__.py            ← version + psfgen import guard
│   ├── utils.py               ← OpenMM system assembly; importlib.resources FF loading
│   └── forcefield/            ← 19 bundled .inp files (installed INSIDE the package)
├── scripts/                   ← analysis/run scripts (MDAnalysis lives here)
├── examples/                  ← legacy setup.py (ignore) + working examples
└── docs/requirements.txt      ← sphinx + RTD theme (documentation builds only)
```

Note the deliberate contrast between the two `setup`-like files: the modern `[tool.setuptools]` configuration in the root `pyproject.toml` is what `pip install .` consumes, including the package-data rule that bundles the force field files [pyproject.toml](pyproject.toml#L51-L59). The `forcefield/` directory therefore never needs to be located manually at runtime — that resolution is handled for you [HyresBuilder/utils.py](HyresBuilder/utils.py#L10-L16).

Sources: [pyproject.toml](pyproject.toml#L51-L59), [HyresBuilder/utils.py](HyresBuilder/utils.py#L10-L16), [docs/requirements.txt](docs/requirements.txt#L1-L2)

---

## Where to Go Next

With a verified environment, the natural progression through the catalog is:

- **[Quick Start](2-quick-start)** — run your first end-to-end build → PSF → simulation cycle using the freshly installed console commands
- **[Command-Line Tools Reference](4-command-line-tools-reference)** — exhaustive flags for the six entry points installed by `pip install .`
- **[Example Notebooks & Scripts](5-example-notebooks-and-scripts)** — guided walkthroughs including the Colab-ready `HyRes_Quickstart.ipynb` referenced in the README [README.md](README.md#L14)
- **[Architecture Overview](6-architecture-overview)** — how the modules you just installed relate to each other internally

For environment-adjacent topics deeper in the catalog, see **[Bundled Topology & Parameter Files](18-bundled-topology-and-parameter-files)** (what was installed into your site-packages under `forcefield/`) and **[Running Production MD](20-running-production-md)** (GPU/OpenMM platform configuration in practice).