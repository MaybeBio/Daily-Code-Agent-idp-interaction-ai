

This page covers everything needed to get X-EISDv2.2 running on your machine: the three supported installation routes, the dependencies that are installed automatically, and — critically for a scoring tool — the *external calculators* that X-EISD can call to predict observables (SAXS curves, chemical shifts, J-couplings, and more) when you do not supply precomputed predictions. By the end, you will have a verified `xeisd --version` output and a clear picture of which external programs, if any, your science requires.

The good news for beginners: **X-EISD runs fully out-of-the-box with no external calculators at all** if you provide precomputed back-calculations (`bc_*.saxs`, `bc_*.cs`, etc.). The bundled toy example is specifically designed this way — it uses synthetic SAXS and chemical-shift data with precomputed predictions, so it runs without third-party executables. External tools only become mandatory when you want X-EISD to *generate* predictions during a run.

![X-EISD project banner](<https://github.com/Kostalab/X-EISDv2.2>/blob/main/docs/xeisd_ascii.png?raw=true)

Sources: [README.rst](README.rst#L29-L44), [docs/installation.rst](docs/installation.rst#L47-L53)

## Prerequisites and System Requirements

Before installing, confirm you have three things: **Python** (3.8 or newer; 3.10 is the version the documentation and conda recipe target), **Git** for cloning the repository, and a **C++ compiler**. The compiler requirement surprises many newcomers — it exists because one of the pinned dependencies, IDPConformerGenerator, ships a native extension built with pybind11 at install time. The package itself declares `python_requires='>=3.8, <4'` and is classified for POSIX, macOS, and Windows.

Sources: [docs/installation.rst](docs/installation.rst#L5-L8), [setup.py](setup.py#L59-L66), [setup.py](setup.py#L76)

For orientation, here is where the files that govern installation live in the repository — you only touch any of these if you need to customize the build:

```
X-EISDv2.2/
├── setup.py              # Package metadata, pinned dependency URLs, CLI entry point
├── requirements.txt      # pip dependency list (includes pybind11, tox)
├── requirements.yml      # Conda environment recipe (python=3.10)
├── src/xeisd/            # The package source (installed via `pip install .`)
│   └── components/
│       └── helper.py     # Bridges to CRYSOL, Pepsi-SAXS, UCBShift, SPyCi-PDB
├── docs/installation.rst # Canonical install + external-tool guide
└── integrations/         # Optional LDRS CSSS patch for IDPConformerGenerator
```

Sources: [setup.py](setup.py#L37-L103), [src/xeisd/components/helper.py](src/xeisd/components/helper.py#L1-L35)

## Three Installation Routes

All routes follow the same pattern: create an isolated environment, then install from the source checkout with pip. The differences are in how the environment is created and which Python version you use. Pick **one** route — Route A is the recommended default for beginners.

| Route | Best for | Key commands | Watch out for |
|---|---|---|---|
| **A. Virtual environment** (recommended) | First-time users, standard setups | `python3.10 -m venv .venv` → activate → `pip install .` | Must activate the venv in every new shell (tcsh uses `activate.csh`) |
| **B. Python 3.13** | Users on newer Python | Pre-install `setuptools>=70,<80`, `wheel`, `pybind11>=2.13.6,<3`, then `pip install --no-build-isolation .` | Upstream IDPConformerGenerator declares an older pybind11; build isolation must be disabled |
| **C. Conda** | HPC clusters, conda-managed machines | `conda env create -f requirements.yml` → `conda activate xeisd` → `pip install .` | The recipe pins `python=3.10`; you still run `pip install .` afterwards |

Sources: [docs/installation.rst](docs/installation.rst#L13-L45), [requirements.yml](requirements.yml#L1-L16)

**Route A — virtual environment (step by step):**

```bash
git clone https://github.com/Kostalab/X-EISDv2.2
cd X-EISDv2.2
python3.10 -m venv .venv
source .venv/bin/activate          # tcsh: source .venv/bin/activate.csh
python -m pip install --upgrade pip
python -m pip install .
xeisd --version                    # should print 2.2.3
```

For development work on X-EISD itself, replace the last install line with `python -m pip install -e .` so your edits take effect immediately. The version check works through either `xeisd --version` or `xeisd -v`, both wired to the package's `__version__` attribute (`2.2.3`).

Sources: [docs/installation.rst](docs/installation.rst#L13-L22), [docs/installation.rst](docs/installation.rst#L24-L35), [src/xeisd/libs/libcli.py](src/xeisd/libs/libcli.py#L139-L157), [src/xeisd/__init__.py](src/xeisd/__init__.py#L82)

The install command itself is a single `pip install .` because the package metadata carries everything: numerical dependencies (numpy, scipy, pandas, matplotlib, numba, natsort) plus **two pinned source builds** fetched directly from GitHub at exact commits — IDPConformerGenerator (commit `dde97bd…`) and SPyCi-PDB (commit `afe9b85…`). Pinning exact commits is a deliberate reproducibility decision: every user gets byte-identical calculator code. After installation, the `xeisd` command is exposed via a console-script entry point that resolves to `xeisd.clis.cli:maincli`.

Sources: [setup.py](setup.py#L77-L88), [setup.py](setup.py#L98-L103), [requirements.txt](requirements.txt#L1-L10)

> [!TIP]
> Route B exists because pybind11's build requirements changed: on Python 3.13, install `pybind11>=2.13.6,<3` *first* and build with `--no-build-isolation` so pip uses your environment's pybind11 instead of the outdated one the dependency declares. Without those two extra flags, the IDPConformerGenerator extension build fails.

## Verify Your Installation

Verification takes two commands. First, confirm the CLI resolves and reports its version. Second, run the test suite — the README documents `python -m pip install pytest` followed by `python -m pytest tests` from the checkout as the standard validation loop, and the validation guide explains what those checks establish.

```bash
xeisd --version                     # → 2.2.3
python -m pip install pytest
python -m pytest tests
```

A smoke test with real scoring is also worthwhile and needs no external tools:

```bash
xeisd score -pdbs examples/toy/pool -df examples/toy/data -o toy_score.json
xeisd workflow examples/toy/study.json --output toy_results
```

Sources: [docs/installation.rst](docs/installation.rst#L19-L45), [README.rst](README.rst#L34-L44), [README.rst](README.rst#L98-L100)

## Architecture: Where External Calculators Fit

Understanding the calculator architecture before installing anything saves hours of confusion. X-EISD never computes SAXS curves or chemical shifts itself — it delegates to four categories of providers, selected per observable module. The dispatch logic lives in `selective_calculator()`, which maps each experimental module to its calculator and runs predictions across the conformer pool in parallel:

```mermaid
flowchart LR
    subgraph XEISD["X-EISD core"]
        SC["selective_calculator()"]
    end
    subgraph Precomputed["Precomputed files (zero installs)"]
        BC["bc_*.saxs, bc_*.cs, bc_*.jc ..."]
    end
    subgraph SAXS["SAXS backends (external executables)"]
        CR["crysol\n(ATSAS)"]
        PE["Pepsi-SAXS"]
    end
    subgraph CS["Chemical shifts"]
        UC["UCBShift via\nspycipdb.helpers\n(CSpred.py on PYTHONPATH)"]
    end
    subgraph Bundled["Bundled with install (no extra setup)"]
        SPY["SPyCi-PDB:\nJ-coupling, NOE, PRE, smFRET"]
    end
    BC --> SC
    SC -->|"--saxs-backend crysol (default)"| CR
    SC -->|"--saxs-backend pepsi"| PE
    SC -->|"cs module"| UC
    SC -->|"jc / noe / pre / fret modules"| SPY
```

Sources: [src/xeisd/components/helper.py](src/xeisd/components/helper.py#L351-L371), [src/xeisd/components/helper.py](src/xeisd/components/helper.py#L417-L497)

The decision logic for *you* as an installer is therefore simple — check which observables you need and whether predictions already exist:

```mermaid
flowchart TD
    A["Start: what do my data folders contain?"] --> B{"bc_* prediction\nfiles present?"}
    B -->|"Yes"| C["Install X-EISD only.\nNo external tools needed."]
    B -->|"No, live back-calculation"| D{"Which observables?"}
    D -->|"SAXS"| E["Install ATSAS/CRYSOL or Pepsi-SAXS\n(PATH or ATSAS env var)"]
    D -->|"Chemical shifts"| F["Install UCBShift files,\nCSpred.py dir on PYTHONPATH"]
    D -->|"JC, NOE, PRE, smFRET"| G["Nothing extra —\nSPyCi-PDB installed with X-EISD"]
```

Sources: [docs/installation.rst](docs/installation.rst#L47-L70), [README.rst](README.rst#L39-L44)

## CRYSOL — The Default SAXS Backend

CRYSOL is the default value of `--saxs-backend`, so if you score SAXS data with live back-calculation and configure nothing, this is what runs. CRYSOL is distributed separately by EMBL under the ATSAS license and must be installed from the ATSAS website. X-EISD locates it in one of two ways: either the `crysol` executable is already on your `PATH`, or you set the `ATSAS` environment variable to the ATSAS installation root — the code then automatically prepends `$ATSAS/bin` to `PATH` before each invocation. This dual mechanism is handy on clusters where ATSAS lives outside the standard binary directories.

```bash
# Option 1: crysol already reachable
export PATH="/opt/atsas/bin:$PATH"
# Option 2: let X-EISD find it
export ATSAS=/opt/atsas
```

Sources: [docs/installation.rst](docs/installation.rst#L55-L61), [src/xeisd/components/helper.py](src/xeisd/components/helper.py#L48-L62)

Internally, each CRYSOL call runs in an isolated temporary directory (`xeisd-crysol-…`): the conformer PDB is copied in as `model.pdb`, `crysol` executes with the flags below, and X-EISD parses the resulting `model.abs` file (skipping its header) to extract the q-grid and intensities. Empty output raises a hard error rather than silently scoring garbage. All parameters are exposed on the command line with sensible physics defaults:

| CLI flag | Default | Meaning |
|---|---|---|
| `--lm` | `20` | Number of spherical harmonics (accuracy vs. cost) |
| `--ns` | auto | Data points; auto-matches experimental q-points with a margin, falls back to 101 |
| `--smax` | auto | Max scattering angle (Å⁻¹); auto-derived as max q × 1.05, falls back to 0.5 |
| `--shell` | `water` | Hydration shell model (`water` or `directional`) |
| `--dns` | `0.334` | Solvent density (e/Å³) |
| `--dro` | `0.03` | Hydration shell contrast (e/Å³) |
| `--fb` | `17` | Fibonacci grid order (for `directional` shell) |

Sources: [src/xeisd/components/helper.py](src/xeisd/components/helper.py#L37-L71), [src/xeisd/libs/libcli.py](src/xeisd/libs/libcli.py#L315-L409)

## Pepsi-SAXS — The Alternative Backend

Pepsi-SAXS is selected with `--saxs-backend pepsi` and, like CRYSOL, only requires its executable (named exactly `Pepsi-SAXS`) to be on `PATH`. It is free software from INRIA's Nano-D team — no license registration needed, which makes it the lower-friction option for quick setups. The invocation differs structurally from CRYSOL: instead of a temp directory, output `.dat` and `.log` files are written to the current working directory with process-unique names and cleaned up in a `finally` block, so interrupted runs do not litter your folder.

Sources: [docs/installation.rst](docs/installation.rst#L62-L64), [src/xeisd/components/helper.py](src/xeisd/components/helper.py#L86-L167)

Note the deliberate unit asymmetry between the two backends — Pepsi's contrast flag takes a *percentage of bulk density*, not e/Å³ like CRYSOL's `--dro`. The flag help text warns about this explicitly, because it is the single most common way to produce scientifically inconsistent comparisons between backends:

| CLI flag | Default | Meaning |
|---|---|---|
| `--pepsi-dro-percent` | native | Hydration-shell contrast as **% of bulk** (different unit than CRYSOL `--dro`) |
| `--pepsi-bulk-sld` | native water | Bulk solvent SLD in 10⁻⁶ Å⁻² |
| `--pepsi-ncoeff` | adaptive | Spherical-harmonic expansion order |
| `--pepsi-esmodel` | `0` | Excluded-solvent model: `0` = Fraser, `1` = numeric density integration |
| `--saxs-backend` | `crysol` | `crysol`, `pepsi`, or — in the `score` subcommand — `both` for backend comparison |

Sources: [src/xeisd/libs/libcli.py](src/xeisd/libs/libcli.py#L440-L510), [src/xeisd/clis/score_args.py](src/xeisd/clis/score_args.py#L79-L93)

## UCBShift — Live Chemical Shifts

Live chemical-shift prediction uses UCBShift, which is *not* pip-installable through X-EISD. The mechanism is a lazy import: when the `cs` module needs live prediction, X-EISD attempts to import the calculator from the bundled SPyCi-PDB package, which in turn needs the UCBShift predictor files (specifically a directory containing `CSpred.py`) available on your `PYTHONPATH`. If that import fails, you get a descriptive `ImportError` telling you exactly what to fix — or to fall back to supplying `bc_*.cs` files instead. Follow the SPyCi-PDB installation guide for the UCBShift model files, then:

```bash
export PYTHONPATH="/path/to/ucbshift:$PYTHONPATH"
```

Two operational details matter at runtime: pH is passed through with `--cs-ph` (default `5`), and the predictor is memory-hungry — the code itself prints a warning when you assign 10 or more cores to chemical-shift prediction, suggesting fewer CPUs. Predictions arrive as per-atom columns (`H`, `HA`, `C`, `CA`, `CB`, `N`) keyed by residue number and are aligned against your experimental rows, with `--cs-chain-mode first` (legacy behavior) or `mean-equivalent` (average repeated chains) controlling multi-chain handling.

Sources: [docs/installation.rst](docs/installation.rst#L65-L67), [src/xeisd/components/helper.py](src/xeisd/components/helper.py#L74-L83), [src/xeisd/components/helper.py](src/xeisd/components/helper.py#L490-L521), [src/xeisd/libs/libcli.py](src/xeisd/libs/libcli.py#L412-L437)

## SPyCi-PDB — Bundled Calculators (No Extra Setup)

J-couplings, NOEs, PREs, and smFRET need **zero additional installation**: their calculators (`calc_jc`, `calc_noe`, `calc_pre`, `calc_smfret`) live inside the SPyCi-PDB package that pip installs as a pinned dependency alongside X-EISD. The dispatch code imports them directly from `spycipdb.core.calculators` and fans them out over the conformer pool with the same parallel machinery used for SAXS and shifts. SAXS and chemical-shift tasks run over string paths while the SPyCi-PDB calculators receive native Path objects — a detail invisible to you, but a good example of the adapter pattern in `selective_calculator`.

Sources: [docs/installation.rst](docs/installation.rst#L68-L70), [src/xeisd/components/helper.py](src/xeisd/components/helper.py#L421-L448), [src/xeisd/components/helper.py](src/xeisd/components/helper.py#L500-L503)

## Optional: The LDRS CSSS Integration Patch

If you plan to generate conformers with the CSSS-guided LDRS workflow, there is a fourth, optional installation: a patch that extends the public IDPConformerGenerator with CSSS secondary-structure guidance. The standard X-EISD install keeps the pinned public release untouched; the patch applies instead to a specific upstream commit (`0757fad…`, IDPConformerGenerator 0.7.20) and must live in a **separate Python environment** so it does not disturb the pinned dependency X-EISD ships with:

```bash
git clone https://github.com/julie-forman-kay-lab/IDPConformerGenerator
cd IDPConformerGenerator
git checkout --detach 0757fad0e172b387b9d4430566c500e6eebd62b1
git apply --check /path/to/X-EISDv2.2/integrations/idpconfgen-ldrs-csss.patch
git apply /path/to/X-EISDv2.2/integrations/idpconfgen-ldrs-csss.patch
python -m pip install -r requirements.txt
python -m pip install .
idpconfgen ldrs --help     # verify the patch took effect
```

You then point your study configuration's `generator.executable` at the *absolute path* of this patched `idpconfgen` and add `"csss"` plus `--dloop-off` to its arguments. Integration tests exist at `integrations/test_cli_ldrs_csss.py` to validate the patched setup. This topic is expanded in [LDRS CSSS Integration](19-ldrs-csss-integration); for the JSON side, see [JSON Study Configuration](14-json-study-configuration).

Sources: [integrations/README.rst](integrations/README.rst#L4-L29), [integrations/README.rst](integrations/README.rst#L38-L41)

## Troubleshooting Quick Reference

| Symptom | Root cause | Fix |
|---|---|---|
| `command not found: crysol` | CRYSOL not on PATH and no `ATSAS` variable | `export PATH=…/atsas/bin:$PATH` or `export ATSAS=…` (code prepends `$ATSAS/bin`) |
| `ImportError: Live chemical shifts require UCBShift/CSpred on PYTHONPATH` | UCBShift predictor directory missing from `PYTHONPATH` | Add the `CSpred.py` parent directory to `PYTHONPATH`, or supply `bc_*.cs` instead |
| Build failure on Python 3.13 | Stale pybind11 declared by upstream IDPConformerGenerator | Route B: pre-install `pybind11>=2.13.6,<3` and build with `--no-build-isolation` |
| `CRYSOL produced no absolute-scale data` / `Pepsi-SAXS produced no data` | Backend ran but emitted no rows | Check backend runs standalone on one of your PDBs; verify output format |
| `Back-calculated SAXS profiles have different q grids` | Pool members predicted on inconsistent q-grids | Regenerate predictions with identical `--ns`/`--smax` settings |
| UCBShift memory pressure | Predictor is RAM-hungry per worker | Reduce `-n/--ncores` below 10 (the code warns at ≥10) |

Sources: [src/xeisd/components/helper.py](src/xeisd/components/helper.py#L49-L52), [src/xeisd/components/helper.py](src/xeisd/components/helper.py#L74-L83), [docs/installation.rst](docs/installation.rst#L24-L35), [src/xeisd/components/helper.py](src/xeisd/components/helper.py#L65-L67), [src/xeisd/components/helper.py](src/xeisd/components/helper.py#L500-L510), [src/xeisd/components/helper.py](src/xeisd/components/helper.py#L490-L492)

> [!TIP]
> Environment variables set inside a Jupyter notebook (`%env ATSAS=…` or `os.environ[...]`) do not affect subprocesses spawned by an already-imported helper in some setups — export them in the shell that launches `xeisd` to be safe, since `crysol_helper` copies `os.environ` at call time.

## What You Have Now, and Where to Go Next

After completing this page you possess a working `xeisd` CLI (version 2.2.3) with IDPConformerGenerator and SPyCi-PDB pinned inside your environment, plus any external backends your science demands. Your natural next steps, in reading order:

1. **[Input Data Formats and Units](4-input-data-formats-and-units)** — learn the `exp_*`/`bc_*` file conventions that determine whether you need any external calculator at all.
2. **[JSON Study Configuration](14-json-study-configuration)** — wire external generators and calculators into reproducible study files.
3. **[SAXS Backends: CRYSOL and Pepsi-SAXS](17-saxs-backends-crysol-and-pepsi-saxs)** — a deep dive into backend physics, the `both` comparison mode, and intensity scaling.
4. **[Live Chemical Shifts with UCBShift](18-live-chemical-shifts-with-ucbshift)** — operational details of the `PYTHONPATH`-based CS pipeline you just installed.
