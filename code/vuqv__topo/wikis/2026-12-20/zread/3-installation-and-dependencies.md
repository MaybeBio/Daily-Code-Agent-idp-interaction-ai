

This page covers everything needed to get TOPO running on your machine: the Python dependencies TOPO imports, the external command-line programs it calls, the two supported ways to install the package, and how to verify the result. TOPO is a coarse-grained protein simulation package built on OpenMM; it is **not published on PyPI**, so you install it from source after preparing an environment. All steps target **Linux**. By the end of this page you will have a working `topo-mdrun` command and a verified STRIDE installation — the two prerequisites for every tutorial.

Sources: [installation.rst](docs/modules/installation.rst#L1-L10), [pyproject.toml](pyproject.toml#L10-L12)

## The Three Layers of a TOPO Installation

Understanding what gets installed — and *where* — prevents most beginner confusion. A working TOPO setup has three independent layers, each installed by a different tool. The Python environment provides the computational engine and I/O libraries; the TOPO package itself is a thin layer that orchestrates them; and the external C binaries are compiled programs that `pip` cannot manage, so they live on your shell's `PATH` instead of inside Python.

```mermaid
graph TB
    subgraph L1["Layer 1 - Conda environment from conda-forge"]
        PY["Python >= 3.9"]
        OM["OpenMM >= 7.7<br/>MD engine with CUDA/OpenCL kernels"]
        LIBS["NumPy, SciPy, ParmEd,<br/>MDAnalysis, mdtraj, pandas, PyYAML"]
    end
    subgraph L2["Layer 2 - TOPO package installed with pip"]
        PKG["topo package + 6 console commands"]
    end
    subgraph L3["Layer 3 - External C binaries via install_deps.sh"]
        ST["stride - required"]
        PU["pulchra - optional backmapping"]
    end
    PKG -->|"imports at runtime"| OM
    PKG -->|"imports at runtime"| LIBS
    PKG -.->|"locates on PATH or via TOPO_STRIDE"| ST
    PKG -.->|"locates only for backmapping"| PU
    PY --- OM
```

In the repository, each layer has a dedicated anchor: the Python dependencies are declared in `pyproject.toml` (and mirrored in `requirements.txt` for conda users), the binary installer is `scripts/install_deps.sh`, and the runtime lookup logic lives in `topo/utils/external.py`. Keeping these three concerns separate is deliberate — compiled binaries are platform-specific and, in STRIDE's case, have restrictive redistribution terms, so they are kept out of the installable wheel.

Sources: [pyproject.toml](pyproject.toml#L1-L25), [requirements.txt](requirements.txt#L1-L9), [install_deps.sh](scripts/install_deps.sh#L1-L15), [external.py](topo/utils/external.py#L1-L14)

## Python Dependencies

TOPO declares eight hard runtime dependencies — all of them are imported the moment you run `import topo`. Version floors are the oldest releases known to work; there are **no upper caps**, so the package runs on current releases such as NumPy 2.x and OpenMM 8.x. Install them from the `conda-forge` channel: OpenMM ships compiled CUDA/OpenCL kernels, which makes conda/mamba (rather than pip) the reliable source for it.

| Package | Minimum version | Role in TOPO |
|---|---|---|
| Python | ≥ 3.9 | Runtime |
| OpenMM | ≥ 7.7 | The MD engine running Langevin dynamics |
| ParmEd | ≥ 3.4 | System/topology construction |
| NumPy | ≥ 1.22 | Numerics |
| SciPy | ≥ 1.7 | Scientific routines |
| MDAnalysis | ≥ 2.2 | Trajectory/structure I/O |
| mdtraj | ≥ 1.9.7 | Trajectory/structure I/O |
| pandas | ≥ 1.4 | Tabular output |
| PyYAML | ≥ 6.0 | `domain.yaml` parsing |

Sources: [pyproject.toml](pyproject.toml#L12-L25), [installation.rst](docs/modules/installation.rst#L13-L29), [README.md](README.md#L33-L51)

Two version details matter in practice. OpenMM 7.7 is a true floor, not a suggestion: `getStepCount()` behaves unreliably before 7.7, and TOPO needs it for restart support — OpenMM 8.2 is recommended for better performance. Separately, the standalone analysis tools under `scripts/` (not the package itself) additionally want `matplotlib` and `numba`; `requirements.txt` flags those in a commented optional block for conda-based installs (`mamba install -c conda-forge --file requirements.txt`), while a `pip install` of TOPO resolves everything from `pyproject.toml` automatically.

Sources: [installation.rst](docs/modules/installation.rst#L17-L20), [requirements.txt](requirements.txt#L19-L23)

> [!TIP]
> Install OpenMM with conda/mamba from `conda-forge`, never with pip — the conda build ships the compiled CUDA/OpenCL kernels matched to your toolkit; `mamba` is recommended for faster, more reliable dependency solves.

## External Programs: STRIDE, PULCHRA, cg2all

Beyond Python packages, TOPO works alongside third-party **command-line binaries**. Only STRIDE is part of a normal install; the other two concern backmapping (reconstructing all-atom coordinates from a coarse-grained trajectory) and can be skipped entirely if you never do that. Because these are compiled C programs, `pip install` neither fetches nor bundles them — you install them once, and TOPO finds them on your system at run time.

| Program | Needed? | Used for |
|---|---|---|
| STRIDE | **Required** | Secondary-structure and backbone H-bond assignment; TOPO runs `stride -h` to build the native-contact list and to find helix/strand segments for mirror-image detection |
| PULCHRA | Optional (opt-in) | Backmapping a Cα coarse-grained structure to an all-atom model |
| cg2all | Optional alternative | Neural-network backmapping, run by hand in its own environment — TOPO does not call it and it is unvalidated against TOPO output |

Sources: [external_dependencies.rst](docs/usage/external_dependencies.rst#L10-L39)

One important exemption keeps setups minimal: **STRIDE is only invoked when TOPO must *build* the contact map**. If you supply a precomputed STRIDE output (`stride_output_file=...` in the API, or `-s` on the mirror CLI), that particular run works without STRIDE installed at all. All tutorial downloads ship a ready-made `*_stride.dat` file, which is why you can run many tutorials immediately even before installing the binary.

Sources: [external_dependencies.rst](docs/usage/external_dependencies.rst#L41-L45), [installation.rst](docs/modules/installation.rst#L38-L41)

### Installing STRIDE and PULCHRA with the bundled helper

The repository ships a single installer script that handles both tools. By default it installs STRIDE into `$HOME/.local/bin`; PULCHRA is installed only when you name it. For each tool, the script tries three sources **in order** — upstream source build, a GitHub source mirror, then the binary vendored under `assets/` — so the run succeeds even when the upstream websites are down.

| Command | Result |
|---|---|
| `scripts/install_deps.sh` | STRIDE only, into `~/.local/bin` |
| `scripts/install_deps.sh pulchra` | PULCHRA only (opt-in) |
| `scripts/install_deps.sh stride pulchra` | Both |
| `PREFIX=~/bin scripts/install_deps.sh` | Custom install location |

Sources: [install_deps.sh](scripts/install_deps.sh#L17-L21), [external_dependencies.rst](docs/usage/external_dependencies.rst#L64-L76)

The vendored fallbacks in `assets/` are prebuilt **Linux x86-64** binaries; on macOS, Windows, or ARM Linux you must build from source and point TOPO at your own binary. Their licenses differ in a way that explains the install design: STRIDE is academic-use with restrictive redistribution terms, so it stays out of the wheel and requires citation of Frishman & Argos (1995); PULCHRA is MIT-licensed (Rotkiewicz & Skolnick 2008), so its binary ships freely in the repository. Environment variables `STRIDE_URL`, `STRIDE_GIT`, `PULCHRA_URL`, and `PULCHRA_GIT` let you override the source locations if they move.

Sources: [install_deps.sh](scripts/install_deps.sh#L31-L37), [external_dependencies.rst](docs/usage/external_dependencies.rst#L93-L99), [assets/stride/README.md](assets/stride/README.md#L22-L34), [assets/pulchra/README.md](assets/pulchra/README.md#L35-L39)

## Step-by-Step Installation

The canonical path from zero to a verified install takes four steps. Steps 1 and 3 are one-time environment work; steps 2 and 4 are repeated only when you update the source.

```mermaid
flowchart TD
    S1["Step 1. Create a conda/mamba env<br/>with all Python dependencies"] --> S2["Step 2. Clone the repo<br/>TOPO is not on PyPI"]
    S2 --> S3["Step 3. Run scripts/install_deps.sh<br/>builds STRIDE into ~/.local/bin"]
    S3 --> S4{"Do you want console commands<br/>like topo-mdrun?"}
    S4 -->|"Yes - recommended"| S5["Step 4a. pip install -e ."]
    S4 -->|"No - import only"| S6["Step 4b. export PYTHONPATH=.../topo"]
    S5 --> V["Verify: topo-mdrun -h<br/>python -c 'import topo'"]
    S6 --> V
    V --> OK["Ready for Tutorial A1"]
```

**Step 1 — create the environment.** One `mamba create` command pulls Python plus every binary-backed dependency from `conda-forge` in a single, consistent solve:

```bash
mamba create -n topo -c conda-forge python">=3.9" openmm parmed \
    mdanalysis mdtraj numpy pandas pyyaml
mamba activate topo
```

Sources: [installation.rst](docs/modules/installation.rst#L59-L64)

**Step 2 — get the source.** Clone the repository (or download the ZIP from GitHub via "Code" → "Download ZIP" — the remaining steps are identical):

```bash
git clone https://github.com/vuqv/topo.git /path/to/topo
cd /path/to/topo
```

Sources: [installation.rst](docs/modules/installation.rst#L66-L74)

**Step 3 — install STRIDE.** From the repository root, run the helper (add `pulchra` as an argument only if you plan to backmap to all-atom models):

```bash
scripts/install_deps.sh
```

Sources: [installation.rst](docs/modules/installation.rst#L76-L79)

**Step 4 — install TOPO itself**, using one of the two methods compared below.

Sources: [installation.rst](docs/modules/installation.rst#L81-L109)

## Choosing an Install Method: pip vs PYTHONPATH

Both methods give you `import topo`; they differ in whether the six console commands are registered on your shell and in how source edits propagate. The pip editable install is the recommended default, including for first-time users, because every tutorial invokes commands like `topo-mdrun`.

| | `pip install -e .` (editable) | `pip install .` (regular) | `PYTHONPATH` (no install) |
|---|---|---|---|
| Console commands (`topo-mdrun`, …) | ✅ registered | ✅ registered | ❌ use `python -m topo.mdrun` instead |
| Source edits take effect | Immediately | Require reinstall | Immediately |
| Package location | Linked to repo | Copied into `site-packages` | Stays in repo |
| Best for | Development and tutorials | Stable deployment | Quick `import topo` experiments |

Sources: [installation.rst](docs/modules/installation.rst#L83-L109), [README.md](README.md#L81-L126)

For the PYTHONPATH route, add the repo root (the parent of `topo/`) to the variable — persist it in `.bashrc` — and invoke tools as modules (`python -m topo.mdrun -f md.ini`). You must still install the Python dependencies from Step 1 either way.

```bash
export PYTHONPATH=$PYTHONPATH:/path/to/topo
```

Sources: [installation.rst](docs/modules/installation.rst#L86-L94)

## Console Commands You Get

A pip install registers six entry points, each also available in module form as `python -m <module>`. You only need `topo-mdrun` for the basic simulation tutorials; the rest map to the deeper workflows covered later in this catalog.

| Command | Module | Purpose |
|---|---|---|
| `topo-mdrun` | `topo.mdrun` | Run a folded-protein simulation from an `md.ini` control file |
| `topo-optimize` | `topo.optimize` | Calibrate per-domain/per-interface contact `nscale` |
| `topo-csp` | `topo.csp.protocol` | Continuous synthesis on an explicit coarse-grained ribosome |
| `topo-cylinder` | `topo.csp.cylinder` | Continuous synthesis through an analytic cylindrical tunnel |
| `topo-csp-movie` | `topo.csp.movie` | Stitch synthesis trajectories into one VMD movie |
| `topo-make-mrna` | `topo.csp.synth_mrna` | Pre-generate a fastest/slowest synonymous-codon mRNA |

Sources: [pyproject.toml](pyproject.toml#L27-L44), [installation.rst](docs/modules/installation.rst#L110-L140)

## How TOPO Finds External Binaries at Runtime

When a run needs STRIDE or PULCHRA, the function `topo.utils.external.find_executable` searches three locations **in a fixed order and uses the first hit**. This design means the same install works whether the binary is on your `PATH`, pinned by an environment variable, or vendored into the package — and it produces a precise, actionable error when nothing resolves.

```mermaid
flowchart TD
    A["TOPO needs stride or pulchra"] --> B{"Env override set?<br/>TOPO_STRIDE / TOPO_PULCHRA"}
    B -->|"Set and executable"| HIT["Use that path"]
    B -->|"Set but NOT executable"| ERR["RuntimeError:<br/>'not an executable file'"]
    B -->|"Not set"| C{"Found on PATH?<br/>shutil.which"}
    C -->|"Yes"| HIT
    C -->|"No"| D{"Copy in topo/bin ?"}
    D -->|"Yes - off by default"| HIT
    D -->|"No"| ERR2["RuntimeError with fix hint:<br/>install, set env var, or run install_deps.sh"]
```

Sources: [external.py](topo/utils/external.py#L26-L76), [external_dependencies.rst](docs/usage/external_dependencies.rst#L48-L61)

The `topo/bin/` fallback is a deliberate escape hatch rather than a default: `pyproject.toml` includes a `bin/*` package-data glob so that *if* you vendor binaries there (via `PREFIX=topo/bin scripts/install_deps.sh`), a built wheel would ship them — but the directory is normally absent and the glob matches nothing. If an explicit `TOPO_STRIDE` path is set but is not an executable file, TOPO fails immediately rather than silently falling through, which surfaces misconfiguration early. A subtle robustness detail in the STRIDE runner: TOPO validates output **by content** (presence of expected records) rather than by exit code, because some STRIDE builds return non-zero even on success.

Sources: [pyproject.toml](pyproject.toml#L55-L61), [external.py](topo/utils/external.py#L44-L54), [external.py](topo/utils/external.py#L120-L128)

> [!TIP]
> If `topo-mdrun` later fails with *"STRIDE executable not found"*, you do not need to reinstall anything: either put `~/.local/bin` on `PATH`, or point TOPO straight at the binary with `export TOPO_STRIDE="$HOME/.local/bin/stride"` — the env override always wins.

## Verifying Your Installation

Run these three checks after installing. The first two confirm the Python layer and console commands; the last confirms the binary layer is visible to TOPO. If you plan to use the GPU, note that tutorial control files default to `device = GPU` (OpenMM's CUDA platform) — set `device = CPU` on machines without a CUDA GPU.

```bash
topo-mdrun -h                                      # help text = console commands installed
python -c "import topo; print(topo.__version__)"   # imports + prints version
python -c "from topo.utils.external import find_executable; \
           print(find_executable('stride'))"       # prints the resolved binary path
```

Sources: [installation.rst](docs/modules/installation.rst#L142-L150), [external_dependencies.rst](docs/usage/external_dependencies.rst#L158-L162), [A0_start_here/README.md](tutorials/A0_start_here/README.md#L69-L84)

## Troubleshooting

The failure modes below account for nearly all first-run installation problems. Each maps directly onto the three-layer architecture described above.

| Symptom | Likely cause | Fix |
|---|---|---|
| `'stride' executable not found` (RuntimeError) | STRIDE not on `PATH` | `export PATH="$HOME/.local/bin:$PATH"` or set `TOPO_STRIDE` to the full binary path |
| `TOPO_STRIDE=... is set but is not an executable file` | Env var points to a wrong/non-executable path | Correct the path; check with `ls -l "$TOPO_STRIDE"` |
| `import topo` fails on `openmm` | OpenMM missing or pip-installed without kernels | Recreate the env from `conda-forge` (Step 1) |
| Restart support misbehaves on OpenMM < 7.7 | Old OpenMM lacks reliable `getStepCount()` | Upgrade OpenMM (≥ 7.7 required; 8.2 recommended) |
| Vendored `assets/stride` binary won't run | Non-Linux or non-x86-64 platform | Build STRIDE from source; point `TOPO_STRIDE` at your build |
| `topo-mdrun: command not found` | Used PYTHONPATH method | Either `pip install -e .` or call `python -m topo.mdrun` |

Sources: [external.py](topo/utils/external.py#L44-L76), [installation.rst](docs/modules/installation.rst#L17-L20), [external_dependencies.rst](docs/usage/external_dependencies.rst#L137-L141), [A0_start_here/README.md](tutorials/A0_start_here/README.md#L78-L81)

## Where to Go Next

With the environment verified, the natural progression through this catalog is: run your first simulation in [Quick Start](2-quick-start), then follow the guided sequence in [Tutorial Roadmap](4-tutorial-roadmap) (tutorial A.1 finishes in seconds to minutes with its demo settings). When your first real run starts writing files, [Outputs & Log Files](5-outputs-and-log-files) explains what each one is, and [Architecture Overview](6-architecture-overview) shows how the layers you just installed fit together in code. The figure below sketches the full journey your fresh install enables — from an all-atom structure to native-contact (Q) curves.

![Stages, files and commands of a TOPO refolding simulation](https://github.com/vuqv/topo/blob/main/tutorials/A0_start_here/img/workflow_schematic.png?raw=true)

Sources: [A0_start_here/README.md](tutorials/A0_start_here/README.md#L12-L27), [A0_start_here/README.md](tutorials/A0_start_here/README.md#L86-L88)

For configuration-level questions once you start running, jump to the [md.ini Configuration Reference](11-md-ini-configuration-reference); for how the external-binary lookup you just exercised fits into the wider module design, see [Architecture Overview](6-architecture-overview).