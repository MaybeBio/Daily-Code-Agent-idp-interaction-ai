

IDPAnneal is a five-stage pipeline in which every stage has its own scientific dependencies — molecular dynamics engines, deep-learning frameworks, and structure-prediction tools that often conflict with each other's library versions. Instead of fighting those conflicts inside one giant environment, the framework gives **each module its own self-contained conda environment**, built by that module's `install.sh` script into a local `tools/` directory. This page walks you through the one file you must configure before installing (`shared/paths.sh`), the recommended installation order, what each environment contains, and the design patterns that make the installers safe to re-run. Everything here concerns setup only; actually *running* the pipeline is covered in [Running the Pipeline End to End](4-running-the-pipeline-end-to-end).

![IDPAnneal workflow](https://github.com/tiwarylab/IDPAnneal/blob/main/docs/fig1_idpanneal.png?raw=true)

*The five modules whose environments you will install: pool generation, clustering, multi-temperature MD, learning thermodynamics, and generation + backmapping.* Sources: [README.md](/README.md#L33-L41)

## The One-Environment-Per-Module Philosophy

If you are new to conda-style environments: an environment is an isolated folder containing a specific Python version and a specific set of libraries, so that package versions demanded by one tool (say, OpenMM 8.4 with CUDA 12.8) can never clash with another tool's requirements (say, HOOMD-blue 2.9). IDPAnneal leans into this isolation: **every module's installer builds its environments under `<module>/tools/`**, a gitignored directory, so modules cannot interfere with each other and deleting one `tools/` folder cleanly uninstalls that module. Modules 4 and 5 are the deliberate exception — they share a single environment (`idp-env`) because they form one continuous learning-and-generation chain.
Sources: [README.md](/README.md#L184-L186), [learning_thermodynamics/install.sh](/learning_thermodynamics/install.sh#L2-L5)

The second design principle is **cluster-agnosticism**: nothing about your specific cluster (where micromamba lives, where large outputs should go, which CUDA build to use) is hard-coded in any script. All of it lives in one file you create once.
Sources: [README.md](/README.md#L136-L138)

The complete environment layout after installation looks like this:

```
IDPAnneal/
├── shared/
│   ├── paths.sh.template      ← copy to paths.sh (the ONE file you edit)
│   ├── paths.sh               ← your cluster's locations (gitignored)
│   ├── config.sh              ← default→working config helpers
│   └── gpu_probe.sh           ← GPU sanity check for job scripts
├── clustering/
│   └── tools/env              ← CPU: mdtraj + scikit-learn
├── conformation_pool_generation/
│   └── tools/
│       ├── colabfold/         ← Apptainer .sif image + AF2 weights cache
│       ├── calvados/env       ← OpenMM 8.4 + CALVADOS2 (CUDA)
│       ├── cg2all/env         ← CPU torch 2.1 + DGL (backmapper)
│       └── hpsss/env          ← HOOMD-blue 2.9 (CUDA-era v2 API)
├── multitemp_aamd/
│   └── tools/
│       ├── gmx-env            ← GROMACS (CPU, system prep)
│       ├── omm-env            ← OpenMM + ParmEd + MDTraj (CUDA, production)
│       └── cupotential-env    ← optional NVIDIA cuPotential engine
├── learning_thermodynamics/
│   └── tools/idp-env          ← PyTorch+CUDA + einops + mdtraj (shared with module 5)
└── generation_and_backmapping/ ← no installer; reuses idp-env
```

Architecturally, one file rules them all, and every module installer depends on it:

```mermaid
graph TB
    subgraph Shared["shared/ — the framework-wide layer"]
        PATHS["paths.sh<br/>(copied from paths.sh.template)<br/>RUNS · MAMBA_BIN · TMPDIR · CUDA tags"]
        GPU["gpu_probe.sh"]
        CFG["config.sh"]
    end
    subgraph M1["Module 1: conformation_pool_generation"]
        I1["install.sh"] --> I1A["install_colabfold.sh"]
        I1 --> I1B["install_cg.sh"]
        I1A --> E1A["tools/colabfold<br/>(Apptainer image + weights)"]
        I1B --> E1B["tools/calvados/env<br/>tools/cg2all/env<br/>tools/hpsss/env"]
    end
    subgraph M2["Module 2: clustering"]
        I2["install.sh"] --> E2["tools/env (CPU)"]
    end
    subgraph M3["Module 3: multitemp_aamd"]
        I3["install.sh"] --> E3["tools/gmx-env + tools/omm-env"]
    end
    subgraph M45["Modules 4 + 5: learning + generation"]
        I4["learning_thermodynamics/install.sh"] --> E4["tools/idp-env (PyTorch+CUDA)"]
    end
    PATHS --> I1 & I2 & I3 & I4
```

Sources: [shared/paths.sh.template](/shared/paths.sh.template#L1-L28), [conformation_pool_generation/install.sh](/conformation_pool_generation/install.sh#L10-L14), [generation_and_backmapping/README.md](/generation_and_backmapping/README.md#L1-L11)

## Prerequisites: micromamba, a GPU, and Internet

Before installing, check you have the three baseline requirements. The framework was tested with **Linux + an NVIDIA GPU**, but only some stages actually need the GPU: MD production, model training, and generation run on CUDA, while featurization, clustering, and analysis are CPU-only.
Sources: [README.md](/README.md#L123-L134)

| Requirement | Needed for | Notes for beginners |
|---|---|---|
| Linux + NVIDIA GPU | MD production, SPIB/TM training, generation | CPU stages (clustering, AMINO featurization, backmapping) work without it |
| [micromamba](https://mamba.readthedocs.io/) or conda | Building every environment | If you only have conda, point `MAMBA_BIN` at your `conda` binary — both share the `create -p` / `run -p` interface the scripts use |
| Apptainer or Singularity | ColabFold only (module 1) | The other installers need no container runtime |
| Internet access | Environment builds only | Compute nodes often lack outbound network — build on a login node; the later SLURM jobs need no internet |

If you have neither micromamba nor conda, step 0 of the README shows a root-free, single-binary install: extract micromamba into a prefix of your choice (on HPC, use project/scratch space rather than a quota-limited home directory).
Sources: [README.md](/README.md#L128-L153)

## The Single Configuration Point: `shared/paths.sh`

Every installer, and the run-creation script `init_run.sh`, begins the same way: locate `shared/paths.sh`, and **exit with an error if it does not exist**. You create it by copying the shipped template and editing a handful of variables:

```bash
cd shared && cp paths.sh.template paths.sh && vim paths.sh
```

Sources: [init_run.sh](/init_run.sh#L8-L11), [README.md](/README.md#L158-L164)

This is the only file you must edit to make the framework cluster-specific. The variables it defines:

| Variable | What it controls | Default / guidance |
|---|---|---|
| `IDPANNEAL_ROOT` | Framework root directory | Auto-detected from the template's location — leave as-is |
| `RUNS` | Where per-system run outputs go (`runs/<system>/<run_id>/<module>/`) | `<repo>/runs`; point at large/fast cluster storage |
| `MAMBA_ROOT_PREFIX` | micromamba root prefix | `$HOME/micromamba` |
| `MAMBA_BIN` | The micromamba **or conda** binary used by all installers | Auto-detects `micromamba` on PATH; **required** — installers abort without it |
| `TMPDIR` | Temp dir for environment builds | Defaults under `RUNS`; override if your cluster's node-local `/tmp` is small |
| `COLABFOLD_TAG` | Optional ColabFold container tag, e.g. `1.6.2-cuda13` | Empty = auto-detect from driver |
| `OPENMM_CUDA_VERSION` | Optional CUDA build pin for OpenMM envs, e.g. `12.8` | Empty = default `12.8` |

Sources: [shared/paths.sh.template](/shared/paths.sh.template#L9-L28)

> [!TIP]
> Because every module sources `paths.sh` and derives its own locations from it, the **edit order of variables does not matter** — you can reference `RUNS` when setting `TMPDIR` regardless of which line comes first. This is also why pointing `MAMBA_BIN` at a `conda` binary works: installers only use the `create -p`, `run -p`, and `install -p` interfaces that both tools share.

## Installing Environments, Module by Module

The README prescribes an order: **build the light modules first and `conformation_pool_generation` last**, because its ColabFold step needs a container runtime and is the slowest.
Sources: [README.md](/README.md#L166-L182)

```mermaid
flowchart TD
    A["0. Install micromamba<br/>(skip if you have conda)"] --> B["1. git clone IDPAnneal"]
    B --> C["2. cp shared/paths.sh.template → paths.sh<br/>set MAMBA_BIN (+ RUNS, TMPDIR)"]
    C --> D["3a. clustering/install.sh<br/>→ CPU env"]
    C --> E["3b. multitemp_aamd/install.sh<br/>→ gmx-env (CPU) + omm-env (CUDA)"]
    C --> F["3c. learning_thermodynamics/install.sh<br/>→ idp-env (PyTorch+CUDA)<br/>shared with module 5"]
    D & E & F --> G{"Container runtime<br/>available?"}
    G -- yes --> H["4. conformation_pool_generation/install.sh<br/>= install_colabfold.sh + install_cg.sh"]
    G -- no --> I["4. install_cg.sh only<br/>(CALVADOS + cg2all + HPS-SS)"]
    H --> J["Done — every install.sh<br/>self-verifies its imports"]
    I --> J
```

Each installer is **idempotent**: if its environment directory already exists, it prints `-> skip` and moves on, so re-running any `install.sh` is always safe (delete the `tools/` subfolder to force a rebuild). Every installer ends with a verification step that imports the key libraries and prints an `OK` line, so a silent partial install is immediately visible.
Sources: [clustering/install.sh](/clustering/install.sh#L13-L18), [multitemp_aamd/install.sh](/multitemp_aamd/install.sh#L21-L33), [learning_thermodynamics/install.sh](/learning_thermodynamics/install.sh#L17-L18)

### Module 1 — `conformation_pool_generation`: four tools, two installers

This module is split deliberately: `install.sh` just runs two sub-installers in turn, so clusters without Apptainer can install only the coarse-grained half.
Sources: [conformation_pool_generation/install.sh](/conformation_pool_generation/install.sh#L10-L14)

**`install_colabfold.sh`** pulls the ColabFold container image from `ghcr.io` into `tools/colabfold/containers/colabfold.sif`, then runs the container once to download the AlphaFold2 weights into `tools/colabfold/cache/`. It requires `apptainer` on PATH (on module-based clusters: `module load apptainer`) and raises the soft process limit before building the SIF. If `ghcr.io` is throttled, you can pre-pull the image yourself and the installer skips the download.
Sources: [install_colabfold.sh](/conformation_pool_generation/install_colabfold.sh#L7-L21), [conformation_pool_generation/README.md](/conformation_pool_generation/README.md#L39-L44)

**`install_cg.sh`** builds three conda environments and fetches two packages from GitHub plus one model checkpoint from Zenodo:

| Environment under `tools/` | Contents | Special handling |
|---|---|---|
| `calvados/env` | Python 3.13, OpenMM 8.4, `cuda-version=$OMM_CUDA`, MDAnalysis 2.9, mdtraj 1.11, pdbfixer | CALVADOS package itself is pip-installed from the KULL-Centre GitHub repo |
| `cg2all/env` | Python 3.10, CPU-only torch 2.1.0, DGL 1.1.3, torchdata 0.7.1, numpy<2, e3nn 0.5.1 | Pinned stack (newer DGL breaks on import); downloads the `CalphaBasedModel.ckpt` checkpoint from Zenodo into the installed package |
| `hpsss/env` | Python 3.9, HOOMD-blue **2.9.\***, gsd **2.\*** | The HPS-SS generator uses the v2 API (`hoomd.deprecated`, `context.initialize`) removed in v3+ |

Sources: [install_cg.sh](/conformation_pool_generation/install_cg.sh#L11-L40), [cg2all-requirements.txt](/conformation_pool_generation/envs/cg2all-requirements.txt#L1-L8), [hpsss.yml](/conformation_pool_generation/envs/hpsss.yml#L1-L12)

A third, **nested** installer exists at `conformation_pool_generation/hps_ss/install.sh`, which builds a standalone `hoomd-env` inside the `hps_ss/` sub-tool and asserts the HOOMD major version starts with `2.` — a safety net against accidentally picking up the incompatible v3.
Sources: [hps_ss/install.sh](/conformation_pool_generation/hps_ss/install.sh#L16-L32)

### Module 2 — `clustering`: one CPU environment

The simplest installer: one prefix at `tools/env` with Python 3.11, mdtraj, scikit-learn, scipy, numpy, pandas, matplotlib, natsort, and pyyaml — no GPU, no containers, no external downloads.
Sources: [clustering/install.sh](/clustering/install.sh#L11-L19)

### Module 3 — `multitemp_aamd`: two environments, CPU + GPU

System preparation (pdb2gmx/solvation/ion placement) runs in a **CPU GROMACS environment** (`gmx-env`), while equilibration and production run in an **OpenMM environment** (`omm-env`) with ParmEd, MDTraj, and NetCDF4, pinned to `cuda-version=$OPENMM_CUDA_VERSION`. The split is intentional: keeping GROMACS CPU-only avoids the CUDA-GROMACS vs. OpenMM conflict inside one environment.
Sources: [multitemp_aamd/install.sh](/multitemp_aamd/install.sh#L14-L33), [gmx.yml](/multitemp_aamd/envs/gmx.yml#L1-L8)

### Modules 4 + 5 — `learning_thermodynamics`: one shared `idp-env`

`learning_thermodynamics/install.sh` builds the single combined environment used by **both** module 4 (AMINO, SPIB, Thermodynamic Maps) and module 5 (generation, backmapping — which has no installer of its own). It contains mdtraj + scipy + scikit-learn for featurization and analysis, plus PyTorch with CUDA and einops for SPIB/TM training and sampling. The verification step even imports `AMINO`, `tm.core.loader`, and `tm.architectures.unet_1d` from the vendored source trees, confirming the whole learning stack resolves.
Sources: [learning_thermodynamics/install.sh](/learning_thermodynamics/install.sh#L2-L5), [learning_thermodynamics/install.sh](/learning_thermodynamics/install.sh#L47-L58), [idp.yml](/learning_thermodynamics/envs/idp.yml#L1-L12)

> [!TIP]
> If the large PyTorch+CUDA build is killed midway on a memory-capped login node, re-run with `SPLIT_BUILD=1 ./install.sh`. This builds the environment in **two transactions** — light packages first, then `pytorch::pytorch` + `pytorch::pytorch-cuda=12.1` from the pytorch/nvidia channels — keeping peak linking memory low. The channel-qualified spec exists because an unconstrained solve can otherwise pick conda-forge's CPU-only pytorch build, which silently leaves `torch.cuda.is_available()` false.

## Full Environment Inventory

For reference, here is every environment the installers create, what each stage uses it for, and its hardware needs:

| Module | Environment path | Key packages | Hardware | Used by |
|---|---|---|---|---|
| 1 | `tools/colabfold/` | ColabFold 1.6.2 Apptainer image + AF2 weights | GPU (via `--nv`) | `colabfold` stage |
| 1 | `tools/calvados/env` | OpenMM 8.4, CALVADOS2 (pip from GitHub), pdbfixer | CUDA | `cgmd: calvados` stage |
| 1 | `tools/cg2all/env` | torch 2.1 CPU, DGL 1.1.3, e3nn, cg2all + checkpoint | CPU | CG→all-atom backmapping |
| 1 | `tools/hpsss/env` | HOOMD-blue 2.9.*, gsd 2.* | CPU/CUDA | `cgmd: hps-ss` stage |
| 2 | `tools/env` | mdtraj, scikit-learn, scipy | CPU | Clustering + CV selection |
| 3 | `tools/gmx-env` | GROMACS (CPU build), pyyaml | CPU | System prep (`setup.sh`, prep array) |
| 3 | `tools/omm-env` | OpenMM, ParmEd, MDTraj, NetCDF4, `cuda-version=12.8` | CUDA | Equilibration + production |
| 4+5 | `tools/idp-env` | PyTorch+CUDA 12.1, einops, mdtraj, scikit-learn | CUDA (training); CPU (featurize/backmap) | AMINO, SPIB, TM, generation, backmapping |
| 3 (optional) | `tools/cupotential-env` | `openmm[cuda13]>=8.4,<8.5`, nv-openmm-plugin, Python 3.12 | CUDA (driver R615+) | Opt-in `engine: cupotential` MD |

Sources: [install_cg.sh](/conformation_pool_generation/install_cg.sh#L11-L39), [multitemp_aamd/install.sh](/multitemp_aamd/install.sh#L20-L29), [learning_thermodynamics/install.sh](/learning_thermodynamics/install.sh#L27-L43), [spib_tm.yml](/learning_thermodynamics/envs/spib_tm.yml#L1-L16), [README.md](/README.md#L203-L221)

Note that the `envs/*.yml` files in each module are **reference specifications**, not the files the installers execute — `install.sh` scripts build environments via inline `micromamba create` commands, precisely so they can rewrite `cuda-version` at install time to match your host driver or `paths.sh` pin. The YAML files document intent; the installers are the source of truth.
Sources: [clustering/envs/clustering.yml](/clustering/envs/clustering.yml#L1-L2), [calvados.yml](/conformation_pool_generation/envs/calvados.yml#L1-L4), [omm.yml](/multitemp_aamd/envs/omm.yml#L8)

## How the Installers Work: Four Recurring Patterns

All four module installers share a common skeleton, sourced (for module 1) from `_install_common.sh`. Understanding these four patterns makes every `install.sh` readable.

**Pattern 1 — paths resolution and hard failure.** Each installer resolves its own directory, walks up to the framework root, sources `shared/paths.sh`, and aborts with a clear message if `MAMBA_BIN` is unset or the binary is missing. Module 1's common script additionally records the `tools/` sub-paths for each generator so the sub-installers share them.
Sources: [_install_common.sh](/conformation_pool_generation/_install_common.sh#L3-L18), [clustering/install.sh](/clustering/install.sh#L4-L9)

**Pattern 2 — CUDA auto-detection.** `_install_common.sh` queries `nvidia-smi` for the driver's reported CUDA version; a driver at CUDA ≥ 13 selects the ColabFold tag `1.6.2-cuda13`, otherwise `1.6.2-cuda12`. Your `COLABFOLD_TAG` / `OPENMM_CUDA_VERSION` overrides in `paths.sh` always win over auto-detection.
Sources: [_install_common.sh](/conformation_pool_generation/_install_common.sh#L20-L24)

**Pattern 3 — idempotency.** Environment creation is guarded by a directory-existence check (`[ -d "$ENV" ] && skip`), and the same guard applies to the ColabFold SIF, the AF2 weights cache, the cg2all checkpoint, and the CALVADOS git clone.
Sources: [install_cg.sh](/conformation_pool_generation/install_cg.sh#L11-L29), [install_colabfold.sh](/conformation_pool_generation/install_colabfold.sh#L15-L20)

**Pattern 4 — `--override-channels` + post-install verification.** Every `micromamba create` uses `--override-channels -c conda-forge` (plus `-c pytorch -c nvidia` for the GPU env) so a fresh micromamba never stalls solving against the Anaconda default channel. Each installer then runs imports inside the new environment — e.g. module 1 verifies `import calvados`, `import dgl`, and `import hoomd.deprecated` — printing an explicit `OK` per tool.
Sources: [learning_thermodynamics/install.sh](/learning_thermodynamics/install.sh#L20-L22), [install_cg.sh](/conformation_pool_generation/install_cg.sh#L36-L39)

## HPC Installation Notes and Troubleshooting

The install-time notes in the README address the situations most likely to bite you on a cluster.
Sources: [README.md](/README.md#L188-L202)

| Symptom / situation | Cause | Fix |
|---|---|---|
| `apptainer not on PATH` error from ColabFold installer | Module-1 sub-installer checks for a container runtime before anything else | `module load apptainer`, or run `install_cg.sh` only and skip ColabFold |
| Environment build stalls at solver step | Fresh micromamba falls back to the Anaconda default channel | Already prevented by `--override-channels`; never remove that flag |
| Large GPU env build killed mid-link | Login-node memory limits | `SPLIT_BUILD=1 ./install.sh`, or build on an interactive/compute node with more memory |
| Build fails writing temp files | Node-local `/tmp` too small for conda/pip extractions | Set `TMPDIR` in `paths.sh` to large/fast storage (installers create it and export it) |
| `ghcr.io` throttled during ColabFold pull | Registry rate limit | Pre-pull manually: `apptainer pull colabfold.sif docker://ghcr.io/sokrypton/colabfold:1.6.2-cuda13`, copy into `tools/colabfold/containers/`, re-run installer |
| Compute node cannot reach conda-forge | No outbound internet on compute nodes | Run `install.sh` on a login node; later SLURM jobs need no internet |
| `torch.cuda.is_available()` false after install | Solver picked a CPU-generic PyTorch build | Keep the `pytorch::pytorch` + `pytorch::pytorch-cuda=12.1` channel-qualified spec from the installer |

For the optional NVIDIA **cuPotential** MD engine, there is no `install.sh` — the README documents a manual recipe: create a Python 3.12 prefix, pip-install `openmm[cuda13]` plus the `nv-openmm-plugin` package from PyPI, then symlink the prefix into `multitemp_aamd/tools/cupotential-env`. After that, `engine: cupotential` in a run's `config/sim.yaml` selects it. Stock OpenMM remains the default.
Sources: [README.md](/README.md#L211-L221)

## Verifying Your Installation

Beyond each installer's built-in import checks, two shared utilities help you confirm the setup works in situ. **`shared/gpu_probe.sh`** defines `gpu_probe_or_exit <micromamba> <env-prefix> [openmm|torch]`: it builds a one-particle CUDA context (OpenMM) or sums a device tensor (PyTorch), and on failure prints the node name, writes a `.bad_node` marker, and exits 90 — turning a broken-GPU allocation into an immediate, legible failure instead of hours of wasted walltime (or a silent CPU fallback).
Sources: [shared/gpu_probe.sh](/shared/gpu_probe.sh#L16-L58)

The config side needs **no installation step at all**: `shared/config.sh` provides `ensure_config`, which copies each module's tracked `X.default.yaml` to a working `X.yaml` on first use — so a fresh clone runs without any setup, and your edits never dirty git status. Its companion `record_config` snapshots the config actually read beside each stage's output, which is how results stay reproducible.
Sources: [shared/config.sh](/shared/config.sh#L19-L34)

## What Comes Next

Once `paths.sh` is set up and each module prints its `install complete` line, you are ready to create your first run directory:

- Follow the hands-on sequence in [Quick Start](2-quick-start) for a minimal end-to-end run
- See the full stage-by-stage command walkthrough in [Running the Pipeline End to End](4-running-the-pipeline-end-to-end)
- Understand what module 1's environments actually execute in [Conformational Pool Generators](7-conformational-pool-generators)
- Tune behavior via YAML in [Configuration Reference](18-configuration-reference)
- For scheduler details, partitions, and batch scripts, continue to [HPC Deployment with SLURM](19-hpc-deployment-with-slurm)