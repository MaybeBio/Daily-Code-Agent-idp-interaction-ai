

This page takes you from a freshly cloned repository to a **finished protein simulation** in about five minutes. You will install TOPO and its external helper program, feed one protein structure plus two small text files into the runner, and inspect the trajectory it produces — using the ready-made files in `tutorials/A1_single_domain_quickstart/`, which simulate a small 106-residue protein (`P0CX28`) and finish in roughly 2 seconds on a CPU. Everything here is verified against the repository; deeper theory and references are linked at the end.

Sources: [README.md](/README.md#L1-L13), [tutorials/A1_single_domain_quickstart/README.md](/tutorials/A1_single_domain_quickstart/README.md#L1-L7)

## The Big Picture: One Structure, Three Files, One Command

TOPO turns an all-atom protein structure into a **one-bead-per-residue** coarse-grained model (each residue becomes a single particle at its alpha-carbon position) and runs Langevin dynamics with OpenMM. Because the model is *structure-based* — the native contacts of your input PDB define the energy minimum — a complete quick-start run needs exactly three inputs and one command:

```mermaid
flowchart TD
    A["Step 1 — Install<br/>conda env + pip install -e . + scripts/install_deps.sh"] --> B["Step 2 — Verify<br/>topo-mdrun -h · import topo · which stride"]
    B --> C["Step 3 — Prepare inputs<br/>PDB + domain.yaml + md.ini"]
    C --> D["Step 4 — Run<br/>topo-mdrun -f md.ini"]
    D --> E["Step 5 — Inspect<br/>traj/traj.log · traj/traj.dcd"]
    E --> F{"Log healthy?<br/>T ≈ 300 K, stable energy"}
    F -- "Yes" --> G["Visualize in VMD<br/>vmd traj/traj.psf traj/traj.dcd"]
    F -- "No" --> H["Troubleshooting table ↓"]
```

The full refolding workflow that professional users follow (structure → domains → `nscale` calibration → quench → Q analysis) looks like this — the Quick Start below is stage 0 plus a first taste of stage 3:

![Stages, files and commands of a TOPO refolding simulation](https://github.com/vuqv/topo/blob/main/tutorials/A0_start_here/img/workflow_schematic.png?raw=true)

Sources: [tutorials/README.md](/tutorials/README.md#L16-L43), [tutorials/A0_start_here/README.md](/tutorials/A0_start_here/README.md#L1-L25)

## Step 1: Install TOPO and STRIDE

TOPO's Python dependencies (Python ≥ 3.9, OpenMM ≥ 7.7, ParmEd ≥ 3.4, NumPy, pandas, PyYAML, MDAnalysis, mdtraj) are declared in `pyproject.toml` and installed with conda/mamba — OpenMM ships compiled CUDA/OpenCL kernels, so **conda-forge is the recommended channel**, not pip. One external compiled binary is also required: **STRIDE**, which assigns backbone hydrogen bonds and secondary structure for the contact map. STRIDE cannot come from `pip`; install it once with the bundled helper script.

| Component | Version floor | How you get it | Needed for |
|---|---|---|---|
| Python | ≥ 3.9 | conda env | everything |
| OpenMM | ≥ 7.7 | `conda-forge` | the MD engine |
| ParmEd / NumPy / pandas / PyYAML / MDAnalysis / mdtraj | ≥ 3.4 / ≥ 1.22 / ≥ 1.4 / ≥ 6.0 / ≥ 2.2 / ≥ 1.9.7 | `conda-forge` | model I/O, config, analysis |
| STRIDE | any current build | `scripts/install_deps.sh` | contact-map construction |
| PULCHRA | optional | `scripts/install_deps.sh pulchra` | backmapping to all-atom only (skip it for now) |

Copy-paste the whole block, from the repository root (the directory containing `pyproject.toml`):

```bash
# 1. Environment with the binary dependencies:
mamba create -n topo -c conda-forge python">=3.9" openmm parmed mdanalysis \
    mdtraj numpy pandas pyyaml
mamba activate topo

# 2. TOPO itself, editable install (registers the console commands):
pip install -e .

# 3. STRIDE, into $HOME/.local/bin:
scripts/install_deps.sh
```

Verify that all three pieces are visible. Every command below must succeed before moving on:

```bash
topo-mdrun -h                                                    # console command registered
python -c "import topo, openmm; print('OK', openmm.__version__)" # package importable
which stride                                                     # STRIDE on PATH
```

If `which stride` prints nothing, either add `$HOME/.local/bin` to your `PATH` or set the `TOPO_STRIDE` environment variable to the full binary path — TOPO resolves STRIDE in the order `$TOPO_STRIDE` → `PATH` → a vendored copy in `topo/bin/`. An alternative no-install setup exists: adding the repo root to `PYTHONPATH` gives you `import topo` and module-form commands (`python -m topo.mdrun -f md.ini`) but **not** the `topo-*` console commands, which only `pip install` creates.

Sources: [README.md](/README.md#L35-L79), [README.md](/README.md#L90-L126), [pyproject.toml](/pyproject.toml#L11-L23), [docs/modules/installation.rst](/docs/modules/installation.rst#L55-L83), [docs/modules/installation.rst](/docs/modules/installation.rst#L135-L150)

## Step 2: Meet the Three Input Files

Navigate to the quickstart tutorial folder — it ships every file you need, including the input structure `P0CX28_clean.pdb`:

```bash
cd tutorials/A1_single_domain_quickstart
```

| File | Written by | Role |
|---|---|---|
| `P0CX28_clean.pdb` | you (shipped here) | Input all-atom structure; TOPO keeps only the Cα atoms → 106 residues become 106 particles |
| `domain.yaml` | you | Declares which residues form which domain and the calibrated contact `nscale` |
| `md.ini` | you | Run control: length, temperature, thermostat, outputs, hardware |
| `run_simulation.py` | shipped shim | Thin wrapper calling `topo.mdrun`; equivalent to the console command |

Sources: [tutorials/A1_single_domain_quickstart/README.md](/tutorials/A1_single_domain_quickstart/README.md#L16-L23), [tutorials/A1_single_domain_quickstart/run_simulation.py](/tutorials/A1_single_domain_quickstart/run_simulation.py#L1-L9)

### `domain.yaml` — the domain definition

For this single-domain protein the file is eight lines of content. Every residue from 1 to `n_residues` must belong to exactly one named domain; residue numbers are **positions in the chain counted from 1**, not the numbers printed in the PDB file:

```yaml
n_residues: 106
intra_domains:
  A:
    residues: [1-106]
    nscale: 2.5044
```

> [!TIP]
> `nscale` is not a formality — it is the global scale factor on the sidechain–sidechain native-contact energies, and the shipped value **2.5044** is *calibrated* so P0CX28 stays realistically folded at 300 K. Setting it to the raw value 1.0 would leave the protein under-stabilized and only marginally folded. When you later move to your own proteins, the `topo-optimize` command calibrates this factor automatically (see [nscale Ladder Optimizer](17-nscale-ladder-optimizer)).

Sources: [tutorials/A1_single_domain_quickstart/domain.yaml](/tutorials/A1_single_domain_quickstart/domain.yaml#L1-L18), [tutorials/A1_single_domain_quickstart/README.md](/tutorials/A1_single_domain_quickstart/README.md#L31-L39)

### `md.ini` — the simulation control file

The shipped configuration is deliberately short and CPU/laptop-friendly. The most important keys:

| Key | Value in tutorial | Meaning |
|---|---|---|
| `pdb_file` | `P0CX28_clean.pdb` | Structure to coarse-grain |
| `model` | `topo` | The (only) force-field model |
| `domain_def` | `domain.yaml` | Domain definitions from the file above |
| `md_steps` | `3_000` | Integration steps — short on purpose |
| `dt` | `0.015` | Time step in ps |
| `tcoupl` / `ref_t` / `tau_t` | `yes` / `300` / `0.05` | Langevin thermostat at 300 K |
| `pbc` / `pcoupl` | `no` / `no` | Single chain in vacuum: no box, no pressure coupling |
| `minimize` | `no` | The native structure is already the model's energy minimum |
| `output_dir` / `outname` | `traj` / `traj` | Outputs land in `traj/traj.*` |
| `nstxout` / `nstlog` | `50` / `50` | Frame/log writing interval, in steps |
| `device` | `GPU` in the file, **change to `CPU`** | CUDA GPU if available; `CPU` runs anywhere (with `ppn = 4` threads) |

Note what is *absent*: there is no `stride_output_file` line, so TOPO invokes the `stride` binary automatically on first run and caches its result as `P0CX28_clean_stride.dat` next to the PDB — you never manage that file by hand.

Sources: [tutorials/A1_single_domain_quickstart/md.ini](/tutorials/A1_single_domain_quickstart/md.ini#L1-L53), [tutorials/A1_single_domain_quickstart/README.md](/tutorials/A1_single_domain_quickstart/README.md#L60-L71), [tutorials/README.md](/tutorials/README.md#L52-L62)

## Step 3: Run the Simulation

From the tutorial folder, launch with any of the three equivalent forms — the console command, the module form, or the shipped shim:

```bash
topo-mdrun -f md.ini                  # == python -m topo.mdrun -f md.ini
python run_simulation.py -f md.ini    # equivalent in-folder shim
```

You will watch TOPO build the model — it prints the number of chains, adds each force term, runs STRIDE, and constructs the contact matrices — then step the dynamics, ending with a `--- Finished in … seconds ---` line. On a CPU this specific run takes about 2 seconds.

Sources: [tutorials/A1_single_domain_quickstart/README.md](/tutorials/A1_single_domain_quickstart/README.md#L73-L83), [tutorials/README.md](/tutorials/README.md#L64-L79)

## Step 4: Inspect the Outputs

Everything a run generates lands in one automatically created folder, `traj/`, named `traj.*`, plus the cached STRIDE file beside your input PDB:

| File | What it is |
|---|---|
| `traj/traj.log` | Fixed-width, space-aligned energy/temperature log, one line every `nstlog` steps |
| `traj/traj.dcd` | Coordinate trajectory (every `nstxout` steps); open with VMD or MDAnalysis |
| `traj/traj.chk` | Binary checkpoint (positions + velocities) for restarting later |
| `traj/traj.psf` | Topology of the Cα model — needed to load the DCD in analysis tools |
| `traj/traj_final.pdb` | Last conformation; reusable as `init_position` to seed a follow-up run |
| `traj/traj_runinfo.log` | Run provenance: package versions, hardware, GPU, timing |
| `P0CX28_clean_stride.dat` | Cached STRIDE output (auto-generated) |

The fastest health check is the log — its columns are step, time (ps), potential/kinetic/total energy (kJ/mol), temperature (K), speed, and remaining time:

```bash
head traj/traj.log
```

A temperature hovering near 300 K and a potential energy that does not explode mean the run is healthy. Then watch the fold move:

```bash
vmd traj/traj.psf traj/traj.dcd
```

> [!TIP]
> Each run **overwrites** the `traj/` folder. To keep a result, copy the folder aside or point `output_dir` at a fresh location such as `output_dir = runs/P0CX28_T300` before rerunning.

Sources: [tutorials/A1_single_domain_quickstart/README.md](/tutorials/A1_single_domain_quickstart/README.md#L85-L116)

## What Happened Under the Hood

During those two seconds, control and data flow through the package like this — the runner is the only entry point you touched, but it orchestrates model construction, the external STRIDE call, and OpenMM's Langevin integrator:

```mermaid
flowchart LR
    subgraph inputs ["Your inputs"]
        PDB["PDB file<br/>(all-atom structure)"]
        YML["domain.yaml<br/>(domains + nscale)"]
        INI["md.ini<br/>(run control)"]
    end
    subgraph pkg ["topo package"]
        MD["topo.mdrun<br/>runner"]
        MODEL["topo.core/models<br/>build Cα coarse-grain model"]
        FF["topo.parameters<br/>force-field constants"]
    end
    EXT["STRIDE binary<br/>H-bond / SS assignment"]
    OM["OpenMM<br/>Langevin dynamics"]
    subgraph out ["traj/ outputs"]
        LOG["traj.log"] ; DCD["traj.dcd"] ; CHK["traj.chk"] ; PSF["traj.psf"]
    end
    INI --> MD ; PDB --> MD ; YML --> MODEL
    MD --> MODEL ; PDB --> EXT ; EXT --> MODEL
    FF --> MODEL ; MODEL --> OM ; OM --> out
```

The force field combines CA-chain geometry (bonds as rigid constraints, angles, sequence-dependent torsions), Debye–Hückel screened electrostatics between charged residues, and the signature **structure-based contact potential**: residue pairs close together in your native structure get an attractive well, everything else is repulsive, with strengths scaled by the `nscale` you saw in `domain.yaml`. The physics of each term is documented separately — see [Gō-like Energy Function](8-go-like-energy-function).

The parts of the repository a beginner actually touches form a small subtree:

```
topo/            ← the importable package (mdrun/, core/, parameters/, …)
tutorials/       ← ordered, ready-to-run examples ← you are here (A1)
examples/        ← hackable Python workflow scripts
scripts/         ← standalone analysis tools + install_deps.sh
docs/            ← Sphinx documentation source
```

Sources: [tutorials/README.md](/tutorials/README.md#L29-L43), [README.md](/README.md#L215-L233), [tutorials/A1_single_domain_quickstart/README.md](/tutorials/A1_single_domain_quickstart/README.md#L25-L30)

## Troubleshooting the First Run

| Symptom | Likely cause | Fix |
|---|---|---|
| `topo-mdrun: command not found` | PYTHONPATH install instead of pip | `pip install -e .`, or use `python -m topo.mdrun -f md.ini` |
| `which stride` finds nothing | STRIDE missing from PATH | Run `scripts/install_deps.sh`; add `$HOME/.local/bin` to PATH or set `TOPO_STRIDE` |
| OpenMM platform error at startup | `device = GPU` without CUDA | Set `device = CPU` (and optionally `ppn`) in `md.ini` |
| Protein falls apart in the trajectory | `nscale` left at 1.0 | Use a calibrated value (2.5044 here) or run `topo-optimize` |
| `n_residues` mismatch error | `domain.yaml` count differs from PDB | Count residues; numbers are chain positions from 1 |
| Lost your previous run | New run overwrote `traj/` | Set a fresh `output_dir` before rerunning |

Sources: [tutorials/A1_single_domain_quickstart/README.md](/tutorials/A1_single_domain_quickstart/README.md#L115-L116), [tutorials/A0_start_here/README.md](/tutorials/A0_start_here/README.md#L58-L80)

## Experiment, Then Continue

Two safe experiments on the tutorial before moving on: raise `md_steps` to `50000` to see longer dynamics, and raise `ref_t` toward the protein's unfolding temperature while watching the potential energy climb as native contacts break. Below is the shipped quickstart trajectory at 300 K — the calibrated `nscale` keeps the fold stable throughout:

![P0CX28 300 K trajectory: 3000-step Langevin dynamics, Cα trace coloured N→C](https://github.com/vuqv/topo/blob/main/tutorials/A1_single_domain_quickstart/img/process.gif?raw=true)

Once this run is behind you, the recommended reading path through this documentation is:

1. **[Installation & Dependencies](3-installation-and-dependencies)** — if anything in Step 1 felt shaky, or you need PULCHRA/backmapping.
2. **[Tutorial Roadmap](4-tutorial-roadmap)** — the ordered A.1 → A.7, B.1 → B.2 tutorial series; A.2 adds multidomain proteins with per-domain `nscale`.
3. **[Outputs & Log Files](5-outputs-and-log-files)** — every file a run writes, and how to parse `traj.log`.
4. **[md.ini Configuration Reference](11-md-ini-configuration-reference)** — every control-file key you just used.
5. **[Restart & Checkpointing](12-restart-and-checkpointing)** — put the `traj.chk` file you generated to work.
