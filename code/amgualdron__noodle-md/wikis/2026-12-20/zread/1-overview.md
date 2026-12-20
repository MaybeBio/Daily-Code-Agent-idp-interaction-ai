

This page is your map of **noodle-md**: what the tool is for, the vocabulary it uses, the shape of a study from input sequences to result tables, and how the repository is organized. It deliberately stays at the conceptual level — each section points to a dedicated page in this catalog where the details live.

## What Is noodle-md?

noodle-md is a command-line tool that runs **coarse-grained molecular dynamics simulations of intrinsically disordered proteins (IDPs)**. You hand it a list of protein sequences; it simulates each one — on a university SLURM cluster or on your own computer — and returns a table describing how each protein behaves: how big it is, what shape it takes, how high it stands when attached to a surface, and more. No programming is required: you type short `noodle` commands and fill in one settings file [README.md](/README.md#L1-L14), [REFERENCE.md](/REFERENCE.md#L26-L41).

"Coarse-grained" means each amino acid is represented as a single bead rather than modeling every atom, which makes simulations of long, disordered chains tractable. The force field used is the **HPS model** (Hydropathy Scaling, Dignon et al. 2018), running on the **HOOMD-blue** simulation engine [physics.yaml](/physics.yaml#L22-L28), [noodle](/noodle#L11).

## The Three Words You Will See Everywhere

Everything in noodle-md is organized around three concepts, and knowing them precisely makes every later page easier:

| Word | Meaning | Example |
|---|---|---|
| **run** | One study, in its own folder: a list of proteins and the conditions to simulate them in. Every run gets a **number** you can type instead of its name | `my_first_run`, number 1 |
| **task** | One single simulation: one protein (or one brush of it) under one set of conditions | protein A, free in water |
| **job** | One computer core on the cluster, working through one or more tasks, one after another | job 7 runs proteins A, B and C |

One protein typically produces several tasks: simulating it under two conditions yields two tasks, and three replicates of one condition yield three more — so 100 proteins × 2 conditions × 3 replicates = 600 tasks. This task/job split is what lets a single study scale from a handful of simulations on a laptop to thousands on a cluster, with identical commands [README.md](/README.md#L69-L80). The dedicated page [Core Concepts: Runs, Tasks and Jobs](3-core-concepts-runs-tasks-and-jobs) develops this vocabulary in depth.

## Four Simulation Situations

Each protein can be simulated in four physical situations, selected by name in the run's settings file:

| Situation | What is simulated |
|---|---|
| **bulk** | One free chain in a large box of implicit salt water |
| **grafted** | One chain attached by one end (N- or C-terminus) to a flat neutral surface |
| **charged wall** | A grafted chain over a uniformly charged surface |
| **brush** | 100 copies of the chain grafted on a square lattice, periodic sideways like an infinite brush |

These situations are packaged as named **physics sets** in `physics.yaml` — `baseline`, `grafted`, `grafted_reversed`, `grafted_charged`, `brush`, `brush_charged`, plus tiny `test_*` versions that finish in about a minute for trying things out [README.md](/README.md#L204-L218), [REFERENCE.md](/REFERENCE.md#L31-L35). You can also define your own variant that `extends` an existing set and lists only what changes — the full configuration model is covered in [Physics Sets Configuration Reference](17-physics-sets-configuration-reference).

## How a Study Flows: From Sequences to Tables

A complete study follows one pipeline, driven by five commands in sequence. First you create a run and fill in its `run.yaml` settings (which sequences, which physics, how many replicates); then you launch it, watch its status, gather results, and export them off the cluster:

```mermaid
flowchart LR
    IN["sequences CSV<br/>run.yaml · physics.yaml"] -->|"noodle launch<br/>check · freeze · group into jobs"| JA["SLURM job array<br/>one core per job"]
    JA -->|"per task"| SIM["simulate.py<br/>build → equilibrate →<br/>produce trajectory → analyse"]
    SIM -->|"writes"| JF["jobs/job_NNNN.csv<br/>trajectories/*.gsd"]
    JF -->|"noodle analyze<br/>pool replicates"| OUT["manifest.csv<br/>analysis/"]
    OUT -->|"noodle export"| EXP["exports/&lt;name&gt;/"]
```

This mirrors the pipeline diagram in the project's own reference documentation [REFERENCE.md](/REFERENCE.md#L45-L59). The five-step workflow (`noodle new` → `noodle launch` → `noodle status` → `noodle analyze` → `noodle export`) is exactly what the [Quick Start](2-quick-start) page walks through hands-on:

| Command | What it does |
|---|---|
| `noodle new <name>` | Makes a new run folder with a settings file |
| `noodle launch <run>` | Checks settings, shows the plan, starts the run; later, continues whatever stopped |
| `noodle status <run>` | Progress report; with no run name, lists every run |
| `noodle analyze <run>` | Gathers the results into `manifest.csv` and `analysis/` |
| `noodle export <run> ...` | Copies the results of one or more runs into `exports/` |
| `noodle cancel <run>` | Stops the run's jobs on the cluster |
| `noodle clean <run>` | Deletes large simulation files, keeping the results |
| `noodle check` | Tests that everything works |

Sources: [README.md](/README.md#L189-L200), [noodle](/noodle#L13-L21)

The final output is designed for ordinary analysis tools: `manifest.csv` holds one row per protein and physics set, with sequence descriptors, measured averages (size, shape, height), uncertainties in `_err` columns, and quality-check columns like `independent_samples` and `drift` [README.md](/README.md#L242-L268). What every column means exactly is documented in [Observables and Block Errors](14-observables-and-block-errors).

## Inside the Repository

The repository is small and deliberately flat: one bash entry point, one configuration file, bundled sequence data, and a `src/` folder of single-purpose Python programs. The `noodle` script is the only thing you ever invoke — it dispatches your command to the matching program in `src/`, using the tool's own Python environment so conda never needs to be loaded or activated [noodle](/noodle#L1-L7):

```
noodle-md/
├── noodle                    # bash dispatcher: maps "noodle <command>" → src/<program>.py
├── noodle-completion.bash    # Tab completion for commands and run names
├── setup.sh                  # one-time setup: builds ./env, runs the physics self-test
├── physics.yaml              # named physics sets (baseline, grafted, brush, ...)
├── sequences/                # bundled CSVs: human_idrs_12k.csv, mobidb_idps_15k.csv, ...
└── src/
    ├── new_run.py            # noodle new
    ├── launch_run.py         # noodle launch
    ├── status.py             # noodle status
    ├── analyze_run.py        # noodle analyze
    ├── cancel_run.py         # noodle cancel
    ├── export_runs.py        # noodle export
    ├── clean_run.py          # noodle clean
    ├── check_physics.py      # noodle check
    ├── simulate.py           # the engine: one job = its tasks, one after another
    ├── forcefield.py         # HPS residue-pair and wall forces
    ├── observables.py        # per-task measurements
    ├── descriptors.py        # sequence descriptors (charge, hydropathy, ...)
    ├── runs.py               # run folder layout, shared file I/O
    ├── run_template.yaml     # template for a new run's run.yaml
    ├── slurm_job.sh          # SLURM wrapper for one job
    └── environment.yml       # the conda environment definition
```

Sources: [noodle](/noodle#L37-L48), [README.md](/README.md#L134-L143)

> [!TIP]
> Notice the strict separation of concerns in `src/`: each `noodle` command maps to exactly one file (see the `program_of` mapping in the dispatcher), while the three *engine* modules — `simulate.py`, `forcefield.py`, `observables.py` — are called by the cluster-side job script, not by you. Reading a command's `--help` actually prints that file's docstring, so the source is self-documenting [noodle](/noodle#L52-L62).

Layered as an architecture, the same picture looks like this:

```mermaid
flowchart TB
    U["You, in a terminal"] -->|"noodle &lt;command&gt;"| D["./noodle<br/>bash dispatcher"]
    D -->|dispatches| CMD["src/*.py<br/>new · launch · status · analyze<br/>cancel · export · clean · check"]
    CMD -->|"launch validates and<br/>submits job array"| S["SLURM cluster<br/>(or local terminal)"]
    S -->|"one process per job"| ENG["src/simulate.py<br/>HOOMD-blue engine"]
    ENG --> FF["forcefield.py<br/>HPS forces"]
    ENG --> OB["observables.py<br/>per-task analysis"]
    ENG -->|"checkpoints, job CSVs,<br/>GSD trajectories"| FS["runs/&lt;name&gt;/ folder"]
```

The engine layer is worth naming precisely: each job process builds its chains, equilibrates them, records production frames as GSD trajectories, and analyses them — reading everything it needs from the run folder and writing progress back there as it goes [src/simulate.py](/src/simulate.py#L1-L26). The full data flow is the subject of [Architecture and Pipeline Overview](5-architecture-and-pipeline-overview).

## The Technology Stack

For orientation before any deep dive, here is what noodle-md is built from and where each piece lives:

| Layer | Technology | Where it lives |
|---|---|---|
| Simulation engine | HOOMD-blue molecular dynamics framework | [src/simulate.py](/src/simulate.py#L37-L42), verified at setup [setup.sh](/setup.sh#L45) |
| Force field | HPS coarse-grained model (one bead per amino acid), Dignon et al. 2018 | [physics.yaml](/physics.yaml#L22-L28), [src/forcefield.py](/src/forcefield.py) |
| Trajectory format | GSD files, one per task | [src/simulate.py](/src/simulate.py#L37-L39) |
| Cluster orchestration | SLURM job array, one core per job; direct local execution otherwise | [src/slurm_job.sh](/src/slurm_job.sh), [src/simulate.py](/src/simulate.py#L6-L7) |
| Python environment | Self-contained conda environment in `./env`, built once by `setup.sh` | [setup.sh](/setup.sh#L1-L14), [src/environment.yml](/src/environment.yml) |
| User interface | Single `noodle` bash command with Tab completion | [noodle](/noodle#L9-L28), [noodle-completion.bash](/noodle-completion.bash) |

> [!TIP]
> The self-contained `./env` is a deliberate design choice: because `./noodle` invokes `./env/bin/python` directly, neither you nor the SLURM jobs ever need `module load` or `conda activate` — the environment travels with the repository clone, which is what makes group-shared installations practical [noodle](/noodle#L71-L74).

## Built-In Safety Nets

Several behaviors make noodle-md forgiving for beginners, and they are consequences of architecture rather than add-ons. **Nothing is lost when a task stops**: each task saves a checkpoint every 10 minutes and when asked to stop — whether by a cluster time limit, `noodle cancel`, or Ctrl-C — and relaunching continues from the last checkpoint; finished and queued tasks are left alone, so re-running `launch` is always safe [README.md](/README.md#L280-L288), [src/simulate.py](/src/simulate.py#L17-L21). A launched run is **frozen**: its settings and physics are copied into the run folder at launch time, so later edits to the global `physics.yaml` never change an existing run [physics.yaml](/physics.yaml#L4-L7), [README.md](/README.md#L289-L291). Quality is made explicit rather than assumed: every result row carries `independent_samples` (below 20, the simulation was too short to trust) and `drift` (should be 0), and `noodle analyze` warns you about suspect rows [README.md](/README.md#L264-L270).

Each of these mechanisms is a page of its own when you need it: [Checkpointing and Resume](12-checkpointing-and-resume), [Launch Workflow and Run Validation](9-launch-workflow-and-run-validation), and [SLURM Integration and Signal Handling](11-slurm-integration-and-signal-handling).

## Where to Go Next

This page gave you the map; the catalog takes you down each road in a deliberate order:

- **[Quick Start](2-quick-start)** — install, create your first run, and follow it through all six steps on a real example.
- **[Core Concepts: Runs, Tasks and Jobs](3-core-concepts-runs-tasks-and-jobs)** — solidify the run/task/job vocabulary that everything else rests on.
- **[Command Reference](4-command-reference)** — every `noodle` command, flag by flag.
- **[Architecture and Pipeline Overview](5-architecture-and-pipeline-overview)** — how the pieces you saw above actually cooperate, file by file.

When you are ready to understand *why* the physics is shaped the way it is, continue into the *Simulation Physics* track with [HPS Model and Force Field](6-hps-model-and-force-field), then [Simulation Geometries: Bulk, Grafted, Brush](7-simulation-geometries-bulk-grafted-brush).