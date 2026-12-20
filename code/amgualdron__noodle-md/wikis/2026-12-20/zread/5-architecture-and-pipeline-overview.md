

This page maps how noodle-md is built and how data flows through it, from a CSV of protein sequences to a pooled results table. It is the entry point of the Deep Dive section: each subsystem described here gets its own dedicated page later in the catalog. Nothing here assumes you have read the other deep dive pages — only that you understand the run/task/job vocabulary from [Core Concepts: Runs, Tasks and Jobs](3-core-concepts-runs-tasks-and-jobs).

 noodle-md follows a deliberately flat design: eight single-purpose command programs share one small library and one state convention. There are no classes, no daemons and no databases — the architecture is a set of scripts, a folder per run, and a rule about who writes which file.

Sources: [README.md](README.md#L1-L14), [runs.py](src/runs.py#L1-L10)

## The Three-Layer Architecture

The system separates into three layers with a strict dependency direction. A thin **bash dispatcher** turns a `noodle <verb>` call into a Python program call; a **command layer** of eight programs implements each verb; and a **library and kernel layer** holds the shared logic (`runs.py`), the physics (`forcefield.py`, `physics.yaml`), the measurement code (`observables.py`), and the simulation engine (`simulate.py`), which drives HOOMD-blue. Commands never talk to HOOMD directly, and the kernel never parses command-line intent beyond a run folder and a job number.

```mermaid
flowchart TB
    subgraph CLI["Layer 1 — CLI dispatcher (bash)"]
        NOODLE["noodle<br/>verb → program mapping<br/>env isolation, umask, NOODLE_CWD"]
    end
    subgraph CMD["Layer 2 — Command programs (src/*.py)"]
        NEW["new_run.py"] 
        LAUNCH["launch_run.py<br/>validate → freeze → group → submit"]
        STATUS["status.py"]
        ANALYZE["analyze_run.py"]
        OTHER["cancel / export / clean / check"]
    end
    subgraph CORE["Layer 3 — Library and kernel"]
        RUNS["runs.py<br/>registry, run lookup, job-file I/O"]
        SIM["simulate.py<br/>job runner: chunks, signals, checkpoints"]
        FF["forcefield.py<br/>HPS model forces (pure functions)"]
        PHYS["physics.yaml<br/>named physics sets (extends: ...)"]
        OBS["observables.py<br/>analyse_task() per trajectory"]
        HOOMD["HOOMD-blue + GSD"]
    end
    USER(["researcher terminal"]) --> NOODLE
    NOODLE --> NEW & LAUNCH & STATUS & ANALYZE & OTHER
    NEW & LAUNCH & STATUS & ANALYZE & OTHER --> RUNS
    LAUNCH -->|"submits job array"| SIM
    SIM --> RUNS
    SIM --> FF & OBS
    FF & OBS --> HOOMD
    PHYS -.->|"frozen into run at launch"| SIM
```

The dispatcher is 75 lines of bash with one job table: `program_of()` maps each verb (`new`, `launch`, `status`, `analyze`, `cancel`, `export`, `clean`, `check`) to its `src/<verb>.py` program, then `exec`s the project's own interpreter `env/bin/python` — which is why no `conda activate` is ever needed, on a laptop or a cluster login node. It also does two things with architectural consequence: it exports `NOODLE_CWD` so a run can be selected simply by being inside its folder, and it sets `umask 002` when the repo lives in a setgid group folder, so files created by your commands *and* by cluster jobs stay group-writable.

Sources: [noodle](noodle#L30-L48), [noodle](noodle#L63-L75), [runs.py](src/runs.py#L119-L132)

**Decoupling by import discipline** is what keeps the layers honest. `forcefield.py` contains the residue table, electrostatics and every force formula, but imports HOOMD only *inside* the functions that build forces — so non-simulation commands (`launch`'s plan estimate, `analyze`, `export`, `clean`) load the residue table instantly instead of paying the multi-minute cost of importing HOOMD on a shared cluster filesystem. Likewise, `launch_run.py` duplicates the 20 amino-acid letters as a plain string set (comment: "repeated here so this script does not have to load HOOMD") purely to validate sequences cheaply. `forcefield.py` is deliberately file-blind: "Nothing in here reads files or knows about runs; simulate.py calls these functions with numbers taken from the run's physics.yaml."

Sources: [forcefield.py](src/forcefield.py#L1-L21), [launch_run.py](src/launch_run.py#L42-L46), [simulate.py](src/simulate.py#L44-L48)

## Module Responsibilities

Each module owns exactly one concern, and the docstring of each states it in the first line. The table below is the load-bearing map of the `src/` folder:

| Module | Role | Reads | Writes |
|---|---|---|---|
| `noodle` (bash) | verb → program dispatch, env setup | nothing | nothing |
| `runs.py` | shared library: registry, run lookup by name/number/cwd, job-file and task CSV I/O, task state assembly | all run files | `runs/runs.csv` (registry only) |
| `new_run.py` | create run folder + `run.yaml` skeleton | `runs/runs.csv` | run folder, registry |
| `launch_run.py` | validate settings, freeze run, expand tasks, group into jobs, submit SLURM array (or run locally) | `run.yaml`, sequences CSV | `tasks.csv`, frozen `physics.yaml`, `manifest.csv`, `jobs/*.csv`, `jobs/submitted.csv` |
| `simulate.py` | run one job: its tasks one after another, with checkpointing and signal-safe stops | `jobs/job_NNNN.csv`, `tasks.csv`, frozen `physics.yaml` | trajectory `.gsd`, checkpoint `.gsd`, job-file status rows |
| `status.py` | merge all job files into live task states, update time estimates | `jobs/*.csv` | `log.csv`, registry |
| `observables.py` | `analyse_task()`: per-trajectory averages with block-averaged error bars | trajectory `.gsd` | averages into the task's job-file row |
| `analyze_run.py` | pool per-task results into `analysis/replicates.csv`, `report.json`, and the results columns of `manifest.csv` | job files, trajectories | `analysis/*`, `manifest.csv` |
| `cancel_run.py` / `clean_run.py` / `export_runs.py` / `check_physics.py` | scancel the array / delete analysed trajectories / copy results out / physics self-test | varies | `trajectories.sha256` (clean) |

Sources: [runs.py](src/runs.py#L1-L26), [simulate.py](src/simulate.py#L1-L27), [launch_run.py](src/launch_run.py#L1-L21), [analyze_run.py](src/analyze_run.py#L1-L24), [observables.py](src/observables.py#L1-L24)

Two structural properties of this table are worth naming. First, **the job is the unit of execution and the job file is the unit of state**: `simulate.py` takes exactly two arguments (`<run folder> <job number>`) and does everything else by reading and writing that job's file. Second, **analysis is split across two places by design**: the expensive per-trajectory measurement (`observables.py`) runs on the compute node, inside the job, immediately when a task finishes — so `noodle analyze` only *pools* rows that already exist and reruns in seconds at any point during a run.

> [!TIP]
> When you debug a running cluster job, the job file `runs/<name>/jobs/job_0007.csv` is ground truth: it is written by the job itself (`simulate.py`) and read by everything else (`status`, `analyze`). A task's *current* state is its row in the newest job file that lists it — resumed or retried tasks append a row to a new job, and rows in older jobs become history. This append-only convention means every `noodle` command and every job can run concurrently without any locking.

Sources: [runs.py](src/runs.py#L7-L26), [simulate.py](src/simulate.py#L9-L18), [analyze_run.py](src/analyze_run.py#L2-L6)

## The End-to-End Pipeline

The lifecycle of a run has five stages, each owned by one program. The transition that matters most is the **freeze** at first launch: `launch_run.py` copies your `run.yaml` choices into fully written-out artifacts — `tasks.csv` (one row per protein × physics set × replicate, with its random seed), a self-contained `physics.yaml`, and the conditions part of `manifest.csv` — after which cluster jobs consume only these frozen files and never the originals. Editing the repo-level `physics.yaml` or `run.yaml` afterwards can never corrupt a launched run.

```mermaid
flowchart LR
    A["run.yaml<br/>(you fill in)"] --> B["1. noodle new<br/>run folder + number"]
    C["sequences/*.csv<br/>id, sequence, descriptors"] --> D
    B --> D["2. noodle launch<br/>validate · plan · ask"]
    D --> E["FREEZE<br/>tasks.csv · physics.yaml<br/>manifest.csv (conditions)"]
    E --> F["group tasks → jobs<br/>by chain length, ≤ max_jobs"]
    F -->|sbatch exists| G["SLURM job array<br/>slurm_job.sh × N"]
    F -->|laptop| H["jobs run sequentially<br/>in this terminal"]
    G & H --> I["3. simulate.py per job<br/>build → equilibrate → produce<br/>checkpoint every 10 min"]
    I --> J["trajectories/*.gsd<br/>+ per-task averages<br/>written into job file"]
    J --> K["4. noodle status<br/>merge job files → log.csv"]
    J --> L["5. noodle analyze<br/>pool → replicates.csv<br/>→ manifest.csv results"]
    L --> M["noodle export<br/>exports/<name>/"]
```

On a cluster, the grouping stage ends with one SLURM array submission: `slurm_job.sh` receives `<run folder> <offset>` and computes `job number = offset + SLURM_ARRAY_TASK_ID`, so every array element is one noodle job (a few tasks, one after another, on one core). The script ends with `exec`, which replaces the shell with Python so that SLURM's signals reach the simulation process directly — a small detail with large consequences for the checkpointing design. On your own computer the same jobs simply run sequentially in the terminal, which is why the pipeline has exactly one code path after submission.

Sources: [launch_run.py](src/launch_run.py#L4-L21), [physics.yaml](physics.yaml#L4-L8), [slurm_job.sh](src/slurm_job.sh#L1-L33)

The compute kernel turns this flow into physics. `simulate.py` runs the simulation in wall-clock chunks of about 60 seconds; between chunks it checks the clock, writes progress into the job file, and saves a checkpoint (every 10 minutes). Signals are recorded but never interrupt HOOMD mid-step: SLURM's `SIGUSR1` ten minutes before the time limit, `scancel`'s `SIGTERM`, and Ctrl-C's `SIGINT` all cause the *current* task to finish its chunk, save, and stop cleanly — a stopped job exits with code 3, which `launch_run.py` recognizes and resumes from the checkpoint on the next `noodle launch`. After each task finishes, the same process calls `analyse_task()` and writes the averages into the job file, closing the loop back to analysis.

Sources: [simulate.py](src/simulate.py#L50-L66), [slurm_job.sh](src/slurm_job.sh#L15-L17), [launch_run.py](src/launch_run.py#L45-L46)

> [!TIP]
> The configuration inheritance (`extends:` in `physics.yaml`) is resolved *at freeze time*, not at simulation time: the run's `physics.yaml` is "fully written out", so a job never walks an inheritance chain. This is why the file-protocol table in `runs.py` can promise that `physics.yaml` in a run folder is written exactly once, by `launch_run.py`, and only ever read afterwards.

Sources: [physics.yaml](physics.yaml#L3-L7), [launch_run.py](src/launch_run.py#L51-L52)

## Where the Code Lives

The repository mirrors the architecture: one bash entry point at the root, all Python in `src/`, immutable reference data at the top level, and everything the pipeline produces appearing only at runtime under `runs/` (and `exports/`).

```
noodle-md/
├── noodle                    # Layer 1: bash dispatcher (verb → src/*.py)
├── noodle-completion.bash    # Tab completion for commands and run names
├── setup.sh                  # builds env/ (the project's own Python)
├── physics.yaml              # named physics sets; extends: inheritance
├── sequences/                # bundled sequence sets (CSV: id, sequence, descriptors)
├── CHANGELOG.md · README.md · REFERENCE.md · OBSERVABLES.md
└── src/
    ├── noodle commands       # new_run, launch_run, status, analyze_run,
    │                         # cancel_run, export_runs, clean_run, check_physics
    ├── core library          # runs.py
    ├── compute kernel        # simulate.py  (+ slurm_job.sh wrapper)
    └── physics & measurement # forcefield.py, observables.py, run_template.yaml
```

Sources: [runs.py](src/runs.py#L41-L43), [launch_run.py](src/launch_run.py#L37-L40)

The only runtime state is in the run folders (`runs/<name>/`) and the registry (`runs/runs.csv`). The registry is rebuilt defensively: `registry()` rescans `runs/` for folders with a `run.yaml` and assigns numbers to any it does not know, and numbers are never reused even when a folder is deleted — a run identified by number or by name always resolves through this single table, via `find_run()` (name → number → path, including the folder-you-are-in case).

Sources: [runs.py](src/runs.py#L52-L70), [runs.py](src/runs.py#L135-L150)

## Design Principles in One Look

Three principles explain nearly every choice above, and each one is testable in the code:

| Principle | Where you see it | Why it matters |
|---|---|---|
| **One writer per file** | The file-protocol table in `runs.py` L7–L25 | login-node commands and cluster jobs never overwrite each other; no locks, no race conditions |
| **Freeze at launch** | `tasks.csv` + full `physics.yaml` written once, by `launch_run.py` only | runs are reproducible and immune to later config edits; jobs read simple, self-contained files |
| **Push cost to the compute node** | per-task `analyse_task()` inside the job; lazy HOOMD imports everywhere else | `analyze` and `status` are seconds-fast login-node operations; multi-minute HOOMD loads happen once per job, not per command |

Sources: [runs.py](src/runs.py#L7-L26), [launch_run.py](src/launch_run.py#L5-L11), [forcefield.py](src/forcefield.py#L18-L21)

## Where to Go Next

This page gave you the map; the Deep Dive section now walks each territory in dependency order. For how the plan is validated and the freeze performed, start with [Launch Workflow and Run Validation](9-launch-workflow-and-run-validation), then see how the task→job grouping balances load in [Job Grouping and Load Balancing](10-job-grouping-and-load-balancing). The cluster side of the pipeline — signals, arrays and clean stops — is detailed in [SLURM Integration and Signal Handling](11-slurm-integration-and-signal-handling) and [Checkpointing and Resume](12-checkpointing-and-resume), with live monitoring in [Status Monitoring and Time Estimates](13-status-monitoring-and-time-estimates). The physics layers you saw only as configuration here are unpacked in [HPS Model and Force Field](6-hps-model-and-force-field) and [Simulation Geometries: Bulk, Grafted, Brush](7-simulation-geometries-bulk-grafted-brush); the measurement half of the pipeline in [Observables and Block Errors](14-observables-and-block-errors); and the full per-file protocol summarized in [Run Folder File Protocol](16-run-folder-file-protocol).