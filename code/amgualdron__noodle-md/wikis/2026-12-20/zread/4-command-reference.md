

Every interaction with noodle-md happens through a single terminal command: `noodle`. This page is the complete reference for all nine commands (`new`, `launch`, `status`, `analyze`, `cancel`, `export`, `clean`, `check`, `help`), what each one reads and writes, and how to address a run by its name, number, or folder. No programming is needed — commands are short, interactive where it matters, and safe to rerun.

Sources: [noodle](noodle#L1-L7), [README.md](README.md#L14-L14)

## How the noodle Command Works

`noodle` is a small bash **dispatcher**, not a monolithic program. When you type `noodle launch my_run`, the wrapper script resolves the command name to one Python program inside `src/` (e.g., `launch_run.py`), then executes it with the tool's own interpreter at `env/bin/python` — the environment created by `setup.sh`. This is why conda never needs to be loaded or activated on the cluster, and why typing `./noodle` from inside the repository works identically to the `noodle` alias.

Sources: [noodle](noodle#L1-L7), [noodle](noodle#L63-L74)

The wrapper also handles environment hygiene before handing control over: it records your current directory in `NOODLE_CWD` (so a run can later be picked "by being inside its folder"), sets `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1` (preventing a known numpy crash on cluster login nodes), enables unbuffered output, and — if the shared folder has the setgid bit — sets a `umask 002` so everything the tool and its jobs create stays group-writable for collaborators.

Sources: [noodle](noodle#L30-L35), [noodle](noodle#L71-L74)

```mermaid
flowchart LR
    U["You type:<br>noodle launch my_run"] --> W["noodle<br/>(bash wrapper)"]
    W -->|resolve command| M{"command →<br>src/ program"}
    M -->|new| P1["new_run.py"]
    M -->|launch| P2["launch_run.py"]
    M -->|status| P3["status.py"]
    M -->|analyze| P4["analyze_run.py"]
    M -->|cancel| P5["cancel_run.py"]
    M -->|export| P6["export_runs.py"]
    M -->|clean| P7["clean_run.py"]
    M -->|check| P8["check_physics.py"]
    P1 & P2 & P3 & P4 & P5 & P6 & P7 & P8 --> E["env/bin/python<br/>(setup.sh environment)"]
    E --> R["runs/&lt;name&gt;/ folder"]
```

The `program_of` mapping in the wrapper is the authoritative definition of the command surface — each of the eight working commands corresponds to exactly one script in `src/`, and `help` simply prints the docstring at the top of whichever script you ask about.

Sources: [noodle](noodle#L37-L48), [noodle](noodle#L53-L62)

## The Command Surface at a Glance

Tab completion (enabled by the `setup.sh` lines you add to `~/.bashrc`) completes command names after `noodle`, and run names after any command that takes a run argument — with `export` accepting any number of them.

Sources: [noodle-completion.bash](noodle-completion.bash#L1-L6), [noodle-completion.bash](noodle-completion.bash#L15-L26)

| Command | Usage | What it does |
|---|---|---|
| `noodle new <name>` | one argument: folder-safe name | makes a new run folder with a settings file |
| `noodle launch <run>` | run name, number, or nothing | starts the run; later, continues whatever stopped |
| `noodle status [run]` | optional run | how the run is going; no run lists every run with its number |
| `noodle analyze <run>` | one run | gathers the results into `manifest.csv` and `analysis/` |
| `noodle cancel <run>` | one run | stops the run's jobs on the cluster (`launch` continues them later) |
| `noodle export <run>...` | one or more runs | copies the results of one or more runs into `exports/` |
| `noodle clean <run>` | one run | deletes the large simulation files, keeping the results |
| `noodle check` | no arguments | physics self-test |
| `noodle help [command]` | optional command name | the command list, or one command in detail |

Sources: [noodle](noodle#L9-L28), [README.md](README.md#L189-L200)

> [!TIP]
> Unknown commands never fail silently: the wrapper prints `There is no command '<name>'.` followed by the full help text and exits with an error — so a typo is caught before anything touches your runs. Tab completion guards the same mistakes before you press Enter.

Sources: [noodle](noodle#L63-L69), [noodle-completion.bash](noodle-completion.bash#L11-L13)

## How to Address a Run: Name, Number, or Folder

Three conventions for `<run>` work everywhere, and understanding them removes the most common beginner friction. First, the **name** — the folder under `runs/` (e.g., `my_first_run`). Second, the **number**: `noodle new` registers every run in `runs/runs.csv` with a sequential number that is never reused, and any command accepts that number as a shorthand. Third, **nothing at all**: if you `cd` into `runs/<name>/` (or any subfolder of it), the command infers the run from your current directory. A path to the run folder — the exact string tab completion fills in — also works.

Sources: [noodle](noodle#L23-L25), [src/runs.py](src/runs.py#L135-L152), [src/runs.py](src/runs.py#L172-L184)

The resolution logic is worth knowing in one detail: a number only resolves if its folder still exists. If a run's folder was deleted, its number remains reserved in the registry (numbers are never reused), and using it produces a clear error — `Run <n> (<name>) no longer exists: its folder was deleted.` — rather than silently pointing at the wrong study.

Sources: [src/runs.py](src/runs.py#L145-L151), [src/runs.py](src/runs.py#L59-L70)

The registry itself, `runs/runs.csv`, is written only by `noodle` commands (`new`, `launch`, `status`, `analyze`) and never by running jobs; `noodle status` with no argument is the command that brings it up to date and prints every run with its number, progress, and description.

Sources: [src/runs.py](src/runs.py#L24-L25), [src/runs.py](src/runs.py#L155-L169), [src/status.py](src/status.py#L3-L4)

## Run Lifecycle Commands

The nine commands decompose into a natural lifecycle: create → configure → launch → monitor → interrupt/resume → harvest → export → archive. The following flowchart shows where each command sits; the subsections then cover each in detail.

```mermaid
flowchart TD
    A["noodle new my_run"] --> B["edit runs/my_run/run.yaml"]
    B --> C["noodle launch my_run<br/>(checks, shows plan, asks)"]
    C -->|yes| D["SLURM job array or<br/>local sequential run"]
    D --> E["noodle status my_run<br/>(as often as you like)"]
    E -->|needs to stop| F["noodle cancel my_run<br/>(checkpoints first)"]
    F -->|later| C
    E -->|done / partly done| G["noodle analyze my_run<br/>(rerun anytime)"]
    G --> H["noodle export my_run<br/>→ exports/my_run/"]
    H --> I["noodle clean my_run<br/>(delete trajectories,<br/>keep results)"]
    A -.-> Z["noodle help · noodle check"]
```

Sources: [README.md](README.md#L82-L180), [noodle](noodle#L9-L28)

### `noodle new <name>`

Creates `runs/<name>/` containing a copy of the settings template `src/run_template.yaml`, and assigns the run its number in `runs/runs.csv`. The name must use only letters, digits, `.`, `_` and `-`, and cannot be only digits (since numbers stand for registry run numbers); an existing folder name is refused. The command ends by printing your two next steps: edit `run.yaml`, then `noodle launch`.

Sources: [src/new_run.py](src/new_run.py#L1-L5), [src/new_run.py](src/new_run.py#L20-L42)

The generated `run.yaml` documents every setting inline: `sequences_csv`, `name_column`, `sequence_column`, `rows` (`all`, one row, a range like `101-200`, or several in brackets like `[1-50, 75]`), `max_residues`, `physics` (a set name or a bracketed list), `replicates`, and the cluster settings `max_jobs`, `time_limit_days`, `max_running`, `extra_sbatch`. Cluster settings can still be changed after launching — they apply from the next `noodle launch`.

Sources: [src/run_template.yaml](src/run_template.yaml#L10-L60), [src/launch_run.py](src/launch_run.py#L48-L50)

### `noodle launch <run>`

The workhorse command, and the only one that starts simulations. The **first** launch reads `run.yaml` plus your sequences CSV, checks every setting (unknown or missing settings, impossible values, non-standard amino acid letters), prints the full plan — how many tasks, how many steps, roughly how many core-hours and how much disk — and asks before doing anything. On approval it **freezes** the run by writing three files: `tasks.csv` (one row per task: protein × physics set × replicate, with its random seed), `physics.yaml` (the physics sets this run uses, fully written out), and `manifest.csv` (one row per protein and physics set, with conditions and sequence descriptors).

Sources: [src/launch_run.py](src/launch_run.py#L1-L11), [src/launch_run.py](src/launch_run.py#L74-L80)

Every **later** launch is an incremental resume: it shows what is done, what is still in the queue, and what will be (re)started, then starts only tasks that are neither completed nor in the queue — and stopped tasks resume from their checkpoints. Tasks are grouped into jobs (one core each, at most `max_jobs` per run, grouped by chain length so the longest proteins run alone and the shortest are pooled together); on a cluster they go out as one SLURM job array, on your own computer they run sequentially in the launching terminal. You can safely log out after launching on a cluster.

Sources: [src/launch_run.py](src/launch_run.py#L9-L20), [README.md](README.md#L150-L156)

> [!TIP]
> The job grouping depends only on the tasks (chain length and physics set), never on speed estimates — so the same run always produces the same jobs, and you can see the exact grouping in the plan before agreeing. This makes `noodle launch` idempotent and predictable to rerun.

Sources: [src/launch_run.py](src/launch_run.py#L12-L18), [README.md](README.md#L117-L119)

### `noodle status [run]`

Reports a run's health in the order that needs your attention first — `failed`, `stopped`, `running`, `waiting`, `not launched`, `done` — as a progress bar plus per-state counts, followed by what needs your attention, the time left, and suggested next steps. With **no run** given, it lists every run with its number and progress instead.

Sources: [src/status.py](src/status.py#L1-L5), [src/status.py](src/status.py#L32-L33), [README.md](README.md#L158-L169)

The state of each task comes from two places: its row in the newest job file that lists it (`jobs/job_NNNN.csv`, written by the job itself, recording how far it got) and the SLURM queue (whether its job is waiting or running now). On a computer without SLURM, a task counts as running if its row was updated recently. Every task — with state, progress, job and error — is also written to `runs/<run>/log.csv`, ready to open in a spreadsheet for sorting and filtering.

Sources: [src/status.py](src/status.py#L10-L15), [src/runs.py](src/runs.py#L21-L22)

### `noodle analyze <run>`

Pools the per-task measurements into result tables. This takes **seconds** and can be rerun at any time while the run is still going, because each job already measured its own tasks as they finished. It writes three things: `analysis/replicates.csv` (one row per analysed replicate, every observable with a block-average error bar), `analysis/report.json` (how many tasks are analysed, observable ranges per physics set, and rows worth a look — drift, too few samples), and the results columns of `manifest.csv` (replicate-averaged observables; the columns written at launch stay untouched).

Sources: [src/analyze_run.py](src/analyze_run.py#L1-L16)

Error bars (`<name>_err` columns) use the standard error of the mean across replicates when there are two or more, and a replicate's own block-average error when there is only one. Diagnostics columns — `tau_rg_tu`, `tau_ree_tu`, `independent_samples`, `drift` — summarize whether the measurements are trustworthy. As a safety net, any completed task its job could not analyse is re-analysed here from its trajectory, into `analysis/reanalysed.csv`.

Sources: [src/analyze_run.py](src/analyze_run.py#L14-L23)

### `noodle cancel <run>`

Takes a run's jobs out of the SLURM queue. It counts the running-or-waiting jobs belonging to that run, asks for confirmation, and then cancels them with `scancel` — cancelling whole job arrays in one short command, since every array a run submitted belongs to it alone. Nothing is lost: running tasks save a checkpoint before they stop, and a later `noodle launch` resumes the run from those checkpoints.

Sources: [src/cancel_run.py](src/cancel_run.py#L1-L10), [src/cancel_run.py](src/cancel_run.py#L43-L50)

On your own computer (no SLURM), `noodle cancel` tells you so and exits: a local run lives in the terminal it was launched from, and Ctrl-C there stops it the same way.

Sources: [src/cancel_run.py](src/cancel_run.py#L7-L9), [src/cancel_run.py](src/cancel_run.py#L23-L25)

### `noodle export <run> [<run> ...]`

Assembles the results of one or more runs into a single portable folder, `exports/<name>/`. It first brings each run's analysis up to date (exactly as `noodle analyze` would), then writes `manifest.csv` (every run's manifest, one after another), `replicates.csv`, `runs.csv` (the runs' registry rows: numbers, dates, counts, core-hours), and `physics/<run>.yaml` (the fully written-out physics sets each run used). Every table starts with a `run` column so rows from different runs stay apart; copy the folder to your own computer with `scp`, `rsync`, or Globus and work from there — the heavy trajectories stay behind.

Sources: [src/export_runs.py](src/export_runs.py#L1-L15)

With a single run, the export folder takes that run's name; with several, the command asks, suggesting what the names have in common. It warns about runs that are not fully analysed, and about a physics set name that means different settings in different runs — two quiet failure modes of multi-run data merging that the tool surfaces explicitly.

Sources: [src/export_runs.py](src/export_runs.py#L12-L15), [src/export_runs.py](src/export_runs.py#L41-L61)

### `noodle clean <run>`

Reclaims disk space safely. Trajectories are big (megabytes per task) and only needed to compute new observables, so once they are copied to long-term storage they can go — but only in a guarded sequence: first the results are pooled (as `noodle analyze` does), then the SHA-256 checksum of each trajectory is recorded in `trajectories.sha256` (a verifiable record of exactly what was deleted), then it shows what it would delete and keeps, and deletes only once you type the run's name.

Sources: [src/clean_run.py](src/clean_run.py#L1-L12)

**Never deleted**: unfinished tasks' trajectories and checkpoints (needed to resume), and everything small — `run.yaml`, `tasks.csv`, `physics.yaml`, `manifest.csv`, `jobs/`, `log.csv`, `analysis/`. Because `analyze` works from the per-job summaries in `jobs/` and `analysis/`, it keeps working after cleaning. Rerun `noodle clean` as more tasks finish.

Sources: [src/clean_run.py](src/clean_run.py#L14-L17), [src/clean_run.py](src/clean_run.py#L58-L70)

### `noodle check`

Runs the physics self-test: verifies that the implemented forces, unit system, and run-length machinery match what the documentation states. It prints PASS/FAIL per check and exits with an error if anything failed. `setup.sh` runs it automatically at install time (the success marker is `All physics checks passed.`), and it takes about a minute because it loads the full simulation stack.

Sources: [src/check_physics.py](src/check_physics.py#L1-L6), [README.md](README.md#L50-L51)

### `noodle help [command]`

With no argument, prints the command summary shown in the table above. With a command name, it prints the explanation embedded at the top of that command's Python program — extracted directly from the source with Python's `ast` module, so the in-tool help can never drift from the code.

Sources: [noodle](noodle#L9-L28), [noodle](noodle#L53-L62)

## Command-to-File Map: Who Writes What

A design rule makes concurrent use safe: **every file in a run folder has exactly one program that writes it at any given time**, so commands on the login node and jobs on the cluster never overwrite each other's information. This table doubles as a troubleshooting map — if you wonder which command produced (or owns) a file, look it up here.

| File in `runs/<name>/` | Written by |
|---|---|
| `run.yaml` | you |
| `tasks.csv`, `physics.yaml` | `noodle launch`, once, at the first launch |
| `manifest.csv` | `noodle launch` creates it; `noodle analyze` adds the averages |
| `jobs/submitted.csv` | `noodle launch`, one line per submitted job |
| `jobs/job_NNNN.csv`, `jobs/job_NNNN.out` | `launch` writes the row; from then on only job NNNN itself updates it |
| `log.csv` | `noodle status` (every task's current state, merged from `jobs/`) |
| `analysis/` | `noodle analyze` |
| `trajectories.sha256` | `noodle clean` |
| `runs/runs.csv` | only `noodle` commands (`new`, `launch`, `status`, `analyze`) |

Sources: [src/runs.py](src/runs.py#L7-L25)

## Where to Go Next

For a hands-on walkthrough of the full `new` → `launch` → `status` → `analyze` → `export` sequence with real settings, continue with [Quick Start](2-quick-start). The vocabulary used throughout these commands — run, task, job, replicate, checkpoint — is defined precisely in [Core Concepts: Runs, Tasks and Jobs](3-core-concepts-runs-tasks-and-jobs). To understand what happens inside `noodle launch` (validation, freezing, job grouping), see [Launch Workflow and Run Validation](9-launch-workflow-and-run-validation) and [Job Grouping and Load Balancing](10-job-grouping-and-load-balancing); `noodle status` internals are covered in [Status Monitoring and Time Estimates](13-status-monitoring-and-time-estimates), resume behavior in [Checkpointing and Resume](12-checkpointing-and-resume), and the meaning of every column `noodle analyze` and `noodle export` produce in [Observables and Block Errors](14-observables-and-block-errors) and [Run Folder File Protocol](16-run-folder-file-protocol). The physics sets you can write into the `physics` setting of `run.yaml` are catalogued in [Physics Sets Configuration Reference](17-physics-sets-configuration-reference).
