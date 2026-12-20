

A noodle-md run is a folder, and the folder's files are the entire contract between you, the `./noodle` commands on the login node, and simulation jobs running on the cluster. This page documents that contract: which files exist inside `runs/<name>/`, which program writes each one and when, which programs read them, and the rules that let dozens of concurrent processes share one folder without ever corrupting each other's data. The protocol is stated once, centrally, in the shared module `runs.py`: every file in a run folder has exactly one program that writes it at any given time.

Sources: [runs.py](src/runs.py#L7-L9)

## The Single-Writer Principle

The protocol exists to solve one problem: `./noodle` commands run on the login node while SLURM jobs run on compute nodes, all against the same shared filesystem, at the same time. The solution is ownership — the module docstring assigns every file exactly one writer at any moment: `run.yaml` belongs to you; `tasks.csv` and `physics.yaml` are written once by `launch_run.py` at the first launch; each `jobs/job_NNNN.csv` is created by `launch_run.py` and then owned exclusively by that one job (`simulate.py`); `log.csv` belongs to `status.py`; `analysis/` belongs to `analyze_run.py`; `trajectories.sha256` belongs to `clean_run.py`. No two writers ever touch the same file concurrently, so no locking is needed anywhere in the codebase.

Sources: [runs.py](src/runs.py#L10-L19)

A second rule governs the *task state* — the heart of the protocol. A task's current state is its row in the **newest job file that lists it**: when a task is resumed or retried, it gets a fresh row in a new job file, and its rows in older job files become immutable history. This gives you a append-only audit trail per task for free, with the newest row always authoritative.

Sources: [runs.py](src/runs.py#L21-L22)

The lifecycle of the folder divides into four phases, which is the mental model for everything below:

```mermaid
flowchart LR
    subgraph P1["1 · you"]
        R["run.yaml"]
    end
    subgraph P2["2 · freeze — launch_run.py, once"]
        T["tasks.csv"]
        PH["physics.yaml"]
        M1["manifest.csv launch columns"]
    end
    subgraph P3["3 · jobs — simulate.py"]
        J["jobs/job_NNNN.csv"]
        Q["jobs/submitted.csv"]
        O["jobs/job_NNNN.out"]
        TR["trajectories/"]
        CP["checkpoints/"]
    end
    subgraph P4["4 · derived — login-node commands"]
        L["log.csv (status.py)"]
        A["analysis/ (analyze_run.py)"]
        M2["manifest.csv results columns"]
        S["trajectories.sha256"]
    end
    R -->|"noodle launch"| P2
    P2 -->|"sbatch"| Q
    Q --> J
    J --> TR
    J --> CP
    TR -->|"analyse in job"| J
    J -->|"noodle status"| L
    J -->|"noodle analyze"| A
    A --> M2
    TR -->|"noodle clean"| S
```

## Folder Anatomy at a Glance

| File / folder | Written by | When | Principal readers |
|---|---|---|---|
| `run.yaml` | you | before launch (cluster settings: anytime) | `launch_run.py`, `status.py` |
| `tasks.csv` | `launch_run.py` | once, at first launch | `simulate.py`, `status.py`, `analyze_run.py`, `clean_run.py` |
| `physics.yaml` | `launch_run.py` | once, at first launch | `simulate.py`, `status.py`, `export_runs.py` |
| `manifest.csv` | `launch_run.py` (launch columns) → `analyze_run.py` (results columns) | first launch; every `noodle analyze` | analysis, export |
| `jobs/job_NNNN.csv` | `launch_run.py` creates; then only job *NNNN* itself | before submission; continuously while running | `status.py`, `analyze_run.py` |
| `jobs/submitted.csv` | `launch_run.py` | one row per job submission | `status.py` (SLURM id lookup) |
| `jobs/job_NNNN.out` | job *NNNN*'s own stdout | while the job runs | debugging |
| `jobs/slurm.out` | SLURM itself | while jobs run | debugging |
| `log.csv` | `status.py` | every `noodle status` | you, spreadsheets |
| `analysis/replicates.csv`, `reanalysed.csv`, `report.json` | `analyze_run.py` | every `noodle analyze` | `export_runs.py` |
| `trajectories/task_NNNN_<name>.gsd` | `simulate.py` | during production | the job's analysis step |
| `checkpoints/task_NNNN.gsd` | `simulate.py` | every ~10 min and on stop; deleted at completion | resume logic |
| `trajectories.sha256` | `clean_run.py` | before each deletion | `sha256sum -c` |

Sources: [runs.py](src/runs.py#L10-L19), [simulate.py](src/simulate.py#L9-L18)

One registry lives outside the run folders: `runs/runs.csv` at the repository root, with one row per run (number, name, dates, task counts, core-hours, trajectory gigabytes). It is written only by `./noodle` commands — never by jobs — so the cluster nodes cannot race with the login node over it.

Sources: [runs.py](src/runs.py#L24-L25), [runs.py](src/runs.py#L53-L56)

## Configuration Files: What You Write

`noodle new <name>` creates the folder and a single file: `run.yaml`, instantiated from `src/run_template.yaml` with the name and creation date substituted. The name is restricted to letters, digits, `.`, `_` and `-` — because run names and protein names end up inside file paths — and cannot be purely numeric, since numbers are reserved as registry identifiers. The run receives the next unused number in `runs/runs.csv`, and numbers are never reused even after a folder is deleted.

Sources: [new_run.py](src/new_run.py#L21-L35), [runs.py](src/runs.py#L59-L64)

`run.yaml` is the only file owned by you. It declares the sequence source (`sequences_csv`, `name_column`, `sequence_column`, `rows`, `max_residues`), the science (`physics`, `replicates`), and the cluster block (`max_jobs`, `time_limit_days`, `max_running`, `extra_sbatch`). Two optional neighbors extend it: a private sequence CSV placed directly in the run folder takes priority over the shared sets in `sequences/` (resolution order: run folder first, then `sequences/`), and an optional `physics_sets.yaml` in the run folder may define extra physics sets — it may not redefine names that already exist in the shared `physics.yaml`.

Sources: [run_template.yaml](src/run_template.yaml#L12-L30), [launch_run.py](src/launch_run.py#L148-L161), [launch_run.py](src/launch_run.py#L197-L210)

The file's authority is time-limited. Once launched, the run is frozen: only the cluster block may still change, and it applies from the next `./noodle launch`. Everything scientific lives on in derived files instead.

Sources: [launch_run.py](src/launch_run.py#L403-L403)

## The Launch Freeze: tasks.csv, physics.yaml, manifest.csv

At the first launch, `write_tasks` freezes three files. `physics.yaml` receives the physics sets fully resolved — every `extends` inheritance flattened — so `simulate.py` on a compute node never needs the inheritance logic or the shared `physics.yaml`. `tasks.csv` receives one row per task — a task being one protein × physics set × replicate — with columns `task_id, sequence_name, physics, replicate, seed, length, sequence`.

Sources: [launch_run.py](src/launch_run.py#L258-L267), [launch_run.py](src/launch_run.py#L246-L255), [runs.py](src/runs.py#L237-L239)

Note that the full sequence text is copied into every task row. That is the point of the freeze: the shared sets in `sequences/` are read *in place* at launch, but the sequences a run actually uses are written into its `tasks.csv`, so editing or replacing a file in `sequences/` later can never alter a run that has already launched. Reproducibility is achieved by copying inputs, not by trusting mutable sources.

Sources: [launch_run.py](src/launch_run.py#L151-L153)

> [!TIP]
> The freeze is a deliberate one-way door: `physics.yaml` and `tasks.csv` have no "unfreeze" code path. If you need different physics or more proteins, the intended move is a new run folder — which is why the registry deliberately never reuses numbers, keeping history monotonic.

`manifest.csv` starts as the launch-time table: one row per protein × physics set, carrying `name`, `physics`, the full `sequence`, provenance (`source_csv`, `source_row`), the physics *conditions* (geometry, temperature, salt, wall charge, grafting density — the settings that say what was actually simulated, whatever the set is called), and the sequence descriptors. Its results columns are appended later by `analyze_run.py`, keeping a single file that joins inputs to outcomes.

Sources: [launch_run.py](src/launch_run.py#L270-L284), [runs.py](src/runs.py#L313-L326)

## Job Bookkeeping: the jobs/ Directory

Job files implement a clean **ownership transfer**. `launch_run.py` writes `jobs/job_NNNN.csv` just before submitting job *NNNN*; from that moment, only job *NNNN* itself (`simulate.py`) updates it. Each row starts as `status="submitted"` with progress columns carried over from the task's previous attempts (`step`, `run_time_s`, `attempts`, `host`, timestamps), so relaunching preserves history while writing it into a fresh, exclusively-owned file.

Sources: [runs.py](src/runs.py#L14-L15), [launch_run.py](src/launch_run.py#L472-L488)

The `status` column of a job file follows a five-value lifecycle, each value written by exactly one transition:

| status | meaning | written by |
|---|---|---|
| `submitted` | sits in a job that has not reached it yet | `launch_run.py`, at job creation |
| `running` | executing now (or the job died without saying so — `status.py` detects that) | `simulate.py`, at task start |
| `stopped` | stopped itself when asked (time limit, `scancel`, Ctrl-C), after saving a checkpoint | `simulate.py`, on stop request |
| `failed` | ended with an error (`error` column; full traceback in the job's `.out`) | `simulate.py`, exception handler |
| `completed` | done — and analysed immediately by the same job (`analysed_at`, or `analysis_error` if that failed) | `simulate.py`, at completion |

Sources: [runs.py](src/runs.py#L271-L276)

```mermaid
stateDiagram-v2
    [*] --> submitted: launch_run.py writes the row
    submitted --> running: simulate.py starts the task
    running --> completed: all steps done, analysed in place
    running --> stopped: stop signal, checkpoint saved
    running --> failed: exception, job moves on
    stopped --> running: next launch resumes from checkpoint
    failed --> running: next launch, after confirmation
    completed --> [*]
```

The columns of a job file fall into three groups, ordered identity → progress → analysis:

| Group | Columns | Writer |
|---|---|---|
| identity | `task_id, sequence_name, physics, replicate, N` | `launch_run.py`, once |
| progress | `status, phase, step, total_steps, steps_per_second, run_time_s, attempts, frames, host, started_at, last_update, completed_at, stop_reason, error` | `simulate.py`, continuously |
| analysis | `analysed_at, analysis_error` + every observable and its `_err`, plus diagnostics | the job's analysis step, at completion |

Sources: [runs.py](src/runs.py#L250-L255), [runs.py](src/runs.py#L261-L269)

The observable column names are deliberately defined in `runs.py` rather than `observables.py`, so that read-only commands (`analyze`, `export`, `clean`) can parse job files without importing numpy, scipy or HOOMD — on a cluster's shared filesystem, loading those alone can take half a minute. Column order is an API decision with a performance rationale.

Sources: [runs.py](src/runs.py#L256-L260)

Two sidecar files complete the picture. `jobs/submitted.csv` maps each job number to its SLURM array id (one row appended per submission), which is how `status.py` correlates job-file rows with the live queue. Each job's own stdout goes to `jobs/job_NNNN.out` (via `slurm_job.sh`), while SLURM's own messages — time-limit notices and the like — collect in `jobs/slurm.out`.

Sources: [launch_run.py](src/launch_run.py#L571-L578), [runs.py](src/runs.py#L306-L309), [launch_run.py](src/launch_run.py#L557-L561)

## Simulation Outputs: trajectories/ and checkpoints/

`simulate.py` derives both binary paths from the task identity: trajectories are named `trajectories/task_0001_<sequence_name>.gsd` and checkpoints `checkpoints/task_0001.gsd`, produced into folders created on demand. Production frames append to the trajectory; the full simulation state (positions and velocities, double precision) is checkpointed roughly every ten minutes and at every clean stop.

Sources: [runs.py](src/runs.py#L242-L247), [simulate.py](src/simulate.py#L262-L264), [simulate.py](src/simulate.py#L220-L227)

Their lifecycles differ sharply. The trajectory is the product — it survives task completion and is what later analysis reads. The checkpoint is scaffolding: when a task completes, the job deletes its checkpoint immediately; when a task resumes, frames written after the checkpoint are dropped from the trajectory and recomputed, keeping the file exactly consistent with the resumed state.

Sources: [simulate.py](src/simulate.py#L344-L348), [simulate.py](src/simulate.py#L230-L248)

The last write a job performs is the protocol's key optimization: each job measures its own task's observables *on the compute node, right after the task finishes*, and stores the averages directly in the task's job-file row. Analysis therefore happens where the data is, in parallel across all jobs, and the login-node aggregation step becomes trivially cheap.

Sources: [observables.py](src/observables.py#L3-L5), [simulate.py](src/simulate.py#L353-L363)

> [!TIP]
> This is why `noodle clean` can delete trajectories safely: results live in `jobs/` and `analysis/`, not in the trajectory files, so `analyze` and `export` keep working after deletion — the only thing you lose is the ability to compute *new* observables. Before deleting, `clean_run.py` records each trajectory's SHA-256 into `trajectories.sha256` in `sha256sum -c` format, so any off-site copy can be verified against exactly what was removed.

Sources: [clean_run.py](src/clean_run.py#L5-L9), [clean_run.py](src/clean_run.py#L26-L54)

## Derived Files: log.csv, analysis/, exports/

`status.py` never writes to job files — it is a pure reader of them plus the SLURM queue, and the only writer of `log.csv`: one flat row per task with the merged current state, computed progress percentage, estimated time left and error text, in a spreadsheet-friendly column set. It also refreshes the run's registry row (done/failed/analysed counts, core-hours, trajectory GB).

Sources: [status.py](src/status.py#L6-L8), [status.py](src/status.py#L288-L290), [status.py](src/status.py#L346-L347)

`analyze_run.py` owns `analysis/`, rerunning safely at any time: `analysis/replicates.csv` holds one row per analysed task with every observable and its block-average error bar; `analysis/report.json` records counts, per-physics-set observable ranges, and the rows worth a look (drift, too few independent samples, analysis failures); `analysis/reanalysed.csv` catches completed tasks whose job failed to analyse them, redoing the measurement from the trajectory on the login node.

Sources: [analyze_run.py](src/analyze_run.py#L7-L12), [analyze_run.py](src/analyze_run.py#L22-L23), [analyze_run.py](src/analyze_run.py#L41-L50)

The pooling step rewrites `manifest.csv` along its existing spine: the launch-time columns are kept verbatim, and `replicates`, every observable with its `_err` (standard error of the mean across replicates, or the single replicate's own block error), `reduced_density`, and the diagnostics are appended. One file, two writers, strictly sequential phases — the manifest is the protocol's only shared file, and its ownership is staged in time rather than split by row.

Sources: [analyze_run.py](src/analyze_run.py#L140-L161), [analyze_run.py](src/analyze_run.py#L14-L16)

`noodle export` assembles a portable bundle under `exports/<name>/`: `manifest.csv`, `replicates.csv` and `runs.csv` all gain a leading `run` column so rows from different runs stay apart, and `physics/<run>.yaml` snapshots the exact physics each run used — including a warning when the same set name means different settings in different runs.

Sources: [export_runs.py](src/export_runs.py#L3-L10), [export_runs.py](src/export_runs.py#L106-L110)

## Cross-Process Safety: Atomic Writes Everywhere

The single-writer rule handles *who* writes; a uniform write pattern handles *how*. Every CSV in the protocol is written by the same helper: build the full content in a `.tmp` file, then `os.replace` it over the original in one filesystem step — a reader therefore never observes a half-written table. The same temp-then-replace discipline protects checkpoints (a task killed mid-save keeps its previous checkpoint), the checksum file, and whole export folders (built under `exports/.<name>.tmp`, then moved).

Sources: [runs.py](src/runs.py#L212-L233), [simulate.py](src/simulate.py#L223-L227), [export_runs.py](src/export_runs.py#L112-L113)

```mermaid
flowchart TB
    T["tasks.csv — frozen sequences + seeds"] --> S["simulate.py job"]
    P["physics.yaml — frozen settings"] --> S
    S -->|"production frames"| TR["trajectories/task_NNNN_name.gsd"]
    S -->|"progress updates"| J["jobs/job_NNNN.csv"]
    TR -->|"analyse_task, inside the job"| J
    J -->|"noodle status"| L["log.csv"]
    J -->|"noodle analyze"| A["analysis/replicates.csv + report.json"]
    M["manifest.csv — launch columns"] --> A
    A -->|"pooled averages appended"| M
    M -->|"noodle export"| E["exports/name/"]
    A --> E
```

## Related Pages

The files described here are produced and consumed by the mechanisms documented elsewhere in this catalog. For how the freeze and job grouping decisions are made, see [Launch Workflow and Run Validation](9-launch-workflow-and-run-validation) and [Job Grouping and Load Balancing](10-job-grouping-and-load-balancing). For the signals that produce `stopped` rows and the checkpoint semantics behind `checkpoints/`, see [SLURM Integration and Signal Handling](11-slurm-integration-and-signal-handling) and [Checkpointing and Resume](12-checkpointing-and-resume). The observable columns inside job files and `analysis/replicates.csv` are defined in [Observables and Block Errors](14-observables-and-block-errors), the time estimates that fill `log.csv`'s `time_left_h` in [Status Monitoring and Time Estimates](13-status-monitoring-and-time-estimates), and the rules for adding your own columns and commands in [Extending and Developing the Code](18-extending-and-developing-the-code).