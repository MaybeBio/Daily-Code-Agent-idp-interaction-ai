

This page explains the cluster-facing half of noodle-md: how `./noodle launch` turns a run's jobs into SLURM job array elements, how those elements find and report their work, and — most critically — how the three-signal *deferred-stop protocol* guarantees that a job interrupted by a time limit, a `scancel`, or a Ctrl-C loses no simulation work. The mechanism spans four files: the job script template `slurm_job.sh`, the submitter `launch_run.py`, the worker `simulate.py`, and the shared helpers in `runs.py` (plus `cancel_run.py` for graceful removal from the queue).

Sources: [slurm_job.sh](src/slurm_job.sh#L1-L34), [launch_run.py](src/launch_run.py#L541-L589), [simulate.py](src/simulate.py#L58-L76), [runs.py](src/runs.py#L466-L483)

## Architecture: Arrays, Not Individual Jobs

noodle-md never submits one SLURM job per task. Instead, each launch groups the run's remaining tasks into *jobs* (grouping strategy itself is covered in [Job Grouping and Load Balancing](10-job-grouping-and-load-balancing)) and submits all of them as one or more **SLURM job arrays** — one array element per job, one CPU core per element. Every array element executes the same template script, `src/slurm_job.sh`, which computes its real job number from an offset plus `SLURM_ARRAY_TASK_ID`, redirects all output into the run folder, and `exec`s into `simulate.py`. If `sbatch` is not on the PATH, the exact same jobs run sequentially in the terminal instead — one code path, two execution modes.

Sources: [launch_run.py](src/launch_run.py#L18-L20), [launch_run.py](src/launch_run.py#L624-L654), [slurm_job.sh](src/slurm_job.sh#L2-L11)

```mermaid
flowchart TB
    subgraph Login["Login node — ./noodle launch (launch_run.py)"]
        LR["main()"] --> G["group_into_jobs()"]
        G --> WJ["write_jobs()<br/>jobs/job_NNNN.csv"]
        WJ --> Q1{"sbatch on PATH?"}
    end
    Q1 -- "cluster mode" --> SB["submit_to_slurm()<br/>sbatch --array=..."]
    SB --> LEDGER[("jobs/submitted.csv<br/>job number → SLURM id")]
    SB --> QUEUE[("SLURM queue")]
    Q1 -- "local mode" --> HERE["run_jobs_here()<br/>sequential subprocesses"]
    QUEUE --> TPL["slurm_job.sh<br/>(one array element per job)"]
    TPL -- "exec" --> SIM["simulate.py<br/><job number> = offset + array index"]
    SIM --> FILES[("jobs/job_NNNN.out · job_NNNN.csv<br/>trajectories/ · checkpoints/")]
    HERE --> FILES
```

The diagram's prerequisite concepts: a **task** is one simulation (protein × physics set × replicate); a **job** is what SLURM runs — a few tasks executed one after another on a single core. `jobs/job_NNNN.csv` is the live state file for job NNNN, and `submitted.csv` is the run's permanent ledger mapping job numbers to SLURM ids.

Sources: [runs.py](src/runs.py#L3-L9), [runs.py](src/runs.py#L306-L309), [launch_run.py](src/launch_run.py#L472-L488)

## The Job Script Template: Anatomy of slurm_job.sh

The template is deliberately minimal — everything variable (job name, time limit, array range, SLURM's own output file) is injected by `sbatch` flags at submission time, so the script itself only fixes what every job shares. Its fixed directives request exactly one node, one task, and one CPU per job: HOOMD's CPU build runs a simulation on a single core, and a run gets its parallelism from many jobs side by side rather than from threads. The environment is pinned to match (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`), with `PYTHONUNBUFFERED=1` so progress lines stream into the output file unbuffered.

Sources: [slurm_job.sh](src/slurm_job.sh#L12-L22), [launch_run.py](src/launch_run.py#L381-L385)

| Template element | Line(s) | Purpose |
|---|---|---|
| `#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1` | L12–L14 | One core per job; parallelism comes from array width |
| `#SBATCH --signal=B:USR1@600` | L17 | SLURM sends `SIGUSR1` to the batch shell 600 s (10 min) before the time limit |
| `export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1` | L22 | Single-core numerics, unbuffered progress output |
| `[ -g . ] && umask 002` | L24 | Files stay group-writable in shared group folders |
| `JOB=$(( $2 + SLURM_ARRAY_TASK_ID ))` | L26 | Job number = offset (script arg 2) + array index |
| `exec >> "$1/jobs/job_XXXX.out" 2>&1` | L28 | All job output lands in the run's own `jobs/` folder |
| `exec ./env/bin/python src/simulate.py "$1" "$JOB"` | L33 | Shell is *replaced* by Python from the tool's own environment |

Sources: [slurm_job.sh](src/slurm_job.sh#L12-L33)

> [!TIP]
> The `exec` on line 33 is not a style choice — it is what makes the signal protocol work at all. Because `exec` replaces the shell process with Python, the batch shell SLURM signals *is* `simulate.py`. Without it, `SIGUSR1` would hit the wrapper shell, and `--signal=B:USR1@600` (the `B` targets only the batch shell) would never reach the code that checkpoints the simulation.

The offset arithmetic on line 26 exists because a run's job numbers must stay stable across multiple submissions, while SLURM array indices must stay below the cluster's `MaxArraySize`. When a launch submits jobs whose numbers exceed one array's capacity, they are sent as several arrays, each with its own offset — every element still resolves to the same run-folder job number it was written for.

Sources: [slurm_job.sh](src/slurm_job.sh#L5-L10), [launch_run.py](src/launch_run.py#L547-L551)

## Submission Mechanics: sbatch, Array Chunking and the Submitted Ledger

`submit_to_slurm()` is the only place in the codebase that talks to `sbatch`. Before submitting anything, it asks the cluster for its `MaxArraySize` via `scontrol show config` (falling back to 1001 if `scontrol` is unavailable), then walks the job numbers in chunks of `MaxArraySize - 1`, one array per chunk, each passing its chunk's offset as an argument to the template.

Sources: [launch_run.py](src/launch_run.py#L535-L551)

| `run.yaml` setting | Translation to SLURM | Code |
|---|---|---|
| `time_limit_days` | `--time=<minutes>` (minimum 1 min; 0 days would mean "no limit", which SLURM arrays must not get) | L544, L560 |
| `max_running` | `%N` appended to `--array=` — SLURM's built-in array throttling | L555–L556 |
| `extra_sbatch` | Passed through verbatim, e.g. `--partition=normal` | L561 |
| — (fixed) | `--job-name=<run>`, `--chdir=<repo root>`, `--open-mode=append`, `--output=jobs/slurm.out` | L559–L561 |

Two output files are deliberately separated: `--output` collects only *SLURM's own messages* (e.g. time-limit notifications) into a single `jobs/slurm.out`, appended across resubmissions, while everything the simulation prints goes to `jobs/job_NNNN.out` via the template's redirect. The array spec itself is produced by `compress()`, which renders a job-number list as the range syntax `sbatch --array` expects (`[1, 2, 3, 7]` → `1-3,7`).

Sources: [launch_run.py](src/launch_run.py#L544-L562), [runs.py](src/runs.py#L443-L450)

Submission uses `--parsable` so the array id can be extracted cleanly from `sbatch`'s output, and every submitted job is immediately recorded — job number, SLURM id (e.g. `1234_7`), timestamp — as a row in `jobs/submitted.csv`. This ledger is the run's memory of what it owns in the queue; after all arrays are submitted, the function re-reads the queue and reports how many of the submitted ids are actually visible in it, so a misconfigured partition or a typo'd `extra_sbatch` is caught in seconds rather than at the next `./noodle status`.

Sources: [launch_run.py](src/launch_run.py#L557-L589), [runs.py](src/runs.py#L306-L309)

## Queue Awareness: squeue Integration

All queue queries funnel through one helper, `slurm_queue(run_name)`, which shells out to `squeue --noheader --array --format="%i %T" --name=<run>` and returns a `{SLURM id: state}` map (`{'1234_17': 'RUNNING', '1234_18': 'PENDING'}`). It returns `None` on machines without SLURM — every caller treats that as "run locally". Note that `squeue --name` lists *every user's* jobs with that name; on a shared checkout, a colleague may have launched the run, so callers never trust the name alone: they intersect the queue with the run's own `submitted.csv` ids.

Sources: [runs.py](src/runs.py#L466-L483), [cancel_run.py](src/cancel_run.py#L27-L28)

This queue awareness drives the relaunch decision. On a later `./noodle launch`, `plan_relaunch()` sorts tasks into done / still-in-queue / failed / to-start, and **leaves in-queue tasks alone** — a task whose job's SLURM id is still in the queue is neither restarted nor duplicated. Tasks that are neither queued nor completed and that have a checkpoint file on disk will resume from it; the rest start from the beginning. The stale-`run.yaml` warning in `main()` completes the picture: after the first launch, only the cluster settings (`max_jobs`, `time_limit_days`, `max_running`, `extra_sbatch`) may still change.

Sources: [launch_run.py](src/launch_run.py#L492-L531), [launch_run.py](src/launch_run.py#L637-L640)

## Cancellation: scancel at Array Granularity

`./noodle cancel <run>` is the polite way to empty a run's slot in the queue. It first reports how many of the run's submitted jobs are queued, grouped by state, asks for confirmation, then cancels. The key efficiency: because every job array a run submitted belongs to that run alone, cancellation targets the *base array ids* (`1234`, not `1234_1`, `1234_2`, …), so one short `scancel` removes exactly the run's jobs. A running task that receives the resulting `SIGTERM` saves a checkpoint before it stops — the same path as the time limit — so `cancel` loses nothing and a later `launch` picks up from the checkpoints.

Sources: [cancel_run.py](src/cancel_run.py#L19-L50)

On a machine without SLURM, `cancel` refuses with the local-mode message: a run there lives in the terminal it was launched from, and Ctrl-C is the cancel button. The confirmation prompt even tolerates a closed stdin (`EOFError` → no), so piping into the command cannot accidentally cancel anything.

Sources: [cancel_run.py](src/cancel_run.py#L23-L25), [cancel_run.py](src/cancel_run.py#L36-L41)

## The Deferred-Stop Protocol

The core design question this page turns on: how do you stop a running molecular-dynamics job *cleanly*, when the simulation engine cannot be interrupted? HOOMD cannot be interrupted in the middle of `sim.run()`, so killing the process means losing every step since the last checkpoint. noodle-md's answer is to make stopping **cooperative and deferred**: a signal handler merely records *that* a stop was requested, and the simulation loop — which runs in small, adaptively sized chunks — notices the request at the next chunk boundary (about 60 seconds away at most), saves a checkpoint, and exits on its own terms.

Sources: [simulate.py](src/simulate.py#L50-L55), [simulate.py](src/simulate.py#L58-L67)

| Signal | Sender | Recorded reason | Handler behavior |
|---|---|---|---|
| `SIGUSR1` | SLURM, 10 min before the time limit (`--signal=B:USR1@600`) | `"time limit"` | Append reason to `stop_requests`; loop drains to the next chunk boundary |
| `SIGTERM` | `scancel` (via `./noodle cancel`) | `"cancelled"` | Same as above |
| `SIGINT` | Ctrl-C on a local run | `"Ctrl-C"` | Same — *but a second* `SIGINT` raises `KeyboardInterrupt` for an immediate quit |

Sources: [simulate.py](src/simulate.py#L66-L76)

All three handlers are registered up front in `simulate.py`'s `main()` by iterating `STOP_REASONS` — the dictionary *is* the signal configuration. The ten-minute `SIGUSR1` head start is sized so that, even in the worst case (a chunk plus a 10-minute reporting interval of work remaining), the checkpoint lands well before SLURM kills the job; the template's own comment states the contract plainly: a job that runs out of time loses nothing.

Sources: [simulate.py](src/simulate.py#L408-L410), [slurm_job.sh](src/slurm_job.sh#L15-L17)

```mermaid
sequenceDiagram
    participant SRC as SLURM / scancel / keyboard
    participant PY as simulate.py (the exec'd batch shell)
    participant FS as Run folder

    SRC->>PY: SIGUSR1 / SIGTERM / SIGINT
    Note over PY: request_stop(): append reason,<br/>print "Asked to stop (...)"
    Note over PY: current chunk (≤ ~60 s) finishes
    PY->>FS: save_checkpoint() — atomic tmp + os.replace
    PY->>FS: job file row: status=stopped,<br/>stop_reason=<reason>
    PY-->>SRC: exit code 3 (STOPPED_EXIT_CODE)
    Note over FS: later: ./noodle launch resumes<br/>from the checkpoint
```

### Inside the chunked run loop

`run_task()` never calls `sim.run()` for the whole remaining simulation. It advances in chunks — 1000 steps first, then resized after every full chunk so the next one takes roughly `CHUNK_SECONDS` (60 s) on the current hardware — and the loop condition checks both completion and `stop_requests`:

```python
while sim.timestep < total and not stop_requests:
    ...
    sim.run(steps)
```

Every 10 minutes (`REPORT_EVERY_MINUTES`), the loop flushes the trajectory writer, saves a checkpoint, and rewrites the job file row with the current step, measured speed, and accumulated run time — which is what makes `./noodle status` estimates possible (see [Status Monitoring and Time Estimates](13-status-monitoring-and-time-estimates)). A useful side effect: since a checkpoint is at most ten minutes old at any moment, even a forced second-Ctrl-C quit loses at most ten minutes of work.

Sources: [simulate.py](src/simulate.py#L299-L331), [simulate.py](src/simulate.py#L70-L76)

### Stopped vs completed exit paths

When the loop exits because a stop was requested, the task's full state is checkpointed, its row is marked `stopped` with the recorded reason, and the job stops working through its remaining tasks (`run_job` breaks on a stopped task). When the task instead reaches its final step, the row is marked `completed`, the frame count is recorded — and the checkpoint is *deleted*, since a finished task never needs resuming. Either way, `run_job` returns `"stopped"` or `"done"`, and `main()` translates `"stopped"` into exit code 3 (`STOPPED_EXIT_CODE`) — a contract duplicated verbatim in `launch_run.py`, where the local runner checks for exactly this code.

Sources: [simulate.py](src/simulate.py#L333-L350), [simulate.py](src/simulate.py#L366-L405), [simulate.py](src/simulate.py#L408-L416), [launch_run.py](src/launch_run.py#L45-L46)

## Failure Isolation and the Local Execution Path

A job's tasks are isolated from each other's failures. Inside `run_job`, each task runs in its own `try` block: an ordinary exception is printed in full (it lives in the job's `.out` file), the row is marked `failed` with a one-line summary, and the job **continues with the next task** — one bad task never wastes its job-mates' core-hours. Analysis failures are recorded separately as `analysis_error`, leaving the simulation result untouched for `./noodle analyze` to retry. A `KeyboardInterrupt` (the second Ctrl-C) is the one exception that propagates: the row is marked `stopped` with an explanatory reason first, then the signal is re-raised so the process dies immediately.

Sources: [simulate.py](src/simulate.py#L387-L398), [simulate.py](src/simulate.py#L400-L404)

The local (no-SLURM) path mirrors the cluster's guarantees with different machinery. `run_jobs_here()` runs each job as a subprocess and — crucially — installs `signal.SIG_IGN` for `SIGINT` in the *parent*: a Ctrl-C is delivered to the running child, which checkpoints and exits with code 3, while the parent simply declines to start any further jobs. The same exit-code-3 check (`STOPPED_EXIT_CODE`) that the template's caller would need is what stops the local sequence gracefully.

Sources: [launch_run.py](src/launch_run.py#L592-L610)

| Aspect | Cluster mode (`sbatch` found) | Local mode |
|---|---|---|
| Job execution | SLURM array elements, in parallel | Sequential subprocesses |
| Stop triggers | `SIGUSR1` (time limit), `SIGTERM` (cancel) | Ctrl-C (`SIGINT`) |
| Who reacts to the stop signal | `simulate.py` directly (via `exec`) | Child `simulate.py`; parent ignores `SIGINT` and stops dispatching |
| Clean-stop contract | Exit code 3 | Exit code 3 (checked by `run_jobs_here`) |
| Resume trigger | Next `./noodle launch` | Same, in the same terminal |

Sources: [launch_run.py](src/launch_run.py#L620-L654), [launch_run.py](src/launch_run.py#L599-L610)

## Concurrency Safety: One Writer Per File

Everything above assumes files can be shared safely between login-node commands and dozens of concurrently running cluster jobs — and that guarantee comes from a strict ownership protocol documented in `runs.py`: every file in a run folder has exactly one writer at any given time. `jobs/submitted.csv` is written only by `launch_run.py`; `jobs/job_NNNN.csv` is written by launch once (just before submitting job NNNN) and from then on *only by job NNNN itself*; `log.csv` belongs to `status.py`; the run registry is written only by `./noodle` commands, never by jobs. Nothing locks, because nothing contends.

Sources: [runs.py](src/runs.py#L7-L25)

> [!TIP]
> All CSV writes — job files, `submitted.csv`, the registry — go through `write_csv()`, which writes a temporary file and `os.replace`s it into place in one step, so a concurrent reader (a `./noodle status` on the login node, say) never sees a half-written file. The checkpoint saver uses the identical tmp-then-replace pattern with the same justification: a task killed *while saving* still has its previous checkpoint.

Sources: [runs.py](src/runs.py#L212-L233), [simulate.py](src/simulate.py#L220-L228)

A task's current state is defined as its row in the **newest** job file that lists it (`task_states()` iterates job files in order and overwrites), so a resumed or retried task simply gets a fresh row in a new job, and its older rows become history. This append-only state model is what lets launch, cancel, status, and the jobs themselves all read a consistent picture without any synchronization with the queue.

Sources: [runs.py](src/runs.py#L21-L22), [runs.py](src/runs.py#L296-L303), [runs.py](src/runs.py#L271-L276)

## Task Status Vocabulary

| Status | Set by | Meaning |
|---|---|---|
| `submitted` | `launch_run.py` (in `write_jobs`) | In a job that has not reached this task yet |
| `running` | `simulate.py` (at task start, then refreshed) | Running now — or the job died without saying so |
| `stopped` | `simulate.py` | Stopped itself when asked (time limit / scancel / Ctrl-C), after a checkpoint |
| `failed` | `simulate.py` | Ended with an error (one-line `error` column; full text in the job's `.out`) |
| `completed` | `simulate.py` | Done; checkpoint deleted; analysed right away by the job |

Sources: [runs.py](src/runs.py#L271-L276), [launch_run.py](src/launch_run.py#L472-L488)

## Where This Fits in the Pipeline

The machinery on this page is the transport layer under several neighboring concerns: how tasks are divided into jobs is the subject of [Job Grouping and Load Balancing](10-job-grouping-and-load-balancing); what a checkpoint contains and how resume reconstructs exact simulation state (including dropping trajectory frames written past the checkpoint) is detailed in [Checkpointing and Resume](12-checkpointing-and-resume); how launch validates a run before any of this runs is [Launch Workflow and Run Validation](9-launch-workflow-and-run-validation); and how the live `steps_per_second` columns that jobs write feed time estimates is [Status Monitoring and Time Estimates](13-status-monitoring-and-time-estimates).
