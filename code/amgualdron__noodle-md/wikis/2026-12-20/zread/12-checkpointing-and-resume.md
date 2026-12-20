

Long MD tasks exceed cluster time limits, get preempted, and get cancelled — by design, not by accident. noodle-md treats interruption as a first-class workflow state rather than a failure mode: every running task periodically writes a **full-state checkpoint**, every stop path routes through that checkpoint, and every relaunch reconstructs exactly where each task left off — with at most ten minutes of recompute even under the worst failure. This page documents the mechanism end to end: the checkpoint artifact, the chunked execution loop that makes stopping safe, the trajectory repair performed on resume, the signal protocol that links SLURM to Python, and the relaunch planner that turns stored progress into new jobs. It builds on the job model described in [Launch Workflow and Run Validation](9-launch-workflow-and-run-validation) and the SLURM layer in [SLURM Integration and Signal Handling](11-slurm-integration-and-signal-handling).

Sources: [simulate.py](src/simulate.py#L16-L21), [slurm_job.sh](src/slurm_job.sh#L15-L17)

## Why Checkpointing Exists: Time Limits Are a Design Input

A task's simulation length scales with chain size (Rouse-like N²·² scaling), so a long protein can easily need more compute than one SLURM allocation provides. The launcher surfaces this at planning time: any task whose estimated cost exceeds `time_limit_days` triggers an explicit warning stating that it will "stop at the limit and continue at the next `./noodle launch`," including how many launches the longest task will need. The same warning covers shared jobs whose combined tasks overflow the limit, with the hint that a higher `max_jobs` splits the work finer. Checkpointing is what turns that forecast from a warning into a seamless continuation.

Sources: [launch_run.py](src/launch_run.py#L371-L376), [launch_run.py](src/launch_run.py#L393-L397), [runs.py](src/runs.py#L350-L367)

Three asynchronous stop requests can interrupt a job, each mapped to a human-readable reason:

| Signal | Source | Recorded reason | Delivery mechanism |
|---|---|---|---|
| `SIGUSR1` | SLURM, 10 min before time limit | `time limit` | `#SBATCH --signal=B:USR1@600` |
| `SIGTERM` | `scancel` via `./noodle cancel` | `cancelled` | signal to the Python process |
| `SIGINT` | Ctrl-C (local runs) | `Ctrl-C` | terminal / launcher |

Sources: [simulate.py](src/simulate.py#L58-L66), [slurm_job.sh](src/slurm_job.sh#L15-L17), [cancel_run.py](src/cancel_run.py#L43-L50)

## The Checkpoint Artifact: Atomic Full-State Snapshots

A checkpoint is a complete HOOMD state — positions and velocities in **double precision** — written as a GSD file at `checkpoints/task_0001.gsd`. The save is crash-safe by construction: the GSD writer targets a `.tmp` sibling first, and only after the write completes does `os.replace` atomically move it into place. A task killed mid-save therefore always leaves the previous checkpoint intact, never a truncated file. This is why a checkpoint can be saved every ten minutes with no lock or recovery metadata: the filesystem rename is the transaction.

> [!TIP]
> The atomic-rename pattern (`tmp` + `os.replace`) is used for *every* mutable file in a run folder — checkpoints, job CSVs (`write_csv` in runs.py), trajectory truncations. Combined with the single-writer protocol (`jobs/job_0007.csv` is written only by job 7 after submission), it eliminates read-tear between concurrent `./noodle` commands and running jobs without any locking layer.

Checkpoints are transient by design: on completion the file is unlinked, so `checkpoints/` holds state only for unfinished work — its mere existence is the resume signal (see the relaunch planner below).

Sources: [simulate.py](src/simulate.py#L219-L227), [simulate.py](src/simulate.py#L343-L350), [runs.py](src/runs.py#L246-L247), [runs.py](src/runs.py#L212-L233)

## Chunked Execution: Cooperating with HOOMD's Run Loop

HOOMD cannot be interrupted in the middle of `sim.run(n)` — a signal arriving there is only queued by Python. The simulation therefore advances in **chunks of roughly 60 seconds** (`CHUNK_SECONDS = 60`), and the signal handler merely records the stop request; the actual stop happens at a chunk boundary, where the task saves a checkpoint and exits cleanly. The worst-case stop latency is thus one chunk (~1 minute), not one time limit.

The chunk size is self-tuning: the first chunk is 1000 steps; after each full chunk the next is sized to the measured speed so it takes about `CHUNK_SECONDS`. This keeps the check-the-clock / check-the-stop-flags overhead negligible regardless of whether a core does 0.5 or 2 million residue-steps per second.

Between chunks, progress reporting and checkpointing share one cadence: an early report after 60 seconds (so speed appears immediately), then every `REPORT_EVERY_MINUTES = 10` the writer is flushed, a checkpoint saved, and the job CSV updated with step, phase, measured `steps_per_second`, and accumulated `run_time_s` — the fields that [Status Monitoring and Time Estimates](13-status-monitoring-and-time-estimates) reads.

```mermaid
sequenceDiagram
    participant SLURM as SLURM / scancel / Ctrl-C
    participant Handler as request_stop()
    participant Loop as chunk loop
    SLURM->>Handler: signal arrives (mid sim.run)
    Handler->>Handler: append reason to stop_requests
    Note over Loop: current chunk (≤ ~60 s) runs to completion
    Loop->>Loop: check stop_requests between chunks
    alt stop requested
        Loop->>Loop: save_checkpoint (tmp → os.replace)
        Loop->>Loop: job CSV: status="stopped", stop_reason, step
        Loop->>SLURM: exit code 3
    else not requested
        Loop->>Loop: every 10 min: flush + checkpoint + CSV update
    end
```

Sources: [simulate.py](src/simulate.py#L50-L55), [simulate.py](src/simulate.py#L299-L331), [simulate.py](src/simulate.py#L333-L341)

## Resuming a Task: State Restoration and Trajectory Repair

`run_task` branches on checkpoint existence. If `checkpoints/task_0001.gsd` is present, the simulation state is rebuilt with `sim.create_state_from_gsd` and the printout announces the resume step. The subtle part is the **trajectory**: frames written after the checkpoint step describe evolution that is about to be recomputed, so they must be removed before the writer resumes appending.

`drop_frames_after` performs this repair with the low-level `gsd.fl` module, copying chunks frame by frame into a `.tmp` file up to (and including) the checkpoint's step, then atomically replacing the original. Preserving `application`, `schema`, and `schema_version` means the rewritten file is byte-compatible with what HOOMD wrote, and the writer — opened in append mode (`mode="ab"`) — continues appending seamlessly.

> [!TIP]
> Frame alignment across resumes is guaranteed by the writer trigger, not by resume logic: `hoomd.trigger.Periodic(save_every, phase=equilibration % save_every)` fires at absolute timesteps counted from step 0 of the simulation. Because the restored checkpoint restores `sim.timestep`, a resumed task lands back on exactly the same frame grid — no duplicate, skipped, or off-grid frames even after many interruptions.

The no-checkpoint branch is equally defensive: a fresh start from the generated snapshot, and any leftover trajectory from an attempt that died before its first checkpoint is deleted — preventing a future resume from appending frames with mismatched history.

Sources: [simulate.py](src/simulate.py#L270-L285), [simulate.py](src/simulate.py#L230-L248), [simulate.py](src/simulate.py#L277-L279)

## The Stop Protocol: Exit Codes and Escalation

When a task stops short of its total step count, it records `status="stopped"` with the first received `stop_reason`, and `run_job` returns immediately — remaining tasks of that job are left for the next launch. The job process then exits with the reserved code `STOPPED_EXIT_CODE = 3`, which the local (non-SLURM) launcher treats as "stop everything gracefully" rather than an error. `SIGTERM` from `./noodle cancel` flows through the identical path: running tasks checkpoint within roughly a minute, and the command's confirmation message points you to `noodle status` then `noodle launch` to continue.

A **second Ctrl-C escalates**: the handler raises `KeyboardInterrupt` immediately, skipping the clean path. The task row is then marked `stopped` with reason "Ctrl-C twice (resumes from the last checkpoint)" — the trade-off being that you resume from the last periodic checkpoint, at most ten minutes stale, instead of the current instant.

Sources: [simulate.py](src/simulate.py#L70-L76), [simulate.py](src/simulate.py#L387-L393), [simulate.py](src/simulate.py#L408-L416), [launch_run.py](src/launch_run.py#L592-L603), [cancel_run.py](src/cancel_run.py#L49-L50)

## Job-Level Failure Isolation

Interruption stops the whole job, but a Python exception stops only one task. `run_job` wraps each task so a crash prints the full traceback into the job's `.out` file, records `status="failed"` plus a one-line `error` in the job CSV, and continues with the job's next task. A failure in the post-hoc trajectory analysis is recorded separately (`analysis_error`) without tainting the simulation result — `./noodle analyze` retries it later. This separation means one malformed sequence or a transient GPU error never blocks its job siblings.

Sources: [simulate.py](src/simulate.py#L394-L399), [simulate.py](src/simulate.py#L400-L405), [runs.py](src/runs.py#L271-L276)

## The Resume Loop: plan_relaunch and Job Regrouping

Resume is not a flag — it is a full re-plan. On every `./noodle launch` of an existing run, `plan_relaunch` classifies each task from its newest job-file row plus the live SLURM queue:

| Classification | Criterion | Action |
|---|---|---|
| done | `status == "completed"` | skipped |
| in the queue | its job's SLURM id is still queued/running | left alone |
| failed | `status == "failed"`, not queued | restarted **only after explicit confirmation**, errors shown first |
| to start | everything else | new job; resumes from checkpoint if one exists |

The planner explicitly counts how many "to start" tasks have a checkpoint file — printed as "N resume from a checkpoint, M from the beginning" — making the resume state visible before anything is submitted.

New job files are then written with fresh numbering, and the task's prior progress is **carried over** into the new row: `step`, `total_steps`, `steps_per_second`, `run_time_s`, `attempts`, `host`, `started_at`, and `last_update`; status resets to `submitted`. Under the versioned-row model, a task's current state is its row in the newest job file listing it — older rows become history — so nothing is ever mutated in place. Notably, `run_time_s` accumulation crosses resume boundaries: `run_task` seeds its session stopwatch with `previous_run_time` from the carried-over field, so core-hour accounting stays continuous across any number of interruptions.

```mermaid
flowchart TD
    A[noodle launch] --> B{tasks.csv exists?}
    B -- no --> C[first launch: plan, freeze, start all]
    B -- yes --> D[plan_relaunch]
    D --> E{any tasks to start?}
    E -- no --> F[nothing to do]
    E -- yes --> G[task_work: remaining residues × steps per task]
    G --> H[group_into_jobs by remaining work]
    H --> I[write_jobs: new job files, progress carried over]
    I --> J{SLURM available?}
    J -- yes --> K[sbatch job array, record submitted.csv]
    J -- no --> L[run jobs locally, honor exit code 3]
    K --> M[running jobs checkpoint every 10 min]
    L --> M
    M --> N[time limit / cancel / Ctrl-C]
    N --> O[checkpoint + status stopped + exit 3]
    O --> A
```

Regrouping is driven by `task_work` — residues × remaining steps, computed from the carried-over `step` — so a half-finished long protein is scheduled by *what is left*, not what it originally was. Because the grouping depends only on task definitions and recorded progress, it is fully deterministic: the same unfinished set always yields the same jobs, independent of machine speed.

Sources: [launch_run.py](src/launch_run.py#L491-L531), [launch_run.py](src/runs.py#L296-L303), [launch_run.py](src/launch_run.py#L472-L488), [launch_run.py](src/launch_run.py#L416-L450), [launch_run.py](src/launch_run.py#L636-L654), [simulate.py](src/simulate.py#L301-L303)

## Detecting Silently Interrupted Jobs

A checkpoint-based design has a blind spot: a job killed hard (node failure, `SIGKILL`, OOM) never writes its `stopped` row — its CSV still says `running`. `status.py` closes this gap by cross-checking the job file against reality: on a cluster, a `running` task whose SLURM job is no longer in the queue is reported as `stopped`; locally, a task silent for more than `STALE_HOURS = 0.5` (three missed reports of a running task) is likewise reported as stopped. Tasks that self-stopped are flagged yellow and grouped with the action hint "noodle launch starts them." The relaunch planner needs no special handling for these — a dead job's rows simply fall into the "to start" bucket — but the distinction matters for operators reading [Status Monitoring and Time Estimates](13-status-monitoring-and-time-estimates).

Sources: [status.py](src/status.py#L30-L33), [status.py](src/status.py#L42-L78), [status.py](src/status.py#L183-L186)

## Failure Semantics: What Is Never Lost

The end-to-end guarantee, per scenario:

| Scenario | Stop path | Work lost | Resume point |
|---|---|---|---|
| SLURM time limit | `SIGUSR1` 10 min early → checkpoint at limit | 0 | exactly the limit step |
| `./noodle cancel` (`SIGTERM`) | checkpoint after current chunk (~1 min) | 0 | current step |
| Single Ctrl-C | checkpoint after current chunk | 0 | current step |
| Second Ctrl-C | immediate `KeyboardInterrupt` | ≤ 10 min (last periodic checkpoint) | last report step |
| Node crash / OOM / `SIGKILL` | no clean stop | ≤ 10 min | last periodic checkpoint |
| Killed *during* checkpoint save | atomic rename | 0 (previous checkpoint intact) | last periodic checkpoint |
| Task raises an exception | recorded `failed`, job continues | only that task's current attempt | from scratch (or checkpoint) on confirmed relaunch |

The ten-minute worst case is a direct consequence of the checkpoint cadence doubling as the report cadence — a deliberate coupling: any accounting interval you are willing to print is an interval you can afford to recompute.

Sources: [simulate.py](src/simulate.py#L318-L329), [simulate.py](src/simulate.py#L70-L76), [launch_run.py](src/launch_run.py#L521-L531)

## Putting It Together

Checkpointing and resume in noodle-md compose four independent mechanisms into one guarantee: **atomic** state files (POSIX rename), **cooperative** stopping (chunk boundaries around an uninterruptible C loop), **append-only bookkeeping** (versioned job rows with carried-over progress), and **re-planning instead of resuming** (every launch rebuilds jobs from remaining work). Each layer alone would be fragile; together they make `./noodle launch` idempotent — safe to re-run at any time, on any subset of live or dead jobs, on a cluster or a laptop.

To go deeper: the file layout these mechanisms rely on is specified in [Run Folder File Protocol](16-run-folder-file-protocol), the queue visibility they feed is covered in [Status Monitoring and Time Estimates](13-status-monitoring-and-time-estimates), and the signal delivery mechanics belong to [SLURM Integration and Signal Handling](11-slurm-integration-and-signal-handling). For how jobs are formed in the first place, see [Job Grouping and Load Balancing](10-job-grouping-and-load-balancing).
