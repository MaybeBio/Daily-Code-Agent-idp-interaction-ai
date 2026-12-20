

This page explains how `./noodle launch` turns a run's task list into SLURM jobs of approximately equal work: the work metric that makes grouping deterministic, the greedy grouping algorithm, the `max_jobs` / `max_running` / `time_limit_days` knobs that shape throughput, and how jobs are re-grouped on relaunch as checkpoints drain work from unfinished tasks. It assumes you have read [Launch Workflow and Run Validation](9-launch-workflow-and-run-validation).

## The Task → Job Hierarchy

The pipeline rests on a two-level unit model, defined once in `runs.py` and reused everywhere. A **task** is one simulation: one protein × one physics set × one replicate, carrying its own 16-bit random seed so replicates are truly independent (`plan_tasks` builds one row per such combination in `tasks.csv`). A **job** is what the cluster actually schedules: one element of a SLURM job array, pinned to a single CPU core, executing its assigned tasks strictly one after another until the queue is exhausted.

```mermaid
graph TB
    subgraph "noodle launch"
        T["tasks.csv<br/>1 row = 1 task<br/>protein × physics × replicate"]
        G["group_into_jobs()<br/>sort by work, cut into ≤ max_jobs groups"]
        J["jobs/job_00NN.csv<br/>1 file = 1 job = ordered task queue"]
    end
    subgraph "SLURM"
        A["sbatch --array=...<br/>1 array element = 1 job"]
        C["1 CPU core<br/>cpus-per-task=1"]
    end
    S["simulate.py<br/>runs its tasks sequentially,<br/>updates its job file as it goes"]
    T --> G --> J --> A --> C --> S
```

The one-core-per-job contract is enforced on both sides of the boundary. `slurm_job.sh` requests `--nodes=1 --ntasks=1 --cpus-per-task=1` and pins `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`, because HOOMD's CPU build uses one core and — crucially — *a run gets its throughput from many jobs side by side, not from threads*. This is the design premise that makes the load balancer simple: since every job consumes exactly one core, balancing jobs balances cores.

Each job's task queue lives in `jobs/job_00NN.csv`, written by `launch_run.py` just before submission and updated only by `simulate.py` (the running job) from then on. This single-writer-per-file protocol is what lets `./noodle status` merge per-job progress into `log.csv` without racing the cluster.

Sources: [runs.py](/src/runs.py#L1-L26), [launch_run.py](/src/launch_run.py#L222-L255), [slurm_job.sh](/src/slurm_job.sh#L12-L22), [runs.py](/src/runs.py#L250-L303)

## The Work Metric: Deterministic Residue-Steps

Grouping quality depends entirely on the work metric, and here it is deliberately *not* wall-clock time. `task_work()` defines the remaining work of a task as:

```
work = chains × N × (total_steps − steps_done)
```

three quantities known exactly from the task's identity and its checkpoint, never from measurements. `N` is the sequence length stored in `tasks.csv`; `chains` comes from `brush_size()`, which returns 1 for bulk geometries and a square number of chains for brushes (widening the lattice if the box would fall below twice the force cutoff); the step counts come from `run_lengths()`.

The step counts are where the physics enters the load balancer. Unless a physics set overrides them, equilibration and production steps both scale as `multiplier × N^2.2 / dt` — Rouse scaling for a chain with excluded volume, i.e. steps grow with the chain's relaxation time. Combined with the linear-in-N particle count of the work metric, a brush task's total work grows as ~N^3.2 (which is why `max_residues` exists to cap brush costs). For the balancer this means one extra residue matters far more at the long end of the distribution — precisely the region the algorithm treats most carefully.

Why refuse speed estimates here? Measured core speeds vary by ~2× across cluster nodes and are only known *after* tasks run. Grouping that depended on them would not be reproducible, and regrouping on relaunch would shuffle tasks unpredictably. The code states the invariant explicitly: "The grouping depends only on the tasks (their chain length and physics set), never on speed estimates." Speed measurements still exist in the system (`measured_speeds`, `step_time`) but belong exclusively to the time-estimation layer covered in [Status Monitoring and Time Estimates](13-status-monitoring-and-time-estimates).

Sources: [launch_run.py](/src/launch_run.py#L416-L421), [runs.py](/src/runs.py#L350-L367), [runs.py](/src/runs.py#L329-L347), [launch_run.py](/src/launch_run.py#L13-L20), [runs.py](/src/runs.py#L370-L402)

## The Greedy Grouping Algorithm

`group_into_jobs()` receives `{task_id: work}` and a `max_jobs` cap and returns a list of task-id lists. The algorithm is longest-processing-time-first (LPT) bin packing against a *receding share target*:

```mermaid
flowchart TD
    A["Sort tasks by work,<br/>descending (tie-break: task id)"] --> B{"#tasks ≤ max_jobs<br/>or max_jobs = 0?"}
    B -- "yes" --> C["One task per job"]
    B -- "no" --> D["share = work left / jobs left"]
    D --> E["Start a job with the<br/>largest remaining task"]
    E --> F{"Does at least half the<br/>next task fit the share?"}
    F -- "yes" --> G["Append it, update totals"]
    G --> F
    F -- "no" --> H{"Is this the last<br/>available job?"}
    H -- "no" --> D
    H -- "yes" --> I["Last job takes<br/>everything remaining"]
    I --> J["Done"]
```

Three rules define the behavior. First, the trivial case: with `max_jobs` unset (defaults to 1000), `max_jobs = 0`, or fewer tasks than the cap, every task gets its own job — maximum parallelism, zero packing needed. Second, the share recursion: `share = left / (max_jobs − len(groups))` recomputes after every job closes, so jobs opened late see a fair fraction of whatever work remains. Third, the **half-fit condition**: a task joins the current job only while `total + next_work/2 ≤ share` — i.e. only if at least half of it still fits. This bounds each job's overshoot by half the work of the last task it admitted, and since tasks arrive in descending order, that last task is the smallest in the job. The final job on offer is exempt: it takes whatever is left, guaranteeing no task is orphaned.

A worked example makes the balance visible. Nine bulk tasks (chains = 1) with work in units of residue-steps, `max_jobs = 4`:

| Sorted task | Work (×10⁶) | Job | Reasoning at each step |
|---|---|---|---|
| t1 (longest protein) | 1000 | 1 | share 4000/4 = 1000; next (900): 1000 + 450 > 1000 → close |
| t2 | 900 | 2 | share 3000/3 = 1000; next (600): 900 + 300 > 1000 → close |
| t3 | 600 | 3 | share 2100/2 = 1050; t4 (500): 600 + 250 ≤ 1050 → join (total 1100); t5 (300): 1250 > 1050 → close |
| t4 | 500 | 3 | ↑ pooled with t3 |
| t5–t9 (shortest) | 300, 250, 200, 150, 100 | 4 | last available job takes the remainder = 1000 |

Result: four jobs of 1000 / 900 / 1100 / 1000 — a maximum deviation of 10% from the mean, with the two longest proteins isolated (they are the critical path) and the five shortest pooled into one queue. Since every job occupies one core, equal work means jobs finish at nearly the same time and no core idles while a straggler runs.

The sort's tie-breaker on `task_id` plus the fully deterministic work metric yields a reproducibility guarantee: "The same tasks always give the same jobs." Complexity is O(n log n) for the sort plus a single O(n) pass. Job numbering follows the sort order — `write_jobs()` assigns consecutive numbers to the groups, so the jobs holding the longest proteins get the lowest numbers and, in a SLURM array (whose elements are dispatched roughly in index order), start first. Starting the critical path first is what minimizes the wall-clock makespan under a `max_running` cap.

Sources: [launch_run.py](/src/launch_run.py#L424-L450), [launch_run.py](/src/launch_run.py#L472-L488), [launch_run.py](/src/launch_run.py#L17-L18), [launch_run.py](/src/launch_run.py#L453-L469)

## Tuning with Cluster Settings

Four settings in `run.yaml` govern orchestration (the "Cluster" block). They are the only settings that may still be changed after launch — the run's physics and task list are frozen — and they take effect from the next `./noodle launch`:

| Setting | Default | Meaning | Interaction with grouping |
|---|---|---|---|
| `max_jobs` | 1000 | Upper bound on jobs (= busy cores) the run may split into | 0 or ≥ #tasks → one job per task; below that, controls packing granularity |
| `time_limit_days` | 3 | Per-job SLURM wall-clock limit (decimals allowed) | Shared jobs whose summed work exceeds it stop at the limit and resume next launch |
| `max_running` | 0 | Max jobs running concurrently (0 = no cap) | Appended as `%N` to `sbatch --array`, throttling at the queue level |
| `extra_sbatch` | node constraint | Raw `sbatch` options passed through | Default constrains to same-speed CPU generations, keeping the one-core model uniform |

> [!TIP]
> `max_jobs` doubles as the resolution control for respecting `time_limit_days`. Before launching, the plan compares each *shared* job's summed work against the limit and warns: "a higher max_jobs splits the work finer." Conversely, a single task whose work exceeds the limit cannot be fixed by any setting — it will checkpoint and continue over multiple launches (the plan reports how many for the longest task).

Because grouping is by work, the planner can also predict throughput before anything is submitted: it converts each job's task costs into seconds at the rough `RESIDUE_STEPS_PER_SECOND` reference speed and runs `side_by_side()` — a greedy list-scheduling simulation that feeds jobs into `min(max_running, #jobs)` slots, each starting the moment a slot frees — to estimate the wall time until the whole run is done, queue wait excluded.

| Scenario | Behavior |
|---|---|
| Tasks ≤ `max_jobs` | One job per task; `describe_jobs` prints "one task per job" |
| `max_jobs = 0` | Same as above (documented as "no limit") |
| 0 < `max_jobs` < #tasks | LPT packing as described; longest proteins alone, shortest pooled |
| Shared job work > time limit | Warning at plan time; at runtime the job checkpoints at the limit and resumes next launch |
| Any task alone > time limit | Warning naming the task count and launches needed for the longest |

Sources: [run_template.yaml](/src/run_template.yaml#L43-L59), [launch_run.py](/src/launch_run.py#L88-L90), [launch_run.py](/src/launch_run.py#L320-L323), [launch_run.py](/src/launch_run.py#L366-L397), [runs.py](/src/runs.py#L421-L429), [runs.py](/src/runs.py#L45-L49)

## Submitting as SLURM Job Arrays

On a machine with `sbatch`, the new jobs are submitted as one or more SLURM job arrays by `submit_to_slurm()`. The translation from noodle job numbers to array elements must survive a cluster limit: `max_array_size()` queries `scontrol show config` for `MaxArraySize` (falling back to 1001), and the jobs are chunked so that each `sbatch` call's indices stay under it, using an offset such that **job number = offset + array index** — the same formula `slurm_job.sh` reverses when it resolves which job file to run. Contiguous job numbers are compacted by `compress()` into sbatch array syntax (`[1,2,3,7]` → `1-3,7`).

| Job numbers | Chunk (MaxArraySize = 1001) | sbatch call | SLURM ids recorded |
|---|---|---|---|
| 1–1000 | offset 0 | `--array=1-1000` | `1234_1` … `1234_1000` |
| 1001–1200 | offset 1000 | `--array=1-200` | `1235_1` … `1235_200` |

`max_running` is the load balancer's actuator on the cluster side: it is appended to the array spec as `%N`, which tells SLURM to run at most N elements of the array concurrently. Since each element is one core, `max_running` is a cap on the run's core footprint — the packing above decides *what* each core will do, the throttle decides *how many cores run at once*. The per-job `--time` limit is `time_limit_days` in minutes (minimum 1), `extra_sbatch` is spliced in verbatim, and each mapping of noodle job → SLURM id (`{7: '1234_7'}`) is appended to `jobs/submitted.csv` — the ledger that later lets `slurm_queue()` distinguish this run's queued jobs from anyone else's same-named jobs on a shared installation. After submission, the queue is polled once to confirm the jobs registered.

The non-cluster path is the same pipeline with the scheduler deleted: `run_jobs_here()` runs the same `simulate.py` processes one after another in the terminal, treating Ctrl-C exactly as a SLURM time limit — the running job checkpoints (exit code 3) and the next `./noodle launch` continues.

Sources: [launch_run.py](/src/launch_run.py#L541-L589), [launch_run.py](/src/launch_run.py#L535-L538), [runs.py](/src/runs.py#L443-L450), [slurm_job.sh](/src/slurm_job.sh#L1-L33), [runs.py](/src/runs.py#L306-L309), [runs.py](/src/runs.py#L467-L483), [launch_run.py](/src/launch_run.py#L592-L610)

## Regrouping on Relaunch: Checkpoint-Aware Balance

Every `./noodle launch` after the first re-derives the job structure from scratch, because the work distribution has changed: completed tasks have vanished, checkpoints have shrunk others. `plan_relaunch()` first partitions unfinished tasks into four buckets — **done**, **in the queue** (its job's SLURM id still appears in `slurm_queue`, via `submitted.csv`; these are left strictly alone), **failed** (restarted only with explicit confirmation, since they will likely fail again), and **to start**. Only the last bucket is regrouped.

> [!TIP]
> The regrouping is checkpoint-aware by construction: `work_left()` credits each task with its persisted progress (`state["step"]`), so `task_work` returns the *residue-steps still missing*, not the original total. A long protein that was stopped at 90% no longer dominates its share calculation — it may land in a pool instead of a private job — while the ordering guarantee ("longest first") still holds against the true remaining work.

The new groups are written as fresh job files, numbered after the run's existing jobs (`max(job_numbers) + 1`), and each task's history — attempts, accumulated run time, steps, host — is carried over into its new row, preserving the invariant that a task's current state is its row in the newest job file that lists it. Older job files are never rewritten; they become history. This is also why the balance remains stable across interruptions: grouping is a pure function of `(tasks, current progress)`, so repeated launches converge rather than thrash.

Sources: [launch_run.py](/src/launch_run.py#L492-L531), [launch_run.py](/src/launch_run.py#L613-L617), [launch_run.py](/src/launch_run.py#L636-L649), [runs.py](/src/runs.py#L21-L22), [runs.py](/src/runs.py#L283-L303)

## Where This Fits in the Pipeline

Job grouping is the hinge between run definition and cluster execution: upstream it consumes the validated, frozen task list from [Launch Workflow and Run Validation](9-launch-workflow-and-run-validation); downstream, the per-job stop signal on time limit and the resume mechanics are detailed in [SLURM Integration and Signal Handling](11-slurm-integration-and-signal-handling) and [Checkpointing and Resume](12-checkpointing-and-resume), while the measured-speed estimates that deliberately play no role in grouping are covered in [Status Monitoring and Time Estimates](13-status-monitoring-and-time-estimates).
