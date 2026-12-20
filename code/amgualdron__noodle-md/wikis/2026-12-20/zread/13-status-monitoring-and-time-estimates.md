

`noodle status` is the tool's window into running computations. It answers two questions for any run — *how far along is it?* and *how long until it finishes?* — without you having to inspect job files or query SLURM yourself. Every task is classified into one of five states (`done`, `running`, `waiting`, `stopped`, `failed`, plus `not launched`), the report is printed in color on screen, and the full per-task table is written to `log.csv` for spreadsheet analysis. This page explains how those states are resolved from raw data, how the "Time left" estimates are computed from speeds the run measures about itself, and what the numbers in the report do and do not guarantee.

Sources: [status.py](src/status.py#L1-L15), [REFERENCE.md](REFERENCE.md#L348-L353)

## Two Sources of Truth: Job Files and the SLURM Queue

The central design decision is that a task's current state is *derived, never stored centrally*. It comes from two places: **its row in the newest job file that lists it** (how far the task got, written by the job itself as it runs) and **the SLURM queue** (whether its job is waiting or running right now). This follows the repository's strict file-ownership protocol — `jobs/job_NNNN.csv` is written by `launch` once, and from then on *only by that job* — so the login node and compute nodes never overwrite each other. Status merges these sources read-only: it calls `task_states()` to collapse all job files into `{task_id: newest row}`, `read_submissions()` to map job numbers to SLURM ids from `jobs/submitted.csv`, and `slurm_queue()` to ask `squeue --array --name=<run>` for live job states. The queue lists every user's jobs with the run's name, but lookups are restricted to the SLURM ids recorded in this run's own `submitted.csv`, so another user's identically-named run never pollutes the report — important in shared group copies.

```mermaid
flowchart LR
    subgraph inputs["Inputs"]
        TF["jobs/job_NNNN.csv<br/>newest row per task"] -->|"task_states()"| ST["task_state()<br/>state · percent · silent"]
        SUB["jobs/submitted.csv<br/>job → SLURM id"] --> ST
        SQ["squeue --name=&lt;run&gt;<br/>live queue states"] --> ST
        TC["tasks.csv + physics.yaml"] --> ST
    end
    subgraph est["Speed estimates"]
        MS["measured_speeds()<br/>from job-file rows"] --> STL["step_time() / seconds_left()"]
        STL --> WT["waiting_time()<br/>job serialization<br/>× max_running slots"]
    end
    ST --> REP["build_report()"]
    WT --> REP
    REP --> OUT["colored screen report<br/>(≤10 tasks per group)"]
    REP --> LOG["log.csv<br/>(every task)"]
    REP --> REG["runs/runs.csv refresh"]
```

On a computer without SLURM, `slurm_queue()` returns `None` (it detects the missing `squeue` binary), and the whole state machine degrades gracefully to timestamp-based liveness — covered in the next section.

Sources: [runs.py](src/runs.py#L1-L26), [runs.py](src/runs.py#L296-L309), [runs.py](src/runs.py#L466-L483), [status.py](src/status.py#L329-L341), [REFERENCE.md](REFERENCE.md#L462-L488)

## How a Task Gets Its State

`task_state()` resolves one task from its job-file row, its SLURM job id, the queue snapshot, and a `job_active` hint (used only without SLURM). The logic is a **precedence chain**: terminal statuses win first, then absence of a row, then the ambiguity between `submitted` and `running` rows is resolved against the queue. A `completed` or `failed` row is trusted outright — SLURM state is irrelevant once a task has recorded its outcome. A task with no row anywhere is `not launched`. The interesting cases are the in-flight ones: a `submitted` row means the job has not reached the task yet, so it is `waiting` only if its job is actually in the queue (or active); otherwise the job ended before reaching it and the task is `stopped`. A `running` row is only believed if the task's job is still in the queue on a cluster, or if it reported recently on a personal machine.

| job-file `status` | SLURM job in queue? | shown as | interpretation |
|---|---|---|---|
| `completed` | — | done | 100%, analysed in-job |
| `failed` | — | failed | message in `error` column |
| *(no row)* | — | not launched | never assigned to a job |
| `submitted` | yes | waiting | job queued, or working through earlier tasks |
| `submitted` | no | stopped | job ended before reaching it |
| `stopped` | — | stopped | stopped itself (`stop_reason`: time limit, scancel, Ctrl-C) |
| `running` | yes | running | flagged `stuck?` if silent > 30 min |
| `running` | no | stopped | the job died without saying so |

<CgxTip>The "newest job file wins" rule is what makes retries and resumes safe: when `noodle launch` restarts a stopped task, it writes a *fresh row in a new job file* carrying over `attempts` and `run_time_s`, while the rows in older job files remain untouched history. `task_states()` iterates job numbers in ascending order and lets later files overwrite earlier ones — so state resolution and history preservation are the same mechanism.

Sources: [status.py](src/status.py#L42-L78), [REFERENCE.md](REFERENCE.md#L355-L367), [runs.py](src/runs.py#L296-L303), [REFERENCE.md](REFERENCE.md#L390-L396)

## Liveness and the "stuck?" Warning

A job-file row saying `running` proves nothing about the present — the job may have been killed mid-chunk. Status therefore treats the job file as a **heartbeat**: a running task updates its row at least once every 10 minutes (with one early report 60 seconds after start), so anything silent longer than `STALE_HOURS` = 0.5 h (three missed reports) is suspect. The detection mechanism differs by environment. On a cluster, a task stays `running` while its SLURM job is in the queue, but if it has not reported within 30 minutes the report flags it in yellow: *"no report for 20m: stuck?"* — typically a node doing I/O, a stalled filesystem, or a hung simulation. Without SLURM, liveness is *inferred purely from recency*: the row counts as running only if `last_update` is younger than `STALE_HOURS`, and a job is considered active if any of its tasks reported recently (the `active_jobs` set in `main()`), which lets `submitted` siblings of that job correctly show as `waiting`.

| environment | `running` believed if… | overdue signal | `submitted` becomes |
|---|---|---|---|
| with SLURM | job id in `squeue` output | `silent` flag → "stuck?" | waiting (job in queue) |
| without SLURM | `last_update` < 30 min old | silently reclassified `stopped` | waiting (a sibling task is active) |

Sources: [status.py](src/status.py#L28-L35), [status.py](src/status.py#L70-L78), [status.py](src/status.py#L333-L335), [simulate.py](src/simulate.py#L50-L55), [simulate.py](src/simulate.py#L318-L329), [REFERENCE.md](REFERENCE.md#L366-L367)

## Anatomy of the Report

Invoke it three ways: `noodle status` inside a run folder (or naming it by name, number, or path), or with no run at all — then `list_all_runs()` refreshes every run's registry row and prints the one-line-per-run overview (`#`, name, "X of Y done", description). Inside a run, `build_report()` assembles four layers. The **summary header** shows the run name, description, elapsed wall time (either "X since launch" or, when finished, "took X" from launch to the last `completed_at`), and a 30-character progress bar of `█` done, `▓` running, `░` remaining, followed by colored per-state counts. If the run mixes physics sets, a **per-physics table** repeats the counts per set (done shown as done/total). Then come **task groups**, one heading per non-empty state in urgency order — `failed, stopped, running, waiting, not launched, done` — each listing at most `SHOW_ON_SCREEN` = 10 lines on screen (all tasks are always in `log.csv`), with a "… and N more" dimmed tail. Finally, a **next-step line** tells you exactly what command to run: `noodle analyze` when all done, `noodle launch <name> resumes/stops…` for stopped or unlaunched tasks, a reminder to fix errors before relaunching, or "Nothing to do: check back later."

| report section | content | source lines |
|---|---|---|
| Summary | name, description, elapsed/launch timestamps, progress bar, per-state counts | [status.py](src/status.py#L161-L175) |
| Time left | "until done" + "computing in all" estimates (next sections) | [status.py](src/status.py#L177-L195) |
| Per-physics table | counts per physics set, only when > 1 set | [status.py](src/status.py#L197-L208) |
| Failed | grouped by error message, biggest group first, task ids compressed `1-3,7` with job numbers | [status.py](src/status.py#L210-L223) |
| Stopped | percent reached, run time, `stop_reason`, estimated time still needed | [status.py](src/status.py#L225-L231) |
| Running | phase, percent, time so far, time left, stuck warning | [status.py](src/status.py#L233-L247) |
| Waiting / not launched | counts, plus how many waiting tasks will resume from a checkpoint | [status.py](src/status.py#L249-L255) |
| Done | fastest→slowest run times with chain lengths, total; individual lines only for small runs (≤ 20 tasks) | [status.py](src/status.py#L257-L267) |
| Next step | the suggested command | [status.py](src/status.py#L269-L283) |

The failure grouping embodies a debugging philosophy: one root cause typically fails many tasks, so errors are deduplicated and ranked by count, with full tracebacks pointed to `jobs/job_<number>.out`. Colors are ANSI codes applied only when stdout is a tty and `NO_COLOR` is unset — the same builder produces plain text for `log.csv`-style output.

Sources: [status.py](src/status.py#L109-L150), [status.py](src/status.py#L153-L284), [status.py](src/status.py#L319-L347), [runs.py](src/runs.py#L135-L152), [runs.py](src/runs.py#L155-L169), [REFERENCE.md](REFERENCE.md#L369-L388)

## Where the Speed Numbers Come From

All time estimates rest on speeds the run **measured about itself** — there are no benchmarks per machine or hand-tuned tables. Every running task writes `steps_per_second` into its job-file row at each report (first at 60 s, then every 10 minutes), and every completed task leaves behind its authoritative average: `run_time_s / total_steps`, accumulated across all attempts. `measured_speeds()` collects these as tuples of *(physics set, particles, seconds per step)*, where **particles = chains × N** — a brush task of 100 × 50 residues is treated as 5000 particles, making single-chain and brush measurements comparable on one axis. Before any task has reported (roughly a minute after the first launch), `speeds` is empty and the report honestly says: *"Time left not known yet: each task measures its speed a minute after it starts."*

Sources: [runs.py](src/runs.py#L370-L384), [simulate.py](src/simulate.py#L318-L329), [simulate.py](src/simulate.py#L301-L303), [REFERENCE.md](REFERENCE.md#L372-L374)

## From Speeds to Seconds: `step_time` and `seconds_left`

Per-task estimates flow down a **three-rung ladder**, always using the most specific measurement available. Rung one: if the task has its own measured `steps_per_second`, its remaining time is simply remaining steps divided by it. Rung two: otherwise, the estimate is extrapolated from the run's other measurements via `step_time()` — because a simulation step's cost is well modeled as a *fixed overhead plus time per particle*, a straight line is fitted through the (particles, s/step) points and read at the task's size. The fit prefers measurements of the *same physics set* (whose force field and geometry differ) whenever at least two distinct sizes were measured for it, and falls back to all of the run's speeds otherwise. Rung three: with no measurements at all, `seconds_left` returns `None` and no estimate is shown (only the launch plan uses the rough built-in constant `RESIDUE_STEPS_PER_SECOND` = 1.0e6 residue-steps/s as a fallback). The remaining step count comes from the task's `total_steps − step` when a row exists, or from the Rouse-scaling formula `multiplier × N^2.2 / dt` when it does not (the same `run_lengths()` used by the simulator — see [Run Length Scaling and Statistics](8-run-length-scaling-and-statistics)).

```mermaid
flowchart TD
    A["simulate.py: steps_per_second + run_time_s<br/>written 60 s after start, then every 10 min"] --> B["measured_speeds()<br/>(physics set, chains × N, s/step)"]
    B --> Q1{"task has its own<br/>steps_per_second?"}
    Q1 -->|yes| D1["remaining steps ÷ own speed"]
    Q1 -->|no| Q2{"≥ 2 distinct particle sizes<br/>measured in this run?"}
    Q2 -->|yes| D2["linear fit: intercept + slope × particles<br/>(same physics set preferred)"]
    Q2 -->|no| D3["closest measured task,<br/>scaled up by size, never down"]
    D1 --> E["add_time_left(): per-task seconds"]
    D2 --> E
    D3 --> E
    E --> F["waiting_time():<br/>serialize within each job,<br/>run jobs side by side"]
    F --> G["'until done' + 'computing in all'"]
```

| rung | data used | accuracy character |
|---|---|---|
| own speed | this task's latest `steps_per_second` | best: same machine, same chain |
| linear fit | ≥ 2 sizes, same physics set if possible | good: captures overhead + scaling trend |
| nearest scaled | 1 measurement | rough: assumes cost scales with size, never cheaper |
| none | — | no estimate shown ("not known yet") |

<CgxTip>`step_time()` has two defensive floors worth knowing when reading estimates skeptically: the fitted line is clamped to never predict below the *fastest measured step per particle* (guarding against a degenerate fit), and the single-measurement fallback multiplies the nearest task's time by `max(1, particles/size)` — estimates can grow with size but are never allowed to shrink below the reference measurement. This keeps estimates conservative rather than optimistic.

Sources: [runs.py](src/runs.py#L387-L402), [runs.py](src/runs.py#L405-L418), [runs.py](src/runs.py#L45-L49), [runs.py](src/runs.py#L350-L367), [REFERENCE.md](REFERENCE.md#L372-L377)

## The Two Time Figures

When estimates exist, the report prints two deliberately different numbers. **"Until done"** answers *when can I run the analysis?*: `waiting_time()` sums the remaining seconds of the `running` and `waiting` tasks per job (a job executes its tasks one after another — see [Job Grouping and Load Balancing](10-job-grouping-and-load-balancing)), then asks `side_by_side()` how long those jobs need when at most `max_running` of them run in parallel (greedy assignment to the least-loaded slot; the answer is the makespan, i.e., the slowest slot's total; without SLURM everything is serialized, one job at a time). Queue wait is *excluded* — the report notes "plus any wait in the SLURM queue" on a cluster, since that depends on the shared scheduler, not the run. If any running/waiting task lacks an estimate, the figure is withheld entirely rather than shown partial. **"Computing in all"** answers *how much work is left?*: the sum of remaining seconds over *every* unfinished task, including `stopped` and `not launched` ones — effectively the core-hours still to spend, annotated with "M stopped or not launched: noodle launch starts them" when relaunching is the blocker.

| figure | tasks included | models parallelism? | includes queue wait? | withheld when… |
|---|---|---|---|---|
| **until done** | running + waiting | yes: `max_running` slots, serialization within jobs | no (stated separately) | any included task lacks an estimate |
| **computing in all** | all unfinished (incl. stopped, not launched) | no: raw sum | no | no speed measured at all |

Sources: [status.py](src/status.py#L81-L105), [status.py](src/status.py#L177-L195), [runs.py](src/runs.py#L421-L429), [runs.py](src/runs.py#L461-L463), [REFERENCE.md](REFERENCE.md#L379-L384)

## Outputs: `log.csv` and the Registry

Beyond the screen, status produces two durable artifacts. **`log.csv`** mirrors the report for *every* task — one row with 20 columns: identity (`task_id`, `sequence_name`, `physics`, `replicate`, `N`), the resolved `state` and `percent`, live progress (`phase`, `job`, `slurm_job`, `steps_per_second`, `run_time_h`, `time_left_h`), and forensics (`attempts`, `host`, `started_at`, `last_update`, `completed_at`, `stop_reason`, `error`). The file is meant for sorting and filtering in a spreadsheet — for example, finding the slowest tasks by `run_time_h`, or all tasks that ever retried by `attempts > 1`. Like every table in the repository, it is written atomically (temporary file, then `os.replace`), so a reader never sees a half-written file even while jobs update their own job files concurrently. **`runs/runs.csv`** is refreshed via `refresh_registry()`: done/failed/analysed counts, cumulative `core_hours`, `trajectories_gb`, `finished` timestamp (only when all tasks completed), and `last_checked` — which is what keeps the no-argument `noodle status` overview accurate. Note the ownership rule: `runs.csv` is written only by `noodle` commands, never by cluster jobs.

Sources: [status.py](src/status.py#L288-L307), [status.py](src/status.py#L344-L347), [runs.py](src/runs.py#L95-L116), [runs.py](src/runs.py#L212-L233), [REFERENCE.md](REFERENCE.md#L514-L518), [REFERENCE.md](REFERENCE.md#L548-L557)

## Reading the Report as a Diagnostic Tool

Each state group doubles as a triage checklist, and the details lines encode the *cause* of every anomaly. Failed tasks: grouped by error with the most common cause first, plus the exact job numbers whose `.out` files hold the tracebacks — fix once, retry many. Stopped tasks: percent reached, accumulated run time, and the `stop_reason` (`time limit`, `cancelled`, `Ctrl-C`) tell you whether they stopped cleanly at a checkpoint or never started; the "needs ~X more" suffix hints whether relaunching will finish them or hit the limit again (see [Checkpointing and Resume](12-checkpointing-and-resume)). Running tasks going silent produce the yellow "stuck?" flag. Waiting tasks announce how many will resume from a checkpoint versus start fresh. The done group reports the fastest→slowest spread annotated with chain lengths — a quick sanity check that run time grows with N as the physics predicts.

| symptom in report | meaning | typical action |
|---|---|---|
| N × same error, listed first | shared root cause, most common | read `job_<n>.out`, fix, `noodle launch` retries |
| stopped at X% `(time limit)` | task outgrew its walltime | relaunch: resumes from checkpoint, possibly needs several launches |
| running, "no report for 1h 20m: stuck?" | in queue but silent ≥ 3 missed heartbeats | inspect the node / job output |
| "not launched" present | tasks never assigned a job | `noodle launch <name>` starts them |
| counts per physics set uneven | one set's tasks systematically failing/slow | compare speeds across sets in `log.csv` |

Sources: [status.py](src/status.py#L210-L267), [runs.py](src/runs.py#L443-L450), [REFERENCE.md](REFERENCE.md#L390-L396)

## What the Estimates Do Not Cover

Three boundaries keep the numbers honest. First, **SLURM queue wait is never predicted** — "until done" measures only compute time once jobs run, and the report says so explicitly on clusters. Second, estimates assume **uniform hardware per measurement**: the linear fit is only as good as the assumption that all cores step at similar rates, which is why new runs get an `extra_sbatch` node constraint by default — it keeps jobs off slower node generations, making per-step times uniform and the fit reliable. Third, nothing is shown until the first heartbeat: a freshly launched run reports "not known yet" for about a minute. When you need an estimate *before* any task has ever run, the launch plan provides one — computed from the same work model but the rough built-in core speed instead of measured data (see [Launch Workflow and Run Validation](9-launch-workflow-and-run-validation)).

Sources: [status.py](src/status.py#L177-L195), [REFERENCE.md](REFERENCE.md#L308-L314), [REFERENCE.md](REFERENCE.md#L384-L388)

## Tuning Constants

All monitoring cadences are compile-time constants, chosen so defaults need no configuration: tasks report early enough for estimates to appear within a minute, yet write to the shared filesystem rarely enough to stay cheap.

| constant | value | effect |
|---|---|---|
| `SHOW_ON_SCREEN` | 10 | max task lines per state group on screen (all go to `log.csv`) |
| `LIST_DONE_UP_TO` | 20 | runs this small also list every finished task individually |
| `STALE_HOURS` | 0.5 | silence longer than this flags "stuck?" or reclassifies as stopped |
| `FIRST_REPORT_SECONDS` | 60 | first job-file update, so speed estimates appear fast |
| `REPORT_EVERY_MINUTES` | 10 | heartbeat + checkpoint cadence while running |

Sources: [status.py](src/status.py#L28-L35), [simulate.py](src/simulate.py#L50-L55)

## Where to Go Next

Status is the read-only observer of everything the other pages describe: the job structure it reports on is built by [Job Grouping and Load Balancing](10-job-grouping-and-load-balancing), the queue interaction and stop signals it interprets come from [SLURM Integration and Signal Handling](11-slurm-integration-and-signal-handling), the checkpoints behind "will resume from a checkpoint" are covered in [Checkpointing and Resume](12-checkpointing-and-resume), and the file-ownership rules that make concurrent reads safe are detailed in [Run Folder File Protocol](16-run-folder-file-protocol). Once the report says "All tasks are done", continue with [Observables and Block Errors](14-observables-and-block-errors) to see what `noodle analyze` extracts; the command surface of `noodle status` itself is summarized in [Command Reference](4-command-reference).