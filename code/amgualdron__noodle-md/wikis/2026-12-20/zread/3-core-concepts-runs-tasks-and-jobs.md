

Every noodle-md workflow is built from three words: **run**, **task**, and **job**. Understanding how they relate — and how each one maps to a concrete thing (a folder, a row in a CSV, a SLURM array element) — is the key to using the tool confidently. This page explains each concept from first principles, then shows how they connect: how one run unfolds into tasks, how tasks are grouped into jobs, who is allowed to write each file, and how a task's state is tracked across restarts.

## Three Words That Name Everything

The README states the vocabulary plainly: a **run** is one study in its own folder — a list of proteins plus the conditions to simulate them in — and every run gets a number you can type instead of its name. A **task** is one single simulation: one protein (or one brush of it) under one set of conditions. A **job** is one computer core on the cluster working through one or more tasks, one after another. The source code's shared helper module repeats these exact definitions, so the words mean the same thing everywhere in the codebase.

Sources: [README.md](README.md#L73-L75), [runs.py](src/runs.py#L1-L5)

| Concept | What it is physically | Created by | Scale | Example |
|---|---|---|---|---|
| **Run** | A folder under `runs/` plus a row in `runs/runs.csv` | `noodle new` (you) | One per study | `my_first_run`, number 1 |
| **Task** | One row in `tasks.csv` (protein × physics × replicate) | `noodle launch`, first launch only | Thousands per run | Protein A, free in water, copy 2 |
| **Job** | One SLURM array element = one CPU core | `noodle launch`, every launch | At most `max_jobs` per run | Job 7 runs proteins A, B, C |

The relationship is a hierarchy with a twist: a run *contains* tasks, but a job *processes* tasks rather than containing them — grouping happens at launch time and can change between launches.

```mermaid
flowchart TD
    subgraph Registry["runs/runs.csv — the registry"]
        REG["#1 my_first_run · #2 wall_study · …"]
    end
    subgraph Folder["Run folder: runs/my_first_run/"]
        Y["run.yaml<br>(your settings, the only file you edit)"] -->|"noodle launch<br>(first time, once)"| T["tasks.csv<br>one row per task:<br>protein × physics × replicate"]
        Y --> P["physics.yaml<br>the physics sets, frozen"]
        T -->|"grouped by chain length"| J["jobs/job_0001.csv …<br>one file per job"]
    end
    REG -.->|"name or number<br>selects the run"| Folder
    J -->|"one SLURM array element<br>= one CPU core"| S["simulate.py works through<br>its tasks one after another"]
```

Sources: [README.md](README.md#L73-L75), [runs.py](src/runs.py#L7-L19)

One protein usually produces several tasks: simulating it under two conditions makes two tasks; simulating it three times under the same conditions — to shrink the error bars — makes three tasks. The arithmetic multiplies quickly: 100 proteins × 2 conditions × 3 copies = 600 tasks. This multiplication is exactly what `plan_tasks` computes at the first launch, as proteins × physics sets × replicates.

Sources: [README.md](README.md#L77-L80), [launch_run.py](src/launch_run.py#L317-L319)

## What Is a Run?

A run begins with `noodle new <name>`, which creates a folder `runs/<name>/` containing only one file: `run.yaml`, a settings template filled with comments. The same command assigns the run a number by appending a row to `runs/runs.csv`, the registry of every run ever made in this copy of noodle-md. The registry stores the number, name, description, dates, and live progress counters (tasks, jobs, done, failed, core-hours, disk usage), and numbers are never reused — even if you delete a run's folder, its row and number remain taken.

Sources: [new_run.py](src/new_run.py#L1-L4), [new_run.py](src/new_run.py#L27-L38), [runs.py](src/runs.py#L54-L59), [runs.py](src/runs.py#L62-L66)

A few naming rules are enforced for good reasons: names may only use letters, digits, `.`, `_`, `-` (names end up inside file names), a name must be unique, and a purely numeric name is forbidden — because digits stand for registry numbers, and the two namespaces must never collide.

Sources: [new_run.py](src/new_run.py#L17-L25)

Every command accepts the run by **name** (`noodle status my_first_run`), by **number** (`noodle status 1`), or by **nothing at all** when you are already inside the run's folder — the `find_run` helper resolves all three, and shell tab-completion is wired to run names too. The registry row is written only by `./noodle` commands (new, launch, status, analyze), never by the cluster jobs themselves.

Sources: [runs.py](src/runs.py#L123-L142), [runs.py](src/runs.py#L24-L25)

The most important property of a run is that it **freezes at first launch**. The plan you see before launching says so explicitly: once launched, only the cluster settings (`max_jobs`, `time_limit_days`, `max_running`, `extra_sbatch`) can still change. If you edit `run.yaml` afterwards, launch warns you that only those cluster settings take effect — for anything else, make a new run. This freeze is what guarantees reproducibility: the same run always produces the same tasks and the same jobs.

Sources: [launch_run.py](src/runs.py#L346-L348), [launch_run.py](src/launch_run.py#L637-L639)

The main `run.yaml` settings that shape the task list:

| Setting | Meaning | Default |
|---|---|---|
| `sequences_csv` | A CSV in the run folder, or a shared set in `sequences/` | `human_idrs_12k.csv` |
| `rows` | Which rows: `all`, one (`7`), a range (`101-200`), or a list (`[1-50, 75]`) | `all` |
| `physics` | One physics set from `physics.yaml`, or several as a list | `baseline` |
| `replicates` | Independent copies (different random seeds) per protein per physics set | `1` |
| `max_residues` | Skip proteins longer than this (a brush's cost grows ~N³·²) | `0` (no limit) |
| `max_jobs` | At most this many SLURM jobs (cores); `0` = one job per task | `1000` |

Sources: [run_template.yaml](src/run_template.yaml#L15-L25), [run_template.yaml](src/run_template.yaml#L28-L36), [run_template.yaml](src/run_template.yaml#L40-L44)

After creation, the run folder anatomy looks like this (files appear as the workflow touches them):

```
runs/my_first_run/
├── run.yaml            ← you write this, once
├── tasks.csv           ← the frozen task list (first launch)
├── physics.yaml        ← the physics sets, frozen (first launch)
├── manifest.csv        ← one row per protein × physics set
├── jobs/
│   ├── submitted.csv   ← job number → SLURM job id
│   ├── job_0001.csv    ← each task's state, updated by its job
│   └── job_0001.out    ← everything the job printed
├── log.csv             ← status.py's merged view of all tasks
├── trajectories/       ← task_0001_<name>.gsd
└── analysis/           ← analyze_run.py's tables
```

Sources: [runs.py](src/runs.py#L7-L19)

## What Is a Task?

A task is the atom of simulation work: **one protein × one physics set × one replicate**. At the first launch, `plan_tasks` expands your settings into this full list and assigns each task an id (`task_id`, starting at 1), plus a **seed** — a random 16-bit number drawn without replacement, so two replicates can never be the identical simulation by accident.

Sources: [launch_run.py](src/launch_run.py#L222-L252), [launch_run.py](src/launch_run.py#L243-L247)

The frozen task list lives in `tasks.csv`:

| Column | Meaning |
|---|---|
| `task_id` | The task's number, used by every other file |
| `sequence_name` | The protein's name from the CSV (sanitized for file names) |
| `physics` | Which physics set it runs under |
| `replicate` | Which copy (1, 2, 3…) |
| `seed` | Its unique random seed |
| `length`, `sequence` | The protein itself, copied in at launch time |

Sources: [runs.py](src/runs.py#L236-L239), [launch_run.py](src/launch_run.py#L254-L262)

> [!TIP]
> The sequence text itself is copied into `tasks.csv` at the first launch — deliberately. If you later edit or replace a file in `sequences/`, already-launched runs are untouched; their tasks carry a private snapshot of the exact proteins they were launched with. A launched run's science can never silently drift.

Sources: [launch_run.py](src/launch_run.py#L183-L188)

Every task moves through five states during its life, recorded in the job file that carries it:

| Status | Meaning |
|---|---|
| `submitted` | In a job that has not reached it yet |
| `running` | Running now (or the job died without saying so) |
| `stopped` | Stopped itself when asked — time limit, `scancel`, Ctrl-C — after saving a checkpoint |
| `failed` | Ended with an error (short message in the CSV, full message in the job's `.out`) |
| `completed` | Done, and analysed right away by the job itself |

Sources: [runs.py](src/runs.py#L271-L276)

Alongside its identity, each task's row carries live progress data: which phase it is in, which step of how many total, its measured speed, accumulated run time, attempt count, host, and timestamps.

Sources: [runs.py](src/runs.py#L250-L255)

## What Is a Job?

A job is what the batch system actually runs: **one element of a SLURM job array, one CPU core, working through a few tasks one after another** (or a single long one). The shell script that SLURM executes computes the job number as `<offset> + SLURM_ARRAY_TASK_ID` — the offset exists because clusters cap array sizes, so very large runs are sent as several arrays — and then replaces itself with a Python process running `simulate.py` for that one job.

Sources: [runs.py](src/runs.py#L1-L5), [slurm_job.sh](src/slurm_job.sh#L4-L10), [slurm_job.sh](src/slurm_job.sh#L26-L33)

One core per job is a deliberate choice: HOOMD's CPU build simulates on a single core, and a run gets its throughput from many jobs running side by side rather than from threads inside one job. Output is forced unbuffered so progress lands in the log file as it happens.

Sources: [slurm_job.sh](src/slurm_job.sh#L17-L22)

Each job owns two files. `jobs/job_0007.csv` is written by launch just before job 7 is submitted, and from then on only job 7 itself updates it — never launch, never another job. `jobs/job_0007.out` collects everything the job printed. A third file, `jobs/submitted.csv`, maps each job number to its SLURM job id (like `1234_7`), which lets `noodle status` find jobs still sitting in the queue.

Sources: [runs.py](src/runs.py#L7-L18), [runs.py](src/runs.py#L306-L309)

Jobs are hardware-aware in one specific way: ten minutes before a job's time limit, SLURM sends `SIGUSR1`, and the running task saves a checkpoint and stops cleanly — a job that runs out of time loses nothing. On your own computer (no SLURM), the same job script's logic runs in your terminal instead: jobs execute one after another, Ctrl-C checkpoints and stops, and the next `noodle launch` continues where it left off.

Sources: [slurm_job.sh](src/slurm_job.sh#L12-L17), [launch_run.py](src/launch_run.py#L37), [launch_run.py](src/launch_run.py#L572-L586)

## How Tasks Become Jobs

Grouping is the step that turns thousands of tasks into at most `max_jobs` jobs. Its core idea is a **machine-independent measure of work**: each task's remaining work is `chains × residues × steps still to compute` — known exactly from the chain length, the physics set, and (for a task that ran before) its checkpointed step. No timing guesswork enters the grouping, which is why **the same tasks always give the same jobs**.

Sources: [launch_run.py](src/launch_run.py#L418-L425), [launch_run.py](src/launch_run.py#L427-L447)

The algorithm is classic *longest-first* load balancing: sort tasks from most work to least, then cut them into consecutive groups, giving each job roughly the remaining work divided by the jobs still available. A task bigger than its share earns a job of its own; the last available job takes whatever is left. The result is that the longest proteins run alone while the shortest are pooled many to a job — and because groups come out in descending work order, **the jobs with the longest proteins get the lowest numbers and are started first**.

Sources: [launch_run.py](src/launch_run.py#L427-L447), [launch_run.py](src/launch_run.py#L1-L21)

```mermaid
flowchart TD
    A["tasks.csv:<br>every unfinished task"] --> B["work per task:<br>chains × residues × steps left<br>(no speed estimates involved)"]
    B --> C{"tasks ≤ max_jobs?"}
    C -->|"yes"| D["one job per task —<br>they all run at once"]
    C -->|"no"| E["sort by work, longest first<br>cut into max_jobs groups<br>of about equal work"]
    E --> F["longest proteins: a job each ·<br>shortest: pooled many to a job"]
    D --> G["write jobs/job_NNNN.csv<br>(longest = lowest number)"]
    F --> G
    G --> H["submit as SLURM job array<br>(or run sequentially here)"]
```

The `max_jobs` setting (default 1000, `0` = unlimited) therefore controls a real trade-off:

| Situation | Grouping behavior | Consequence |
|---|---|---|
| Tasks ≤ `max_jobs` | One job per task | Everything runs at once; run finishes as fast as its slowest task |
| Tasks > `max_jobs` | Longest-first pooling, ~equal work per job | Bounded core usage; short proteins share cores |
| `max_jobs: 0` | Always one job per task | Maximum parallelism, maximum queue pressure |

Sources: [run_template.yaml](src/run_template.yaml#L40-L44), [launch_run.py](src/launch_run.py#L427-L447)

The README's worked example makes the pooling concrete: 12,000 proteins with `max_jobs: 1000` means every protein over ~330 residues runs alone, while the ~3,900 shortest (20–37 residues) share the last job. `noodle launch` shows you this grouping — task count, job count, and per-job chain-length ranges — and asks for confirmation before submitting anything.

Sources: [README.md](README.md#L112-L119), [launch_run.py](src/launch_run.py#L449-L462)

> [!TIP]
> When a stopped run is relaunched, grouping happens again — but only over what is left. `task_work` subtracts each resumed task's checkpointed step from its total, so a half-done long task is placed fairly among the remaining work, and its accumulated progress (steps, run time, attempts) is carried over into its new job file row.

Sources: [launch_run.py](src/launch_run.py#L418-L425), [launch_run.py](src/launch_run.py#L464-L481)

## Who Writes Which File

A run folder is written to from two places at once: `./noodle` commands on the login node, and dozens of jobs on the cluster. The design rule that prevents corruption is **one writer per file** — every file has exactly one program that writes it at any given time, so concurrent processes never overwrite each other's information. (CSV writes themselves are atomic too: each table is written to a temporary file and then swapped in.)

Sources: [runs.py](src/runs.py#L7-L19), [runs.py](src/runs.py#L212-L216)

| File | Sole writer | When |
|---|---|---|
| `run.yaml` | You | Before launch (cluster settings may change later) |
| `tasks.csv`, `physics.yaml` | `launch_run.py` | Once, at the first launch |
| `manifest.csv` | `launch_run.py` creates it; `analyze_run.py` adds averages | At launch, then at analysis |
| `jobs/submitted.csv` | `launch_run.py` | One line per job submitted |
| `jobs/job_0007.csv` | `launch_run.py` writes it just before submitting; then **only job 7 itself** updates it | At submission, then during execution |
| `jobs/job_0007.out` | Job 7 only | Everything it prints |
| `log.csv` | `status.py` | Merges all `jobs/*.csv` into one view |
| `analysis/` | `analyze_run.py` | When you analyze |
| `runs/runs.csv` | `./noodle` commands only | Never touched by jobs |

Sources: [runs.py](src/runs.py#L7-L25)

## Task States and Their History

Because a task can be resumed or retried, it can appear in several job files over its life. The state model is **newest row wins**: a task's current state is its row in the newest job file that lists it, and its rows in older jobs become history. `task_states` simply walks the job files in order and lets each newer row overwrite the older ones, attaching the owning job's number along the way.

Sources: [runs.py](src/runs.py#L21-L22), [runs.py](src/runs.py#L296-L303)

```mermaid
stateDiagram-v2
    [*] --> submitted: launch writes the job file
    submitted --> running: the job reaches this task
    running --> completed: done — analysed by the job itself
    running --> stopped: time limit / scancel / Ctrl-C (checkpoint saved)
    running --> failed: error (full message in job_NNNN.out)
    stopped --> submitted: next noodle launch resumes it
    failed --> submitted: noodle launch, if you confirm the retry
    completed --> [*]
```

Sources: [runs.py](src/runs.py#L271-L276)

This model gives relaunches their intelligence. On every `noodle launch` after the first, tasks are sorted into done / still in the queue / failed / to start: tasks whose SLURM job is still queued or running are left alone, stopped tasks resume from their checkpoints, and **failed tasks restart only if you explicitly agree** — the tool warns they will most likely fail again and points you at the full error messages.

Sources: [launch_run.py](src/launch_run.py#L484-L516)

## Where to Go Next

You now have the vocabulary every other page assumes. A natural path from here:

- **[Command Reference](4-command-reference)** — each command and its flags, one page up in the catalog.
- **[Launch Workflow and Run Validation](9-launch-workflow-and-run-validation)** — what `noodle launch` checks and shows before it commits.
- **[Job Grouping and Load Balancing](10-job-grouping-and-load-balancing)** — the longest-first algorithm and `max_jobs` in depth.
- **[Checkpointing and Resume](12-checkpointing-and-resume)** — how stopped tasks survive and resume.
- **[Run Folder File Protocol](16-run-folder-file-protocol)** — the one-writer-per-file contract in full detail.
- **[Status Monitoring and Time Estimates](13-status-monitoring-and-time-estimates)** — how `noodle status` turns job files into progress bars and ETA.
