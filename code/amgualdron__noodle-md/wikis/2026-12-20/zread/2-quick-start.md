

This page takes you from an empty terminal to your first table of protein simulation results. You will install the tool once, create a small simulation study (a **run**), launch it, watch it, and collect the results — using nothing but short `noodle` commands and one settings file. Everything here is the shortest safe path through the tool; deeper material (physics, cluster mechanics, file formats) is covered by the pages this one links to at the end.

Sources: [README.md](README.md#L1-L14)

## What noodle-md Does, in One Minute

noodle-md simulates **disordered proteins**. You hand it a CSV file of protein sequences; it simulates each one either **free in salt water**, **attached by one end to a surface**, or as a **brush** (100 copies grafted side by side), and produces a table describing each protein: how big it is (`rg_nm`), what shape it takes, how high it stands above a surface, and more. The same commands work on a university SLURM cluster and on your own computer, and you never write code — you type commands and fill in one YAML file.

The whole tool is one command, `noodle`, which dispatches to one focused Python script per action. The diagram below shows the flow of your first session; read it left to right: your inputs on the left, the results table on the right.

```mermaid
flowchart LR
    A["sequences CSV<br/>(yours, or a bundled set)"] --> B["run.yaml<br/>(your settings)"]
    B --> C["noodle launch"]
    C --> D["tasks.csv<br/>one task per<br/>protein x physics x replicate"]
    D --> E["SLURM job array<br/>(cluster) or sequential<br/>runs (own computer)"]
    E --> F["trajectories/<br/>simulation files"]
    F --> G["noodle analyze"]
    G --> H["manifest.csv<br/>one row per protein"]
```

The only two things you author are the CSV of sequences and `run.yaml`. Everything in between — task lists, job submission, progress tracking, result tables — the tool generates and maintains inside the run's own folder.

Sources: [README.md](README.md#L1-L14), [noodle](noodle#L9-L28)

## Prerequisites

You need a **terminal**. On the cluster you work after logging in (`ssh your_username@cluster.address`); on your own computer you additionally need conda — if `conda --version` reports "command not found", install [Miniforge](https://github.com/conda-forge/miniforge) first. Everything else (Python 3.12, HOOMD-blue, numpy, scipy, pandas and the rest) is installed for you by the setup script into a private environment.

Sources: [README.md](README.md#L31-L36), [src/environment.yml](src/environment.yml#L1-L14)

## Install Once per Computer

**1. Download and enter the code:**

```bash
git clone https://github.com/amgualdron/noodle-md.git noodle-md
cd noodle-md
```

**2. Run the setup.** It takes 15 to 30 minutes and differs only in how it starts:

| where | command | watch progress with |
|---|---|---|
| on the cluster | `sbatch setup.sh` | `tail setup.log` |
| on your own computer | `bash setup.sh` | (the terminal itself) |

The script builds the tool's own Python environment in `./env` from `src/environment.yml`, then runs the physics self-test (`src/check_physics.py`). You know it worked when the end says `All physics checks passed.` and `Setup finished`. On a cluster whose conda module has a different name, edit `CONDA_MODULE=` at the top of `setup.sh` (`module avail conda` lists candidates).

**3. Make `noodle` work from any folder.** The end of the setup prints two lines like these; paste them at the end of `~/.bashrc` (then open a new terminal):

```bash
alias noodle='/home/you/noodle-md/noodle'
source '/home/you/noodle-md/noodle-completion.bash'
```

After this, `noodle` works anywhere and **Tab** completes commands and run names. Without those lines, `cd` into `noodle-md` and type `./noodle` instead.

> [!TIP]
> The environment is fully self-contained: after setup, the `noodle` wrapper calls `./env/bin/python` directly, so you never need to load or activate conda again — on the cluster included. To rebuild from scratch, delete the `env` folder and run setup again.

Sources: [README.md](README.md#L38-L63), [setup.sh](setup.sh#L37-L57), [src/environment.yml](src/environment.yml#L1-L14), [noodle](noodle#L1-L7)

## Three Words You Will See Everywhere

The tool's vocabulary is small, and the distinction matters for every command:

| word | meaning | example |
|---|---|---|
| **run** | one study, in its own folder: a list of proteins plus the conditions to simulate them in. Every run gets a **number**, which you can type instead of its name | `my_first_run`, number 1 |
| **task** | one single simulation: one protein (or one brush of it) under one set of conditions | protein A, free in water |
| **job** | one computer core on the cluster, working through one or more tasks one after another | job 7 runs proteins A, B and C |

One protein usually produces several tasks: simulating it free *and* grafted makes two tasks, and three replicates of each make six. So 100 proteins × 2 conditions × 3 replicates = 600 tasks. The full data model is explained in [Core Concepts: Runs, Tasks and Jobs](3-core-concepts-runs-tasks-and-jobs).

Sources: [README.md](README.md#L69-L80)

## Where Everything Lives

A short guided tour of the repository, so file references later make sense:

```
noodle-md/
├── noodle                    ← the one command you type; dispatches to src/
├── noodle-completion.bash    ← Tab completion (sourced from ~/.bashrc)
├── setup.sh                  ← one-time installer: builds ./env, runs physics checks
├── physics.yaml              ← named physics sets your run.yaml picks by name
├── sequences/                ← two bundled sequence sets (CSV)
│   ├── human_idrs_12k.csv    ← 12,000 human disordered regions
│   └── mobidb_idps_15k.csv   ← 15,000 disordered proteins
├── src/                      ← one script per noodle command (new_run.py, launch_run.py, ...)
├── runs/                     ← created by you: one folder per run
└── exports/                  ← created by noodle export: results to take home
```

Sources: [noodle](noodle#L37-L48), [README.md](README.md#L134-L144)

## Your First Run in Six Steps

This is the complete workflow. Each numbered step is one command (plus one edit in step 2); the sections below walk through them in order.

```mermaid
flowchart TD
    S1["1. noodle new my_first_run<br/>creates the folder and run.yaml"] -->
    S2["2. edit run.yaml<br/>pick sequences, rows, physics"] -->
    S3["3. noodle launch my_first_run<br/>checks, shows the plan, asks, starts"] -->
    S4["4. noodle status my_first_run<br/>progress, time left, attention needed"] -->
    S5["5. noodle analyze my_first_run<br/>results into manifest.csv"] -->
    S6["6. noodle export my_first_run<br/>everything into exports/"]
```

Steps 4 and 5 can be repeated as often as you like while the run is going — you do not wait for it to finish to peek at results.

Sources: [README.md](README.md#L67-L181)

### Step 1 — Create the Run

```bash
noodle new my_first_run
```

```
Created runs/my_first_run/, run number 1
```

This creates `runs/my_first_run/` containing an empty settings file `run.yaml`, and registers the run with a number in `runs/runs.csv` — from now on, every command accepts the run's **name**, its **number**, or nothing at all when you are standing inside its folder. Run names may use letters, digits, `.`, `_` and `-`, but cannot be all digits (numbers are reserved for run numbers).

Sources: [src/new_run.py](src/new_run.py#L14-L41), [README.md](README.md#L82-L90)

### Step 2 — Fill In Its Settings

Open `runs/my_first_run/run.yaml` (e.g. `nano runs/my_first_run/run.yaml`) and fill in the main settings:

| setting | what to write | example |
|---|---|---|
| `description` | one line saying what the run is for | `"Top 500 human IDRs, charged wall"` |
| `sequences_csv` | file with your sequences | `human_idrs_12k.csv` |
| `rows` | which proteins: `all`, one (`7`), a range (`1-500`), or several in brackets (`[1-50, 75]`) | `1-500` |
| `physics` | how to simulate: one set name, or several as a list | `baseline` or `[baseline, grafted]` |
| `replicates` | independent copies per protein per condition; more copies = smaller error bars | `3` |
| `max_residues` | skip proteins longer than this (0 = no limit) | `200` |

Square brackets always mean "several" — several rows, several physics sets. The remaining settings control the cluster; one is worth knowing now: `max_jobs` (default 1000), the most jobs (cores) a run is split into. With fewer tasks than `max_jobs`, every task gets its own job and they all run at once; with more, tasks share jobs grouped by protein length so each job gets roughly equal work. The complete settings file is annotated line by line in [src/run_template.yaml](src/run_template.yaml), and the job-splitting rules are covered in [Job Grouping and Load Balancing](10-job-grouping-and-load-balancing).

**Sequences.** Two sets ship with the code in `sequences/`: `human_idrs_12k.csv` (12,000 human disordered regions, 20–599 residues) and `mobidb_idps_15k.csv` (15,000 disordered proteins, 20–500 residues). Both are ordered so the first rows are the most different from each other — `rows: 1-500` gives 500 very varied proteins. To use your own sequences, put a CSV in the run folder with an `id` column (unique name per protein) and a `sequence` column (one-letter code).

**Try a tiny test first.** `physics: [test_bulk, test_grafted]` with `rows: 1-2` runs in about a minute and exercises every step of the pipeline — results will be meaningless, but the machinery will be proven.

Sources: [README.md](README.md#L92-L146), [src/run_template.yaml](src/run_template.yaml#L10-L41)

### Step 3 — Launch It

```bash
noodle launch my_first_run
```

On first launch, the tool reads your `run.yaml` and CSV, **checks the settings** (misspelled names get "did you mean…?" suggestions), and shows the plan: how many tasks and jobs, roughly how many core-hours and how much disk — then **asks before doing anything**. If you confirm, it freezes the run (writes `tasks.csv`, a fully expanded `physics.yaml`, and `manifest.csv` inside the run folder) and starts the work: as a SLURM job array on the cluster — where you can safely log out — or sequentially in that terminal on your own computer.

> [!TIP]
> A launched run is frozen: editing `run.yaml` or `physics.yaml` afterwards does not change it (the cluster settings are the only exception). For something different, create a new run with `noodle new` — cheap and clutter-free.

Sources: [README.md](README.md#L148-L156), [src/launch_run.py](src/launch_run.py#L1-L21), [src/launch_run.py](src/launch_run.py#L74-L93)

### Step 4 — Check On It

```bash
noodle status my_first_run
```

```
████████████████████████▓░░░░░  2571 of 3000 tasks done (86%)
  2 failed · 14 stopped · 9 running · 404 waiting · 2571 done
```

The report continues with whatever needs your attention, an estimate of the time left, and what to do next. Task states, in the order the report prioritizes them: **failed** (red), **stopped** (can be resumed), **running**, **waiting** (queued), and **done**. With no run named, `noodle status` lists every run with its number. Every task's full detail is also written to `runs/<name>/log.csv` for spreadsheet sorting and filtering.

Sources: [README.md](README.md#L158-L169), [src/status.py](src/status.py#L1-L33)

### Step 5 — Get the Results

```bash
noodle analyze my_first_run
```

This gathers the measurements of every finished task into `runs/my_first_run/manifest.csv` — the main results table, one row per protein and physics set — plus `analysis/replicates.csv` (per-task rows, to see how much copies differ) and `analysis/report.json` (a summary flagging rows worth a careful look). It takes seconds and can be rerun at any time, even while the run is still going.

Sources: [README.md](README.md#L171-L177), [src/analyze_run.py](src/analyze_run.py#L1-L24)

### Step 6 — Take Them Home

```bash
noodle export my_first_run
```

Copies everything worth keeping into `exports/my_first_run/`, ready to copy off the cluster.

Sources: [README.md](README.md#L179-L181)

## Command Cheat Sheet

All nine commands, for reference while you work. `<run>` means the run's name, its number, or nothing at all when you are inside the run's folder — and `noodle help <command>` explains any one of them in detail.

| command | what it does |
|---|---|
| `noodle new <name>` | makes a new run folder with a settings file |
| `noodle launch <run>` | starts the run; later, continues whatever stopped |
| `noodle status [run]` | how the run is going; with no run: every run |
| `noodle analyze <run>` | gathers results into `manifest.csv` and `analysis/` |
| `noodle cancel <run>` | takes the run's jobs out of the SLURM queue (`launch` continues later) |
| `noodle export <run>...` | copies results of one or more runs into `exports/` |
| `noodle clean <run>` | deletes large simulation files, keeping the results |
| `noodle check` | tests that the physics works (setup runs it too) |
| `noodle help [command]` | the command list, or one command in detail |

Sources: [noodle](noodle#L13-L25), [README.md](README.md#L184-L200)

## Reading Your First Results

`manifest.csv` is an ordinary table — open it in Excel, LibreOffice or Python. Each row carries the protein's name and sequence, the conditions, sequence descriptors (charge, hydrophobicity, charge patterning), then the measured averages, each with its uncertainty in the column ending in `_err`. The columns most people want (lengths in nm):

| column | meaning |
|---|---|
| `rg_nm` | radius of gyration: overall size of the protein |
| `ree_nm` | distance between its two ends |
| `rh_nm` | hydrodynamic radius |
| `asphericity` | shape: 0 = round, 1 = rod-like |
| `nu` | how open the chain is: ≈0.33 compact, 0.5 relaxed, 0.6 swollen |
| `com_height_nm` | attached proteins: average height above the surface |
| `independent_samples` | quality check: **below 20, the simulation was too short to trust** |
| `drift` | quality check: should be 0 (otherwise still changing at the end) |

`noodle analyze` also warns you about rows that fail these quality checks. Exact definitions of every column live in [Observables and Block Errors](14-observables-and-block-errors); which files a run folder contains is catalogued in [Run Folder File Protocol](16-run-folder-file-protocol).

Sources: [README.md](README.md#L240-L270), [src/analyze_run.py](src/analyze_run.py#L14-L20)

## Safety Rails Worth Knowing Before You Go

Four behaviors make the workflow forgiving for a first session. **Nothing is lost when a task stops**: before a job hits its time limit — or when you `noodle cancel` or press Ctrl-C — the running task saves a checkpoint, and the next `noodle launch` resumes it from there. Running `launch` again is always safe: finished and still-queued tasks are left untouched. **Many runs at once are fine** and never interfere. **Disk space is the one real constraint**: trajectories are large; when a run is done and analysed, copy `runs/<name>/trajectories/` to group storage, then `noodle clean <run>` deletes them locally while keeping every result.

Sources: [README.md](README.md#L282-L297)

## If Something Goes Wrong

The failures a first session can actually hit, with their fixes:

| problem | what to do |
|---|---|
| `noodle: command not found` | the two lines aren't in `~/.bashrc` yet, or you need a new terminal; meanwhile use `./noodle` inside `noodle-md` |
| `The environment is missing` | setup didn't finish: check the end of `setup.log`, run setup again |
| setup: `Could not load the module 'anaconda'` | find your cluster's name with `module avail conda`, write it in `CONDA_MODULE=` at the top of `setup.sh` |
| setup: download errors | cluster compute nodes have no internet: run `bash setup.sh` instead of `sbatch` |
| `There is no run called ...` | check the name or number: `noodle status` lists them |
| `Can't find the sequence file` | the CSV must be in the run folder or in `sequences/`, named exactly as written in `run.yaml` |
| `physics.yaml has no set called ...` | a typo in `physics:`; the message lists the valid names |
| changed `run.yaml` but nothing happened | a launched run is frozen: make a new run |
| a task failed | `noodle status <run>` shows the error; the full message is in `runs/<name>/jobs/job_<number>.out` |
| delete a run | `noodle cancel <run>`, then `rm -rf runs/<name>` |

Sources: [README.md](README.md#L312-L327)

## Where to Go Next

You have completed the loop: sequences in, results table out. The natural reading order from here:

1. **[Core Concepts: Runs, Tasks and Jobs](3-core-concepts-runs-tasks-and-jobs)** — the data model behind the words run, task and job you just used.
2. **[Command Reference](4-command-reference)** — every command with its full options.
3. **[Architecture and Pipeline Overview](5-architecture-and-pipeline-overview)** — how the pieces of `src/` fit together, if you want to look under the hood.
4. **[Physics Sets Configuration Reference](17-physics-sets-configuration-reference)** — what `baseline`, `grafted`, `brush` and friends actually mean, and how to define your own set with `extends:`.
5. **[Status Monitoring and Time Estimates](13-status-monitoring-and-time-estimates)** — how to interpret the progress report and time-left estimates on longer runs.