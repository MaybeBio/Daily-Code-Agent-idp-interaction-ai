

`./noodle launch <run>` is the command that turns a run folder's `run.yaml` intent into actual simulations — and it is deliberately conservative about it. Before anything is submitted, the launch workflow passes through a sequence of validation gates that clear misspellings, impossible values, infeasible physics, and unusable sequences; it then shows a cost/plan summary and asks for confirmation. On first launch it *freezes* the run definition into immutable files; on later launches it triages task states and resumes only what is unfinished. This page explains both the workflow and its validation machinery. Deeper aspects of job sizing and cluster signaling are covered in [Job Grouping and Load Balancing](10-job-grouping-and-load-balancing) and [SLURM Integration and Signal Handling](11-slurm-integration-and-signal-handling).

Sources: [launch_run.py](/src/launch_run.py#L1-L16), [runs.py](/src/runs.py#L1-L29)

## The Two-Path Launch Workflow

The entry point is `main()`, and its very first decisions determine everything downstream. The command resolves the run (by name, number, or current folder), loads `run.yaml`, validates it, and probes the environment for `sbatch` to distinguish a SLURM cluster from a local machine. The fork point is the existence of `tasks.csv`: if the run has never been launched, the workflow plans, validates, and freezes; otherwise it triages existing task states and starts only what remains.

```mermaid
flowchart TD
    A["./noodle launch <run>"] --> B["resolve run folder<br/>check_run_settings(run.yaml)"]
    B --> C{"sbatch available?"}
    C -->|yes| D["on_cluster = true"]
    C -->|no| E["on_cluster = false"]
    B --> F{"tasks.csv exists?"}
    F -->|"no — first launch"| G["plan_tasks: sequences × physics<br/>× replicates, validated"]
    G --> H["group_into_jobs by work"]
    H --> I["show_plan: cost, disk, warnings"]
    I --> J{"confirm?"}
    J -->|no| K["Nothing was launched"]
    J -->|yes| L["write_tasks: FREEZE<br/>tasks.csv + physics.yaml + manifest.csv"]
    F -->|"yes — relaunch"| M["plan_relaunch:<br/>done / in-queue / failed / to start"]
    M --> N["group remaining tasks by work left"]
    L --> O["write_jobs → job files"]
    N --> O
    O --> P{"on_cluster?"}
    P -->|yes| Q["submit_to_slurm<br/>job array + queue check"]
    P -->|no| R["run_jobs_here<br/>sequential, Ctrl-C safe"]
```

The two paths share a contract: both end in `write_jobs` (which turns groups of task IDs into `jobs/job_NNNN.csv` files) followed by either SLURM submission or local sequential execution. The design goal stated in the module docstring is idempotence — launching is safe to repeat, because it starts only tasks that are neither completed nor still queued.

Sources: [launch_run.py](/src/launch_run.py#L620-L654), [launch_run.py](/src/launch_run.py#L472-L488), [launch_run.py](/src/launch_run.py#L592-L610)

| Aspect | First launch | Re-launch |
|---|---|---|
| Task list | Built from `run.yaml` + CSV, validated | Read from frozen `tasks.csv` |
| Definition | Frozen: `tasks.csv`, `physics.yaml`, `manifest.csv` | Immutable (only cluster settings may change) |
| Tasks started | All of them | Unfinished, not-in-queue; failed only on confirmation |
| Confirmation | Explicit plan + `[y/N]` prompt | Summary of done/queued/failed/to-start |
| Stopped tasks | — | Resume from last checkpoint |

Sources: [launch_run.py](/src/launch_run.py#L626-L647)

## Validation Gates: Fail Fast Before Anything Runs

Validation is layered, and each layer targets a distinct failure class. The first gate, `check_run_settings`, verifies `run.yaml` structurally: unknown keys are rejected with a `difflib`-powered "did you mean" suggestion, required keys must be present (older templates may omit `OPTIONAL` keys), and numeric settings (`max_residues`, `replicates`, `time_limit_days`, `max_jobs`, `extra_sbatch`) are type- and range-checked. Notably `max_jobs` explicitly rejects booleans — a Python quirk where `isinstance(True, int)` is `True`.

Sources: [launch_run.py](/src/launch_run.py#L35-L41), [launch_run.py](/src/launch_run.py#L44-L87)

The second gate, `check_physics_set`, validates each requested physics set against *reference sets*: a bulk simulation must be complete relative to the `baseline` set, a grafted one relative to `grafted` (see `REFERENCE_SETS`). Unknown settings are again matched against the full union of bulk-plus-grafted settings, enum-valued settings (`geometry`, `graft_terminus`, `wall_potential`, `wall_attraction_scale`) are checked against `CHOICES`, and grafted sets face physical feasibility constraints: `grafting_density` must lie in [0, 1] chains/nm² (above ~1/nm² grafting points would overlap), and `chains` must be a perfect square, since brushes are built on a square lattice.

Sources: [launch_run.py](/src/launch_run.py#L89-L117), [launch_run.py](/src/launch_run.py#L37-L38)

The third gate operates on data: `read_sequences` resolves the CSV (`sequences_csv` searched in the run folder first, then the shared `sequences/` directory), verifies the configured columns exist, sanitizes names into filename-safe characters, rejects duplicate names, and classifies unusable rows — those with non-standard amino-acid letters go to a *skipped* list, and those longer than `max_residues` go to a *too long* list. Both are reported, not fatal; only a fully empty selection stops the launch. Additionally, a run may define private physics sets in `runs/<name>/physics_sets.yaml`, but redefining names already in the shared `physics.yaml` is a hard error, and every set must pass a final coherence check that `production_steps ≥ frames` (via `run_lengths`).

Sources: [launch_run.py](/src/launch_run.py#L141-L185), [launch_run.py](/src/launch_run.py#L187-L219), [launch_run.py](/src/launch_run.py#L239-L244)

| Gate | Function | Failure class caught | Behavior on failure |
|---|---|---|---|
| Run settings | `check_run_settings` | Typos, missing keys, bad values in `run.yaml` | Hard stop with suggestions |
| Physics sets | `check_physics_set` + `resolve_physics` | Incomplete/misspelled settings, invalid choices, impossible brush geometry | Hard stop via `stop_if` |
| Sequence data | `read_sequences`, `select_rows` | Missing columns, duplicate names, bad `rows` syntax, invalid letters, over-length proteins | Skip & report; hard stop only if nothing remains |
| Physics coherence | `run_lengths` via `plan_tasks` | `production_steps < frames` | Hard stop |

Sources: [launch_run.py](/src/launch_run.py#L121-L138), [launch_run.py](/src/launch_run.py#L222-L255)

> [!TIP]
> All validation failures funnel through `stop_if`, which prints a consolidated problem list and exits **before any file is written** — a first launch that fails validation leaves the run folder untouched, so there is no half-frozen state to clean up.

## The Pre-Flight Plan and the Freeze

Before the first launch commits, `show_plan` renders a full projection: how many proteins survived selection (with skip reasons), a one-line physical description of each physics set (including the computed surface potential ψ for charged walls — flagged if it exceeds ~1 kT/e, where the linearized Debye-Hückel model overestimates attraction), the total task count, equilibration/production step counts per set, a rough cost estimate in core-hours (from the hardcoded `RESIDUE_STEPS_PER_SECOND` core speed), estimated trajectory disk usage, and the cluster layout. Two warnings deserve attention: tasks needing more than `time_limit_days` are counted (they will stop at the limit and continue at the next launch), and physics sets whose names begin with `test_` are explicitly labeled as non-physical quick-tests.

Sources: [launch_run.py](/src/launch_run.py#L288-L330), [launch_run.py](/src/launch_run.py#L332-L403), [runs.py](/src/runs.py#L350-L367)

Only after an explicit `[y/N]` confirmation does `write_tasks` freeze the run. Freezing writes three files that from then on define the run: `tasks.csv` (one row per protein × physics set × replicate, each with a unique 16-bit seed sampled without replacement), a fully-resolved `physics.yaml` (each `extends` chain flattened by `resolve_physics`), and `manifest.csv` (sequence descriptors and conditions per protein/set, which `analyze` later augments). This freeze is the workflow's central integrity mechanism: shared CSVs in `sequences/` can be edited or replaced afterwards without corrupting any launched run, because sequences are copied into `tasks.csv` at first launch.

Sources: [launch_run.py](/src/launch_run.py#L246-L284), [launch_run.py](/src/launch_run.py#L213-L219)

Freeze is not absolute for everything: `main()` compares file modification times on every relaunch and warns if `run.yaml` was edited after `tasks.csv`, clarifying that only cluster settings (`max_jobs`, `time_limit_days`, `max_running`, `extra_sbatch`) take effect from the next launch. Scientific content — sequences, physics, replicates — can only be changed by creating a new run with [`noodle new`](4-command-reference).

Sources: [launch_run.py](/src/launch_run.py#L636-L641), [run_template.yaml](/src/run_template.yaml#L40-L60)

> [!TIP]
> The freeze also encodes provenance defensively: `manifest.csv` records each protein's `source_csv` and `source_row` at launch time, so results remain traceable to their original CSV coordinates even after the source file changes.

## Re-Launch Triage: The Task State Model

Understanding re-launch requires understanding how task state is stored. There is no central database: a task's current state is its row in the **newest job file that lists it**. Resumed or retried tasks get fresh rows in new job files, and their older rows become history — an event-sourcing-like pattern where the highest job number wins. The five statuses a task can hold are `submitted` (queued in a job that hasn't reached it), `running`, `stopped` (cleanly halted on request after a checkpoint), `failed` (with an `error` column), and `completed`.

```mermaid
stateDiagram-v2
    [*] --> submitted : write_jobs creates row
    submitted --> running : simulate.py reaches the task
    running --> completed : finished + analysed
    running --> failed : error
    running --> stopped : SIGUSR1 / scancel / Ctrl-C<br/>(checkpoint saved)
    stopped --> submitted : next ./noodle launch
    failed --> submitted : confirm at next ./noodle launch
    completed --> [*]
```

Sources: [runs.py](/src/runs.py#L250-L303), [runs.py](/src/runs.py#L296-L303)

`plan_relaunch` applies this state model with one cluster-aware refinement: it queries `slurm_queue` (an `squeue` call keyed by run name and matched against the run's own `jobs/submitted.csv` SLURM IDs) so that tasks still inside a live SLURM job are left alone rather than double-submitted. The output partitions tasks into *done*, *in queue*, *failed*, and *to start*, with the last group further split into checkpoint-resumes and fresh starts. Failed tasks are never silently restarted — the command prints their error messages (full output lives in `jobs/job_NNNN.out`) and requires explicit confirmation, because they will most likely fail again unless the cause was fixed.

Sources: [launch_run.py](/src/launch_run.py#L492-L531), [runs.py](/src/runs.py#L467-L483)

## Physics Validation: the `check_physics` Harness

Distinct from launch-time configuration checks is `src/check_physics.py`, run once by `setup.sh` (~1 minute), which validates that the *implementation* matches the documented physics. It builds minimal one- and two-particle HOOMD states and compares computed energies against the HPS (Ashbaugh-Hatch + Debye-Hückel) formulas written out independently — eight residue pairs at six distances must agree to below 10⁻⁹ kcal/mol. Electrostatics are validated against known physical constants (Bjerrum length ≈ 0.71 nm at 298 K; Debye length ≈ 0.79 nm at 150 mM), wall potentials against analytic expectations (repulsive walls push, attractive well depths match `wall_epsilon × λ`, charged-surface energies match the linearized solution), and brush geometry against the box-size invariants enforced by `brush_size`.

Sources: [check_physics.py](/src/check_physics.py#L1-L25), [check_physics.py](/src/check_physics.py#L27-L108)

| Check category | Method | Pass criterion |
|---|---|---|
| HPS pair energies | 2-particle state vs. independent formula (8 pairs × 6 distances) | max difference < 10⁻⁹ kcal/mol |
| Electrostatics | `debye_huckel` at 298 K / 150 mM | l_B ≈ 0.71 nm, κ⁻¹ ≈ 0.79 nm |
| Repulsive walls | Energy/force scan near contact (lj93, lj126) | zero beyond contact, monotonic rise, smooth cutoff |
| Attractive walls | Well depth at contact vs. expected | within 2% of `wall_epsilon × λ` |
| Charged walls | Force vs. numeric −dU/dh, analytic DH energy | agreement < 10⁻⁹ |
| End-to-end simulation | One job runs a `test_*` set for every geometry through `simulate.py` | exit 0, finite frames, fixed anchors, correct analysis |

Sources: [check_physics.py](/src/check_physics.py#L110-L153), [check_physics.py](/src/check_physics.py#L155-L246)

The most interesting structural fact: the final check is a genuine integration test. It synthesizes a temporary run folder, calls `write_jobs` and `write_manifest` **from `launch_run.py`**, runs `simulate.py` as a subprocess, and then verifies trajectories (finite positions, grafted anchors never moved, beads between wall and ceiling) and analysis results (one manifest row per simulation, physical Rg ranges, correct column presence per geometry). Validation therefore exercises the exact production launch path, not a parallel test scaffold — any refactor of the launch workflow that breaks the freeze format will fail `check_physics`.

Sources: [check_physics.py](/src/check_physics.py#L155-L199), [check_physics.py](/src/check_physics.py#L200-L235)

## Submission and Post-Submit Verification

After job files are written, `submit_to_slurm` handles two cluster realities. First, SLURM's `MaxArraySize` limit: jobs beyond one array's capacity are sent as several arrays, each with an integer offset, using `compress` to render job numbers into `sbatch` array syntax (`1-3,7`). Second, concurrency control: `max_running` becomes the `%N` array throttle. Every submission is recorded in `jobs/submitted.csv` with its SLURM ID and timestamp — this file is what makes the queue check in `plan_relaunch` safe on shared systems, since only the run's own IDs are matched. The workflow then *verifies its own submission* by re-querying `squeue` and confirming the jobs are present; a partial match is reported rather than treated as an error (jobs may have finished within seconds).

Sources: [launch_run.py](/src/launch_run.py#L535-L589), [runs.py](/src/runs.py#L443-L450), [runs.py](/src/runs.py#L466-L483)

On a machine without SLURM, `run_jobs_here` executes jobs sequentially in the foreground, with one deliberate signal-handling choice: the parent process ignores SIGINT while the child job catches it, saves a checkpoint, and exits with code 3 (`STOPPED_EXIT_CODE`), so Ctrl-C stops gracefully and the next `./noodle launch` resumes — the same clean-stop path a SLURM time-limit signal takes via `slurm_job.sh`'s `--signal=B:USR1@600`. The mechanics of that signal chain belong to [SLURM Integration and Signal Handling](11-slurm-integration-and-signal-handling), and checkpoint formats to [Checkpointing and Resume](12-checkpointing-and-verify-resume). For monitoring a launched run, continue to [Status Monitoring and Time Estimates](13-status-monitoring-and-time-estimates); for how jobs are sized and balanced, see [Job Grouping and Load Balancing](10-job-grouping-and-load-balancing); and for the meaning of every physics setting these validators enforce, see the [Physics Sets Configuration Reference](17-physics-sets-configuration-reference).
