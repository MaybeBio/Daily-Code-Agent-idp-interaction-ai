

This page explains how `multitemp_aamd` turns a handful of cluster-center PDBs into a fleet of independent multi-temperature all-atom MD runs — and how the campaign is set up, launched, monitored, extended, and consolidated. The scope here is **orchestration**: the shell/SLURM control plane, the marker-file state machine, and the idempotent launcher that converges a partially-failed campaign to fully complete without human babysitting. The physics configuration (force fields, water models) is covered in [IDP Force Fields and Water Models](11-idp-force-fields-and-water-models), and the checkpoint/restart internals in [Restart-Safe Production and MD Engines](12-restart-safe-production-and-md-engines).

The design solves a practical HPC problem: a campaign is dozens of long GPU jobs (10 centers × 6 temperatures in the default configuration) running on a shared, preemptable partition. Rather than a central scheduler daemon, the orchestration is built from **idempotent scripts and marker files** — every piece of state lives in the run directory itself, so any tool can determine cell status by looking at the filesystem and `squeue`.

Sources: [README.md](multitemp_aamd/README.md#L1-L16), [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L1-L21)

## The Campaign Model: Centers × Temperatures

The unit of orchestration is a **cell**: one cluster center `rep_<i>` simulated at one temperature `T_<t>`. Each cell is a fully self-contained job directory — it owns its SLURM script, checkpoints, trajectory segments, and state markers. Cells share exactly one expensive artifact: the GROMACS-prepped system (`system.gro` + `system.top`) in the parent `rep_<i>/` directory, which all temperatures of that center consume via symlinks. This means prep runs once per center, while production scales as centers × temperatures.

The full campaign flows through four stages, each with a dedicated entry point:

```mermaid
flowchart LR
    A["clustering/cc_*.pdb<br/>(seed structures)"] --> B["setup.sh<br/>(stage cells + bake SLURM)"]
    C["config/sim.yaml"] --> B
    B --> D["prep_array.sl<br/>CPU array, 1 task per center"]
    D --> E["system.{gro,top}<br/>per rep_i (shared)"]
    B --> F["rep_i/T_t cells<br/>production.sl · restart.sl · extend.sl"]
    E --> G["launch_campaign.sh<br/>(idempotent, re-runnable)"]
    F --> G
    G --> H["production.sl per cell<br/>GPU: equil + 200 ns prod"]
    H --> I["markers + traj1.nc, traj2.nc, ..."]
    G -- "--extend" --> J["extend.sl per cell<br/>GPU: continue to total_ns"]
    J --> I
    I --> K["join_trajectories.sh<br/>(trim overlaps, concatenate)"]
    K --> L["traj_joined.nc / traj_train.nc<br/>(downstream input)"]
```

The default configuration runs six temperatures `[280, 300, 340, 380, 420, 460]` K with 10 ns equilibration, a 200 ns training target (`train_ns`), and an extension path to `total_ns` (1000 ns, staged) — but every number is a config key, nothing is hardcoded.

Sources: [README.md](multitemp_aamd/README.md#L11-L16), [setup.sh](multitemp_aamd/setup.sh#L1-L13), [sim.default.yaml](multitemp_aamd/config/sim.default.yaml#L19-L30)

## Setup: Baking Config into Self-Contained Cells

`setup.sh <run.yaml> [--run-id ID]` is the only step that reads the central config. It resolves the run identity through the shared `helper.py` (`run-spec` and `resolve-run-id`), verifies that cluster centers exist, and then performs two passes over the campaign matrix:

1. **Per-center staging** — copies each `cc_<i>.pdb` to `rep_<i>/input.pdb` and creates a `T_<t>/` subdirectory per configured temperature, symlinking the selected force field into each cell.
2. **Template baking** — generates `production.sl`, `restart.sl`, and `extend.sl` inside every cell by `sed`-substituting `__PLACEHOLDER__` tokens (temperature, production target, equilibration length, walltime, engine, micromamba binary, script paths) with values from `sim.yaml`. It also renders the campaign-level `prep_array.sl` once.

Because every parameter is baked in at setup time, the per-cell job scripts need no config reads at runtime — each cell is a frozen, reproducible artifact. Two snapshot copies of the effective configuration (`sim.used.yaml`, `run.used.yaml`) are written alongside for auditability. The engine choice (`stock` vs `cupotential`) selects both the conda environment and the Python entry scripts at this stage: `stock` maps to `tools/omm-env` with `run_production.py`/`run_equilibrate.py`, while `cupotential` maps to `tools/cupotential-env` with the `_cupotential` variants.

> [!TIP]
> The baked-template pattern is what makes cells portable and race-free: after setup, you can inspect any `rep_i/T_t/production.sl` and know *exactly* what will run, with which engine and walltime — no indirection through shared config at job time. Changing `sim.yaml` afterward requires re-running `setup.sh` to propagate.

Sources: [setup.sh](multitemp_aamd/setup.sh#L43-L83), [setup.sh](multitemp_aamd/setup.sh#L91-L116), [README.md](multitemp_aamd/README.md#L57-L73)

## Stage 1 — GROMACS Prep Array (CPU)

System preparation is embarrassingly parallel across centers, so it runs as a single SLURM **array job**: `#SBATCH --array=0-__NMAX__` with one array task per center, each invoking `gmx/setup_system.sh` in the CPU-only `gmx-env` (solvation, ions, short NVT/NPT). The array is sized from the number of discovered `cc_*.pdb` files, constrained to 4 cores / 16 GB / 4 hours per task on the CPU partition, and logs are archived into the run directory to keep the module tree clean.

Prep produces `system.gro` and `system.top` in each `rep_<i>/`. Production cells never re-run prep — they symlink these files from the parent directory, with a defensive check that refuses to link a directory onto itself and errors out if the prepped files are missing or empty.

Sources: [prep_array.sl](multitemp_aamd/slurm/prep_array.sl#L1-L28), [setup.sh](multitemp_aamd/setup.sh#L109-L130), [production.sl](multitemp_aamd/slurm/production.sl#L51-L58)

## Stage 2 — The Idempotent Campaign Launcher

`launch_campaign.sh` is the heart of the orchestration. Its contract is written into its own header: **re-run it periodically, and it submits only the cells that are neither finished nor already queued, converging to all-finished**. There is no daemon, no lock file, no "already launched" bookkeeping — idempotence falls out of four guards evaluated per cell:

| Guard | Signal | Behavior |
|---|---|---|
| Finished | `simulation.finished` (or `extension_<N>.finished`) present | skip |
| In queue | job name matches in a single snapshot of `squeue` | skip |
| Retry budget exhausted | `.resubmit_count` ≥ `--max-resubmit` (default 20) | skip + warn "investigate" |
| Prep incomplete | `system.{gro,top}` missing in parent `rep_<i>/` | skip all temperatures of that center |

The launcher enumerates cells from the `rep_*` directory tree, joins each cell's temperature from `sim.yaml`, and constructs deterministic job names (`aamd_<system>_<i>_<T>` for production, `ext_<system>_...` for extension) that both the queue check and the status tool key off. Notably, it snapshots `squeue` **once per invocation** rather than once per directory — at 60 cells this is the difference between one scheduler call and sixty.

```mermaid
flowchart TD
    S["Cell rep_i/T_t"] --> P{"system.{gro,top}<br/>present?"}
    P -- "no" --> S1["skip center's temps:<br/>run prep_array.sl first"]
    P -- "yes" --> E{"--extend mode?"}
    E -- "yes" --> B{"simulation.finished?"}
    B -- "no" --> S2["skip: extension only<br/>of completed runs"]
    B -- "yes" --> M{"target marker present?"}
    E -- "no" --> M
    M -- "yes" --> D1["skip: finished"]
    M -- "no" --> Q{"job name in squeue?"}
    Q -- "yes" --> D2["skip: running/queued"]
    Q -- "no" --> R{"resubmit count ≥ max?"}
    R -- "yes" --> D3["skip + warn:<br/>investigate dir"]
    R -- "no" --> SUB["sbatch production.sl / extend.sl<br/>(resumes from state_latest.chk)"]
```

Every invocation ends with a tally — `finished / running / submitted / blocked` against the theoretical total (`n_centers × n_temps`) — and prints `CAMPAIGN COMPLETE` when the matrix saturates. `--dry-run` evaluates all guards and prints the decisions without submitting, which makes it the safe way to inspect campaign state before committing.

> [!TIP]
> A probe failure is deliberately **not charged** to the retry budget: if a job died before doing any work because its node's GPU was broken, the resubmit counter is left untouched. This prevents infrastructure faults from retiring trajectories that never actually failed scientifically — the budget only counts real execution attempts.

Sources: [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L1-L21), [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L61-L68), [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L99-L157), [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L123-L131)

## Campaign-Wide Node Health: Bad-GPU Exclusion

GPU nodes fail in ways a single job cannot fix — a GPU that cannot create an OpenMM context is broken for *every* trajectory scheduled there, not just the one that discovered it. The per-cell job scripts therefore run `gpu_probe_or_exit` before touching OpenMM: the probe refuses bad nodes and records the hostname in a `.bad_node` file inside the cell.

The launcher turns these per-cell signals into campaign-wide protection: it scans all `.bad_node` files under the campaign, deduplicates the hostnames, and submits every subsequent job with `--exclude=<nodes>`. Once a cell's job is resubmitted onto a safe node, its `.bad_node` flag is cleared — the exclusion list *is* the persistent state, so the flag would otherwise be stale. Recovery after a node is repaired is explicit and manual:

```bash
find "$BASE" -name .bad_node -delete
```

This two-level design (probe at job time, aggregate at submit time) means a single broken L40S in a heterogeneous cluster cannot silently poison dozens of otherwise-healthy cells — and there is no need for the operator to know the cluster's hardware state in advance.

Sources: [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L68-L91), [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L143-L149), [production.sl](multitemp_aamd/slurm/production.sl#L27-L29)

## Stage 3 — Per-Cell Anatomy: Probe, Lock, Equilibrate, Retry

Each cell's `production.sl` runs a fixed sequence. First, the engine is verified: for `cupotential`, the NVIDIA plugin must import (a missing plugin is a config error, *not* a bad node, so no `.bad_node` is written). Second, the **engine lock**: on first run the cell records its engine in `.engine`, and every later attempt refuses to proceed if the configured engine differs — because stock and cuPotential checkpoints are not interchangeable, a mid-campaign engine switch would silently corrupt the restart chain.

Third, the cell links the shared prep artifacts, then runs equilibration *only if* `state0.chk` does not already exist — so re-submission never re-equilibrates. The equilibration end state seeds `state_latest.chk`, the canonical restart point. Fourth, production runs inside a **NaN auto-restart loop** tuned for high-temperature blow-ups (380–460 K cells are fragile):

| Condition | Response |
|---|---|
| First NaN/Inf in stderr | re-run with `MD_REASSIGN_VEL=1` (fresh velocities) |
| Second consecutive NaN | roll back to `state_backup.chk` (one-level checkpoint rollback) |
| Persistent failure | exit after `MAX_RETRIES=10` attempts |
| Non-NaN error | exit immediately with the captured stderr |

Errors are teed to per-attempt files (`attempt_<n>.err`) so the pattern-match triage is auditable after the fact.

Sources: [production.sl](multitemp_aamd/slurm/production.sl#L31-L47), [production.sl](multitemp_aamd/slurm/production.sl#L60-L94), [restart.sl](multitemp_aamd/slurm/restart.sl#L50-L65)

### The Convergence Guarantee: Step Accounting

The property that makes repeated blind resubmission *safe* lives in `run_production.py`. A loaded checkpoint may contain either the equilibration end state (first start) or a production checkpoint (resume), and OpenMM's step counter cannot distinguish the two — equilibration's steps would corrupt the production target. The script resolves this with a `production.started` marker:

- **First production start**: zero the step counter, create the marker. Production counts from 0, independent of equilibration.
- **Resume**: keep the counter. `sim.currentStep` is the authoritative measure of progress.

The `-t` argument is always the **cumulative target in ns**, and the script runs only `target_steps - currentStep` remaining steps. Combined with the 1 ns checkpoint interval (`CheckpointReporter` at 250 000 × 4 fs steps) and the protein-subset NetCDF trajectory written every 50 ps, this yields the invariant the launcher depends on: *each cell converges to exactly `prod_ns` no matter how many times it is preempted, crashed, or resumed* — over- and under-shooting are both impossible.

```mermaid
stateDiagram-v2
    [*] --> Staged: setup.sh writes cell
    Staged --> Prepped: prep_array.sl -> system.{gro,top}
    Prepped --> Equilibrating: first submit (no state0.chk)
    Prepped --> Producing: state0.chk exists
    Equilibrating --> Producing: state0.chk seeds state_latest.chk
    Producing --> Producing: NaN retry / preempt / requeue\n(step accounting keeps progress)
    Producing --> Finished: simulation.finished
    Finished --> Extended: launch_campaign --extend
    Extended --> Extending: extension_N.finished chain
```

Sources: [run_production.py](multitemp_aamd/openmm/run_production.py#L193-L221), [run_production.py](multitemp_aamd/openmm/run_production.py#L145-L186), [README.md](multitemp_aamd/README.md#L91-L95)

## Extension Passes: Growing Finished Runs

Training needs 200 ns, but validation and thermodynamic maps benefit from longer trajectories. Rather than editing targets in place, the campaign grows through **staged extension passes**: set `total_ns` to the next milestone (500, then 1000 ns) and re-run `launch_campaign.sh --extend`. In extend mode the launcher switches its entire protocol:

| Aspect | Base production | Extension mode (`--extend`) |
|---|---|---|
| Script | `production.sl` | `extend.sl` |
| Completion marker | `simulation.finished` | `extension_<N>.finished` |
| Retry counter | `.resubmit_count` | `.extend_count_<N>` |
| Job-name prefix | `aamd_<system>_...` | `ext_<system>_...` |
| Eligibility | any prepped cell | only cells with `simulation.finished` |

The markers form a **chain** per cell — `simulation.finished` (200) → `extension_500.finished` (500) → `extension_750.finished` (750) — and `extend.sl` reuses the identical production machinery with `--finished-marker` pointing at the new stage, so the same step-accounting guarantee holds. Extensions append into the same trajectory segment sequence, and the checkpoint walltime is configurable separately (`extend_walltime`, defaulting to a day).

Sources: [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L92-L96), [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L110-L114), [extend.sl](multitemp_aamd/slurm/extend.sl#L14-L17), [extend.sl](multitemp_aamd/slurm/extend.sl#L77-L97), [campaign_status.py](multitemp_aamd/campaign_status.py#L11-L15)

## Monitoring: `campaign_status.py`

The launcher answers "what should I submit?"; `campaign_status.py` answers "where is the campaign?". It is strictly read-only and reports three layers of truth per campaign:

1. **Stage counts** — how many cells carry each marker, with the current extension target marked, plus running/pending/bad-node tallies from `squeue`.
2. **A rep × temperature matrix** of measured trajectory length in ns, with one-character flags: `f` target-done, `R` running, `p` pending, `b` bad-node, `~` marker-only, `.` no production.
3. **Consistency checks** — warnings when a marker claims more ns than the trajectory files contain (unjoined or stale join, missing segments), or when extension markers exist without the base `simulation.finished`.

Measured length comes from NetCDF frame counts (default 0.05 ns/frame): if `traj_joined.nc` exists it is counted plus any `traj<N>.nc` segments newer than it; otherwise the sum of production segments (equilibration's `traj0` excluded). The `production.started`-style duality appears here too: markers are the *declared* stage, frame counts the *measured* progress, and disagreements are surfaced rather than hidden.

One operational detail: `squeue` polling defaults to the `ext_<system>` job-name prefix, so to watch base-production jobs pass `--job-prefix aamd_<system>` explicitly.

Sources: [campaign_status.py](multitemp_aamd/campaign_status.py#L1-L26), [campaign_status.py](multitemp_aamd/campaign_status.py#L86-L134), [campaign_status.py](multitemp_aamd/campaign_status.py#L136-L168)

## Stage 4 — Joining Trajectories for Downstream Consumption

Every resume writes a **new segment** (`traj1.nc`, `traj2.nc`, ...) rather than appending to an open file, so a campaign with any preemption history leaves fragmented trajectories. `join_trajectories.sh` walks every cell and invokes `join_traj.py`, which produces one continuous `traj_joined.nc` per cell:

- **Overlap trimming** — resuming from a checkpoint re-writes frames the previous segment already covered; frames at segment ends that overlap the next segment's start are dropped by simulation-time comparison.
- **Gap detection** — if the kept frames jump by more than one frame interval (50 ps tolerance), the join reports the missing ns explicitly instead of silently concatenating a discontinuity. Gaps are expected after checkpoint rollbacks; they are reported so downstream analysis knows the timeline is honest.
- **Stub tolerance** — a job killed before writing frames leaves a 32-byte or 4 kB NetCDF husk; these are detected and skipped with a note.

By default only cells with `simulation.finished` are joined (`--force` overrides). Two output flavors serve different consumers: `--train` cuts the training window at `train_ns` into `traj_train.nc` (read by AMINO and `training.pkl`), while the default `traj_joined.nc` serves validation (`validation.pkl`). Downstream stages fall back to raw segments when no joined file exists, so joining is an optimization, not a hard dependency.

Sources: [join_traj.py](multitemp_aamd/join_traj.py#L1-L17), [join_traj.py](multitemp_aamd/join_traj.py#L63-L104), [join_trajectories.sh](multitemp_aamd/join_trajectories.sh#L1-L9), [join_trajectories.sh](multitemp_aamd/join_trajectories.sh#L43-L72), [README.md](multitemp_aamd/README.md#L115-L129)

## Operational Workflow and Troubleshooting

The complete operator loop for one campaign:

```bash
# 0) one-time environment setup (see Installation page)
cd multitemp_aamd && ./install.sh

# 1) stage all cells from clustering output
./setup.sh ../runs/<system>/<system>.yaml

# 2) CPU prep of all centers, one array task each
sbatch ../runs/<system>/<run_id>/multitemp_aamd/prep_array.sl

# 3) preview, then launch — re-run periodically until complete
./launch_campaign.sh ../runs/<system>/<system>.yaml --dry-run
./launch_campaign.sh ../runs/<system>/<system>.yaml

# 4) monitor as the matrix fills in
"$MAMBA_BIN" run -p tools/omm-env python campaign_status.py --mt ../runs/<system>/<run_id>/multitemp_aamd

# 5) staged growth, once training is done
#    (raise total_ns in sim.yaml, re-run setup.sh, then:)
./launch_campaign.sh ../runs/<system>/<system>.yaml --extend

# 6) consolidate for downstream stages
./join_trajectories.sh ../runs/<system>/<system>.yaml            # traj_joined.nc
./join_trajectories.sh ../runs/<system>/<system>.yaml --train    # traj_train.nc
```

| Symptom | Signal in the run dir / output | Resolution |
|---|---|---|
| Cell skipped with "hit max-resubmit" | `.resubmit_count` ≥ 20 | inspect the cell's `attempt_*.err`; fix root cause; delete the count file to re-arm |
| Jobs keep landing on the same dead GPU | `.bad_node` file present | fix or drain the node, then `find "$BASE" -name .bad_node -delete` |
| "cell started with engine X, now Y" error | `.engine` disagrees with `sim.yaml` | keep the original engine, or start the cell fresh (checkpoints are engine-specific) |
| Status warning "marker says N ns but measured less" | marker/frames mismatch | re-run `join_trajectories.sh`, or check for missing/unjoined segments |
| "training run not finished -> SKIP" in extend mode | cell lacks `simulation.finished` | expected guard — finish base production before extending |
| Preempted jobs | SLURM requeue (`--requeue` on production/extend) | automatic; launcher is only the safety net for fully dead runs |

Sources: [README.md](multitemp_aamd/README.md#L78-L113), [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L33-L45), [production.sl](multitemp_aamd/slurm/production.sl#L2-L4), [campaign_status.py](multitemp_aamd/campaign_status.py#L154-L168)

## Relationship to the Rest of the Pipeline

The campaign orchestrator sits at the pivot between structure selection and learning: it consumes the seeds from [Clustering and Seed Structure Selection](9-clustering-and-seed-structure-selection), delegates molecular details to [IDP Force Fields and Water Models](11-idp-force-fields-and-water-models) and [Restart-Safe Production and MD Engines](12-restart-safe-production-and-md-engines), and feeds `traj_train.nc` / `traj_joined.nc` into [AMINO Feature Reduction](13-amino-feature-reduction). Its SLURM conventions (partitions, requeue policy, job naming) are part of the broader deployment story in [HPC Deployment with SLURM](19-hpc-deployment-with-slurm), and the config snapshot behavior it exhibits (`sim.used.yaml`) is formalized in [Reproducibility and Config Snapshots](20-reproducibility-and-config-snapshots).
