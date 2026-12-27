

This page documents the execution layer that makes the multi-temperature all-atom MD campaign of IDPAnneal *restart-safe by construction*: how each `(cluster center, temperature)` cell runs OpenMM production that provably converges to its target length across SLURM preemptions, NaN blow-ups, and engine swaps, and how the resulting trajectory segments are stitched back into one continuous ensemble. The engine layer (`stock` vs `cupotential`), the checkpoint/step-accounting contract, the hardened SLURM wrappers, and the trajectory-joining path are all covered here; campaign-wide setup and submission flow belong to [MD Campaign Orchestration](10-md-campaign-orchestration).

Sources: [README.md](multitemp_aamd/README.md#L3-L9), [README.md](multitemp_aamd/README.md#L112-L113)

## Why Production Must Be Restart-Safe

The campaign is a grid of independent simulation cells — one per cluster center `rep_<i>` × one per temperature `T_<temp>` — submitted to a preemptible `scavenger` SLURM partition. Jobs are submitted with `#SBATCH --requeue`, so the scheduler may kill and restart them at any moment; higher temperatures additionally blow up numerically. The design invariant is stated explicitly in the module README: *"Thanks to the step-accounting in `run_production.py`, each run converges to exactly `prod_ns` regardless of how many times it is interrupted or resumed."* Every mechanism on this page exists to uphold that single invariant.

The full lifecycle of one cell, including every recovery path, looks like this:

```mermaid
flowchart TD
    A["state0.chk (equilibration end)"] --> B{"production.started exists?"}
    B -- "no: first start" --> C["currentStep = 0; create marker"]
    B -- "yes: resume" --> D["keep currentStep"]
    C --> E["remaining = target_steps - currentStep"]
    D --> E
    E --> F["sim.step(remaining)"]
    F --> G{"stderr has NaN/Inf?"}
    G -- "yes" --> H["nan_streak+1; resample velocities; rollback after 2"]
    H --> F
    G -- "job killed" --> I["SLURM --requeue or launch_campaign resubmit"]
    I --> B
    G -- "clean end" --> J["saveCheckpoint + touch simulation.finished"]
```

Sources: [production.sl](multitemp_aamd/slurm/production.sl#L2-L12), [README.md](multitemp_aamd/README.md#L97-L113)

## Two Engines, One Contract: `stock` vs `cupotential`

The `engine` key in `config/sim.yaml` selects the OpenMM engine: `stock` (standard OpenMM, the default) or `cupotential` (NVIDIA cuPotential plugin, roughly 2× faster on GPU, opt-in). `setup.sh` resolves this key into an environment/script pair and bakes it into every generated SLURM script: `stock` → `tools/omm-env` running `run_production.py` / `run_equilibrate.py`; `cupotential` → `tools/cupotential-env` running `run_production_cupotential.py` / `run_equilibrate_cupotential.py`. Both engines share an identical *restart contract* — same arguments, same reporters, same checkpoint/step-accounting — so the resilience wrappers are engine-agnostic.

| Aspect | `stock` engine | `cupotential` engine |
|---|---|---|
| Environment | `tools/omm-env` (OpenMM CUDA) | `tools/cupotential-env` (OpenMM + `nv_openmm_plugin`) |
| Production script | `run_production.py` | `run_production_cupotential.py` |
| LJ/NBFIX handling | native from `GromacsTopFile` | tabulated `acoef/bcoef` CustomNonbondedForce rebuilt as analytic LJ, fused with Coulomb into one `nv.NonbondedForce` |
| GPU speed | baseline | ~2× on GPU |
| Validation required | none | `--check` (LJ energy rel. error; accept only ~1e-6 or better) |
| NaN velocity resampling (`MD_REASSIGN_VEL`) | not read by the script | honored: resamples velocities, keeps `currentStep` |
| Checkpoint compatibility | **not interchangeable** across engines (enforced by `.engine` lock) | |

The cupotential conversion exists because water-scaled force fields (e.g. `amber03ws`) load into OpenMM as a tabulated `CustomNonbondedForce`, which the plugin cannot accelerate. `convert_to_cupotential` detects the uniform hub scaling lambda (protein–water interactions) from the table plus explicit per-pair A/B corrections for non-uniform overrides such as ion pairs, and reproduces the tabulated LJ to single-precision roundoff. `check_lj` (invoked via `run_production_cupotential.py -f system --check`) evaluates total potential energy with and without conversion on identical coordinates and prints the relative error.

Sources: [sim.default.yaml](multitemp_aamd/config/sim.default.yaml#L18-L22), [setup.sh](multitemp_aamd/setup.sh#L65-L75), [run_production_cupotential.py](multitemp_aamd/openmm/run_production_cupotential.py#L66-L89), [cupotential_convert.py](multitemp_aamd/openmm/cupotential_convert.py#L1-L20), [cupotential_convert.py](multitemp_aamd/openmm/cupotential_convert.py#L107-L134), [README.md](multitemp_aamd/README.md#L62-L72)

## Engine Identity Is Baked In — and Locked

For each `T_<temp>` directory, `setup.sh` renders `production.sl`, `restart.sl`, and `extend.sl` from the module templates, substituting `__ENGINE__`, `__OMMENV__`, `__PROD_SCRIPT__`, `__EQUIL_SCRIPT__`, temperature, production length, walltime, and the storage-toggle flags. Because the engine is frozen into the rendered scripts, a later edit of `sim.yaml` does not silently change a running cell — the template regenerates only when `setup.sh` is re-run, and even then the lock below intervenes.

At runtime, every wrapper performs a **cuPotential preflight** (`python -c "import nv_openmm_plugin"`) before launching, and enforces an **engine lock**: the first execution writes the engine name into `.engine`, and any later submission with a different engine aborts with *"cell started with engine X, now Y; keep the same engine or start fresh."* The lock is necessary because stock and cuPotential checkpoints are binary-incompatible — resuming a stock checkpoint under the plugin (or vice versa) would silently corrupt state. A missing plugin is treated as a *configuration* problem (exit with an instruction to set `engine: stock`), deliberately **not** written to `.bad_node`, so it never consumes a node's retry budget.

```mermaid
flowchart LR
    A["config/sim.yaml: engine"] --> B{"setup.sh"}
    B -- "stock" --> C["tools/omm-env<br/>run_production.py / run_equilibrate.py"]
    B -- "cupotential" --> D["tools/cupotential-env<br/>*_cupotential.py"]
    C --> E["templated production.sl / restart.sl / extend.sl"]
    D --> E
    E --> F["preflight import nv_openmm_plugin (cupotential only)"]
    F --> G[".engine lock on first run"]
```

Sources: [setup.sh](multitemp_aamd/setup.sh#L90-L107), [production.sl](multitemp_aamd/slurm/production.sl#L31-L47), [README.md](multitemp_aamd/README.md#L62-L68)

## The Checkpoint Contract: Files, Writers, Readers

Restart safety is implemented as a small set of marker and state files with strictly separated writers and readers. The simulation core of `run_production.py` builds the OpenMM system from the GROMACS-prepped `system.gro`/`system.top` (symlinked from the parent `rep_<i>/` so prep runs once per center and all temperatures share it), with PME, 9 Å cutoffs, HBonds constraints, 1.5 amu hydrogen mass, a `LangevinMiddleIntegrator` at 4 fs, and CUDA mixed precision.

On start, the script resolves the restart source with a priority chain: if `-restart_file` was not given, it uses `state_latest.chk`; if `-restart_file` *was* given but `state_latest.chk` exists, **`state_latest.chk` wins**; only when no `state_latest.chk` exists does the explicit fallback apply. Before every load, the chosen checkpoint is copied to `state_backup.chk` — a one-level safety backup that is *overwritten each restart, not accumulated*, and which the NaN-recovery loop rolls back to (see below). The SLURM wrappers always pass `-restart_type checkpoint`; the XML `state` branch exists for portable states but is not exercised by the campaign.

| File | Written by | Read by | Role |
|---|---|---|---|
| `state_latest.chk` | `CheckpointReporter` every 1 ns + final `saveCheckpoint` | production on every (re)start | the resume point |
| `state0.chk` | `run_equilibrate.py` (final) | `production.sl` | equilibration end; gates skip-of-equil and seeds `state_latest.chk` |
| `state_backup.chk` | `cp` before each load | NaN loop (after 2 consecutive NaNs) | one-checkpoint rollback |
| `stage_equil.txt` | `run_equilibrate.py` per stage | `run_equilibrate.py` | stage-aware equilibration resume |
| `production.started` | `run_production.py` (first start only) | `run_production.py` | distinguishes first start from resume |
| `simulation.finished` | `run_production.py` (completion) | `launch_campaign.sh`, `join_trajectories.sh` | training target reached |
| `extension_<N>.finished` | `extend.sl` runs | launcher, status tool | staged extension target |
| `traj<N>.nc` | `NetCDFReporter` (protein subset, 50 ps) | `join_traj.py`, `campaign_status.py` | trajectory segment per restart |
| `thermo1.out`, `thermo2.out`, … | `StateDataReporter` (1000 steps ≈ 4 ps) | analysis | thermodynamics, name-incremented per restart |
| `.engine` | wrappers (first run) | wrappers (every run) | engine identity lock |
| `.resubmit_count`, `.extend_count_<N>` | `launch_campaign.sh` | same | resubmit budget |
| `.bad_node` | GPU probe | launcher | broken-GPU node record |

Sources: [production.sl](multitemp_aamd/slurm/production.sl#L51-L72), [run_production.py](multitemp_aamd/openmm/run_production.py#L115-L131), [run_production.py](multitemp_aamd/openmm/run_production.py#L145-L152), [README.md](multitemp_aamd/README.md#L91-L95)

## Step Accounting: The Convergence Guarantee

The heart of restart safety is a **step-accounting contract** between the checkpoint and a single marker file. The checkpoint loaded at startup may be *either* the equilibration end state (first production start) *or* a production checkpoint (resume after preemption) — and the equilibration run leaves its own steps in the integrator's counter, which must **not** count toward the production target. `run_production.py` therefore distinguishes the two cases with `production.started`: on the first start it zeroes `sim.currentStep` and creates the marker; on every resume it keeps `currentStep`, which now tracks production progress exclusively.

The target is cumulative: `target_steps = round(runTime × 250000)` where 250 000 steps × 4 fs = 1 ns and `runTime` is the *total* production length in ns. The script computes `remaining = target_steps - currentStep` and calls `sim.step(remaining)` — so repeated preempt/requeue cycles converge to exactly the requested length, and an already-satisfied target short-circuits with *"Production target already reached from checkpoint; nothing to run."* Before touching the finish marker, a final `saveCheckpoint('state_latest.chk')` guarantees the marker never implies state that isn't durably checkpointed.

> [!TIP]
> The `production.started` marker — not the checkpoint — is what decouples the production counter from equilibration. Deleting it makes the next resume zero `currentStep` and re-run the *full* target on top of already-simulated time; treat it as part of the run's state, like `state_latest.chk` itself.

Sources: [run_production.py](multitemp_aamd/openmm/run_production.py#L191-L221), [run_production.py](multitemp_aamd/openmm/run_production.py#L222-L231), [run_production_cupotential.py](multitemp_aamd/openmm/run_production_cupotential.py#L150-L161)

## Extension Passes and the Marker Chain

`extend.sl` re-uses the identical production core to push a finished cell to a longer `total_ns` target: it fills `PROD=__EXTEND__` and passes `--finished-marker extension_<total_ns>.finished`, so the base training marker `simulation.finished` is preserved while the extension gets its own marker. Because `-t` is cumulative, the step-accounting code runs only the remainder into the *same* trajectory files — no directory juggling, no double counting. Markers chain over staged extensions (e.g. `simulation.finished` at 200 ns → `extension_500.finished` → `extension_750.finished`), and `campaign_status.py` discovers every `extension_<N>.finished` present to report progress against the current target.

Sources: [extend.sl](multitemp_aamd/slurm/extend.sl#L14-L17), [extend.sl](multitemp_aamd/slurm/extend.sl#L84-L98), [campaign_status.py](multitemp_aamd/campaign_status.py#L13-L24)

## Hardened Production Loop: NaN Auto-Restart

The SLURM wrappers do not trust a single invocation of the production script. They wrap it in a retry loop tuned for **high-temperature numerical blow-ups**, which are expected at 420–460 K. Each attempt's stderr is teed into `attempt_<N>.err` and matched against a broadened regex (`is nan|is inf|energy is (nan|inf)|particle (coordinate|position) is (nan|inf)|unstable`):

| Failure signature | Response |
|---|---|
| NaN/Inf in stderr | increment `nan_streak`, sleep 10 s, retry (up to `MAX_RETRIES=10`) |
| NaN streak ≥ 1 | export `MD_REASSIGN_VEL=1` — the next run resamples velocities after loading the restart state, perturbing a reproducible blow-up while keeping `currentStep` |
| NaN streak ≥ 2 and `state_backup.chk` exists | roll back: `cp state_backup.chk state_latest.chk` (at most ~1 ns of progress lost) |
| any non-NaN exit code | stop immediately and exit — a real bug, not instability |
| `simulation.finished` observed | break, declare success |

The velocity-resampling hook is implemented in the cuPotential production script (`sim.context.setVelocitiesToTemperature` on a flagged restart); the stock script does not read `MD_REASSIGN_VEL`, so on the stock engine NaN recovery relies on retry + rollback alone. `restart.sl` is the manual-resume variant of the same loop — identical NaN handling, but no equilibration stage and no `--requeue`, since a human decides when to resubmit.

> [!TIP]
> The rollback target `state_backup.chk` is refreshed on *every* startup, so it is always exactly one checkpoint (≤1 ns) behind `state_latest.chk` — the worst-case cost of a rollback is bounded, and the rollback can never loop on stale state.

Sources: [production.sl](multitemp_aamd/slurm/production.sl#L74-L94), [restart.sl](multitemp_aamd/slurm/restart.sl#L45-L63), [run_production_cupotential.py](multitemp_aamd/openmm/run_production_cupotential.py#L112-L116)

## Stage-Aware Equilibration: Four Checkpoints to `state0.chk`

Equilibration itself is restart-safe at a finer granularity than production. The staged protocol in `run_equilibrate.py` is: (1) energy minimization with 5 kcal/mol/Å² heavy-atom positional restraints, (2) gradual heating 100 K → target T in 50 K steps of 500 ps with restraints held, (3) 5 ns NVT at target T with restraints reduced to 1 kcal/mol/Å², (4) 5 ns free NVT. Restraints are a `CustomExternalForce` on protein heavy atoms only, keyed by a global `kheavy` parameter with per-particle reference positions `x0/y0/z0` captured from the input coordinates.

Restart granularity comes from `stage_equil.txt`, which records the last completed stage (1–4) or `done`; `state_latest.chk` is saved after every stage. On restart, completed stages are skipped, the checkpoint is loaded, and — critically — `kheavy` is re-set to the value appropriate for the *current* stage, since the restraint strength is stage-dependent state that a checkpoint alone would not restore. A `done` value short-circuits the script entirely. On completion, `state0.chk` is written as the handoff artifact: `production.sl` uses its existence to skip re-equilibration on requeue and to seed `state_latest.chk` for the first production start (the seed is copied unconditionally-if-missing, so production always has a restart file even when equilibration finished in a previous job).

Note the `-t/--runTime` argument is accepted for compatibility but the stage lengths are fixed by the protocol; the campaign length knob is `train_ns`, enforced by production's step accounting, not by equilibration.

Sources: [run_equilibrate.py](multitemp_aamd/openmm/run_equilibrate.py#L1-L24), [run_equilibrate.py](multitemp_aamd/openmm/run_equilibrate.py#L107-L133), [run_equilibrate.py](multitemp_aamd/openmm/run_equilibrate.py#L182-L215), [run_equilibrate.py](multitemp_aamd/openmm/run_equilibrate.py#L216-L253), [production.sl](multitemp_aamd/slurm/production.sl#L60-L72)

## Idempotent Relaunching and Failure Budgets

Above the per-job mechanisms sits an idempotent campaign launcher. `launch_campaign.sh` can be re-run periodically; for each cell it applies a fixed decision list: finished (`simulation.finished`, or the extension marker in `--extend` mode) → skip; job name found in `squeue` → skip; resubmit count ≥ `--max-resubmit` (default 20) → skip with a warning to investigate; otherwise submit `production.sl`, which resumes from `state_latest.chk` via the step-accounting contract. A `--dry-run` mode prints the decisions without submitting.

Two guardrails refine the budget. First, a **GPU-probe failure does not count against the resubmit budget** — the job never ran, so charging it would retire a trajectory that has not actually failed once; the launcher clears the per-cell `.bad_node` flag after resubmitting. Second, all `.bad_node` records across the campaign are aggregated into one campaign-wide `--exclude` list, because a node whose GPU cannot create a context is broken for *every* trajectory, not just the one that discovered it. In `--extend` mode the launcher flips its marker to `extension_<total_ns>.finished`, switches to `extend.sl`, uses a per-target count file `.extend_count_<N>`, and only extends cells whose base `simulation.finished` exists. `campaign_status.py` complements this read-only: it reconstructs the marker chain, measures per-cell trajectory length from NetCDF frame counts (0.05 ns/frame), and emits consistency warnings when a marker claims more time than the measured frames show (unjoined or stale joins, missing segments).

Sources: [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L10-L20), [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L68-L96), [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L99-L150), [campaign_status.py](multitemp_aamd/campaign_status.py#L13-L24), [README.md](multitemp_aamd/README.md#L97-L113)

## Trajectory Continuity: Segments, Overlaps, and Joins

Restart safety has a storage-visible side effect: every production (re)start allocates a fresh numbered output set via `check_file` (`traj1.nc` → `traj2.nc` → …, same for `thermo*.out` and optional DCDs), because blindly reopening would overwrite or corrupt existing frames. A resumed run therefore writes *overlapping* data — resuming from a checkpoint re-records frames already present at the tail of the previous segment — so an interrupted cell leaves `traj1.nc, traj2.nc, …` whose union contains duplicated frames at every restart boundary.

`join_traj.py` collapses these segments into one continuous trajectory: it loads `traj[0-9]*.nc` in index order (the glob deliberately excludes `traj_equil.nc`, and index 0 / `traj0.nc` is dropped as equilibration), trims from each segment every frame at or after the next segment's first timestamp, skips empty/corrupt stub files that a job killed before its first frame (32-byte header-less files, or 4 kB headers with no coordinates variable), warns on detected gaps larger than the 50 ps frame interval, and optionally cuts to the first `--max-ns` of production before writing `traj_joined.nc`.

```mermaid
flowchart LR
    S1["traj1.nc"] --> T{"trim frames >= next segment start"}
    S2["traj2.nc"] --> T
    S3["traj3.nc ..."] --> T
    T --> J["traj_joined.nc"]
    J -- "--train: cut at train_ns" --> K["traj_train.nc"]
    K --> L["AMINO feature reduction"]
    J --> M["ensemble validation / build_reference"]
```

The campaign-level wrapper `join_trajectories.sh` applies this to every `rep_<i>/T_<temp>` that carries `simulation.finished` (unless `--force`), and supports `--train` to emit `traj_train.nc` — the training window cut at `train_ns` — as a separate file. The downstream handoff is explicit: AMINO and the training pickle read `traj_train.nc`; validation and `build_reference` read `traj_joined.nc`, falling back to the raw `traj*.nc` segments when no joined file exists (single-segment or legacy runs). [AMINO Feature Reduction](13-amino-feature-reduction) and [Sampling and Nearest-Neighbour Backmapping](16-sampling-and-nearest-neighbour-backmapping) consume these artifacts.

Sources: [run_production.py](multitemp_aamd/openmm/run_production.py#L153-L172), [join_traj.py](multitemp_aamd/join_traj.py#L57-L101), [join_traj.py](multitemp_aamd/join_traj.py#L104-L112), [join_trajectories.sh](multitemp_aamd/join_trajectories.sh#L42-L72), [README.md](multitemp_aamd/README.md#L115-L128)

## Storage Knobs: Water DCD and Portable XML States

Two trajectory-side and one checkpoint-side outputs are opt-in because of their disk cost, and both are configured in `sim.yaml` and baked into the rendered SLURM scripts as environment variables by `setup.sh`:

| Config key → env var | Default | Effect |
|---|---|---|
| `save_water_dcd` → `SAVE_WATER_DCD` | off | full-system DCD *with* water; the dominant disk cost (~150× an `.nc` frame) |
| `water_dcd_ns` → `SAVE_WATER_DCD_NS` | 10 ns | DCD frame interval when enabled |
| `save_xml_state` → `SAVE_XML_STATE` | off | portable `state_latest.xml` every 1 ns; roughly doubles checkpoint storage |

The always-on outputs are deliberately minimal: the protein-subset NetCDF (50 ps frames, `"not water"` selection — what the analysis pipeline consumes), `state_latest.chk` every 1 ns, and the thermo reporter. This keeps the per-cell footprint proportional to the science (protein conformations), not the solvent.

Sources: [run_production.py](multitemp_aamd/openmm/run_production.py#L153-L185), [sim.default.yaml](multitemp_aamd/config/sim.default.yaml#L32-L35), [setup.sh](multitemp_aamd/setup.sh#L77-L81)

## Where This Fits and What to Read Next

This page is the runtime half of the MD campaign; the setup half — rendering the per-cell directories, the GROMACS prep array, and the first submissions — is covered in [MD Campaign Orchestration](10-md-campaign-orchestration). The physics parameters fed into the engine (force field, water model, `ff_select`/`water_select`) are treated in [IDP Force Fields and Water Models](11-idp-force-fields-and-water-models). For the files this stage produces and how they flow into learning thermodynamics, see [Run Directory Contract and Data Flow](6-run-directory-contract-and-data-flow), then continue to [AMINO Feature Reduction](13-amino-feature-reduction). The full key reference for `engine`, `train_ns`, `total_ns`, and the storage toggles lives in [Configuration Reference](18-configuration-reference), and cluster-level deployment concerns in [HPC Deployment with SLURM](19-hpc-deployment-with-slurm).
