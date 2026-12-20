

Long production runs in TOPO routinely outlive a scheduler's wall-clock limit, a GPU allocation, or an SSH session. This page explains how the `topo.mdrun` runner survives interruption: what the checkpoint file actually stores, how `restart = yes` changes the way a run boots, why `md_steps` means *total* steps rather than *additional* steps, and how the engine layers append-mode reporting on top of OpenMM's checkpoint mechanism to produce one unbroken trajectory across many invocations. Everything here concerns **MD-level checkpointing** (the `traj/traj.chk` mechanism in `topo/engine.py`); the optimizer's planned resume design and the synthesis runner's separate resume machinery are only cross-referenced at the end.

## Why a Full-State Checkpoint, Not Just Coordinates

The checkpoint that TOPO writes — `<output_dir>/<outname>.chk`, i.e. `traj/traj.chk` by default — is an OpenMM checkpoint, not a PDB. It captures the **full dynamical state**: positions *and* velocities, plus the integrator's step counter. That last element is what makes arithmetic restarts possible at all: when a restarted process calls `simulation.context.getState().getStepCount()`, it recovers exactly how many steps the previous process completed, so the runner can compute the remainder deterministically instead of trusting the user to count. This is why the tutorial describes a restarted run as picking up "exactly where it left off (not just the coordinates)" — momenta are continuous, so the Langevin trajectory has no thermodynamic discontinuity at the restart boundary.

Sources: [README.md](tutorials/A3_restart_and_outputs/README.md#L28-L31), [engine.py](topo/engine.py#L139-L148)

There are two write paths for this file. During the run, a `CheckpointReporter` saves the context every `nstchk` steps — so the **maximum work lost to a crash is `nstchk` steps**, which you can tune independently of trajectory-frame frequency (`nstxout`). Then, unconditionally at the end of every invocation, `finalize_simulation` calls `simulation.saveCheckpoint(ctx.checkpoint)` once more, guaranteeing the on-disk checkpoint reflects the final state even if the last interval between periodic writes wasn't reached.

> [!TIP]
> Decouple `nstchk` from `nstxout` on cluster jobs: sparse frames (`nstxout = 5000`) with frequent checkpoints (`nstchk = 500`) shrink your crash-loss window to 500 steps of redone work without bloating the DCD file. The parser makes `nstchk` default to `nstxout` only when you omit it, so setting one never silently moves the other.

Sources: [engine.py](topo/engine.py#L246-L254), [engine.py](topo/engine.py#L268-L271), [simulation_control.rst](docs/usage/simulation_control.rst#L244-L247), [config.py](topo/utils/config.py#L380-L383)

## The Restart Decision, In One Diagram

All restart logic converges on two lines inside `setup_simulation`. First, the checkpoint path is resolved — the explicit `checkpoint` option if set, otherwise `<output_dir>/<outname>.chk`. Then the gate: `restart_active = cfg.restart and Path(checkpoint).is_file()`. Note the *and*: requesting a restart is not sufficient; the checkpoint must physically exist. If `restart = yes` but the file is missing, the runner prints a warning identifying the fallback coordinate source and proceeds as a fresh run with Boltzmann velocities — it never hard-fails, because on a scheduler the checkpoint may legitimately not exist yet (e.g. a run killed during a quench phase, covered below).

```mermaid
flowchart TD
    A["read_simulation_config(md.ini)<br/>restart = yes forces minimize = no"] --> B{"restart = yes?"}
    B -- "no" --> C["FRESH START<br/>coords: init_position or pdb_file<br/>velocities: Boltzmann draw at ref_t<br/>done_steps = 0"]
    B -- "yes" --> D{"checkpoint<br/>file exists?"}
    D -- "no" --> E["print warning:<br/>'restart=yes but checkpoint not found'"]
    E --> C
    D -- "yes" --> F["loadCheckpoint(.chk)<br/>positions + velocities + step counter"]
    F --> G["done_steps = getStepCount()<br/>steps_planned = md_steps − done_steps"]
    G --> H["reporters attach in APPEND mode<br/>traj.log / traj.dcd continue"]
    C --> I["reporters attach fresh<br/>files start clean"]
    H --> J["run only the remaining steps"]
    I --> J
```

Sources: [engine.py](topo/engine.py#L124-L148), [simulation_control.rst](docs/usage/simulation_control.rst#L272-L275)

The coordinate-sourcing logic also explains a subtlety worth knowing before you set `init_position` alongside `restart = yes`: on a *successful* restart, `init_position` is ignored entirely because both coordinates and velocities come from the checkpoint. It only takes effect on fresh starts (or on the fallback path when the checkpoint is missing). A fresh run validates `init_position` against the system's particle count and exits with a clear error on mismatch.

Sources: [engine.py](topo/engine.py#L149-L161), [simulation_control.rst](docs/usage/simulation_control.rst#L268-L271)

## Configuration: The Options That Move

A restart requires exactly **one** semantic change (`restart = yes`) plus a correct reading of `md_steps`. Everything else — `output_dir`, `outname`, `pdb_file` — must remain *identical* between stages, because the resolved checkpoint path and the append targets are all derived from those three values. Here is the complete set of restart-relevant options:

| Option | Default | Role in a restart |
|--------|---------|-------------------|
| `restart` | `no` | Load positions/velocities/step counter from the checkpoint instead of building a fresh state. Forced to imply `minimize = no` at parse time. |
| `md_steps` | `10000` | **Total** target step count of the production phase, not an increment. The engine runs `md_steps − done_steps`. |
| `checkpoint` | `<output_dir>/<outname>.chk` | Explicit path override; normally leave unset so all stages share one run folder. |
| `nstchk` | `nstxout` | Checkpoint write frequency; independent of trajectory frames. Your crash-loss granularity. |
| `minimize` | `yes` | Irrelevant on restart — the parser *forces* it off, since a checkpoint state is already equilibrated and re-minimizing would destroy momenta. |
| `init_position` | unset | Starting coordinates for fresh runs only; ignored when a restart actually loads. |

Sources: [simulation_control.rst](docs/usage/simulation_control.rst#L236-L247), [simulation_control.rst](docs/usage/simulation_control.rst#L268-L279), [config.py](topo/utils/config.py#L492-L495), [config.py](topo/utils/config.py#L509-L515)

The cumulative interpretation of `md_steps` deserves emphasis because it inverts most people's intuition from other MD packages. Tutorial A.3's stage 1 runs 5000 steps with `md_steps = 5000`; stage 2 does *not* set `md_steps = 5000` to add another 5000 — it sets `md_steps = 10000`, and the engine computes `remaining = 10000 − done_steps = 5000`. Internally, `setup_simulation` sets `steps_planned = cfg.md_steps - done_steps` on a restart versus the full `cfg.total_steps()` on a fresh run, and the protocol driver (`run_protocol`) skips any schedule stages already fully consumed and steps only the remainder of a partially-completed stage.

> [!TIP]
> `md_steps` being cumulative makes restarts **idempotent**: re-running a completed stage computes `remaining = 0` and steps nothing, so a batch script can blindly re-invoke `topo-mdrun -f md_restart.ini` after every preemption until the target step count is reached — it is self-healing by construction. This is the pattern the tutorial recommends for cluster resubmission loops.

Sources: [engine.py](topo/engine.py#L163-L177), [protocol.py](topo/mdrun/protocol.py#L74-L94), [md_restart.ini](tutorials/A3_restart_and_outputs/md_restart.ini#L4-L5), [README.md](tutorials/A3_restart_and_outputs/README.md#L33-L39)

## A Two-Stage Restart Walkthrough

Tutorial A.3 exercises the full loop in about two seconds of compute. Stage 1 (`md.ini`, `restart = no`, `md_steps = 5000`) produces `traj/traj.chk`, `traj/traj.log`, and `traj/traj.dcd` through step 5000. Stage 2 (`md_restart.ini`) flips one line — `restart = yes` — and raises `md_steps` to 10000. The console prints `Restart simulation from step: 5000`, the loaded state's potential energy is reported (the build-time force check is deliberately skipped on restart via `check_forces=False`, since the checkpoint state — not the input PDB — is what will be simulated), and the reporters append, extending the same `.log` and `.dcd` to step 10000.

```mermaid
flowchart LR
    subgraph S1["Stage 1 · md.ini · restart = no"]
        A["integrate steps 0 → 5000"] --> B["traj.chk (every nstchk)<br/>traj.log + traj.dcd: 0–5000"]
    end
    subgraph S2["Stage 2 · md_restart.ini · restart = yes"]
        C["load traj.chk<br/>done_steps = 5000"] --> D["remaining = 10000 − 5000<br/>integrate 5000 → 10000<br/>APPEND to log/dcd"]
    end
    B --> C
    D --> E["one continuous record<br/>single traj.log / traj.dcd 0–10000"]
```

Sources: [README.md](tutorials/A3_restart_and_outputs/README.md#L45-L72), [md.ini](tutorials/A3_restart_and_outputs/md.ini#L29-L37), [md_restart.ini](tutorials/A3_restart_and_outputs/md_restart.ini#L36-L41), [config.py](topo/utils/config.py#L112-L127)

The two control files differ in exactly the ways the restart contract demands:

| Aspect | `md.ini` (stage 1) | `md_restart.ini` (stage 2) |
|--------|--------------------|----------------------------|
| `restart` | `no` | `yes` |
| `md_steps` | `5000` | `10000` (total: 5000 done + 5000 more) |
| `minimize` | `no` | unset — forced off by the parser |
| `nstchk` | `1000` (decoupled from `nstxout = 500`) | omitted (irrelevant; checkpoint not rewritten until finalize) |
| `output_dir` / `outname` / `pdb_file` | `traj` / `traj` / `P0CX28_clean.pdb` | identical — must match |

Sources: [md.ini](tutorials/A3_restart_and_outputs/md.ini#L25-L37), [md_restart.ini](tutorials/A3_restart_and_outputs/md_restart.ini#L26-L41)

The restart-relevant output files, and what happens to each across a restart:

| File | Restart behavior |
|------|------------------|
| `traj/traj.chk` | Read at boot (`loadCheckpoint`); rewritten every `nstchk` and again at finalize. |
| `traj/traj.log` | **Appended** — the fixed-width energy log continues without a second header. |
| `traj/traj.dcd` | **Appended** — the DCD grows; the trajectory is never split or overwritten. |
| `traj/traj_final.pdb` | Overwritten with the new last conformation; reusable as `init_position` to seed a *different* fresh run. |
| `traj/traj_runinfo.log` | Records this invocation's provenance, including whether it restarted and where coordinates/velocities came from. |

Sources: [README.md](tutorials/A3_restart_and_outputs/README.md#L78-L89), [simulation_control.rst](docs/usage/simulation_control.rst#L380-L389), [engine.py](topo/engine.py#L178-L210)

## Inside the Engine: Append-Mode Reporters and the Resume Math

The mechanism that keeps the record unbroken lives in `attach_reporters`. On every invocation the runner *replaces* `simulation.reporters` wholesale — this is what lets the annealing protocol swap file sets between phases — and constructs the `DCDReporter` and the fixed-width `topoReporter` with an `append` flag. The runner passes `append=ctx.restart_active`, so a restarted process opens the existing files in append mode instead of truncating them. A restart therefore never produces `traj.1.dcd`, `traj.2.dcd` fragments; there is exactly one trajectory file per phase for the life of the run.

Sources: [engine.py](topo/engine.py#L213-L265), [mdrun.py](topo/mdrun/mdrun.py#L93-L127)

The resume arithmetic is delegated to `run_protocol`, which treats a schedule as a list of `(temperature, n_steps)` stages and a `done_steps` cursor *relative to the start of that schedule*. Stages whose cumulative end is at or before `done_steps` are skipped outright; a stage straddling the cursor runs only `stage_end − done_steps` additional steps. For the single-stage equilibrium schedule this reduces to `simulation.step(md_steps − done_steps)`, which is precisely the `remaining` computation the tutorial describes — but the same code also handles multi-stage annealing schedules resuming mid-ramp.

Sources: [protocol.py](topo/mdrun/protocol.py#L74-L94)

Finally, provenance is preserved. `write_run_start` records whether the run restarted, the checkpoint path, the planned step count, and human-readable coordinate/velocity sources (`checkpoint (...)` vs. `pdb_file (...)` vs. `Boltzmann distribution`), so a `_runinfo.log` tells the full history of a multi-invocation run. The module is designed as a pure side channel — the `[run]`/`[software]`/`[hardware]` sections are written *before* stepping, so even a crashed process leaves a "what was attempted" record.

Sources: [engine.py](topo/engine.py#L178-L210), [runinfo.py](topo/utils/runinfo.py#L1-L26)

## Restarts and the Anneal Protocol

One interaction matters enough to state precisely, even though annealing mechanics belong to [Annealing & Quench Protocols](14-annealing-and-quench-protocols). When `anneal = yes`, a run has a hot quench phase (written to `<outname>_quench.*`) followed by production (`<outname>.*`). The quench phase attaches its reporters with `checkpoint=False` — it never writes the checkpoint — and when production begins the step/time clock is reset to zero, so the single `traj.chk` holds **production-relative** state only. The consequence: `restart = yes` resumes production directly and skips the quench (it is a one-time preparation whose result is already baked into the checkpoint), while a process killed *during* the quench has no checkpoint to load and falls back to the fresh-start path, redoing the quench from scratch.

Sources: [mdrun.py](topo/mdrun/mdrun.py#L93-L127), [simulation_control.rst](docs/usage/simulation_control.rst#L341-L349), [engine.py](topo/engine.py#L163-L177)

## Failure Modes & Troubleshooting

| Symptom | Cause | Fix |
|---------|-------|-----|
| `[warning] restart=yes but checkpoint not found` | The `.chk` was deleted, or `output_dir`/`outname`/`checkpoint` changed between stages so the resolved path no longer matches. | Keep stage-N configs byte-identical in the path-defining options; verify `traj/traj.chk` exists before submitting stage 2. |
| Restart "works" but starts from step 0 with fresh velocities | The warning above fired and the fallback fresh-start path ran. | Same as above — the warning is the tell; don't ignore it. |
| `minimize = yes` in the restart config has no effect | Parser behavior, not a bug: `restart` forces `minimize` off at parse time. | Expected. A checkpoint state must not be re-minimized (it would destroy the loaded momenta). |
| `init_position` seems ignored on restart | Documented behavior: on a successful restart both coordinates and velocities come from the checkpoint. | Use `init_position` only for fresh runs; it still applies on the missing-checkpoint fallback. |
| Re-running the finished stage 2 does nothing | Idempotency: `done_steps = 10000`, `remaining = 0`. | Nothing to fix — this is the safe-resubmission guarantee. |

Sources: [engine.py](topo/engine.py#L127-L148), [config.py](topo/utils/config.py#L509-L515), [simulation_control.rst](docs/usage/simulation_control.rst#L268-L271), [README.md](tutorials/A3_restart_and_outputs/README.md#L74-L76)

## Where To Go Next

The restart options above are a subset of the full control file; for every key and its defaults, see [md.ini Configuration Reference](11-md-ini-configuration-reference). To see restarts interacting with a two-phase temperature schedule, continue to [Annealing & Quench Protocols](14-annealing-and-quench-protocols). For the complete output-file catalog (formats, columns, analysis loaders), see [Outputs & Log Files](5-outputs-and-log-files); the multi-invocation pattern generalizes naturally to [Multi-copy Parallelism](13-multi-copy-parallelism) runs on shared GPUs. Two related-but-distinct mechanisms should not be confused with this one: the nscale optimizer's round-level resume is a *draft design* that deliberately reuses the same `round_N/traj/traj.chk` checkpoints described here ([nscale Ladder Optimizer](17-nscale-ladder-optimizer)), and the co-translational synthesis runner has its own stage-folding resume machinery ([Synthesis Resume & Movie Tools](24-synthesis-resume-and-movie-tools)). To run the walkthrough yourself, start at [Tutorial Roadmap](4-tutorial-roadmap) and follow `A3_restart_and_outputs/` after completing A.1.