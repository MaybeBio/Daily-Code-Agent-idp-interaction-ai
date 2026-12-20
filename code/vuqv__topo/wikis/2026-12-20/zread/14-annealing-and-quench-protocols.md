

This page explains how `topo.mdrun` drives a simulation through a **temperature protocol** instead of a single constant temperature: hold the protein hot enough to unfold, then bring it back down to `ref_t` to observe refolding — via either an instantaneous delta T-jump or a linear cooling ramp. It covers the two-phase data model, the schedule construction code, every `md.ini` option, the runner's execution flow (including the reporter-file split and checkpoint policy), restart semantics, and the physical calibration of hold lengths against thermostat coupling. The runnable counterpart to this page is Tutorial A.6.

Sources: [protocol.py](topo/mdrun/protocol.py#L1-L20), [mdrun.py](topo/mdrun/mdrun.py#L14-L26), [README.md](tutorials/A6_anneal_quench/README.md#L1-L16)

## The Two-Phase Protocol Model

A *protocol* is a list of `(temperature, n_steps)` stages, executed in order by a single OpenMM `Simulation`. With annealing enabled, the runner builds up to **two** schedules, each writing into its own output-file set. The **quench phase** (only when `anneal = yes`) holds at `t_high` and — for a linear ramp — cools down to `ref_t`, writing `<outname>_quench.dcd` / `.log`. The **production phase** runs `md_steps` at `ref_t`, writing the usual `<outname>.dcd` / `.log`; for a plain equilibrium run this is the *whole* schedule.

Sources: [protocol.py](topo/mdrun/protocol.py#L3-L11), [mdrun.py](topo/mdrun/mdrun.py#L84-L118)

Two design invariants follow. First, `anneal_steps` is **separate** from `md_steps`: the grand total is `quench_steps() + md_steps`, and `md_steps` becomes *only* the production length. Second, `ref_t` is always the low / refold temperature — there is no separate `t_low` key. Because the phases write disjoint files, your `traj.dcd` contains only the `ref_t` ensemble: the hot part never contaminates the trajectory you analyze.

Sources: [protocol.py](topo/mdrun/protocol.py#L13-L15), [README.md](tutorials/A6_anneal_quench/README.md#L24-L46)

```mermaid
flowchart LR
    subgraph QP["Quench phase  ->  traj_quench.dcd / traj_quench.log"]
        B["Hold at t_high (600 K)<br/>for anneal_steps"] --> C{"anneal_ramp"}
        C -->|jump| D["no ramp stage —<br/>hold is the whole phase"]
        C -->|linear| E["staircase cooling<br/>t_high to ref_t over<br/>anneal_ramp_steps"]
    end
    subgraph PP["Production phase  ->  traj.dcd / traj.log"]
        F["md_steps at ref_t (300 K)<br/>step clock reset to 0"]
    end
    D -->|"T-jump lands exactly<br/>at the phase boundary"| F
    E -->|"ramp ends exactly on ref_t"| F
```

| Phase | Temperature | Step budget | Output files | Checkpoint written? |
|---|---|---|---|---|
| Quench | `t_high` (→ linear ramp to `ref_t`) | `anneal_steps` (+ `anneal_ramp_steps` if linear) | `<outname>_quench.dcd`, `<outname>_quench.log` | No |
| Production | `ref_t` | `md_steps` | `<outname>.dcd`, `<outname>.log` | Yes (`.chk`) |

Sources: [mdrun.py](topo/mdrun/mdrun.py#L96-L112), [engine.py](topo/engine.py#L213-L265), [README.md](tutorials/A6_anneal_quench/README.md#L26-L36)

> [!TIP]
> The quench is deliberately treated as **one-time preparation that is never restarted**: `attach_reporters(..., checkpoint=False)` disables checkpointing during the quench, the step/time clock is reset to zero when production begins, and the single `<outname>.chk` therefore holds *production state only* — so a restart behaves exactly like restarting a normal run, and the production log's `Step` column starts at 0.

Sources: [mdrun.py](topo/mdrun/mdrun.py#L96-L107), [engine.py](topo/engine.py#L233-L236), [README.md](tutorials/A6_anneal_quench/README.md#L38-L52)

## Temperature Schedules in Code

Both schedules are pure functions of the parsed `SimulationConfig`. `production_schedule(cfg)` is trivially `[(cfg.ref_t, cfg.md_steps)]`. `quench_schedule(cfg)` returns `[]` when annealing is off; otherwise it always starts with the hold stage `[(cfg.t_high, cfg.anneal_steps)]` and appends cooling stages only for the linear mode.

Sources: [protocol.py](topo/mdrun/protocol.py#L24-L40), [protocol.py](topo/mdrun/protocol.py#L57-L59)

**`jump` mode** — the schedule stays `[(t_high, anneal_steps)]`. The actual quench to `ref_t` happens *at the phase boundary*, when production starts and the integrator setpoint changes, so the delta T-jump lands exactly between the `_quench` and production files. Folding then proceeds at a single, well-defined temperature — the standard Gō-model folding-kinetics protocol.

Sources: [protocol.py](topo/mdrun/protocol.py#L29-L31), [md.ini](tutorials/A6_anneal_quench/md.ini#L24-L31), [README.md](tutorials/A6_anneal_quench/README.md#L70-L77)

**`linear` mode** — the hold is followed by `anneal_ramp_increments` discrete cooling stages spanning `anneal_ramp_steps`, each of `base = anneal_ramp_steps // n_inc` steps. The temperature of increment *i* is defined at its **end**: `T_i = t_high + (t_low − t_high) · (i / n_inc)`, so the final increment lands *exactly* on `ref_t`; the integer-division remainder is deliberately pushed onto the last increment so no steps are lost.

Sources: [protocol.py](topo/mdrun/protocol.py#L41-L53), [md_linear.ini](tutorials/A6_anneal_quench/md_linear.ini#L24-L31)

Worked example from `md_linear.ini` (`t_high=600`, `ref_t=300`, `anneal_steps=1500`, `anneal_ramp_steps=3000`, `increments=10` → `base=300`):

| Increment *i* | End temperature | Steps |
|---|---|---|
| hold | 600 K | 1500 |
| 1 | 570 K | 300 |
| 2 | 540 K | 300 |
| … | … | 300 |
| 10 | 300 K (= `ref_t`, remainder included) | 300 |

Total quench = 1500 + 10×300 = 4500 steps; the runner prints `600 K x 1500 -> 570 K x 300 -> ... -> 300 K x 300`, and the grand total is 4500 + 3000 = 7500 steps.

Sources: [protocol.py](topo/mdrun/protocol.py#L45-L53), [README.md](tutorials/A6_anneal_quench/README.md#L155-L170)

The console summary itself is produced by `describe_schedule`, which formats each stage as `T K x n` joined by ` -> ` (e.g. `600 K x 3000 -> 300 K x 3000`).

Sources: [protocol.py](topo/mdrun/protocol.py#L62-L71), [mdrun.py](topo/mdrun/mdrun.py#L88-L89)

### jump vs. linear — when to use which

| `anneal_ramp` | Mechanics | Refolding behavior | Best for |
|---|---|---|---|
| `jump` (default) | Pure hold at `t_high`; instantaneous drop at the phase boundary | Folding at a single, well-defined temperature | Folding *kinetics* — measuring how fast the protein refolds |
| `linear` | Hold at `t_high`, then staircase cool to `ref_t` inside the quench phase | Cooling convolved with folding; slow cooling avoids kinetic traps | Refolding *yield* / structure recovery (classic simulated annealing) |

Sources: [README.md](tutorials/A6_anneal_quench/README.md#L70-L84), [md_linear.ini](tutorials/A6_anneal_quench/md_linear.ini#L1-L14)

## Configuration Reference

All keys live in the same flat `md.ini` alongside the usual settings and are read only when `anneal = yes` (parsing is centralized in `topo.read_simulation_config`; see [md.ini Configuration Reference](11-md-ini-configuration-reference) for the non-protocol options).

Sources: [config.py](topo/utils/config.py#L419-L445), [simulation_control.rst](docs/usage/simulation_control.rst#L50-L60)

| Option | Type (default) | Constraint | Description |
|---|---|---|---|
| `anneal` | bool (`no`) | requires `tcoupl = yes` | Master switch. `no` → constant-`ref_t` equilibrium, one phase, one file set. |
| `t_high` | float [K] (none) | **required** when `anneal = yes` | High / unfolding temperature held during the quench phase. |
| `anneal_steps` | int (`0`) | `> 0` | Quench-phase steps held at `t_high`. Separate from `md_steps`; must span many thermal relaxation times and long enough to unfold. |
| `anneal_ramp` | str (`jump`) | `jump` or `linear` | Selects delta T-jump vs. gradual cool-down. |
| `anneal_ramp_steps` | int (`0`) | `linear` only | Quench-phase steps spent ramping `t_high → ref_t`, added *on top of* `anneal_steps`. |
| `anneal_ramp_increments` | int (`20`) | `linear` only | Number of discrete temperature steps in the ramp; the last lands exactly on `ref_t`. |

Sources: [config.py](topo/utils/config.py#L108-L113), [README.md](tutorials/A6_anneal_quench/README.md#L88-L104)

**Validation rules** enforced at parse time — a misconfigured protocol fails before any hardware is touched:

| Condition | Failure |
|---|---|
| `anneal = yes` with `tcoupl = no` | assertion: *"annealing requires temperature coupling (tcoupl = yes)"* |
| `t_high` absent or empty | `ValueError`: *"anneal = yes requires t_high"* |
| `anneal_steps ≤ 0` | `ValueError`: *"requires anneal_steps > 0"* |
| `anneal_ramp` not `jump`/`linear` | `ValueError` listing the two valid values |

Sources: [config.py](topo/utils/config.py#L422-L433)

Reused, not new: `ref_t` (the low temperature), `tau_t` (thermostat coupling), `md_steps` (now the production length only), and `nstxout` / `nstlog` / `nstchk` apply to both phases' files.

Sources: [README.md](tutorials/A6_anneal_quench/README.md#L96-L101)

### Step accounting

`SimulationConfig` exposes the arithmetic explicitly so the runner and the run metadata agree on run length: `quench_steps()` adds the ramp only for the linear mode, and `total_steps()` is `quench_steps() + md_steps`.

| Mode | Quench phase | Grand total |
|---|---|---|
| `anneal = no` | 0 | `md_steps` |
| `jump` | `anneal_steps` | `anneal_steps + md_steps` |
| `linear` | `anneal_steps + anneal_ramp_steps` | `quench_steps + md_steps` |

Sources: [config.py](topo/utils/config.py#L168-L180), [README.md](tutorials/A6_anneal_quench/README.md#L103-L108)

## Runner Execution Flow

The canonical runner `topo.mdrun` shares all protocol-independent machinery with other run modes through `topo.engine` (`build_system` → `setup_simulation` → `finalize_simulation`); only the schedule and output files differ per phase. Reporters are attached **per phase** by reassigning `simulation.reporters`, which lets the quench write `_quench.*` while production writes the plain `.*` set — the `suffix` string is inserted before the file extension.

Sources: [mdrun.py](topo/mdrun/mdrun.py#L72-L82), [engine.py](topo/engine.py#L1-L9), [engine.py](topo/engine.py#L215-L224)

```mermaid
flowchart TD
    S["read_simulation_config(md.ini)<br/>validate anneal keys"] --> B["engine.build_system<br/>engine.setup_simulation"]
    B --> A{"anneal?"}
    A -->|no| E1["attach_reporters suffix='', checkpoint=True"]
    E1 --> R1["run_protocol production,<br/>resume at ctx.done_steps"]
    A -->|yes| RS{"ctx.restart_active?"}
    RS -->|yes| SK["skip quench entirely<br/>prod_done = ctx.done_steps"]
    RS -->|no| Q1["attach_reporters suffix='_quench',<br/>checkpoint=False, append=False"]
    Q1 --> RQ["run_protocol quench, done_steps=0"]
    RQ --> Z["setStepCount(0), setTime(0.0),<br/>sim.currentStep = 0"]
    Z --> P1
    SK --> P1["attach_reporters suffix='',<br/>checkpoint=True, append=active"]
    P1 --> RP["run_protocol production at ref_t"]
    RP --> F["finalize_simulation:<br/>save .chk, write _final.pdb"]
```

Sources: [mdrun.py](topo/mdrun/mdrun.py#L84-L121)

On a fresh annealed run, positions and velocities carry over in the same context across the phase boundary — so a `jump` is literally the hot structure suddenly thermostatted at `ref_t`, with no re-initialization in between. The `LangevinIntegrator` is created at `ref_t` for byte-identical equilibrium runs, but this initial setpoint is irrelevant to annealed runs because `run_protocol` calls `setTemperature` before the first step of every stage.

Sources: [mdrun.py](topo/mdrun/mdrun.py#L96-L100), [engine.py](topo/engine.py#L92-L101), [protocol.py](topo/mdrun/protocol.py#L90-L92)

## Stage Execution & Resume Semantics

`run_protocol(simulation, schedule, done_steps)` steps the simulation through one schedule, stage by stage. `done_steps` is measured **relative to the start of that schedule**: fully completed stages are skipped, and a partially completed stage runs only its remaining steps (`run = stage_end − max(consumed, done_steps)`). For a single-stage schedule this reduces to `simulation.step(n − done_steps)`.

Sources: [protocol.py](topo/mdrun/protocol.py#L74-L93)

```mermaid
flowchart TD
    S["stage (T, n)"] --> Z{"n <= 0?"}
    Z -->|yes| NX["next stage"]
    Z -->|no| SE["stage_end = consumed + n"]
    SE --> D{"stage_end <= done_steps?"}
    D -->|yes| SK["skip stage,<br/>consumed = stage_end"]
    D -->|no| RUN["run = stage_end -<br/>max(consumed, done_steps)"]
    RUN --> ST["integrator.setTemperature(T)"]
    ST --> STEP["simulation.step(run)"]
```

Sources: [protocol.py](topo/mdrun/protocol.py#L82-L93)

Because production's clock starts at 0 and the checkpoint is production-relative, **annealing + restart composes cleanly**: `restart = yes` skips the quench entirely (it is short, one-time preparation that is never redone), resumes production from `<outname>.chk` appending to the production `.dcd`/`.log`, and leaves the original `_quench.*` files untouched. To extend production, simply raise `md_steps` — `run_protocol` runs only the remaining `md_steps − done_steps`. The general checkpoint/restart mechanics are covered in [Restart & Checkpointing](12-restart-and-checkpointing).

Sources: [mdrun.py](topo/mdrun/mdrun.py#L90-L112), [engine.py](topo/engine.py#L53-L61), [README.md](tutorials/A6_anneal_quench/README.md#L190-L212)

| Scenario | Behavior |
|---|---|
| `restart = yes`, checkpoint exists | Quench skipped; production resumed at `ctx.done_steps`; `_quench.*` untouched |
| `restart = yes`, checkpoint missing | Warning printed; fresh start (Boltzmann velocities at `ref_t`) — the short quench is redone |
| Run killed *during* the quench | No checkpoint exists yet, so any later restart falls back to a fresh run |
| `md_steps` raised between stages | Production extended; only the deficit is integrated |

Sources: [mdrun.py](topo/mdrun/mdrun.py#L90-L94), [engine.py](topo/engine.py#L102-L110), [README.md](tutorials/A6_anneal_quench/README.md#L196-L212)

Keep `output_dir` / `outname` and the protocol keys identical between stages so the restart lands in the same run folder.

Sources: [README.md](tutorials/A6_anneal_quench/README.md#L212-L226)

## Physical Calibration: Hold Length vs. Thermostat Coupling

A Langevin thermostat does not change the system's temperature instantaneously, even on a `jump`: the kinetic energy relaxes toward the new setpoint over roughly `1 / tau_t`. The *setpoint* jumps, but the *system* takes about `1/tau_t` to follow. This yields two practical rules. First, `anneal_steps` must greatly exceed the relaxation time `1/tau_t` (converted to steps via `dt`), or the system never actually reaches `t_high` and will not fully unfold. Second, the hold must be long enough to lose native memory — verify unfolding (native-contact fraction *Q* → 0, `Rg` plateau) in `traj_quench.dcd`, otherwise refolding is biased by leftover native structure. Measure *Q* with the machinery described in [Native Contact Q Analysis](25-native-contact-q-analysis).

Sources: [README.md](tutorials/A6_anneal_quench/README.md#L110-L136), [mdrun.py](topo/mdrun/mdrun.py#L96-L100)

| Setting | `tau_t` [ps⁻¹] | Relaxation time | Equivalent steps (`dt = 0.015 ps`) | Viable `anneal_steps` |
|---|---|---|---|---|
| Tutorial demo (`md.ini`) | 1.0 | ≈ 1 ps | ≈ 67 | 3000 suffices |
| Typical production | 0.05 | ≈ 20 ps | ≈ 1333 | needs a many×20 ps hold (e.g. 3 ns) |

Sources: [README.md](tutorials/A6_anneal_quench/README.md#L128-L136), [md.ini](tutorials/A6_anneal_quench/md.ini#L18-L22)

> [!TIP]
> Scale the hold length with *your* friction, not with the demo numbers: the tutorial configs deliberately use `tau_t = 1.0` ps⁻¹ (fast coupling) so the short 3000-step hold reaches 600 K, while production runs at `tau_t ≈ 0.05` ps⁻¹ would need a proportionally much longer `anneal_steps` for the same unfolding.

Sources: [md.ini](tutorials/A6_anneal_quench/md.ini#L4-L8), [README.md](tutorials/A6_anneal_quench/README.md#L128-L136)

## Worked Example: Tutorial A.6

![unfold then refold trajectory](https://github.com/vuqv/topo/blob/main/tutorials/A6_anneal_quench/img/process.gif?raw=true)

*Temperature protocol (unfold → refold): the quench phase at 600 K unfolds the chain (native contacts break), then the T-jump back to 300 K lets it refold; CA trace colored N→C (blue→red).*

Sources: [README.md](tutorials/A6_anneal_quench/README.md#L18-L22)

Both demo configs use the same single-domain protein (`P0CX28`) and its calibrated `domain.yaml` (stable at 300 K, unfolds at 600 K) as Tutorial A.1 — see [Tutorial Roadmap](4-tutorial-roadmap) for the sequence. The two configs differ only in the protocol block:

| Setting | `md.ini` (jump) | `md_linear.ini` (linear) |
|---|---|---|
| `t_high` / `ref_t` | 600 K / 300 K | 600 K / 300 K |
| `anneal_steps` | 3000 | 1500 |
| `anneal_ramp_steps` / `increments` | — / — | 3000 / 10 |
| Quench total | 3000 | 4500 |
| `md_steps` | 3000 | 3000 |
| Grand total | 6000 | 7500 |
| `output_dir` | `traj_jump/` | `traj_linear/` |

Sources: [md.ini](tutorials/A6_anneal_quench/md.ini#L24-L31), [md_linear.ini](tutorials/A6_anneal_quench/md_linear.ini#L24-L31)

**Step 1 — delta T-jump run:**
```bash
topo-mdrun -f md.ini                  # == python -m topo.mdrun -f md.ini
python run_simulation.py -f md.ini    # equivalent in-folder shim
```
Expected console echo:
```
Temperature protocol [quench -> _quench.*]: 600 K x 3000
Temperature protocol [production -> .*]:    300 K x 3000  (grand total 6000 steps)
```
Outputs: `traj_jump/traj_quench.dcd` + `.log` (the 600 K hold) and `traj_jump/traj.dcd` + `.log` (the 300 K production), plus one shared `traj.chk`.

Sources: [README.md](tutorials/A6_anneal_quench/README.md#L138-L154), [mdrun.py](topo/mdrun/mdrun.py#L88-L89)

**Step 2 — verify each file holds the expected temperature** (judge the *mean*, not single frames — instantaneous CG temperatures are noisy for a small chain):
```python
import numpy as np
from topo.reporter.topo_reporter import readOpenMMReporterFile
q = readOpenMMReporterFile("traj_jump/traj_quench.log")
p = readOpenMMReporterFile("traj_jump/traj.log")
print("quench     mean T:", round(np.array(q["Temperature (K)"]).mean()))   # ~600 K
print("production mean T:", round(np.array(p["Temperature (K)"]).mean()))   # ~300 K
print("production steps :", int(np.array(p["Step"]).min()), "..",
                            int(np.array(p["Step"]).max()))                 # 100 .. 3000 (reset to 0)
```

Sources: [README.md](tutorials/A6_anneal_quench/README.md#L156-L176)

**Step 3 — linear ramp run:** `topo-mdrun -f md_linear.ini` produces the staircase schedule shown earlier; plotting `Temperature (K)` vs `Step` from `traj_linear/traj_quench.log` shows the descent 600 K → 300 K, while `traj_linear/traj.log` sits flat at 300 K.

Sources: [README.md](tutorials/A6_anneal_quench/README.md#L178-L186)

**Step 4 (optional) — confirm unfolding/refolding:** track *Q* across both trajectories; *Q* should fall toward 0 in `traj_quench.dcd` and climb toward 1 in `traj.dcd`. The demo step counts are illustrative only — increase `anneal_steps` and `md_steps` for a meaningful curve.

Sources: [README.md](tutorials/A6_anneal_quench/README.md#L187-L190)

## Troubleshooting

| Symptom | Likely cause | Fix |
|---|---|---|
| Production mean T ≠ `ref_t` in the log | Hold too short for the thermostat to relax to `t_high` | Increase `anneal_steps` to ≫ `1/tau_t` in steps |
| Protein refolds "too well" / kinetics biased | Native structure survived the quench | Verify *Q* → 0 in `traj_quench.dcd`; lengthen the hold or raise `t_high` |
| `ValueError: anneal = yes requires t_high` | Missing key | Add `t_high = <K>` |
| Assertion about `tcoupl` | Annealing with thermostat off | Set `tcoupl = yes` |
| `ValueError` on `anneal_ramp` | Typo in the mode name | Use exactly `jump` or `linear` |
| `anneal_ramp_steps` ignored | Configured while `anneal_ramp = jump` | Ramp keys are only read for `linear` |
| Restart replays the quench / no `_quench.*` appended | Expected behavior | Quench is one-time prep; restart resumes production only |

Sources: [config.py](topo/utils/config.py#L422-L436), [mdrun.py](topo/mdrun/mdrun.py#L90-L107), [README.md](tutorials/A6_anneal_quench/README.md#L110-L136)

## Where to Go Next

- [md.ini Configuration Reference](11-md-ini-configuration-reference) — full option table for all non-protocol keys.
- [Restart & Checkpointing](12-restart-and-checkpointing) — the checkpoint mechanics that the production-only policy builds on.
- [Simulation Engine Internals](7-simulation-engine-internals) — `build_system` / `setup_simulation` / `finalize_simulation`, shared by every run mode.
- [Gō-like Energy Function](8-go-like-energy-function) and [Per-Residue Parameters](10-per-residue-parameters) — why 600 K unfolds and 300 K refolds a calibrated model.
- [Native Contact Q Analysis](25-native-contact-q-analysis) — quantifying unfold/refold from the two trajectories.
- [Replica Exchange Examples](28-replica-examples-28) → [Replica Exchange Examples](28-replica-exchange-examples) — temperature control at the ensemble level, the natural extension of single-run annealing.
