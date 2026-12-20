

`md.ini` is the single control file that drives a TOPO coarse-grained simulation. It is consumed by the canonical runner (`python -m topo.mdrun -f md.ini`), parsed by `topo.read_simulation_config` into a `SimulationConfig` dataclass, and its values are routed into system building, integrator setup, temperature protocols, and reporting. This page is the complete key reference: file-format rules, every recognized option with its default and units, the annealing protocol grammar, validation behavior, and worked recipes drawn from the repository's tutorials.

Sources: [mdrun.py](topo/mdrun/mdrun.py#L1-L27), [config.py](topo/utils/config.py#L1-L20), [config.py](topo/utils/config.py#L323-L352)

## File Format and Parsing Rules

A topo control file is a **flat list of `key = value` lines** — section headers are optional decoration whose names carry no meaning. Every setting in the file is collapsed into one synthetic `[OPTIONS]` section before parsing, so a key that is written is a key that is applied, regardless of which header it sits under. Inline comments starting with `#` or `;` are stripped, `%` in a value is literal data (interpolation is disabled), and keys are lower-cased so `MD_Steps` and `md_steps` are identical. Two structural guarantees are pinned by the test suite: a file with no settings raises `ValueError` instead of silently running on defaults, and a **repeated key is a hard `ValueError`** (never last-one-wins, since silently picking one value would change the run's physics without saying so).

Sources: [config.py](topo/utils/config.py#L257-L320), [config.py](topo/utils/config.py#L221-L232), [test_config_header.py](tests/test_config_header.py#L23-L96), [test_config_header.py](tests/test_config_header.py#L152-L161)

> [!TIP]
> The header-stripping regex is anchored to whole lines (`^\[[^\]\n]*\]$`), which is deliberate: it keeps a *value* like `box_dimension = [10, 10, 10]` from being blanked out as a header — an unanchored pattern there would silently turn PBC off and change the physics with no error. Conversely, an indented `[...]` is read as a value continuation, not a header, because configparser treats indented lines as continuations of the previous value.

The parsing pipeline below shows how a raw `md.ini` becomes a running OpenMM simulation. `read_ini` flattens the file, `read_simulation_config` applies types and OpenMM units, and the resulting `SimulationConfig` feeds the shared engine and the temperature protocol module.

```mermaid
flowchart TD
    A["md.ini<br/>flat key = value lines"] --> B["read_ini()<br/>topo/utils/config.py"]
    B -->|"strip headers,<br/>prepend [OPTIONS]"| C["ConfigParser<br/>one flat section"]
    C -->|"type conversion +<br/>unit application"| D["SimulationConfig<br/>dataclass"]
    D --> E["engine.build_system<br/>model, n_copies, nstcomm"]
    D --> F["engine.setup_simulation<br/>integrator, platform, restart"]
    D --> G["mdrun.protocol<br/>quench + production schedule"]
    E --> H["OpenMM Simulation"]
    F --> H
    G --> H
```

Sources: [config.py](topo/utils/config.py#L294-L320), [config.py](topo/utils/config.py#L323-L371), [mdrun.py](topo/mdrun/mdrun.py#L67-L83)

**Boolean vocabulary.** Flags accept `y / yes / t / true / on / 1` and `n / no / f / false / off / 0`, case-insensitive; anything else raises `ValueError`. Numeric step values accept underscore separators (`md_steps = 500_000` → 500000).

Sources: [config.py](topo/utils/config.py#L29-L41), [config.py](topo/utils/config.py#L331-L333)

## Run Control and Reporting Keys

These keys govern how long the production phase runs and what gets written where. Note two subtleties: `nstchk` falls back to the *file's* `nstxout` when omitted, and `nstcomm` is opt-in — center-of-mass removal suits a single chain but couples the drift of multiple independent chains, so multi-copy runs should leave it unset.

| Key | Type | Default | Description |
|---|---|---|---|
| `md_steps` | int | `10000` | Integration steps of the **production phase**; underscores allowed. On restart this is the *total* target step count (see below). |
| `dt` | float | `0.015` ps | Langevin integration timestep, multiplied by `unit.picoseconds` at parse time. |
| `nstxout` | int | `5000` | Steps between trajectory (DCD) frames. |
| `nstlog` | int | `5000` | Steps between `.log` energy lines. |
| `nstchk` | int | `nstxout` | Steps between checkpoint writes; defaults to the file's `nstxout` when omitted. |
| `nstcomm` | int | unset (`None`) | Center-of-mass motion removal frequency; adds a `CMMotionRemover` only when set. Leave unset for `n_copies > 1`. |
| `log_precision` | int | `4` | Decimal places for float columns in the `.log`; `None`/empty disables rounding. |
| `log_width` | int | `14` | Minimum `.log` column width for aligned fixed-width output; `None` disables. |

Sources: [config.py](topo/utils/config.py#L48-L67), [config.py](topo/utils/config.py#L372-L398), [engine.py](topo/engine.py#L80-L85), [md.ini (A3)](tutorials/A3_restart_and_outputs/md.ini#L27-L33), [md.ini (A4)](tutorials/A4_multicopy/md.ini#L36-L39)

## Model and Bond Keys

The `model` key selects the coarse-grain force field (`topo` is currently the only supported value), while `constraints` selects bond treatment: `AllBonds` renders all backbone bonds rigid via constraint solving, and `none` (or an empty value) leaves harmonic bonds flexible.

| Key | Type | Default | Description |
|---|---|---|---|
| `model` | str | `topo` | Coarse-grain model passed to `buildCoarseGrainModel`. |
| `constraints` | str | `AllBonds` | `AllBonds` = rigid bonds; `none` / empty = flexible harmonic bonds. |
| `constraint_tolerance` | float | `1e-5` | Relative integrator tolerance; only meaningful when `constraints = AllBonds`. |

Sources: [config.py](topo/utils/config.py#L68-L74), [config.py](topo/utils/config.py#L399-L408)

## Thermostat Keys

Temperature coupling selects a Langevin thermostat. Units are applied **only when `tcoupl` is on**: `ref_t` becomes kelvin and `tau_t` becomes an inverse-picosecond friction coefficient (divide-by-`picoseconds`). `tau_t` is the Langevin coupling constant — smaller values mean gentler coupling (production typically `0.05`); annealing demos deliberately use large values (`1.0`) so the system reaches `t_high` quickly.

| Key | Type | Default | Description |
|---|---|---|---|
| `tcoupl` | bool | `yes` | Enables the Langevin thermostat. |
| `ref_t` | float | `300` K | Target temperature. Also the **low/refold** temperature when annealing. |
| `tau_t` | float | `0.05` ps⁻¹ | Friction / coupling time constant (inverse time). |

Sources: [config.py](topo/utils/config.py#L76-L79), [config.py](topo/utils/config.py#L410-L417), [config.py](topo/utils/config.py#L344-L351), [md.ini (A6)](tutorials/A6_anneal_quench/md.ini#L19-L22)

## Temperature Protocol Keys (Annealing)

Setting `anneal = yes` turns one constant-temperature run into a **two-phase protocol**. A *quench phase* holds the system at `t_high` (and, for a linear ramp, cools toward `ref_t`) and writes `<outname>_quench.dcd/.log` **without checkpointing** — it is a short one-time prep that is never restarted. A *production phase* then runs `md_steps` at `ref_t` into the usual `<outname>.dcd/.log`, checkpointed and restartable. The step clock resets to 0 at the phase boundary, so `anneal_steps` is strictly separate from `md_steps` and the grand total is `anneal_steps (+ anneal_ramp_steps) + md_steps`. There is no `t_low` key: `ref_t` is always the low/refold temperature.

Sources: [mdrun.py](topo/mdrun/mdrun.py#L14-L27), [config.py](topo/utils/config.py#L81-L94), [mdrun.py](topo/mdrun/mdrun.py#L86-L112), [protocol.py](topo/mdrun/protocol.py#L1-L14)

```mermaid
flowchart LR
    A["Quench phase<br/>hold t_high for anneal_steps<br/>writes &lt;outname&gt;_quench.dcd/.log<br/>(no checkpoint)"] -->|"linear ramp only:<br/>cool t_high → ref_t over<br/>anneal_ramp_steps in<br/>anneal_ramp_increments"| B["Phase boundary<br/>T-jump lands here<br/>step clock reset to 0"]
    B --> C["Production phase<br/>md_steps at ref_t<br/>writes &lt;outname&gt;.dcd/.log<br/>checkpointed, restartable"]
```

Sources: [protocol.py](topo/mdrun/protocol.py#L16-L43), [mdrun.py](topo/mdrun/mdrun.py#L96-L112)

| Key | Required with `anneal = yes` | Default | Description |
|---|---|---|---|
| `anneal` | — | `no` | Switches on the two-phase protocol. Requires `tcoupl = yes` (asserted). |
| `t_high` | **yes** — `ValueError` if missing | `None` | High/unfolding temperature in kelvin. |
| `anneal_steps` | **yes**, `> 0` | `0` | Quench-phase steps held at `t_high`; separate from `md_steps`. |
| `anneal_ramp` | validated | `jump` | `jump` = instantaneous drop to `ref_t` at the boundary; `linear` = discrete cooling ramp. |
| `anneal_ramp_steps` | only if `linear` | `0` | Quench-phase steps spent ramping `t_high → ref_t`. |
| `anneal_ramp_increments` | only if `linear` | `20` | Number of discrete temperature steps; the final increment lands exactly on `ref_t`. |

Sources: [config.py](topo/utils/config.py#L419-L445), [protocol.py](topo/mdrun/protocol.py#L16-L39)

The two ramp styles answer different scientific questions, and the tutorial pair makes the trade-off explicit: the delta quench gives clean folding kinetics at a single well-defined temperature, while the slow linear cool maximizes refolding yield but convolves cooling with folding.

| Aspect | `anneal_ramp = jump` | `anneal_ramp = linear` |
|---|---|---|
| Quench-phase stages | Single hold at `t_high` (`anneal_steps`) | Hold at `t_high` + `anneal_ramp_increments` cooling stages |
| Quench-phase length | `anneal_steps` | `anneal_steps + anneal_ramp_steps` |
| Drop to `ref_t` | Instantaneous at phase boundary | Gradual across `anneal_ramp_steps` |
| Use case | Folding kinetics (standard Go-model protocol) | Simulated annealing toward the native minimum |
| Reference config | [md.ini (A6)](tutorials/A6_anneal_quench/md.ini#L25-L33) | [md_linear.ini (A6)](tutorials/A6_anneal_quench/md_linear.ini#L25-L33) |

Sources: [protocol.py](topo/mdrun/protocol.py#L20-L39), [md.ini (A6)](tutorials/A6_anneal_quench/md.ini#L4-L10), [md_linear.ini (A6)](tutorials/A6_anneal_quench/md_linear.ini#L4-L11)

> [!TIP]
> On restart with `anneal = yes`, the runner **skips the quench entirely** and resumes production from the checkpoint's step count — the checkpoint is production-relative because the quench reset the step clock. This is why the quench phase writes no checkpoint: it is one-time preparation whose state is carried into production through the live context, not through a file.

## Periodic Boundary and Pressure Keys

Pressure coupling is only meaningful with a periodic box, so `pcoupl = yes` asserts `pbc = yes`. The box can be given as a scalar (expanded to a cube) or an explicit `[x, y, z]` JSON-style list, in nanometers. A defensive fallback keeps the flags consistent: if `pbc = yes` but the box value is invalid or empty, parsing logs the condition and **silently switches `pbc` off** so downstream code never acts as if PBC were active over a boxless system.

| Key | Type | Default | Description |
|---|---|---|---|
| `pbc` | bool | `no` | Enables periodic boundary conditions. |
| `box_dimension` | float or list | `None` | Scalar `L` → cubic `[L, L, L]`; or explicit `[x, y, z]` list (JSON parsing), in nm. |
| `pcoupl` | bool | `no` | Enables pressure coupling; **requires** `pbc = yes`. |
| `ref_p` | float | `1.0` bar | Reference pressure (parsed with `unit.bar`). |
| `frequency_p` | int | `25` | Pressure coupling frequency in steps. |

Sources: [config.py](topo/utils/config.py#L96-L103), [config.py](topo/utils/config.py#L447-L478), [test_config_header.py](tests/test_config_header.py#L99-L118)

## Input Structure Keys

`pdb_file` is the structure the model is built from (and the default starting coordinates). The optional keys adjust provenance: `init_position` swaps in different starting coordinates for a fresh run (atom count must match the built system or the run aborts), `domain_def` points at the domain/contact-scaling definition, and `stride_output_file` supplies precomputed STRIDE secondary-structure assignments — omit it and STRIDE is run automatically, provided `stride` is on your `PATH`. These optional paths are forwarded to the model builder only when set, so the builder's own defaults apply otherwise; on restart the build-time force check is skipped because the checkpoint state, not the input structure, is what gets simulated.

| Key | Type | Default | Description |
|---|---|---|---|
| `pdb_file` | path | `None` | Input structure for model building and default coordinates. |
| `init_position` | path | `None` | Starting coordinates for a fresh run; atom count must equal the built system. |
| `domain_def` | path | `None` | Domain definition (YAML) controlling contact scaling per domain. |
| `stride_output_file` | path | `None` | Precomputed STRIDE output; auto-runs STRIDE when absent. |

Sources: [config.py](topo/utils/config.py#L105-L111), [config.py](topo/utils/config.py#L480-L490), [config.py](topo/utils/config.py#L140-L158), [engine.py](topo/engine.py#L144-L157), [md.ini (A7)](tutorials/A7_idr_mixed_protein/md.ini#L11-L13)

## Output and Checkpoint Keys

All generated files land in one self-contained folder using the template `<output_dir>/<outname><suffix>`, so relocating or renaming a run is a two-key edit. The `checkpoint` key overrides the default checkpoint location; this is what lets a restart configuration point back at a stage-1 checkpoint that lives elsewhere.

| Key | Type | Default | Description |
|---|---|---|---|
| `output_dir` | str | `traj` | Folder for every generated file (created if missing, including parents). |
| `outname` | str | `traj` | Base name for all outputs. |
| `checkpoint` | path | `None` | Explicit checkpoint path; defaults to `<output_dir>/<outname>.chk`. |

Sources: [config.py](topo/utils/config.py#L113-L117), [config.py](topo/utils/config.py#L492-L495), [config.py](topo/utils/config.py#L186-L202), [config.py](topo/utils/config.py#L160-L170)

A single run produces the following file family (names shown for the defaults `output_dir = traj`, `outname = traj`):

| File | Producer | Condition |
|---|---|---|
| `traj/traj.dcd` | Trajectory frames every `nstxout` | always |
| `traj/traj.log` | Energy log lines every `nstlog` | always |
| `traj/traj.psf` | Single-chain topology dump | always |
| `traj/traj.chk` | Checkpoint every `nstchk` | always (production phase) |
| `traj/traj_runinfo.log` | Run provenance header/metadata | always |
| `<pdb-stem>_CA.pdb` | Native structure at CG (CA-only) resolution | always |
| `traj/traj_multi.psf` | Combined multi-copy topology | `n_copies > 1` |
| `traj/traj_quench.dcd/.log` | Quench phase trajectory/log | `anneal = yes` |

Sources: [engine.py](topo/engine.py#L47-L85), [engine.py](topo/engine.py#L168-L200), [mdrun.py](topo/mdrun/mdrun.py#L101-L111)

## Hardware Keys

`device = GPU` selects the CUDA platform in mixed precision on device 0; anything else selects the CPU platform. `ppn` is read only when `device = CPU`, where it sets the thread count.

| Key | Type | Default | Description |
|---|---|---|---|
| `device` | str | `CPU` | `GPU` → CUDA (mixed precision, `DeviceIndex = 0`); otherwise CPU platform. |
| `ppn` | int | `1` | CPU threads; only parsed when `device = CPU`. |

Sources: [config.py](topo/utils/config.py#L119-L121), [config.py](topo/utils/config.py#L204-L218), [config.py](topo/utils/config.py#L497-L501)

## Multi-Copy Keys

`n_copies` replicates the built system into that many **non-interacting copies** within one simulation — a GPU-utilization strategy that yields N independent trajectories in a single run (split afterwards per chain). `copy_shift` spaces the copies along x in nm so they start separated.

| Key | Type | Default | Description |
|---|---|---|---|
| `n_copies` | int | `1` | Number of non-interacting chain copies in one simulation. |
| `copy_shift` | float | `5.0` nm | x-translation between replicated copies at setup. |

Sources: [config.py](topo/utils/config.py#L123-L125), [config.py](topo/utils/config.py#L503-L507), [mdrun.py](topo/mdrun/mdrun.py#L8-L12), [md.ini (A4)](tutorials/A4_multicopy/md.ini#L28-L31)

## Restart and Minimization Keys

`restart = yes` loads positions *and* velocities from the checkpoint resolved by `checkpoint_path()`. Two coupled behaviors matter for correctness: `restart = yes` **forces `minimize` off** regardless of what the file says (minimizing a loaded checkpoint state is meaningless), and `md_steps` is interpreted as the **total target step count**, not additional steps — the runner reads the step count from the checkpoint and integrates only the remainder. If `restart = yes` but the checkpoint file is missing, the run prints a warning and starts fresh from `init_position` (or `pdb_file`) with Boltzmann velocities at `ref_t`, rather than failing.

| Key | Type | Default | Description |
|---|---|---|---|
| `restart` | bool | `no` | Continue from checkpoint; forces `minimize` off; `md_steps` becomes the total target. |
| `minimize` | bool | `yes` | Energy-minimize the input before dynamics (typically `no` for native structures). |

Sources: [config.py](topo/utils/config.py#L127-L129), [config.py](topo/utils/config.py#L509-L515), [engine.py](topo/engine.py#L123-L139), [md_restart.ini (A3)](tutorials/A3_restart_and_outputs/md_restart.ini#L7-L9), [md_restart.ini (A3)](tutorials/A3_restart_and_outputs/md_restart.ini#L36-L38)

## Validation Rules and Error Behavior

The parser fails loudly wherever a silent fallback would change the physics. The table below is the complete set of conditions checked at parse or setup time, with the exact failure mode to expect in each case.

| Condition | Behavior | Raised where |
|---|---|---|
| Same key set twice (any headers) | `ValueError: '<key>' is set more than once (line N)` | parser |
| File has no `key = value` lines | `ValueError: no settings found` | parser |
| Line is not a comment or `key = value` | `configparser.ParsingError` with the **real** line number (header offset corrected) | parser |
| `anneal = yes` without `tcoupl = yes` | `AssertionError` | parser |
| `anneal = yes` without `t_high` | `ValueError` | parser |
| `anneal_steps ≤ 0` with `anneal = yes` | `ValueError` | parser |
| `anneal_ramp` not `jump`/`linear` | `ValueError` | parser |
| `pcoupl = yes` without `pbc = yes` | `AssertionError` | parser |
| `pbc = yes` with invalid/empty `box_dimension` | logged; `pbc` silently switched **off** (flags stay consistent) | parser |
| `init_position` atom count ≠ system particles | `SystemExit` with counts | engine |
| `restart = yes` but checkpoint file missing | warning printed; fresh start, Boltzmann velocities at `ref_t` | engine |

Sources: [config.py](topo/utils/config.py#L282-L320), [config.py](topo/utils/config.py#L419-L478), [config.py](topo/utils/config.py#L366-L369), [config.py](topo/utils/config.py#L235-L254), [engine.py](topo/engine.py#L123-L139), [engine.py](topo/engine.py#L148-L157)

## Recipe Index

Each repository tutorial carries a hand-commented `md.ini` demonstrating one configuration theme. Use this index to jump from intent to a complete, tested file.

| Goal | Keys that matter | Reference config |
|---|---|---|
| Minimal equilibrium run | `pdb_file`, `md_steps`, `tcoupl`, `ref_t`, `tau_t`, `output_dir`, `outname`, `nstxout`, `nstlog`, `device`, `ppn`, `restart`, `minimize` | [md.ini (A1)](tutorials/A1_single_domain_quickstart/md.ini) |
| Tune checkpoint frequency | `nstchk` (independent of `nstxout`) | [md.ini (A3)](tutorials/A3_restart_and_outputs/md.ini#L29) |
| Continue from a checkpoint | `restart = yes`, `md_steps` as total, identical `pdb_file`/`output_dir`/`outname` | [md_restart.ini (A3)](tutorials/A3_restart_and_outputs/md_restart.ini) |
| Many non-interacting copies | `n_copies`, `copy_shift`, `nstcomm` unset | [md.ini (A4)](tutorials/A4_multicopy/md.ini) |
| Delta (T-jump) quench | `anneal = yes`, `t_high`, `anneal_steps`, `anneal_ramp = jump` | [md.ini (A6)](tutorials/A6_anneal_quench/md.ini) |
| Linear slow-cool anneal | `anneal_ramp = linear`, `anneal_ramp_steps`, `anneal_ramp_increments` | [md_linear.ini (A6)](tutorials/A6_anneal_quench/md_linear.ini) |
| Mixed folded + disordered protein | `domain_def` with disordered regions, `stride_output_file` | [md.ini (A7)](tutorials/A7_idr_mixed_protein/md.ini) |

Sources: [tutorials/A1_single_domain_quickstart/md.ini](tutorials/A1_single_domain_quickstart/md.ini#L1-L53), [tutorials/A3_restart_and_outputs/md_restart.ini](tutorials/A3_restart_and_outputs/md_restart.ini#L1-L43), [tutorials/A4_multicopy/md.ini](tutorials/A4_multicopy/md.ini#L1-L49), [tutorials/A6_anneal_quench/md.ini](tutorials/A6_anneal_quench/md.ini#L1-L58)

## Where to Go Next

The configuration surface documented here connects directly to the behaviors it controls. For the checkpoint/restart mechanics behind `restart`, `nstchk`, and `checkpoint`, continue to [Restart & Checkpointing](12-restart-and-checkpointing); for the physics and file layout behind the `anneal*` key family, see [Annealing & Quench Protocols](14-annealing-and-quench-protocols); for the replication machinery behind `n_copies`, see [Multi-copy Parallelism](13-multi-copy-parallelism); for how the parsed values become an OpenMM context, see [Simulation Engine Internals](7-simulation-engine-internals); for interpreting the `.log`/`.dcd`/`.chk` files these keys generate, see [Outputs & Log Files](5-outputs-and-log-files); and for the `domain_def`/`stride_output_file` inputs consumed at model build time, see [Contact Matrix Construction](9-contact-matrix-construction) and [Per-Residue Parameters](10-per-residue-parameters).
