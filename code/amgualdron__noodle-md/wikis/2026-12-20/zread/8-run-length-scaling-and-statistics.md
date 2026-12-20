

In a pipeline that screens thousands of proteins, no one can hand-tune simulation lengths per sequence. noodle-md instead derives every task's duration from a single physical quantity — the chain's slowest structural relaxation time — and then *verifies*, from each finished trajectory, whether the run actually produced statistically independent samples. This page explains the N^2.2 scaling law and its constants, the per-geometry defaults and the measurements behind them, the diagnostics (τ_Rg, independent samples, drift) that act as quality gates, and the protocol for calibrating run lengths for new physics sets. The full definition of every observable and error bar lives in [Observables and Block Errors](14-observables-and-block-errors); this page focuses on how *run length* and *statistical quality* are two sides of the same design decision.

Sources: [physics.yaml](physics.yaml#L33-L47), [runs.py](src/runs.py#L350-L367)

## Why Run Length Scales with Chain Size

A trajectory average is only trustworthy if consecutive frames are not re-sampling the same conformation. The yardstick is therefore the chain's **relaxation time** τ: the time over which Rg (or the end-to-end distance) decorrelates. Under the Langevin dynamics of the HPS model with a fixed time step `dt: 0.02` (in model time units, tu = 0.489 ps, so ~10 fs per step), τ grows like **N^2.2** — Rouse scaling for a chain with excluded volume. Because `dt` never changes, the required *step count* scales as τ/dt, and one multiplier can serve all chain lengths: a 25-mer and a 250-mer get the same number of relaxation times, just stretched by N^2.2.

Sources: [physics.yaml](physics.yaml#L9-L11), [physics.yaml](physics.yaml#L33-L39), [runs.py](src/runs.py#L350-L367), [REFERENCE.md](REFERENCE.md#L152-L158)

Every task runs in two phases: an **equilibration** phase whose frames are never saved (the chain must forget its artificial start — a straight line in bulk, a grown random walk when grafted), followed by a **production** phase during which `frames` configurations are saved evenly spaced. The multipliers implement this as `rouse_multiplier` (2) for equilibration and `production_multiplier` for production, giving steps = multiplier × N^2.2 / dt in both cases.

```mermaid
flowchart LR
    A["initial conformation<br/>(straight line or grown chain)"] --> E["equilibration<br/>2 x N^2.2 / dt steps<br/>no frames saved"]
    E --> P["production<br/>multiplier x N^2.2 / dt steps"]
    P --> F["frames saved<br/>`frames` configs, evenly spaced<br/>every save_every = production // frames steps"]
```

The exponent is not just theory: a calibration run of 35 grafted proteins (N = 22–239) measured τ_Rg = c × N^2.2 tu with c = 0.006–0.062 (median 0.021). The spread (~1.7× at a given N) follows chain expansion — expanded chains relax slowly (c correlates +0.45 with Rg/√N, −0.55 with the hydropathy-decoration descriptor `shd`), and free power-law fits (N^1.74 overall, N^2.45 for N ≥ 100, ±~0.5) are consistent with 2.2. End-to-end relaxation runs typically 2–4× longer than Rg (up to 11×), which matters when you care about `ree_nm` rather than `rg_nm`.

Sources: [physics.yaml](physics.yaml#L67-L74), [REFERENCE.md](REFERENCE.md#L185-L199), [simulate.py](src/simulate.py#L193-L218)

## The Scaling Formula and Its Knobs

The single function `run_lengths(physics, n_residues)` in `src/runs.py` turns a physics set into concrete numbers. If `equilibration_steps` / `production_steps` are set, they override the multipliers (this is how the smoke-test sets get tiny fixed lengths); otherwise the multiplier formulas apply. It also derives the frame spacing: `save_every = production // frames`, and raises a `ValueError` if the production is too short to hold the requested number of frames. The returned triple is (equilibration, production, save_every), in steps.

Sources: [runs.py](src/runs.py#L350-L367), [physics.yaml](physics.yaml#L44-L47)

`simulate.run_task` consumes this triple directly: it computes `total = equilibration + production`, reports both phases to the job file (`phase`, `step`, `total_steps`), and attaches the trajectory writer with `hoomd.trigger.Periodic(save_every, phase=equilibration % save_every)` — so the writer is only active once the integrator passes `equilibration` steps, and the first frame lands exactly at the start of production. The same `save_every × dt` is later passed to `analyse_task` as `frame_time`, the conversion factor from frame lags to model time.

Sources: [simulate.py](src/simulate.py#L266-L297), [simulate.py](src/simulate.py#L353-L363)

| setting | type | role in `run_lengths()` |
|---|---|---|
| `rouse_multiplier` | number | equilibration = multiplier × N^2.2 / dt (default 2) |
| `production_multiplier` | number | production = multiplier × N^2.2 / dt, per physics set |
| `equilibration_steps` | number or empty | fixed override of the equilibration formula |
| `production_steps` | number or empty | fixed override of the production formula |
| `frames` | int | frames saved, evenly spaced over production |

Sources: [physics.yaml](physics.yaml#L33-L47), [runs.py](src/runs.py#L350-L367)

> [!TIP]
> The frame trigger's `phase=equilibration % save_every` is what keeps the frame count exact across checkpoint resumes: the periodic trigger is anchored so its first firing coincides with step `equilibration`, meaning production always yields the same frames regardless of where the task was stopped and restarted.

## Defaults per Geometry: Measured vs. Provisional

Each physics set ships its own multiplier and frame count, and `physics.yaml` is explicit about *why*: grafted chains are the only geometry whose run length is **measured**; bulk and brush values are flagged PROVISIONAL pending calibration. The scaling table in `REFERENCE.md` section 3.6 is the authoritative summary.

| set | geometry | production multiplier | frames | basis |
|---|---|---|---|---|
| `baseline` | bulk (free chain) | 6 | 3000 | provisional: a free chain should relax faster than a grafted one |
| `grafted`, `grafted_charged`, `grafted_reversed` | single grafted chain | 8 | 2000 | measured (35 proteins, N = 22–239) |
| `brush`, `brush_charged` | 10 × 10 brush | 3 | 500 | provisional: every frame averages 100 chains (50,000 chain conformations per task) |
| `test_*` | any | fixed 2000 eq + 20000 prod | 20 | smoke tests, not physically meaningful |

Sources: [physics.yaml](physics.yaml#L33-L47), [physics.yaml](physics.yaml#L67-L74), [physics.yaml](physics.yaml#L103-L116), [physics.yaml](physics.yaml#L135-L161), [REFERENCE.md](REFERENCE.md#L160-L171)

The frame counts encode the same physics. Grafted production is 2000 frames ≈ 5 frames per Rg relaxation time at the median c. The bulk set uses 3000 closely spaced frames because free chains relax faster and τ can only be measured well with a few frames per relaxation time. The brush needs far fewer: each frame already averages over all 100 chains, so per-frame statistics converge much faster — one reason brush production can be 3 rather than 8.

Sources: [physics.yaml](physics.yaml#L67-L74), [physics.yaml](physics.yaml#L103-L116), [REFERENCE.md](REFERENCE.md#L160-L171)

> [!TIP]
> There is a closed-form rule of thumb hiding in the measurements: since production length = multiplier × N^2.2 tu and τ_Rg = c × N^2.2 tu, independent samples ≈ multiplier / (2c). This is exactly why multiplier 8 was chosen — with the worst-case c = 0.062, 8 / (2 × 0.062) ≈ 64, matching the "every protein got at least 64 independent Rg samples" guarantee in the measured comments.

## Calibrating a New Geometry: the Length-Test Protocol

When a multiplier is provisional (bulk, brush), the repository ships a dedicated **length-test physics set**: `length_test_bulk` runs the same production as baseline (multiplier 6) but with 6000 frames — one frame every 0.001 × N^2.2 tu, i.e. ~5 frames per relaxation time even at the fast end (c = 0.005). Dense sampling is what makes τ_Rg measurable in the first place: with too few frames per relaxation time, the autocorrelation function cannot be integrated reliably.

Sources: [physics.yaml](physics.yaml#L123-L133)

The protocol, spelled out in the `physics.yaml` comments, closes the loop between run length and statistics:

```mermaid
flowchart TD
    A["run length_test_bulk on varied proteins<br/>e.g. rows: 1-50, replicates: 1, max_residues: 250"] --> B["noodle analyze"]
    B --> C{"manifest checks:<br/>independent_samples >= 50<br/>drift = 0 everywhere?"}
    C -->|yes| D["c = tau_rg_tu / N^2.2<br/>chosen multiplier = 2 x c x independent samples wanted"]
    C -->|no| E["increase frames / multiplier, rerun"]
    E --> B
```

The recipe: run the test set on a diverse row selection, run `./noodle analyze`, then verify in `manifest.csv` that `independent_samples` stays at 50 or more and `drift` is 0 for every protein. From each row, `tau_rg_tu / N^2.2` recovers that protein's c, and a `production_multiplier` of 2 × c × (independent samples wanted) delivers that sample count. The same procedure is intended for brushes, whose current multiplier 3 carries an explicit caveat to check the `drift` and `independent_samples` columns of the manifest once real 10 × 10 measurements exist.

Sources: [physics.yaml](physics.yaml#L123-L133), [physics.yaml](physics.yaml#L103-L116)

## The Statistics a Task Reports

Every finished task is analysed immediately by its job (`observables.analyse_task`), and four **diagnostics** columns in `runs.py` are the pipeline's statistical self-report. They answer the question the multipliers cannot: *did this particular trajectory actually converge?*

Sources: [runs.py](src/runs.py#L256-L269), [observables.py](src/observables.py#L298-L303)

| diagnostic | computed as | watches for | healthy value |
|---|---|---|---|
| `tau_rg_tu` | integrated autocorrelation time of Rg, in frames × `frame_time` | how slow the chain really is vs. the multiplier's assumption | small relative to production length |
| `tau_ree_tu` | same for the end-to-end vector (typically 2–4× τ_Rg) | observables with slower relaxation than Rg | same |
| `independent_samples` | frames / (2 × τ_Rg) | effective sample size behind the averages | ≥ 20 (warned), ideally ≥ 50 |
| `drift` | 1 if production halves disagree by more than 3 standard errors (Rg; also COM height when grafted) | equilibration not finished or production too short | 0 |

Sources: [observables.py](src/observables.py#L21-L63), [observables.py](src/observables.py#L298-L303)

The machinery behind them: `block_error` cuts a series into 10 consecutive blocks and takes the scatter of block means as the standard error — the per-observable `X_err` columns come from this. `autocorrelation` computes a normalised FFT-based autocorrelation function averaged over chains; `correlation_frames` integrates it (1/2 + sum up to the first negative lag, where noise dominates) to get τ in frames. `drifts` compares the mean of the first production half against the second, flagging disagreement beyond 3 × hypot(err₁, err₂). Analysis requires at least 2 × BLOCKS = 20 frames, and `analyze_run.py` flags every manifest row with fewer than `FEW_SAMPLES = 20` independent samples under `look_at.few_independent_samples` in `analysis/report.json`.

Sources: [observables.py](src/observables.py#L21-L63), [observables.py](src/observables.py#L262-L272), [analyze_run.py](src/analyze_run.py#L31-L32), [analyze_run.py](src/analyze_run.py#L180-L200)

Pooling across replicates then combines these per-task diagnostics. In `analyze_run.pooled()`, each observable's manifest value is the mean of replicate means; with ≥ 2 replicates the error bar is the standard error of the mean across replicates (stdev / √n), and with a single replicate it falls back to that replicate's own block-average error. Diagnostics combine differently by nature: τ values are averaged, `independent_samples` is **summed** across replicates, and `drift` counts how many replicates were still drifting — so adding replicates directly inflates the sample budget.

Sources: [analyze_run.py](src/analyze_run.py#L80-L98), [analyze_run.py](src/analyze_run.py#L1-L20)

## What the Scaling Means for Cost

The scaling has a price side worth internalising before launching. Steps grow as N^2.2, particles grow as N, so single-chain cost grows ~N^3.2 — and a brush multiplies this by 100 chains per task, which is precisely why `run.yaml` offers `max_residues` to keep brush runs affordable. Rough pre-launch estimates assume ~1.0 million residue-steps per second on a recent core (0.6–1.2 million for brushes); `noodle launch` prints the full plan — tasks, total steps, core-hours, disk — before anything is frozen, using per-task step counts from `run_lengths()`. How those steps are split into jobs and converted into wall-clock estimates is covered in [Job Grouping and Load Balancing](10-job-grouping-and-load-balancing) and [Status Monitoring and Time Estimates](13-status-monitoring-and-time-estimates).

Sources: [run_template.yaml](src/run_template.yaml#L17-L26), [runs.py](src/runs.py#L41-L46), [REFERENCE.md](REFERENCE.md#L198-L200), [launch_run.py](src/launch_run.py#L6-L10)

## Where to Go Next

To situate this page in the physics narrative: the force field the relaxation times emerge from is defined in [HPS Model and Force Field](6-hps-model-and-force-field), and the geometries whose multipliers differ (bulk, grafted, brush) are constructed in [Simulation Geometries: Bulk, Grafted, Brush](7-simulation-geometries-bulk-grafted-brush). For the full column-by-column definition of the observables and error bars summarised above, continue to [Observables and Block Errors](14-observables-and-block-errors), and for the complete catalogue of physics-set settings including every run-length knob, see [Physics Sets Configuration Reference](17-physics-sets-config-reference). If you are about to launch a run whose lengths you have just tuned, the validation that happens at launch time is described in [Launch Workflow and Run Validation](9-launch-workflow-and-run-validation).
