

Every finished simulation task must answer one question: *what did it measure, and how much should you trust it?* This page explains how noodle-md turns raw trajectories into the two results tables — `manifest.csv` and `analysis/replicates.csv` — with a statistically honest error bar on every number. It covers the two-phase measurement architecture, the catalogue of observables, the block-averaging scheme that produces `X_err` columns, the quality diagnostics that flag untrustworthy averages, and how replicates are pooled into the final manifest. Exact definitions of every column live in [OBSERVABLES.md](OBSERVABLES.md); sequence descriptors (κ, SCD, ...) are covered separately in [Sequence Descriptors](15-sequence-descriptors).

## The Two-Phase Measurement Architecture

The central design decision is that measurement is split between the cluster's compute nodes and your login node. Phase 1 runs inside each job: `simulate.py` imports `analyse_task` and calls it immediately after each task finishes simulating, while the trajectory is still on the node's local view of the shared filesystem. The resulting averages are written directly into the task's row of that job's file (`jobs/job_NNNN.csv`), stamped with `analysed_at` — or with `analysis_error` if the measurement itself failed. Phase 2, `./noodle analyze`, does no trajectory reading at all: it merely gathers the per-task rows already computed and pools them. This is why the command "takes seconds and can be rerun at any time while a run is going."

```mermaid
flowchart TB
    subgraph phase1["Phase 1 — compute node, inside each job"]
        T["task finishes<br/>run_task()"] --> A["analyse_task()<br/>observables.py"]
        A --> R["averages into the task's row of<br/>jobs/job_NNNN.csv"]
    end
    subgraph phase2["Phase 2 — login node, any time"]
        G["./noodle analyze<br/>analyze_run.py"] -->|"gather + pool"| R
        G --> F["tasks with analysis_error<br/>→ reanalyse() from trajectory"]
        G --> O1["analysis/replicates.csv"]
        G --> O2["manifest.csv"]
        G --> O3["analysis/report.json"]
    end
```

The phase separation is resilient by construction. `run_job()` wraps the analysis call in its own `try/except`: an analysis failure never marks the simulation failed — it records `analysis_error` in the job row and moves on. Later, `gather()` in `analyze_run.py` finds completed tasks lacking `analysed_at`, and `reanalyse()` recomputes them from the trajectory into `analysis/reanalysed.csv` (loading HOOMD only then, "only when needed"). A task that fails again is reported per-task with its error message in `report.json`. This means a broken observation never destroys an expensive simulation, and conversely `./noodle analyze` remains correct even mid-run.

> [!TIP]
> The column lists `OBSERVABLES` and `DIAGNOSTICS` deliberately live in `runs.py`, not `observables.py`, so that read-only commands (`analyze`, `export`, `clean`) never import numpy, scipy and HOOMD — on a cluster's shared filesystem that import alone "can take half a minute."

Sources: [observables.py](/src/observables.py#L1-L9), [simulate.py](/src/simulate.py#L353-L363), [simulate.py](/src/simulate.py#L400-L405), [analyze_run.py](/src/analyze_run.py#L1-L24)
Sources: [analyze_run.py](/src/analyze_run.py#L41-L86), [runs.py](/src/runs.py#L256-L260), [simulate.py](/src/simulate.py#L394-L399)

## The Observable Catalogue: Three Tiers Gated by Geometry

The observable columns are organised in three tiers that mirror the simulation geometries, each computed or left empty depending on what a task actually is. `analyse_task` decides this at entry from two facts: `grafted = physics["geometry"] == "grafted"` and `brush = chains > 1`. Bulk tasks get only the chain tier; a grafted single chain adds the surface tier; a brush adds the whole-brush tier on top. In a brush, the chain-level quantities are computed per chain and per frame, then averaged over chains. Two design consequences follow: every observable `X` carries a companion `X_err`, and curves (density profiles, residue-resolved quantities) are deliberately excluded — "with thousands of tasks they would be far larger than everything else," so they are computed later from the saved trajectories.

| Tier | Gate | Columns | Measured on |
|---|---|---|---|
| Chain | every task | `rg_nm`, `rg_sq_nm2`, `rg_sd_nm`, `rh_nm`, `ree_nm`, `ree_sq_nm2`, `asphericity`, `shape_anisotropy`, `prolateness`, `transverse_rms_nm`, `nu`, `r0_nm`, `bond_cos`, `persistence_nm`, `contacts_per_residue` | each chain, each frame |
| Grafted surface | `geometry == "grafted"` | `com_height_nm`, `end_height_nm`, `max_height_nm`, `height_95_nm`, `rg_perp_nm`, `rg_par_nm`, `end_lateral_rms_nm`, `tilt_cos`, `bond_order`, `adsorbed_fraction` | each chain relative to the wall at `z_wall` |
| Brush | `chains > 1` | `brush_height_nm`, `concentration_mg_ml`, `interchain_contacts_per_residue`, `lateral_heterogeneity` | the whole brush, one frame at a time |
| Diagnostics | every task | `tau_rg_tu`, `tau_ree_tu`, `independent_samples`, `drift` | the task's time series |

The implementation returns exactly these columns, in table order, with `None` where a quantity does not apply (e.g. heights of a free chain) — so downstream tables can distinguish "not applicable" from "computed as zero." The canonical lists are the single source of truth shared by the simulator, the analyzer, and the exporters.

Sources: [runs.py](/src/runs.py#L261-L269), [observables.py](/src/observables.py#L124-L130), [observables.py](/src/observables.py#L21-L24), [observables.py](/src/observables.py#L305-L307)

## Streaming Analysis of One Task

`analyse_task` never loads a whole trajectory into memory. The GSD file is read in chunks of `CHUNK_FRAMES = 50` frames; within each chunk, chain-level quantities are vectorised as `[frame, chain, residue, xyz]` arrays, and the expensive pairwise work is bounded by `PAIRS_AT_ONCE = 1_000_000` residue pairs (~8 MB per array), with chains split into groups for a brush. Each chunk contributes to two kinds of accumulators: per-frame series (one `[frames_in_chunk, chains]` array per observable, later concatenated) and block-indexed sums (`r2_by_block`, `pairs_by_block`) that let the ν fitting be repeated per block for error estimation.

```mermaid
flowchart LR
    GSD["task_NNNN.gsd<br/>wrapped positions"] -->|"50 frames at a time"| W["make chains whole<br/>minimum-image bonds"]
    W --> S1["gyration tensor<br/>size + shape"]
    W --> S2["ends and bonds<br/>stiffness"]
    W --> S3["pair distances<br/>≤ 1M pairs at a time"]
    W --> S4["heights (grafted)<br/>wall tree + grid (brush)"]
    S1 --> ACC["streaming accumulators<br/>series[] / r2_by_block[]"]
    S2 --> ACC
    S3 --> ACC
    S4 --> ACC
    ACC --> AVG["averages + block errors"]
    ACC --> DIA["diagnostics: τ, samples, drift"]
```

Two preprocessing details are essential for correctness and worth understanding before you write your own trajectory code. First, positions in the GSD file are **wrapped into the periodic box**, so a chain can appear cut in pieces; `read_chunks` reconstructs each chain by taking every bond's minimum-image vector (`bonds -= box * round(bonds / box)`) and accumulating from residue 1 — valid because every bond is far shorter than half the box. Second, for brushes the interchain contact count uses a `cKDTree` built from the *raw* wrapped positions, made periodic in x and y only (z is not periodic for grafted systems), while the lateral-heterogeneity grid divides the surface into a √C × √C mesh of one-chain-wide cells.

Sources: [observables.py](/src/observables.py#L35-L41), [observables.py](/src/observables.py#L95-L110), [observables.py](/src/observables.py#L140-L148), [observables.py](/src/observables.py#L189-L204), [observables.py](/src/observables.py#L244-L258), [OBSERVABLES.md](OBSERVABLES.md#L300-L314)

## Block Averaging: From Correlated Frames to Error Bars

Successive trajectory frames are correlated — a chain's size cannot decorrelate faster than its relaxation time — so treating F frames as F independent samples would dramatically understate the uncertainty. The fix is **block averaging**: a series can be cut into consecutive blocks much longer than the correlation time, and those block means are (nearly) independent. The implementation is compact and strict: with `BLOCKS = 10`, `block_error` truncates the chain-averaged series to `10 × ⌊F/10⌋` values, reshapes into 10 equal blocks, and reports the standard deviation of the 10 block means (with n−1) divided by √10. A task saving fewer than `2 × BLOCKS` frames is refused outright (`ValueError`) — too little data to even attempt an error bar.

```mermaid
flowchart TB
    F["F correlated frames<br/>(one task, chains averaged)"] -->|"first 10×⌊F/10⌋ values<br/>into 10 blocks"| BM["10 block means"]
    BM -->|"std(ddof=1) / √10"| BE["X_err in replicates.csv"]
    B2["per-block R²(s)"] -->|"refit ν per block"| NERR["nu_err, r0_nm_err<br/>std of 10 fits / √10"]
    BE -->|"n ≥ 2: stdev / √n"| SEM["X_err in manifest.csv"]
    BE -->|"n = 1: block error passes through"| SEM
    R["n replicate simulations<br/>(independent seeds)"] --> SEM
```

Not every observable is a plain frame-average, so errors are propagated to first order through the nonlinear steps. Four families cover the catalogue: direct averages (error = block error of the per-frame series); quantities defined through an inverse (`rh_nm` = 1/⟨1/r⟩, error of ⟨1/…⟩ × Rh²); quantities defined through a square root (`rg_perp_nm`, `rg_par_nm`, `end_lateral_rms_nm`, error of the mean square divided by twice the value); and the scaling fit (`nu`, `r0_nm`), where the log–log regression is re-run on each block's own R²(s) and the errors are the scatter of the 10 fits / √10. One column intentionally has no error bar: `rg_sd_nm` is a fluctuation width, not a mean.

| Error family | Observables | Rule |
|---|---|---|
| Direct block average | `rg_nm`, `ree_nm`, heights, `tilt_cos`, `bond_order`, contacts, ... | std of 10 block means / √10 |
| Inverse of an average | `rh_nm` | block error of ⟨1/…⟩ × Rh² |
| √ of an average | `rg_perp_nm`, `rg_par_nm`, `end_lateral_rms_nm` | block error of mean square / (2 × value) |
| Fit repeated per block | `nu`, `r0_nm` | std of 10 per-block fits / √10 |
| None | `rg_sd_nm` | left empty by design |

Sources: [observables.py](/src/observables.py#L35-L52), [observables.py](/src/observables.py#L129-L130), [observables.py](/src/observables.py#L262-L296), [observables.py](/src/observables.py#L85-L91), [observables.py](/src/observables.py#L278-L282), [OBSERVABLES.md](OBSERVABLES.md#L230-L246)

## Diagnostics: Trust but Verify

An error bar computed from correlated data is only as honest as the assumption that blocks exceed the correlation time. Rather than hide that assumption, each task publishes four diagnostics. The autocorrelation time is computed with an FFT-based estimator (`autocorrelation` normalises by n − lag so every lag has equal weight, and uses the dot product for vectors like R_ee), truncated at the first negative lag where noise begins to dominate: τ = ½ + Σ C(k) in frames, converted to model time via `frame_time` (the step interval between saved frames × dt). From τ_Rg the code derives `independent_samples = F / (2τ_Rg)`, the effective number of independent size measurements. Finally, `drift` compares the production run's two halves: if mean Rg (or, for a grafted chain, mean centre-of-mass height) shifts between halves by more than 3 × √(e₁² + e₂²) — combining both halves' block errors — the system was still equilibrating during production.

| Diagnostic | Meaning | Flag threshold |
|---|---|---|
| `tau_rg_tu`, `tau_ree_tu` | integrated autocorrelation time of Rg / R_ee (model time units) | informational |
| `independent_samples` | F / (2τ_Rg), per chain | **< 20: averages not trustworthy** (`FEW_SAMPLES`) |
| `drift` | 1 if production's halves differ beyond 3σ | any 1: "equilibrate longer" |

The pooling stage promotes these to run-level warnings: `./noodle analyze` prints, and `report.json` records, every protein × physics row that drifted or fell below 20 independent samples, with the advice "run longer, or more replicates." Run lengths themselves are not arbitrary — production steps scale as N^2.2 (Rouse relaxation with excluded volume), which is precisely the quantity τ measures; see [Run Length Scaling and Statistics](8-run-length-scaling-and-statistics).

Sources: [observables.py](/src/observables.py#L55-L91), [observables.py](/src/observables.py#L298-L303), [simulate.py](/src/simulate.py#L353-L360), [analyze_run.py](/src/analyze_run.py#L36-L37), [analyze_run.py](/src/analyze_run.py#L201-L217), [OBSERVABLES.md](OBSERVABLES.md#L250-L270), [runs.py](/src/runs.py#L350-L367)

## Pooling Replicates into the Manifest

The result is a two-level error budget, and understanding the distinction is the key to reading the tables correctly. `analysis/replicates.csv` holds one row per task: each observable with its **within-task** error — the block-average standard error over that simulation's own frames. `manifest.csv` holds one row per protein × physics set: each observable averaged over the replicates, with the **between-replicate** standard error of the mean (stdev / √n) when n ≥ 2. Because replicates are fully independent simulations (differing only in random seed), this second level is "the most reliable error bar" — it captures genuine trajectory-to-trajectory variability that no within-trajectory estimator can see. When a protein has a single replicate, the manifest gracefully falls back to that replicate's own block error.

| | `analysis/replicates.csv` | `manifest.csv` |
|---|---|---|
| One row per | task (one protein, one physics set, one seed) | protein × physics set |
| Observable value | that task's frame-average | mean over replicates |
| `X_err` meaning | block-average SE over the task's frames | SE of the replicate mean (n ≥ 2); block error if n = 1 |
| Diagnostics | per task | τ averaged; `independent_samples` **summed**; `drift` = count of drifted replicates |

The manifest write is non-destructive and idempotent: `update_manifest` strips any results columns from a previous analysis run, keeps the launch-written condition columns untouched, and appends `replicates`, the observables with `_err`, `reduced_density`, and the diagnostics. `reduced_density` itself is a cross-row synthesis — grafting density × π × ⟨Rg²⟩ of the same protein as a *single* chain at the same temperature and salt (preferring a bulk set if one exists, else a single grafted chain) — a dimensionless crowding measure: near 1 the chains start to touch; well above, a brush. Empty cells for observables are handled consistently: replicates lacking a value are excluded from that column's mean, and rows pool only the tasks grouped by `(name, physics)`.

> [!TIP]
> All result tables are written atomically: `write_csv` writes to a `.tmp` file and `os.replace`s it in one step, so a login-node `./noodle analyze` and a compute-node job updating the same job file can never expose a half-written table to a concurrent reader.

Sources: [analyze_run.py](/src/analyze_run.py#L104-L121), [analyze_run.py](/src/analyze_run.py#L90-L101), [analyze_run.py](/src/analyze_run.py#L140-L161), [analyze_run.py](/src/analyze_run.py#L124-L137), [OBSERVABLES.md](OBSERVABLES.md#L24-L46), [OBSERVABLES.md](OBSERVABLES.md#L273-L289), [runs.py](/src/runs.py#L212-L233)

## Beyond the Tables: Computing New Quantities from Trajectories

The tables are deliberately minimal — scalars only. Curves such as brush density profiles or residue-resolved averages are not computed on the cluster: for thousands of tasks "they would be far larger than the tables." Instead, OBSERVABLES.md's final section documents the raw trajectory contract for post-hoc analysis: `trajectories/task_NNNN_<name>.gsd` files readable with `gsd.hoomd` (or MDAnalysis), with wrapped positions (chain k occupying particles k·N … (k+1)·N−1, residue 1 first), the periodic box centred on 0, and `configuration.step` for converting frame lags to model time (× dt, with tu = 0.489 ps). For grafted systems the surface sits at z_wall = −Lz/2 + 0.5 nm. Two worked examples — a binned density profile and the whole-chain reconstruction for R²(s) — mirror exactly the functions in `observables.py`, which the documentation explicitly offers "as a starting point" for your own observables.

This contract also closes the storage lifecycle. `./noodle clean` re-runs the pooling first (so results survive), records SHA-256 checksums into `trajectories.sha256`, and deletes only the trajectories of completed *and analysed* tasks — `analyze()` literally returns the set of task ids whose results are safely stored. Until deletion, trajectories remain available for exactly these post-hoc computations; the deletion protocol itself is detailed in [Run Folder File Protocol](16-run-folder-file-protocol).

Sources: [observables.py](/src/observables.py#L21-L24), [OBSERVABLES.md](OBSERVABLES.md#L292-L357), [analyze_run.py](/src/analyze_run.py#L221-L239), [clean_run.py](/src/clean_run.py#L1-L17)

## Summary and Next Steps

The observable pipeline rests on three pillars: **measure where the data is** (on the compute node, per task, with bounded memory), **error-bar every number honestly** (block averaging over correlated frames, propagated through nonlinear definitions), and **verify before trusting** (autocorrelation times, independent-sample counts, drift flags surfaced in `report.json`). The pooling layer then combines replicate-level evidence into the manifest with the statistically strongest error bar available — the scatter between independent simulations. If you want to go deeper from here:

- Understand how runs, tasks and jobs relate to what is being measured: [Core Concepts: Runs, Tasks and Jobs](3-core-concepts-runs-tasks-and-jobs)
- See where run lengths come from and why τ matters for them: [Run Length Scaling and Statistics](8-run-length-scaling-and-statistics)
- Before your own sequence-level analyses, review pre-simulation descriptors: [Sequence Descriptors](15-sequence-descriptors)
- For the complete column-by-column reference of both result tables, read [OBSERVABLES.md](OBSERVABLES.md) directly; for the command syntax, see [Command Reference](4-command-reference)
