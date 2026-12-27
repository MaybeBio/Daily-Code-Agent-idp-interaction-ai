

X-EISD cannot score a SAXS profile it has not first *predicted*. For the SAXS observable, back-calculation is delegated to two established external physics codes — **CRYSOL** (from the ATSAS suite) and **Pepsi-SAXS** — which X-EISD wraps as subprocess-driven helpers, normalizes their very different output formats into one shared data contract, and then feeds the result into the Gaussian log-likelihood scorer. This page explains how the two backends are invoked, how their parameters map to the command line, how their raw q/I curves are grid-aligned with your experimental data, and how the `both` mode supports cross-backend validation.

Sources: [helper.py](src/xeisd/components/helper.py#L1-L6), [score_args.py](src/xeisd/clis/score_args.py#L79-L93)

## Why SAXS Back-Calculators Are External

Unlike chemical shifts or J-couplings — where internal formulas or a Python predictor can run in-process — SAXS intensity curves require solving the scattering amplitude of the full atomic model including hydration-shell and excluded-volume corrections. Both CRYSOL and Pepsi-SAXS implement this physics independently, with different solvent models and numerics, so X-EISD treats them as pluggable executables selected by the `--saxs-backend` flag (`crysol` by default, `pepsi` as the alternative). The choice matters scientifically: the two programs parameterize the hydration layer in *different units* and use *different excluded-solvent models*, which is why X-EISD exposes separate, backend-native option sets rather than a unified abstraction.

Sources: [libcli.py](src/xeisd/libs/libcli.py#L440-L455), [libcli.py](src/xeisd/libs/libcli.py#L458-L510)

## Architecture: Two Wrappers, One Data Contract

The integration follows a strict pattern recognition: **each backend is a helper function with a different execution environment but an identical return contract** — a tuple of `(pdb_name, {'index': [q...], 'value': [I...]})`. The dispatcher `selective_calculator` inspects the `saxs_backend` argument, binds the appropriate helper via `functools.partial`, and fans the conformer pool out across workers with `pool_function(..., method='imap')`. Every returned curve is checked against a single canonical q-grid before being assembled into a `Stack` whose `mu` field carries the q-axis and whose `sigma` carries the default SAXS back-calculation uncertainty (0.006, following Lincoff et al. 2020).

```mermaid
flowchart TB
    subgraph inputs["Inputs"]
        PDB["PDB conformer pool (-pdbs)"]
        EXP["exp_*.saxs experimental curve"]
    end
    subgraph dispatch["selective_calculator"]
        SEL{"saxs_backend"}
    end
    subgraph crysol["CRYSOL backend"]
        CH["crysol_helper<br/>TemporaryDirectory + $ATSAS/bin on PATH"]
        ABS["parse model.abs<br/>skip header, q = col 0, I = col 1"]
    end
    subgraph pepsi["Pepsi-SAXS backend"]
        CMD["build_pepsi_saxs_command"]
        PH["pepsi_saxs_helper<br/>PID-suffixed .dat/.log in cwd"]
    end
    CONTRACT["Shared contract<br/>{'index': [q...], 'value': [I...]}"]
    QCHECK["q-grid equality check across conformers"]
    STACK["Stack('saxs', DataFrame,<br/>sigma=0.006, mu=q-grid)"]
    PDB --> SEL
    SEL -->|crysol| CH --> ABS --> CONTRACT
    SEL -->|pepsi| CMD --> PH --> CONTRACT
    EXP -.->|auto-derive ns / smax| SEL
    CONTRACT --> QCHECK --> STACK
```

Sources: [helper.py](src/xeisd/components/helper.py#L351-L371), [helper.py](src/xeisd/components/helper.py#L449-L503), [helper.py](src/xeisd/components/helper.py#L505-L549), [components/__init__.py](src/xeisd/components/__init__.py#L63-L75)

> [!TIP]
> The CRYSOL wrapper runs the binary inside a `TemporaryDirectory` (prefix `xeisd-crysol-`) where the input PDB is copied as `model.pdb`, so ATSAS output filenames are always predictable (`model.abs`) and no artifacts leak into your working directory. It also honors an `ATSAS` environment variable by prepending `$ATSAS/bin` to the subprocess `PATH` — a cleaner pattern than requiring ATSAS to be globally installed.

## The CRYSOL Backend

`crysol_helper` executes `crysol model.pdb --lm={lm} --ns={ns} --smax={smax} --shell={shell} --dns={dns} --dro={dro} --fb={fb}` and then reads `model.abs`, skipping the single header line and collecting column 0 as q and column 1 as intensity from every non-empty row. If the file yields no rows, it raises `ValueError('CRYSOL produced no absolute-scale data for ...')` rather than silently returning an empty curve — a deliberate fail-fast guard that keeps partially-scrambled ATSAS installations from contaminating an ensemble scan.

Sources: [helper.py](src/xeisd/components/helper.py#L37-L71)

| CLI flag | Helper kwarg | Default | Meaning (from argument help text) |
|---|---|---|---|
| `--lm` | `lm` | `20` | Number of spherical harmonics; higher = more accurate, slower |
| `--ns` | `ns` | `None` → auto | Output data points; auto-matches experimental q-points with a margin, falls back to `101` |
| `--smax` | `smax` | `None` → auto | Max scattering angle (Å⁻¹); auto-derived as experimental max q × 1.05, falls back to `0.5` |
| `--shell` | `shell` | `water` | Hydration shell model: `directional` or `water` |
| `--dns` | `dns` | `0.334` | Solvent density in e/Å³ |
| `--dro` | `dro` | `0.03` | Hydration-shell contrast in e/Å³ |
| `--fb` | `fb` | `17` | Fibonacci grid order for the directional shell |

Sources: [libcli.py](src/xeisd/libs/libcli.py#L315-L409), [helper.py](src/xeisd/components/helper.py#L55-L59)

Note the two `None` defaults: `--ns` and `--smax` are the only CRYSOL knobs that are *grid-coupled* to your experimental data. This design means the predicted curve is sampled to align naturally with the measured q-range, reducing the burden on the later interpolation step.

Sources: [libcli.py](src/xeisd/libs/libcli.py#L329-L356)

## The Pepsi-SAXS Backend

The Pepsi-SAXS path is split into a pure command builder and an executor. `build_pepsi_saxs_command` assembles `Pepsi-SAXS <pdb> -o <out> -ns <ns> -ms <smax> --esmodel <esmodel>` plus optional `--dro` (percent contrast), `--bulkSLD`, and `-n` (expansion order) — each optional flag is appended only when its value is not `None`, so omitted parameters cleanly defer to Pepsi-SAXS's own native defaults. `pepsi_saxs_helper` names its outputs `{pdb}_pepsi_{os.getpid()}.dat` and `.log` in the current working directory — embedding the PID is what makes the helper safe under the multi-worker `imap` pool, where several conformers are predicted concurrently. It parses the `.dat` skipping `#` comment lines, takes the first two whitespace-separated fields as q and intensity, raises if nothing was produced, and deletes both artifacts in a `finally` block.

Sources: [helper.py](src/xeisd/components/helper.py#L86-L167)

| CLI flag | Command flag | Default | Meaning |
|---|---|---|---|
| `--pepsi-dro-percent` | `--dro` | `None` → native default | Hydration contrast as a *percentage* of bulk solvent density |
| `--pepsi-bulk-sld` | `--bulkSLD` | `None` → native water default | Bulk solvent SLD in 10⁻⁶ Å⁻² |
| `--pepsi-ncoeff` | `-n` | `None` → adaptive | Spherical-harmonic expansion order |
| `--pepsi-esmodel` | `--esmodel` | `0` | Excluded-solvent model: `0` Fraser, `1` numeric density integration |

Sources: [libcli.py](src/xeisd/libs/libcli.py#L458-L510), [helper.py](src/xeisd/components/helper.py#L97-L111)

> [!TIP]
> The contrast parameters of the two backends are **not interchangeable**: CRYSOL's `--dro` is an absolute electron-density excess in e/Å³, while Pepsi-SAXS's `--pepsi-dro-percent` is a *fraction of the bulk SLD* — the CLI help explicitly warns "This is not the same unit as CRYSOL --dro." Also note that when `pepsi` is selected, `selective_calculator` reuses the shared `--ns`/`--smax` values for Pepsi's `-ns`/`-ms`, so the q-grid knobs are common while contrast knobs stay backend-native.

Sources: [libcli.py](src/xeisd/libs/libcli.py#L458-L469), [helper.py](src/xeisd/components/helper.py#L450-L477)

## Backend Selection and Parallel Dispatch

In `selective_calculator`, the SAXS branch is the largest dispatch block: for `pepsi` it logs a human-readable configuration summary (hydration contrast, bulk SLD, expansion order, excluded-solvent model) so the chosen physics is recorded in the run log; for `crysol` it binds all seven CRYSOL kwargs. Both paths then go through the same `pool_function` with `ncores` workers. As results stream back, the dispatcher enforces the single invariant that makes the whole design sound: **all conformers must produce identical q-grids**, enforced by `np.array_equal` against the first observed grid and a `ValueError` on mismatch. The verified grid is then stored in the SAXS `Stack`'s `mu` slot (a deliberate reuse of the mean field, since SAXS is the one module where `mu` holds an axis rather than offsets).

Sources: [helper.py](src/xeisd/components/helper.py#L417-L511), [helper.py](src/xeisd/components/helper.py#L542-L544)

## From Raw Curves to Scoring Inputs: The q-Grid Pipeline

Backend output is rarely on exactly the experimental grid, so a small alignment pipeline runs between prediction and scoring. Experimental curves are parsed tolerantly (beamline-style `q.../r.../s...` headers are detected and skipped), optionally truncated by `--saxs-qmax` or a `q·Rg` cutoff (`filter_saxs_frame`), and back-calculated curves are mapped onto the experimental q-axis by `interpolate_saxs_profiles`, which performs linear interpolation *with linear extrapolation at both ends* — so a curve slightly narrower than the data is never silently truncated to NaNs. An optional `--saxs-scale-factor` multiplies intensities after interpolation. For precomputed `bc_*.saxs` files, the companion `return_indices_of_bc_saxs` performs exact index-matching truncation instead.

```mermaid
flowchart LR
    A["parse_saxs_data<br/>(beamline-header tolerant)"] --> B{"--saxs-qmax /<br/>--saxs-qrg-max set?"}
    B -->|yes| C["filter_saxs_frame<br/>truncate experimental points"]
    B -->|no| D["auto-derive --ns / --smax<br/>from experimental q-range"]
    C --> D
    D --> E["backend prediction per conformer<br/>(imap pool over -pdbs)"]
    E --> F["interpolate_saxs_profiles<br/>linear interp + end extrapolation<br/>× --saxs-scale-factor"]
    F --> G["merge ensemble profile from weights"]
    G --> H{"--saxs-amplitude-mode"}
    H -->|fixed| I["native X-EISD nuisance<br/>pointwise correction"]
    H -->|ls-aligned| J["fit_saxs_amplitude<br/>nonnegative global amplitude"]
    I --> K["saxs_profile_score →<br/>Gaussian log-likelihood"]
    J --> K
```

Sources: [parser.py](src/xeisd/components/parser.py#L121-L157), [helper.py](src/xeisd/components/helper.py#L170-L226), [helper.py](src/xeisd/components/helper.py#L326-L348), [score_args.py](src/xeisd/clis/score_args.py#L95-L145)

The amplitude treatment is deliberately kept *downstream* of the backend: `fit_saxs_amplitude` fits one nonnegative amplitude via inverse-variance-weighted least squares against experimental σ, and its docstring warns that the scale must be applied to the **merged ensemble profile**, never independently to members. Whether that amplitude stage engages at all is controlled by `--saxs-amplitude-mode fixed|ls-aligned` and `--saxs-pointwise-correction on|off` — the scoring theory is covered in [Amplitude Modes and Ensemble Reweighting](9-amplitude-modes-and-ensemble-reweighting) and the Shannon oversampling correction γ (which consumes `--saxs-dmax` in place of the residue-count proxy) in [SAXS Shannon Oversampling Correction](7-saxs-shannon-oversampling-correction).

Sources: [scorers.py](src/xeisd/components/scorers.py#L91-L166), [scorers.py](src/xeisd/components/scorers.py#L169-L186)

## Running Both Backends for Cross-Validation

`xeisd score` extends the backend choice to `both` via `add_argument_saxs_backend(ap, allow_both=True)` (the only CLI that passes `allow_both`), enabling head-to-head comparison of CRYSOL and Pepsi-SAXS predictions against the same experimental curve. In combination with a grid search, `--plot-saxs-ls-extremes` plots the lowest and highest amplitude-fitted SAXS χ² achieved by each backend, alongside the profiles and residuals actually consumed by the selected X-EISD scorer — a diagnostic view of whether backend physics, not sampling, is dominating your score differences. Dedicated regression coverage exists in `tests/test_dual_saxs_score.py` and `tests/test_score_saxs_cs_grid.py`.

Sources: [score_args.py](src/xeisd/clis/score_args.py#L87-L93), [score_args.py](src/xeisd/clis/score_args.py#L159-L168)

## Operational Checklist and Troubleshooting

Because both backends are external executables, most failures are environmental rather than numerical. The wrappers convert silent failures into loud ones — empty outputs raise `ValueError`, non-uniform q-grids raise `ValueError`, and subprocess errors surface as `CalledProcessError` with captured stdout/stderr.

| Symptom | Root cause | Remedy |
|---|---|---|
| `crysol` binary not found | ATSAS not on subprocess PATH | Set the `ATSAS` environment variable to the ATSAS root; `$ATSAS/bin` is prepended automatically |
| `Pepsi-SAXS` binary not found | Executable not on `PATH` | Install Pepsi-SAXS so the literal command name `Pepsi-SAXS` resolves; it is invoked without an env-var shim |
| `CRYSOL produced no absolute-scale data` | Empty/misformatted `model.abs` | Verify ATSAS licence/version and PDB validity |
| `Pepsi-SAXS produced no data` | Empty `.dat` output | Check the command's captured stderr; confirm output directory is writable |
| `Back-calculated SAXS profiles have different q grids` | Conformers produced inconsistent sampling | Pin `--ns`/`--smax` explicitly instead of relying on auto-derivation |
| Curves misaligned at low/high q | Experimental grid wider than prediction | Rely on the built-in end extrapolation, or widen `--smax` |

Sources: [helper.py](src/xeisd/components/helper.py#L60-L71), [helper.py](src/xeisd/components/helper.py#L140-L167), [helper.py](src/xeisd/components/helper.py#L505-L511), [helper.py](src/xeisd/components/helper.py#L180-L193)

## Where to Go Next

To install ATSAS and Pepsi-SAXS alongside X-EISD, continue with [Installation and External Calculators](3-installation-and-external-calculators); for the exact `.dat`/custom column formats these backends are compared against, see [Input Data Formats and Units](4-input-data-formats-and-units). For how the aligned profiles become likelihoods, read [Gaussian Log-Likelihood Scoring](6-gaussian-log-likelihood-scoring), and for the full CLI surface including lazy subcommand loading, see [Command-Line Interface and Lazy Loading](23-command-line-interface-and-lazy-loading).