

This page documents the PMF (potential of mean force) computation stage of the HyresBuilder enhanced-sampling stack: how umbrella-sampling CV trajectories are converted into free-energy profiles. The entire WHAM apparatus lives in a single module, `HyresBuilder/USampling.py`, and follows a deliberate **delegation architecture**: HyresBuilder implements the input preparation, orchestration, and error analysis in Python, but the histogram reweighting itself is performed by the external Grossfield WHAM program invoked as a subprocess. This page covers the data contract (metafile and CV trajectory formats), the WHAM equations being solved, the `gfwham` command-line interface, and the built-in block-average error estimator. The upstream sampling machinery (`US_collect_cv`, `US_create_windows`) is documented in [Umbrella Sampling Workflow](25-umbrella-sampling-workflow).

Sources: [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L1-L12), [/pyproject.toml](/pyproject.toml#L43-L49)

## Delegation Architecture

The module docstring states the design explicitly: HyresBuilder provides utilities for setting up umbrella sampling with OpenMM and "analysing the resulting CV trajectories with the external Grossfield WHAM program to produce a potential of mean force (PMF)." No histogram reweighting is reimplemented in Python — the module's job is to produce a **metafile** that maps each CV trajectory to its restraint parameters, then shell out to the `wham` binary with a fixed positional signature: `wham <min> <max> <bins> <tol> <temp> 0 <metafile> <pmf> [MC] [seed]`. Consequently, the `wham` executable must be installed separately and available on `PATH` (downloadable from the Grossfield lab site, linked in the module docstring).

Sources: [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L5-L12), [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L131-L151)

The data flow is a linear pipeline with three execution modes at the dispatch point:

```mermaid
flowchart TD
    A["Umbrella production sampling<br/>US_collect_cv per window"] --> B["cv_values_window_i.txt<br/>2-column CV time series"]
    B --> C["US_gen_metafile<br/>metafile.txt: file, center, K"]
    C --> D{"wham dispatch"}
    D -->|"default"| E["wham binary<br/>deterministic PMF"]
    D -->|"--MC N"| F["wham binary MC mode<br/>Monte Carlo error bars"]
    D -->|"--block"| G["wham_block_average<br/>two deterministic WHAM runs"]
    E --> H["pmf.txt<br/>bin centre vs. free energy"]
    F --> H
    G --> I["pmf.txt<br/>mean + per-bin error"]
```

Sources: [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L14-L31), [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L682-L695)

| Component | Location | Role | Output artifact |
|---|---|---|---|
| `US_define_windows(r0, r1, window_num)` | USampling.py | `np.linspace` of window targets | window array (nm) |
| `US_gen_metafile(windows, fc_pull, metafile)` | USampling.py | writes one metafile line per window | `metafile.txt` |
| `wham_block_average(...)` | USampling.py | two-block error analysis via 2× WHAM | 3-column `pmf.txt` + `*_block.log` |
| `wham()` | USampling.py | argparse CLI + subprocess orchestration | `pmf.txt` + `wham.log` |
| `gfwham` console script | pyproject.toml | entry point bound to `USampling:wham` | — |

Sources: [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L165-L182), [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L493-L517), [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L523-L527), [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L644-L645), [/pyproject.toml](/pyproject.toml#L49)

## The WHAM Data Contract

Three file formats form the contract between the sampling stage and the WHAM binary. Understanding them is essential because the Python layer validates almost none of this content — the metafile is parsed by hand in block mode, but the normal/MC modes pass it straight through to the binary.

Sources: [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L33-L67)

**Metafile** (`metafile.txt`) — one umbrella window per line, three whitespace-separated columns: (1) path to the CV trajectory file, (2) restraint centre *r*ᵏ⁰ in CV units, (3) harmonic force constant *K*ᵏ. Blank lines and lines starting with `#` are ignored by the parser. A canonical line looks like `cv_values_window_0.txt   0.76   300`.

**CV trajectory file** (`cv_values_window_{i}.txt`) — two columns: column 0 is the time step (ignored by WHAM), column 1 is the CV value in nanometers. These are written by `US_collect_cv` via `np.savetxt`, one row per `record_steps` interval.

**PMF output** (`pmf.txt`) — standard Grossfield WHAM output: two columns (bin centre, free energy) in normal or MC mode; three columns in block mode (see below).

Sources: [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L33-L67), [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L484-L490)

| File | Producer | Consumer | Columns |
|---|---|---|---|
| `cv_values_window_{i}.txt` | `US_collect_cv` | `wham` binary / block splitter | time step (ignored), CV value (nm) |
| `metafile.txt` | `US_gen_metafile` / `gfwham` | `wham` binary / block parser | CV file path, restraint centre, force constant |
| `pmf.txt` (normal/MC) | `wham` binary | downstream analysis | bin centre, free energy |
| `pmf.txt` (block) | `wham_block_average` | downstream analysis | CV, PMF mean, PMF error |
| `wham.log` / `pmf_block.log` | shell redirect / subprocess stdout | human debugging | raw binary output |

Sources: [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L33-L67), [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L692-L695), [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L544)

### The equations being solved

The module docstring documents the histogram-based self-consistency equations that the external program iterates to convergence:

```
f_k⁻¹ = Σ_b  H_b / [ Σ_j  N_j · f_j · exp(−β·U_j(r_b)) ]

U_k(r) = ½ · K_k · (r − r_k⁰)²        (harmonic window restraint)

A(r)   = −k_B·T · ln P⁰(r)             (unbiased PMF)
```

where *H*_b is the total histogram count in bin *b* across all trajectories, *r*_b the bin centre, *N*_j the sample count in window *j*, and β = 1/k_BT. These are the standard Grossfield WHAM equations; the Python layer never touches them — it only guarantees the binary receives correct restraints and temperatures.

Sources: [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L69-L88)

## The `gfwham` Command-Line Interface

The `wham()` function is registered in `pyproject.toml` as the `gfwham` console script. It combines two responsibilities: (optional) metafile generation and (mandatory) PMF computation, selected through argparse.

Sources: [/pyproject.toml](/pyproject.toml#L49), [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L644-L673)

```mermaid
flowchart TD
    A["gfwham metafile min max window_num fc_pull"] --> B{"--no-gen-metafile?"}
    B -->|"no"| C["rebuild windows via US_define_windows<br/>fc divided by 4.184 kJ to kcal"]
    C --> E{"--block?"}
    B -->|"yes"| D["use existing metafile"]
    D --> E
    E -->|"yes"| F["wham_block_average"]
    E -->|"no"| G{"--MC greater than 0?"}
    G -->|"yes"| H["wham ... MC seed, append to wham.log"]
    G -->|"no"| I["wham ... append to wham.log"]
```

Sources: [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L675-L695)

Four positional arguments are required: `metafile`, `min` (lower CV histogram bound), `max` (upper bound), `window_num`, and `fc_pull`. The full option set:

| Option | Default | Meaning |
|---|---|---|
| `--temp` | `298.0` | simulation temperature (K) |
| `--bins` | `50` | PMF histogram bins |
| `--tol` | `1e-6` | WHAM convergence tolerance |
| `--pmf` | `pmf.txt` | PMF output path |
| `--no-gen-metafile` | off | skip metafile regeneration |
| `--MC` | `0` | Monte Carlo error-estimation steps (Grossfield MC mode) |
| `--seed` | `12345` | RNG seed for MC mode |
| `--block` | off | two-block error analysis (mutually exclusive with `--MC`) |

Sources: [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L654-L673)

Typical invocations from the module docstring:

```bash
# Generate metafile then compute the PMF
gfwham metafile.txt 0.5 5.5 18 300 --temp 300 --bins 100

# Skip metafile generation (metafile already exists)
gfwham metafile.txt 0.5 5.5 18 300 --no-gen-metafile

# Monte Carlo error estimation (Grossfield WHAM MC mode)
gfwham metafile.txt 0.5 5.5 18 300 --no-gen-metafile --MC 50 --seed 42

# Two-block error analysis
gfwham metafile.txt 0.5 5.5 18 300 --no-gen-metafile --block
```

Sources: [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L115-L130)

Note the dispatch priority: `--block` is checked first, so if both `--block` and `--MC` are supplied, block averaging wins and MC options are only forwarded to `wham_block_average` (which appends them to each block's `wham` call only when `MC > 0`). In non-block modes, invocation goes through `os.system` with output appended to `wham.log`; in block mode it goes through `subprocess.run` with explicit exit-code checking. The docstring declares `--block` and `--MC` mutually exclusive because block averaging is defined as two independent *deterministic* runs.

Sources: [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L682-L695), [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L145-L147)

> [!TIP]
> **Auto-generated metafiles assume the canonical layout.** When `--no-gen-metafile` is absent, `wham()` reconstructs windows via `US_define_windows(args.min, args.max, args.window_num)` and rewrites the metafile with filenames hard-coded as `cv_values_window_{i}.txt` and a single uniform force constant. If your windows are non-uniform, sampled with per-window force constants, or your CV files use different names, always pass `--no-gen-metafile` and craft the metafile yourself — otherwise the CLI will silently overwrite it with an incorrect one.

## Block-Average Error Estimation

`wham_block_average` is the only WHAM-adjacent logic implemented natively in Python, and it is architecturally distinct: it never calls the binary on the full dataset. Instead it runs WHAM *twice* on statistical halves of the data and reports the spread between them. Each window's CV trajectory is loaded with `np.loadtxt`, split at `N // 2` frames (`data[:half]` and `data[half:half*2]`), and re-serialized into a temporary directory with `%.10g` formatting. Two block metafiles are written with absolute paths into that tempdir, then WHAM runs once per block.

Sources: [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L523-L527), [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L546-L591)

```mermaid
flowchart TD
    M["metafile.txt parse<br/>skip blank and '#' lines"] --> G{"any entries?"}
    G -->|"empty"| X["ValueError raised"]
    G -->|"ok"| S{"each CV file has<br/>at least 2 frames?"}
    S -->|"no"| Y["ValueError raised"]
    S -->|"yes"| T0["block0 = frames 0 to N/2-1"]
    S --> T1["block1 = frames N/2 to N-1"]
    T0 --> R0["wham subprocess run<br/>pmf_block0.txt"]
    T1 --> R1["wham subprocess run<br/>pmf_block1.txt"]
    R0 --> Z{"exit code 0 and<br/>output file exists?"}
    R1 --> Z
    Z -->|"no"| W["RuntimeError, see block log"]
    Z -->|"yes"| E["mean = A0+A1 over 2<br/>sigma = abs A0-A1 over 2"]
    E --> O["write pmf.txt 3 columns"]
    O --> C["tempdir removed in finally"]
```

Sources: [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L531-L542), [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L556-L606), [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L624-L641)

The per-bin error is the standard two-block estimator: bins present in both blocks get mean *Ā(r) = (A₁ + A₂)/2* and error *σ_b(r) = |A₁(r) − A₂(r)| / 2*; bins where either block has no data are written as `nan` (finite-mask via `np.isfinite`). The output file carries the header `# CV  PMF_mean (kcal/mol)  PMF_error (kcal/mol)`, and all subprocess stdout/stderr is captured in a log file derived by string-replacing `.txt` with `_block.log` in the PMF path (e.g. `pmf.txt` → `pmf_block.log`).

Sources: [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L624-L638), [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L544)

| Aspect | Normal mode | MC mode (`--MC N`) | Block mode (`--block`) |
|---|---|---|---|
| WHAM invocations | 1 | 1 | 2 (per half-dataset) |
| Error estimate | none | bootstrap-style Monte Carlo | half-difference per bin |
| Deterministic | yes | no (seeded) | yes |
| Output columns | 2 | 2 | 3 (`CV, mean, error`) |
| Failure detection | none (shell exit) | none (shell exit) | `RuntimeError` on non-zero exit or missing output |

Sources: [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L56-L67), [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L596-L606)

## Units — The Critical Detail

Unit handling is split across two layers, and the distinction matters. The **simulation layer** (OpenMM) works in nanometers and kJ·mol⁻¹·nm⁻² — `US_collect_cv` and `US_gen_metafile` both default to `fc_pull=300.0` in those units. The **CLI metafile-generation path**, however, explicitly converts before writing: `fc_pull = args.fc_pull / 4.184`, annotated "kJ mol-1 nm-2 → kcal mol-1 nm-2", because the Grossfield WHAM program expects force constants in kcal/mol in its metafile. The module docstring requires that "units must be consistent with those used during simulation," and the `wham()` positional `fc_pull` is documented in kJ — so the conversion happens transparently inside the CLI but *not* if you call `US_gen_metafile` directly from Python.

Sources: [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L136-L141), [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L676-L679), [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L427-L451)

> [!TIP]
> **Direct `US_gen_metafile` calls bypass the kJ→kcal conversion.** The CLI path divides the force constant by 4.184 before writing the metafile (matching the external binary's kcal/mol convention), but the Python function writes whatever number you pass verbatim — its default of `300.0` mirrors the `US_collect_cv` production value in kJ. If you hand-build metafiles in Python for use with the `wham` binary, divide your kJ·mol⁻¹·nm⁻² force constants by 4.184 yourself, or WHAM will over-weight restraints by that factor and distort the PMF.

## Failure Modes & Operational Notes

Block mode is the only path with structured error handling. Guards raise `ValueError` for an empty metafile (no valid entries) or any CV trajectory with fewer than two frames (cannot be split); `RuntimeError` is raised if either block's `wham` subprocess exits non-zero or exits cleanly without producing its expected PMF file. The temporary block directory is removed in a `finally` block, so diagnostics must come from the block log. By contrast, the normal and MC modes use bare `os.system` calls — a missing `wham` binary or a WHAM convergence failure surfaces only as an empty or stale `pmf.txt` and whatever landed in `wham.log`, so inspect that file when non-block runs misbehave.

Sources: [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L541-L542), [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L561-L565), [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L596-L606), [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L640-L641)

| Failure | Mode | Signal | Handling |
|---|---|---|---|
| `wham` not on `PATH` | all | non-zero shell exit / `FileNotFoundError` | check `wham.log` (block: `pmf_block.log`) |
| Empty metafile | block | `ValueError` | verify `US_gen_metafile` output |
| CV file < 2 frames | block | `ValueError` naming the file | increase production steps |
| WHAM exit ≠ 0 or no output | block | `RuntimeError` with log path | inspect `*_block.log` |
| Convergence stall | normal/MC | stale `pmf.txt` | relax `--tol`, check window overlap |

Sources: [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L541-L565), [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L596-L606)

For an end-to-end example binding sampling and analysis together — metafile built from `US_define_windows`/`US_gen_metafile`, then `wham()` invoked via `sys.argv` injection — see the Python API example in the module docstring.

Sources: [/HyresBuilder/USampling.py](/HyresBuilder/USampling.py#L92-L113)

## Where to Go Next

The PMF is only as good as its inputs: window placement, SMD steering, and per-window CV recording are covered in [Umbrella Sampling Workflow](25-umbrella-sampling-workflow), including the harmonic bias construction via `CustomCVForce`. Once a PMF is in hand, trajectory-level structural analysis continues in [Backmapping & Analysis Scripts](27-backmapping-and-analysis-scripts). For the broader production-MD context in which these windows are run, see [Running Production MD](20-running-production-md).
