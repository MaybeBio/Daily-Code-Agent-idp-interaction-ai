

HyresBuilder packages its entire enhanced-sampling capability in a single module, [USampling.py](HyresBuilder/USampling.py#L1-L152), which implements the classic six-stage umbrella sampling (US) protocol on top of OpenMM and delegates PMF construction to the external Grossfield `wham` binary. The module covers the full pipeline: window definition, steered-molecular-dynamics (SMD) preparation, per-window biased production, CV trajectory bookkeeping, metafile generation, and two error-estimation modes (Monte Carlo and two-block averaging). The collective variable is fixed by design as the **center-of-mass distance between two atom groups**, expressed in nanometers, with harmonic biases in kJ mol⁻¹ nm⁻². This page documents the workflow end-to-end for advanced developers; the numerical details of the WHAM self-consistent equations and the `gfwham` CLI are covered in depth in [WHAM PMF Computation](26-wham-pmf-computation).

Prerequisites: the `wham` executable (Grossfield lab) must be installed and available on `PATH`, since PMF computation is executed via a subprocess call rather than reimplemented in Python.
Sources: [USampling.py](HyresBuilder/USampling.py#L131-L141), [pyproject.toml](pyproject.toml#L43-L49)

## Pipeline Architecture at a Glance

The module's docstring defines the canonical ordering of operations, and the function signatures enforce it: each stage consumes the outputs (files or returned arrays) of the previous one. Stages 1–4 are OpenMM simulation phases operating on a live `(system, sim)` pair — typically the tuple returned by `utils.setup()`, which builds the HyRes protein or iConRNA system with positions and velocities initialized. Stages 5–6 are pure file-processing phases with no simulation context required.
Sources: [USampling.py](HyresBuilder/USampling.py#L14-L31), [utils.py](HyresBuilder/utils.py#L49-L60)

```mermaid
flowchart TD
    A["utils.setup(params)<br/>returns (system, sim)"] --> B["1. US_define_windows<br/>linspace(r0, r1, window_num)"]
    B --> C["2. US_initial_windows<br/>SMD pull to first window<br/>→ init.pdb"]
    C --> D["3. US_create_windows<br/>SMD sweep r0 → r1<br/>→ window_i.pdb (per window)"]
    D --> E["4. US_collect_cv × window_num<br/>harmonic bias + CV recording<br/>→ cv_values_window_i.txt"]
    E --> F["5. US_gen_metafile<br/>→ metafile.txt"]
    F --> G["6. wham() / gfwham CLI<br/>subprocess wham binary<br/>→ pmf.txt"]
    G --> H{"Error estimation?"}
    H -->|"default / --MC n"| I["Single PMF (± MC errors)"]
    H -->|"--block"| J["wham_block_average<br/>PMF_mean ± half-difference"]
```

Sources: [USampling.py](HyresBuilder/USampling.py#L165-L182), [USampling.py](HyresBuilder/USampling.py#L493-L517), [USampling.py](HyresBuilder/USampling.py#L644-L699)

## The Collective Variable and Bias Force

All three simulation-side functions construct the identical force stack, so understanding it once explains the whole module. The CV itself is a `CustomCentroidBondForce(2, 'r; r = distance(g1, g2)')` over two registered atom-index groups — this is what makes the COM distance differentiable inside OpenMM's energy expression. The bias wrapping it is a `CustomCVForce('0.5*fc_pull*(cv-r0)^2')` with two global parameters, `fc_pull` (spring constant) and `r0` (restraint center), both mutable at runtime via `context.setParameter()` — the mechanism that drives the SMD anchor.
Sources: [USampling.py](HyresBuilder/USampling.py#L242-L256), [USampling.py](HyresBuilder/USampling.py#L465-L480)

The state-management contract is strict and repeated in every function: after `system.addForce(...)`, the code calls `sim.context.reinitialize(preserveState=True)` so the new force enters the energy evaluation without discarding positions and velocities; anchor updates then happen purely as parameter changes, which are cheap. Because `CustomCentroidBondForce` computes geometric quantities rather than bonded interactions, no particles are added to it — only groups and a single bond.
Sources: [USampling.py](HyresBuilder/USampling.py#L251-L258), [USampling.py](HyresBuilder/USampling.py#L378-L384)

```mermaid
flowchart LR
    subgraph CV["Collective variable definition"]
        G1["group1: list of atom indices"] --> CBF["CustomCentroidBondForce<br/>r = distance(g1, g2)"]
        G2["group2: list of atom indices"] --> CBF
    end
    CBF -->|addCollectiveVariable| CVF["CustomCVForce<br/>0.5*fc_pull*(cv-r0)^2"]
    CVF -->|addForce| SYS["openmm.System"]
    SYS -->|reinitialize| CTX["Context<br/>(preserveState=True)"]
    CTX -->|"setParameter('r0', anchor)"| CVF
    CTX -->|"getCollectiveVariableValues"| LOG["CV readout / recording"]
```

Sources: [USampling.py](HyresBuilder/USampling.py#L242-L258)

> [!TIP]
> The pulling force is **permanently appended** to the `System` by both SMD functions — the module's own notes instruct you to locate it by iterating `system.getForces()` and call `system.removeForce(index)` before production. If you omit this step and then call `US_collect_cv`, the system carries the SMD bias plus the production bias simultaneously, silently double-biasing the CV.

## Stage 1–2: Window Definition and Steering to the First Window

`US_define_windows(r0, r1, window_num)` is a thin wrapper returning `np.linspace(r0, r1, window_num)` — the array of window centers in nm that every later stage consumes. Its placement as a standalone function is deliberate: the same array must be passed to `US_create_windows` (for capture thresholds) and `US_gen_metafile` (for the WHAM bookkeeping), so defining it once guarantees a consistent window lattice.
Sources: [USampling.py](HyresBuilder/USampling.py#L165-L182)

`US_initial_windows` solves the cold-start problem: the system's initial CV value is generally far from the first window center, so a direct harmonic restraint would yank the structure violently. The function attaches the bias force, sets the anchor to the *current* CV value, and advances it toward `r0` at constant velocity `v_pull` (default 0.01 nm/ps), integrating in `increment_steps` chunks. Three behaviors make it production-safe: integration stops early once `cv <= r0 + rcut` (tolerance, default 0.5 nm); the anchor is clamped with `max(anchor - step, r0_nm)` so it never overshoots; and a stall-detection heuristic warns when the CV moves less than 5% of the expected displacement over a 20000-step sliding window — almost always a sign of a conflicting force elsewhere in the system. The final coordinates are always written to `init.pdb` with `enforcePeriodicBox=False` to keep molecules whole across PBC boundaries. A `ValueError` is raised immediately if `r0` is negative.
Sources: [USampling.py](HyresBuilder/USampling.py#L185-L240), [USampling.py](HyresBuilder/USampling.py#L265-L307)

| Parameter | Default | Meaning |
|---|---|---|
| `r0` | required | Target COM distance / first window center (nm); must be ≥ 0 |
| `rcut` | `0.5` nm | Early-stop tolerance: SMD halts when `cv ≤ r0 + rcut` |
| `fc_pull` | `1000.0` kJ mol⁻¹ nm⁻² | Pulling spring constant |
| `v_pull` | `0.01` nm ps⁻¹ | Anchor advance velocity |
| `total_steps` | `100000` | Hard cap on integration steps |
| `increment_steps` | `2` | Steps between CV checks and anchor updates |

Sources: [USampling.py](HyresBuilder/USampling.py#L185-L238), [USampling.py](HyresBuilder/USampling.py#L239-L240)

## Stage 3: Generating Window Structures via SMD Sweep

`US_create_windows` performs the pulling sweep from `r0` to `r1`. The anchor starts at `r0` and is advanced by `v_pull * dt * increment_steps` per increment; whenever the *instantaneous* CV crosses the next element of the windows array, the current positions are captured (not just bookmarked — full position objects are accumulated in memory) and the window index advances. Capture is therefore asynchronous relative to the anchor: a fast-moving CV can satisfy two window targets in successive checks, while a lagging CV simply delays capture. The loop terminates either when all `window_num` windows are captured or after `total_steps`; in the latter case a warning reports `only N/M windows captured` and advises increasing `total_steps` or decreasing `v_pull`. Captured coordinates are flushed to `window_<i>.pdb` files after the loop, again without periodic-image wrapping.
Sources: [USampling.py](HyresBuilder/USampling.py#L310-L363), [USampling.py](HyresBuilder/USampling.py#L385-L423)

| Parameter | Default | Meaning |
|---|---|---|
| `r0`, `r1` | required | Sweep endpoints (nm); `r1` is the furthest window target |
| `window_num` | required | Number of evenly spaced windows (inclusive of both endpoints) |
| `fc_pull` | `1000.0` kJ mol⁻¹ nm⁻² | Pulling spring constant |
| `v_pull` | `0.01` nm ps⁻¹ | Sweep velocity |
| `total_steps` | `100000` | Total integration steps during the sweep |
| `increment_steps` | `10` | Steps between CV checks and anchor updates |

Sources: [USampling.py](HyresBuilder/USampling.py#L310-L347)

Note the deliberate asymmetry in chunking: the steering stage checks every 2 steps (fine control near the target), while the sweep checks every 10 steps (throughput over a long trajectory). Each PDB written here seeds exactly one independent production simulation in the next stage.
Sources: [USampling.py](HyresBuilder/USampling.py#L185-L221), [USampling.py](HyresBuilder/USampling.py#L343-L347)

## Stage 4: Production Sampling with `US_collect_cv`

For each window, `US_collect_cv(system, sim, group1, group2, window_index, windows)` reattaches the same `CustomCentroidBondForce`/`CustomCVForce` stack with `r0` fixed at `windows[window_index]`, runs a 1000-step settle at the restraint center, then enters the recording loop: every `record_steps` steps it appends `[step_index, cv_value_nm]` to a NumPy array and finally writes `cv_values_window_{window_index}.txt`. With defaults (`total_steps=20000000`, `record_steps=1000`), each window yields 20,000 CV samples — the histogram density that WHAM's self-consistent equations consume.
Sources: [USampling.py](HyresBuilder/USampling.py#L426-L490)

Two parameter choices distinguish production from preparation, and both are intentional. The spring constant drops from the SMD value of 1000 to **300 kJ mol⁻¹ nm⁻²**, the softer bias that widens each window's sampling distribution and improves overlap between adjacent windows — the property WHAM depends on. Consistency matters more than the specific number: whatever `fc_pull` you pass here must be the same value later recorded in the metafile, because WHAM reconstructs the unbiased distribution from the biased histograms *given the exact restraint potential used during sampling*.
Sources: [USampling.py](HyresBuilder/USampling.py#L426-L457), [USampling.py](HyresBuilder/USampling.py#L469-L481)

The CV trajectory file format is two columns, whitespace-separated, with the first column (step index) explicitly ignored by the WHAM reader and the second column the CV in nm:

```
0.000000e+00   7.634050e-01
1.000000e+00   6.905046e-01
...
```

Sources: [USampling.py](HyresBuilder/USampling.py#L48-L54), [USampling.py](HyresBuilder/USampling.py#L483-L490)

## Stage 5–6: Metafile Generation and the WHAM Bridge

`US_gen_metafile(windows, fc_pull=300.0, metafile='metafile.txt')` writes one line per window in the Grossfield metafile format — `cv_values_window_{i}.txt {center} {fc_pull}` — which is the complete interface between the simulation phase and the external binary. Blank lines and `#` comments in a metafile are ignored by the parser, so windows can be commented out when pruning a PMF calculation.
Sources: [USampling.py](HyresBuilder/USampling.py#L35-L47), [USampling.py](HyresBuilder/USampling.py#L493-L517)

The `wham()` function serves double duty as the Python entry point and the `gfwham` console script registered in `pyproject.toml`. It takes five positional arguments (metafile path, min, max, window_num, fc_pull) plus optionals; unless `--no-gen-metafile` is passed, it *regenerates* the window lattice from `min`/`max`/`window_num` via `US_define_windows` and rewrites the metafile, converting the force constant from kJ to kcal mol⁻¹ nm⁻² by dividing by 4.184. PMF computation then shells out to the binary with the call signature `wham <min> <max> <bins> <tol> <temp> 0 <metafile> <pmf> [MC] [seed]`, appending stdout to `wham.log`.
Sources: [USampling.py](HyresBuilder/USampling.py#L644-L695), [pyproject.toml](pyproject.toml#L43-L49)

> [!TIP]
> Watch the **unit fork** in metafile generation: the `gfwham` CLI path converts your kJ mol⁻¹ nm⁻² force constant to kcal before writing (`fc_pull / 4.184`), while a direct call to `US_gen_metafile` writes whatever value you pass *verbatim*. If you build the metafile via the Python API and then invoke the binary (or `wham()` with `--no-gen-metafile`), you are responsible for supplying units the WHAM binary expects; the module's own docs demand consistency with simulation units throughout.

Sources: [USampling.py](HyresBuilder/USampling.py#L676-L679), [USampling.py](HyresBuilder/USampling.py#L140-L141)

| `gfwham` flag | Default | Meaning |
|---|---|---|
| `metafile min max window_num fc_pull` | required (positional) | Metafile path, histogram bounds (nm), window count, force constant (kJ mol⁻¹ nm⁻²) |
| `--temp` | `298.0` | Simulation temperature in K (enters β in the WHAM equations) |
| `--bins` | `50` | PMF histogram bins |
| `--tol` | `1e-6` | Self-consistency convergence tolerance |
| `--pmf` | `pmf.txt` | Output PMF file |
| `--no-gen-metafile` | off | Use the existing metafile instead of regenerating it |
| `--MC n` / `--seed` | `0` / `12345` | Monte Carlo bootstrap passes and RNG seed (binary MC mode) |
| `--block` | off | Two-block error analysis (mutually exclusive with `--MC`) |

Sources: [USampling.py](HyresBuilder/USampling.py#L654-L671), [USampling.py](HyresBuilder/USampling.py#L115-L130)

## Error Estimation: Monte Carlo vs. Block Averaging

The module exposes two statistically independent error channels. `--MC` passes the bootstrap count and seed straight through to the Grossfield binary's built-in Monte Carlo mode, which resamples histograms internally. `--block` activates `wham_block_average`, a self-contained Python implementation: each window's CV trajectory is parsed, split into two equal halves (`data[:half]`, `data[half:half*2]`), written into a temp directory as separate block metafiles, and WHAM is run deterministically on each half. The published PMF is the per-bin mean, and the per-bin error is the standard two-block estimate σ_b = |A₁(r) − A₂(r)| / 2; bins where either block has no data are written as `nan`. The output file gains a third column, and diagnostics go to a sibling log file named from the PMF path (e.g. `pmf_block.log`).
Sources: [USampling.py](HyresBuilder/USampling.py#L520-L545), [USampling.py](HyresBuilder/USampling.py#L556-L641)

The implementation is defensive in ways worth knowing when debugging: an empty metafile raises `ValueError`; a CV file with fewer than two frames raises `ValueError` (blocks would be empty); a nonzero WHAM exit code raises `RuntimeError` with the log path; and the temporary directory is always removed in a `finally` block. The two modes are mutually exclusive by construction — when `--block` is set, each half is analyzed in deterministic mode regardless of `--MC`.
Sources: [USampling.py](HyresBuilder/USampling.py#L541-L542), [USampling.py](HyresBuilder/USampling.py#L596-L606), [USampling.py](HyresBuilder/USampling.py#L143-L147)

| Aspect | `--MC n` | `--block` |
|---|---|---|
| Implementation location | Inside the Grossfield binary | Python, in `wham_block_average` |
| Error model | Monte Carlo bootstrap of histograms | Split-half (two-block) half-difference |
| PMF output | 2 columns (bin centre, free energy) | 3 columns (`CV`, `PMF_mean`, `PMF_error`), `nan` for empty bins |
| Log file | Appended to `wham.log` | `pmf_block.log` |
| Determinism | Seeded via `--seed` | Fully deterministic |

Sources: [USampling.py](HyresBuilder/USampling.py#L56-L67), [USampling.py](HyresBuilder/USampling.py#L690-L695)

## File Artifacts Reference

Every stage is file-anchored, which makes the workflow trivially resumable — a crashed window can be rerun in isolation, and metafile lines can be commented out to exclude it from the PMF.
Sources: [USampling.py](HyresBuilder/USampling.py#L35-L47), [USampling.py](HyresBuilder/USampling.py#L415-L421)

| Artifact | Producer | Format | Role |
|---|---|---|---|
| `init.pdb` | `US_initial_windows` | PDB, non-wrapped | Starting structure at the first window |
| `window_<i>.pdb` | `US_create_windows` | PDB per window | Input structures for per-window production |
| `cv_values_window_<i>.txt` | `US_collect_cv` | 2 columns: step (ignored), CV (nm) | Histogram input for WHAM |
| `metafile.txt` | `US_gen_metafile` / `wham()` | 3 columns: CV file, center, force constant | Window registry for WHAM |
| `pmf.txt` | `wham` binary | 2 columns (or 3 in block mode) | Potential of mean force |
| `wham.log` / `pmf_block.log` | subprocess / block mode | Text | WHAM stdout and error diagnostics |

Sources: [USampling.py](HyresBuilder/USampling.py#L305-L307), [USampling.py](HyresBuilder/USampling.py#L419-L421), [USampling.py](HyresBuilder/USampling.py#L489-L490), [USampling.py](HyresBuilder/USampling.py#L516-L517)

## Integration with the HyresBuilder Setup Pipeline

The US functions take an opaque `(system, sim)` pair and mutate it in place, so the natural integration point is the standard system construction path. `utils.setup(params)` returns exactly this pair — a fully built OpenMM system with HyRes/iConRNA forces, integrator, and a CUDA context — and also accepts an optional `modification` hook for injecting extra forces *before* the context is created. Alternatively, forces added *after* setup require the same `sim.context.reinitialize(preserveState=True)` dance that the US functions perform internally; `US_initial_windows` and `US_create_windows` handle this for you, so you only need to worry about it for your own custom modifications.
Sources: [utils.py](HyresBuilder/utils.py#L42-L60), [run_latest.py](scripts/run_latest.py#L49-L64), [simulation.rst](docs/source/simulation.rst#L180-L200)

Group selection is the one piece left to the caller: `group1`/`group2` are plain lists of atom indices into the topology (e.g. all atoms of the protein versus all atoms of a ligand in a binding PMF). Indices are obtained by iterating `sim.topology.atoms()` with your own selection logic, then passed to the functions unchanged.
Sources: [USampling.py](HyresBuilder/USampling.py#L203-L206), [USampling.py](HyresBuilder/USampling.py#L440-L443)

## Troubleshooting Reference

| Symptom | Source | Resolution |
|---|---|---|
| `WARNING: CV moved only ... nm` during steering | Stall-detection heuristic (5% threshold over 20k steps) | Check `system.getForces()` for a conflicting force opposing the pull |
| `WARNING: target r0 not reached after N steps` | `total_steps` exhausted before `cv ≤ r0 + rcut` | Increase `total_steps` or `v_pull`, or widen `rcut` |
| `only N/M windows captured` | Sweep ended before the CV crossed all targets | Increase `total_steps` or decrease `v_pull` |
| `ValueError: r0 must be >= 0 nm` | Negative target in `US_initial_windows` | Correct the window definition |
| `wham` binary not found | External dependency not on `PATH` | Install the Grossfield WHAM program |
| `No valid entries found in metafile` | Empty or fully commented metafile | Regenerate via `US_gen_metafile` or `wham()` |
| `CV file ... has fewer than 2 frames` | Block mode on a too-short trajectory | Increase `total_steps` for that window |
| `RuntimeError: WHAM failed for block i` | Nonzero binary exit code | Inspect `pmf_block.log` for the binary's output |

Sources: [USampling.py](HyresBuilder/USampling.py#L286-L303), [USampling.py](HyresBuilder/USampling.py#L415-L417), [USampling.py](HyresBuilder/USampling.py#L541-L542), [USampling.py](HyresBuilder/USampling.py#L561-L606), [USampling.py](HyresBuilder/USampling.py#L133-L138)

## Where to Go Next

With CV trajectories and a PMF in hand, the natural continuation is the deep dive into the WHAM equations, convergence behavior, and `gfwham` flag semantics in [WHAM PMF Computation](26-wham-pmf-computation). If your trajectories need to return to all-atom resolution for analysis, see [Backmapping & Analysis Scripts](27-backmapping-and-analysis-scripts). For building the condensate-phase systems that PMFs of association are typically measured against, consult [LLPS Condensate Packing](28-llps-condensate-packing); and for the upstream steps that produce the `(system, sim)` pair and the production-MD conventions (time-step switching, reporters, checkpointing), see [System Setup Pipeline](19-system-setup-pipeline) and [Running Production MD](20-running-production-md). The soft-core relaxation protocol in [Soft-Core Pre-Relaxation](21-soft-core-pre-relaxation) is a recommended preparation step before attaching any pulling bias to a freshly built CG structure.
