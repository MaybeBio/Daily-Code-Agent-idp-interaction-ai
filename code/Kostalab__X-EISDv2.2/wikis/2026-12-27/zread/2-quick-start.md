

This page takes you from a fresh checkout of Kostalab/X-EISDv2.2 to a finished ensemble study in six commands. X-EISD (Extended Experimental Inferential Structure Determination) scores candidate protein conformers against solution experiments — SAXS intensities and chemical shifts in the bundled example — and searches the supplied pool for the ensemble whose population-averaged predictions best agree with the measurements, while accounting for experimental and back-calculation uncertainty. Everything below uses the repository's synthetic toy example, so no external calculator executables (CRYSOL, Pepsi-SAXS, UCBShift) are required.
Sources: [README.rst](/README.rst#L1-L9), [README.rst](/README.rst#L39-L44)

![X-EISD banner](https://github.com/Kostalab/X-EISDv2.2/blob/main/docs/xeisd_ascii.png?raw=true)

## Architecture at a glance

The single `xeisd` console script dispatches to five subcommands and orchestrates two stages: a *score* pass over every single conformer (the monad baseline, written to `es1/`), followed by *optimize* searches at each larger ensemble size (`es2/`, `es3/`, …). A `workflow` run driven by a JSON study file chains both stages per branch — a branch being one combination of experimental data, SAXS backend, and scoring options — and then summarizes all results.
Sources: [cli.py](/src/xeisd/clis/cli.py#L23-L29), [README.rst](/README.rst#L61-L70), [test_workflow.py](/tests/test_workflow.py#L44-L58)

```mermaid
flowchart TD
    POOL["pool/*.pdb<br/>candidate conformers"] --> WF["xeisd workflow study.json"]
    EXP["exp_* files<br/>measured observables + errors"] --> WF
    BC["bc_* files<br/>precomputed predictions"] --> WF
    WF --> ES1["score scan — es1/results.csv<br/>every single conformer"]
    WF --> ESN["optimize search — esN/results.csv<br/>ensemble sizes 2..N"]
    ES1 --> SUM["ensemble_sizes.csv<br/>winning_members.csv"]
    ESN --> SUM
    SUM --> PLOT["total_score_vs_ensemble_size.png<br/>COMPLETE marker"]
```

The repository layout relevant to this quick start: the `xeisd` package lives under `src/` (entry point `xeisd.clis.cli:maincli`), the runnable example under `examples/toy/`, and the test suite that asserts the exact outputs you are about to produce under `tests/`.
Sources: [setup.py](/setup.py#L98-L103), [test_workflow.py](/tests/test_workflow.py#L41-L58)

```text
X-EISDv2.2/
├── examples/
│   └── toy/
│       ├── pool/          # 3 synthetic conformer PDBs
│       ├── data/          # exp_* + bc_* inputs (CSV and JSON)
│       ├── study.json     # minimal study configuration
│       └── README.rst
├── src/xeisd/
│   ├── clis/              # cli.py dispatch + one module per subcommand
│   ├── components/        # study.py, scorers.py, optimizer.py, parser.py
│   └── core/, libs/       # exceptions, CLI helpers
└── tests/                 # test_workflow.py, test_cli.py, ...
```

## What you will run

Two commands do the real work. `xeisd score` produces per-conformer scores for the toy pool; `xeisd workflow` runs the full ensemble-size study. Three auxiliary commands (`optimize`, `subset`, `cov`) are invoked directly or in later analyses — `optimize` is what the workflow calls internally for sizes greater than one.
Sources: [README.rst](/README.rst#L36-L37), [cli.py](/src/xeisd/clis/cli.py#L23-L29)

| Command | Purpose (from the CLI registry) | Role here |
|---|---|---|
| `xeisd score` | Score conformational ensembles against experimental data | Step 2 — baseline scores for each conformer |
| `xeisd workflow` | Build a conformer pool and run a configured ensemble study | Step 3 — the complete study |
| `xeisd optimize` | Optimize an ensemble against experimental data | Called by workflow for sizes > 1 |
| `xeisd subset` | Extract structures from optimize results or score grid tables | Later — exporting winning PDBs |
| `xeisd cov` | Optional covariance diagnostics, scoring and ensemble optimization | Advanced — beyond this page |
Sources: [cli.py](/src/xeisd/clis/cli.py#L23-L29)

> [!TIP]
> The CLI loads lazily: `xeisd --version` or `xeisd score -h` imports no scientific stack (numpy, pandas, scipy, matplotlib, numba) at all, so help and version checks stay instant even on slow machines. This is asserted in the test suite, not incidental.
> Sources: [test_cli.py](/tests/test_cli.py#L19-L35)

## Prerequisites and installation

You need Python 3.10 (the supported range is `>=3.8, <4`, but 3.10 is the documented target), a working C++ compiler, and network access during installation — pip pulls `numpy`, `scipy`, `pandas`, `numba`, `matplotlib`, and `natsort` from PyPI, plus pinned `idpconfgen` and `spycipdb` tarballs from GitHub. Create and activate a virtual environment, then install the package in editable-friendly standard mode:
Sources: [README.rst](/README.rst#L29-L34), [setup.py](/setup.py#L76-L88)

```bash
python3.10 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install .
```

Verify the installation. The console script is registered in `setup.py`, and `--version` should report `2.2.3`:
Sources: [setup.py](/setup.py#L98-L103), [__init__.py](/src/xeisd/__init__.py#L82)

```bash
xeisd --version
```

> [!TIP]
> Every `xeisd` invocation writes a `xeisd.version` file into the current working directory before running. Treat it as a free provenance stamp for the directory that produced a given result set.
> Sources: [cli.py](/src/xeisd/clis/cli.py#L73-L86)

## Step 1 — Meet the toy inputs

The toy fixture contains three invented three-residue Cα traces (`examples/toy/pool/`) and synthetic predictions and observations. The predictions exercise CSV and JSON input, ensemble averaging, search, and result reporting; the coordinates are identity placeholders only — the predictions were defined numerically, not calculated from these traces.
Sources: [examples/toy/README.rst](/examples/toy/README.rst#L1-L9)

X-EISD recognizes inputs by filename: experimental files start with `exp_` and end with the observable extension (`saxs`, `cs`, `fret`, `jc`, `noe`, `pre`, `rdc`, `rh`); precomputed predictions start with `bc_` and use the same extensions. The toy data directory therefore holds exactly four files:
Sources: [score_args.py](/src/xeisd/clis/score_args.py#L9-L23), [README.rst](/README.rst#L75-L84)

| File | Format | Content |
|---|---|---|
| `exp_toy.saxs` | CSV | `index,value,error` — q in Å⁻¹, 6 points |
| `exp_toy.cs` | CSV | `index,resnum,atomname,value,error` — shifts in ppm |
| `bc_toy.saxs` | JSON | `format` = q-grid, then one intensity array per `model1.pdb`…`model3.pdb` |
| `bc_toy.cs` | JSON | `format.res` = residue list, then per-model `{atomname: [shifts]}` |
Sources: [exp_toy.saxs](/examples/toy/data/exp_toy.saxs#L1-L8), [exp_toy.cs](/examples/toy/data/exp_toy.cs#L1-L3), [bc_toy.saxs](/examples/toy/data/bc_toy.saxs#L1-L35), [bc_toy.cs](/examples/toy/data/bc_toy.cs#L1-L27)

## Step 2 — Score single conformers

From the repository root, run the score command. It reads every PDB in `-pdbs`, scores each one against the `exp_*`/`bc_*` pair in `-df`, and writes the result to `-o`:
Sources: [README.rst](/README.rst#L36), [score_args.py](/src/xeisd/clis/score_args.py#L59-L75)

```bash
xeisd score -pdbs examples/toy/pool -df examples/toy/data -o toy_score.json
```

A useful behavior to know early: if you supply PDB structures and back-calculated files that X-EISD cannot parse as precomputed predictions, it falls back to back-calculating them for you via SPyCi-PDB. With the toy data the `bc_` files parse directly, so nothing external is launched.
Sources: [score_args.py](/src/xeisd/clis/score_args.py#L1-L7)

## Step 3 — Run the ensemble study

The toy `study.json` configures a two-size study in a single branch named `joint`:
Sources: [examples/toy/study.json](/examples/toy/study.json#L1-L23)

```bash
xeisd workflow examples/toy/study.json --output toy_results
```

| Key | Toy value | Meaning |
|---|---|---|
| `pool` | `pool` | Directory of candidate PDBs (used when no `generator` is configured) |
| `expected_pool_count` | `3` | Guard: workflow aborts unless exactly 3 PDBs are found |
| `ensemble_sizes` | `[1, 2]` | Sizes searched; must include 1 and every size must be < pool size |
| `search` | epochs 4, exchanges 8, ncores 1, seed 0 | Search budget per size; seed makes runs reproducible |
| `branches` | one branch `joint`, `data: data`, `saxs_backend: precomputed` | Independent scoring condition; backend reads the bundled `bc_*.saxs` |
Sources: [study.py](/src/xeisd/components/study.py#L193-L260), [study.py](/src/xeisd/components/study.py#L236-L247)

Internally, `run_study` validates the configuration, records a `pool.csv` with each PDB's SHA-256 hash, stages a verbatim copy of the experimental inputs into the branch with hash provenance, aligns `bc_` predictions to the pool by PDB name, then executes the score scan and the optimize searches as journal-tracked subprocesses. Any child-command failure surfaces with the path to that stage's `command.log`.
Sources: [study.py](/src/xeisd/components/study.py#L32-L77), [study.py](/src/xeisd/components/study.py#L19-L29), [study.py](/src/xeisd/components/study.py#L246-L247)

## Step 4 — Read the results

Inspect the branch output directory. Every file below is asserted to exist by `tests/test_workflow.py`, so this table doubles as a checklist:
Sources: [README.rst](/README.rst#L40-L42), [test_workflow.py](/tests/test_workflow.py#L44-L58)

| Path under `toy_results/` | Content |
|---|---|
| `study.json`, `pool.csv` | Configuration copy; pool inventory with SHA-256 hashes |
| `joint/ensemble_sizes.csv` | Best total score per ensemble size — the headline result |
| `joint/es1/results.csv` | Per-conformer scores for all singles (size 1) |
| `joint/es2/results.csv` | Epoch-by-epoch search results at size 2 |
| `joint/winning_members.csv` | Members of the best ensemble, with weights and Cα geometry |
| `joint/experimental_guinier.json` | Guinier fit of the experimental SAXS profile |
| `joint/total_score_vs_ensemble_size.png` | Plot of score against ensemble size |
| `COMPLETE` | Marker written only after the whole study finishes |
Sources: [test_workflow.py](/tests/test_workflow.py#L44-L58), [study.py](/src/xeisd/components/study.py#L149-L162)

The expected outcome is documented in the fixture: the equally weighted `model1 + model2` pair reproduces the synthetic target and should beat the best single conformer under the same settings — visible as the size-2 total score exceeding the size-1 total in `ensemble_sizes.csv` (and as `ensemble_complementarity` > 0 on that row). Re-run into a fresh `--output` directory if you want to keep the first result available for comparison.
Sources: [examples/toy/README.rst](/examples/toy/README.rst#L15-L17), [test_workflow.py](/tests/test_workflow.py#L49-L52)

Optional self-check: install pytest and run the suite from the checkout — `python -m pip install pytest` then `python -m pytest tests` — to reproduce the guarantees behind the workflow outputs.
Sources: [README.rst](/README.rst#L98-L100)

## Troubleshooting the quick start

All failure modes below are raised verbatim by the workflow validator, so each message points at exactly one misconfiguration:
Sources: [study.py](/src/xeisd/components/study.py#L193-L260), [study.py](/src/xeisd/components/study.py#L32-L77)

| Symptom | Cause | Fix |
|---|---|---|
| `command not found: xeisd` | Virtual environment not activated or install skipped | `source .venv/bin/activate`, reinstall |
| Build failure during `pip install` | Missing C++ compiler (native extension build) | Install gcc/clang, then retry |
| `Found N final PDBs in … Expected M` | Pool contents differ from `expected_pool_count` | Correct the count or the directory contents |
| `… needs a precomputed SAXS file or a live SAXS backend` | `exp_*.saxs` present but no `bc_*.saxs` while `saxs_backend` is `precomputed` | Add the `bc_` file or select `crysol`/`pepsi` |
| `… lacks K PDB-named predictions` | A `bc_` JSON is missing entries for pool PDB names | Add predictions keyed by exact PDB file name |
| `Ensemble sizes must be positive integers and include 1` | `ensemble_sizes` missing 1 or non-integer | Start the list at 1 |
| Output directory error on re-run | Output dirs are created exclusively (`exist_ok=False`) | Use a new `--output` path |
Sources: [study.py](/src/xeisd/components/study.py#L207-L247), [study.py](/src/xeisd/components/study.py#L64-L76)

## Where to go next

You have now produced single-conformer scores and a full ensemble-size study with precomputed predictions. The logical progression from here:

1. **[Installation and External Calculators](3-installation-and-external-calculations)** — alternative install channels, and setting up CRYSOL / Pepsi-SAXS / UCBShift so `saxs_backend` can leave `precomputed`.
2. **[Input Data Formats and Units](4-input-data-formats-and-units)** — column layouts, profile ordering, and unit conventions for all eight observables (`saxs`, `cs`, `fret`, `jc`, `noe`, `pre`, `rdc`, `rh`).
3. **[JSON Study Configuration](14-json-study-configuration)** — every key in `study.json`, including `generator` (IDPConformerGenerator / LDRS) and multi-branch comparisons, using [examples/study.json](/examples/study.json#L1-L31) as the reference.
4. **[Exchange Optimizer and Epochs](10-exchange-optimizer-and-epochs)** — what `epochs` and `exchanges` actually control in the size-2 search you just ran.
5. **[Command-Line Interface and Lazy Loading](23-command-line-interface-and-lazy-loading)** — the full subcommand surface, option inheritance, and the dispatch mechanism.

When you move beyond the toy data, the residual and provenance machinery you saw hinted at here (SHA-256 input staging, `experimental_guinier.json`, score-vs-size plots) is treated in depth in **[Residual Diagnostics and Plots](20-residual-diagnostics-and-plots)** and **[Provenance and Reproducibility Guarantees](16-provenance-and-reproducibility-guarantees)**; the validation guarantees you optionally exercised with pytest are unpacked in **[Testing and Validation Suite](22-testing-and-validation-suite)**.