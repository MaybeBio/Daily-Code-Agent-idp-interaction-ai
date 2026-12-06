

The `idprg` package ships a single argparse-based command-line interface that exposes the full research pipeline: sequence prediction, model evaluation against MD frames, training of both predictors, per-protein maximum-likelihood refitting, and the ablation grid. The interface is intentionally flat — six subcommands with no nested groups — and every command follows the same contract: read inputs from `data/`, write artifacts to a directory you name with `--out`, and print a JSON summary to stdout. This page documents each command's arguments, outputs, and operational behavior; for the underlying models see [Network Architecture and Amplitude Law](11-network-architecture-and-amplitude-law) and [21-Parameter Closed Form](13-21-parameter-closed-form).

Sources: [cli.py](/idprg/cli.py#L1-L16), [README.md](/README.md#L28-L34)

## Entry Points and Invocation

The CLI is reachable in two ways. Installing the package (`pip install -e .`) registers a console script `idprg` mapped to `idprg.cli:main` via `[project.scripts]` in the packaging metadata, so the command is available directly in your shell. Alternatively, `python -m idprg <command>` works from a source checkout without installation, because the package's `__main__.py` imports and immediately calls `main()`. Built-in help is available per command with `idprg <command> -h`; the top-level `--help` lists all six commands. No global options exist — every flag is attached to a subcommand.

Sources: [pyproject.toml](/pyproject.toml#L17-L18), [__main__.py](/idprg/__main__.py#L1-L3), [cli.py](/idprg/cli.py#L1-L1)

## Command Dispatch Architecture

To read the diagram below: each `sub.add_parser(...)` call registers a subcommand whose parsed arguments flow into exactly one handler function via `args.fn`. The handlers are thin orchestrators — `predict` delegates to the package-level `idprg.predict()`, `train` and `fit-closed-form` call the training entry points of their respective modules, and `ablations` bypasses `cli.py` entirely and uses `ablations.run` as its handler. `_model()` is the shared resolver that turns `--model`/`--path` into a callable returning `(lnA, lnS_m, u)` from a descriptor table.

```mermaid
flowchart LR
    E["idprg  |  python -m idprg"] --> M["cli.main()<br/>argparse root parser"]
    M --> P["predict"] --> F1["cmd_predict<br/>→ idprg.predict()"]
    M --> EV["evaluate"] --> F2["cmd_evaluate<br/>→ _model() resolver"]
    M --> T["train"] --> F3["cmd_train<br/>→ network.train()"]
    M --> C["fit-closed-form"] --> F4["cmd_fit_closed_form<br/>→ cf.fit()"]
    M --> MD["fit-md"] --> F5["cmd_fit_md<br/>→ mdfit.fit_free / fit_law"]
    M --> A["ablations"] --> F6["ablations.run<br/>resumable grid"]
```

Sources: [cli.py](/idprg/cli.py#L158-L226), [__init__.py](/idprg/__init__.py#L21-L34), [ablations.py](/idprg/ablations.py#L73-L89)

## Command Summary at a Glance

The table below is the orientation map for choosing a command. Note the frame-store column: only commands that score or fit against MD simulation data require it; `predict` runs from the released model weights alone and `evaluate --set benchmark` compares against experimental tables instead of frames.

| Command | Purpose | Model | Frames needed? | Primary outputs |
|---|---|---|---|---|
| `predict` | `<Rg>`, σ, skewness + distribution parameters of raw sequences | network or closed form | No | CSV (stdout or `--out`), optional density CSV |
| `evaluate` | Score a model on a split or the SAXS benchmark | network or closed form | Yes (except `benchmark`) | `<model>_<set>.csv`, `metrics.json` merge |
| `train` | Retrain the network on a split | network | Yes | `network.eqx` + spec, `per_protein.csv`, `summary.json` |
| `fit-closed-form` | Refit the 21-parameter closed form | closed form | Yes | `closed_form.json`, `per_protein.csv`, `summary.json` |
| `fit-md` | Refit per-protein ML fits (regenerates `data/md_fits.csv` content) | — (fits MD data itself) | Yes | per-protein fits CSV |
| `ablations` | The full ablation grid, resumable | both | Yes | `ablations.csv` |

Sources: [cli.py](/idprg/cli.py#L163-L215), [README.md](/README.md#L80-L91)

## `idprg predict`

This is the only command an end user needs for inference. Sequences arrive either as positional arguments or via a FASTA file (`--fasta`); the two sources can be mixed. FASTA entries take the first whitespace-delimited token of the header as their name, and any sequence without a resolvable name (including all inline arguments) is numbered `seq{n}` continuing across both input channels. If no sequence is supplied the process exits with `give sequences as arguments or with --fasta`. Output is a CSV printed to stdout by default, or written to `--out`:

```
name,N,mean_rg,std_rg,skew,exkurt,nu,S_m,lnA
seq1,140,3.3515,0.72294,0.73944,0.63618,0.57867,3.0401,1.1484
```

| Argument | Type | Default | Effect |
|---|---|---|---|
| `sequence` | positional, zero or more | — | Raw amino-acid sequences; only the 20 standard residues are accepted |
| `--fasta` | path | — | Multi-sequence FASTA input |
| `--closed-form` | flag | off | Use the 21-parameter closed form instead of the network |
| `--density` | path | — | Also write p(Rg) per sequence to this CSV |
| `--out` | path | stdout | Write the main results CSV here |

> [!TIP]
> The `--density` CSV is not a naive full-range sweep: for each sequence the grid is anchored by inverting the distribution at the 0.1% and 99.9% quantiles (`dist.quantiles([1e-3, 1-1e-3], ...)`) and then sampling 200 points across that interval, so every row resolves the informative core of p(Rg) regardless of protein length.

The density file has columns `name, rg, p` with `p` in nm⁻¹. Values in the main CSV use `%.5g` formatting; `mean_rg`, `std_rg`, and `S_m` (the most probable Rg) are in nm. The Python-level twin of this command is documented in [Python Prediction API](3-python-prediction-api) — both share the same `idprg.predict()` implementation with a module-level model cache.

Sources: [cli.py](/idprg/cli.py#L19-L49), [cli.py](/idprg/cli.py#L163-L169), [__init__.py](/idprg/__init__.py#L21-L34), [README.md](/README.md#L31-L43)

## `idprg evaluate`

Evaluation scores a parameter function (network or closed form) on a named protein set and records three artifacts in `--out` (default: the repository's `results/` directory): a per-protein CSV named `{model}_{set}.csv`, a JSON summary printed to stdout, and a merge into `metrics.json` keyed by `[model][set]` — so repeated evaluations accumulate rather than overwrite. The `--set` value is translated through the `SET_SPLIT` table into `(split_name, fold)` pairs consumed by `data.split()`:

| `--set` value | Resolves to | Evaluation population |
|---|---|---|
| `val` (default) | `("standard", -1)` | Validation split |
| `test` | `("test", -1)` | Held-out test split |
| `length` | `("length", -1)` | Training proteins with N ≥ 300 (fit side restricted to N ≤ 200) |
| `sticky` | `("sticky", -1)` | Contact energy ≥ 90th percentile (fit side ≤ 75th) |
| `cv0`, `cv1`, `cv2` | `("standard", k)` | Cluster-grouped cross-validation folds inside the training split |
| `benchmark` | special path | 122 SAXS-measured proteins; **no frame store required** |

> [!TIP]
> The `cv0`–`cv2` sets are only meaningful together with `--path` pointing at a model fitted on the *other* folds — scoring the released model on its own training folds is not what these sets are for. The cross-validation workflow that produced `results/closed_form_cv.csv` works by training three fold-excluded models and evaluating each with this mechanism.

In the non-benchmark branch, per-protein scores come from `metrics.score` against the MD frames (`metrics.summary` collapses them — see [Evaluation Metrics Reference](17-evaluation-metrics-reference) for column definitions). In the benchmark branch, the handler computes predicted moments and compares them against both SAXS and HPS1 reference radii; the summary reports mean error, bias, and MAE versus each experimental source, plus `hps1_mae_vs_saxs_nm` — the force field's own error, which serves as the noise floor. The benchmark CSV additionally carries `family` and both experimental columns alongside the predicted parameters.

| Argument | Type | Default | Effect |
|---|---|---|---|
| `--model` | `network` \| `closed-form` | `network` | Which parameter function to score |
| `--path` | path | released model | Model directory (network) or a `closed_form.json` file |
| `--set` | see table above | `val` | Which protein set to score |
| `--frames` | path | `$IDPRG_FRAMES` | MD frame store (skipped for `benchmark`) |
| `--out` | path | `results/` | Artifact directory (created if missing) |

Sources: [cli.py](/idprg/cli.py#L15-L16), [cli.py](/idprg/cli.py#L52-L91), [cli.py](/idprg/cli.py#L171-L178), [data.py](/idprg/data.py#L38-L59), [README.md](/README.md#L83-L83)

## `idprg train`

Training reproduces the released network from data alone — the README documents that `idprg train --split standard --seed 42 --out runs/net` yields bit-identical weights, which makes this command the anchor of the reproducibility contract ([Reproducibility and Test-Split Ethics](20-reproducibility-and-test-split-eics) covers the test-split discipline that forbids tuning against `test`). All hyperparameter defaults (512×2 MLP, 40 epochs, seed 42) match the released configuration, so omitting them reproduces the reference model. The handler writes the trained model into `--out` (required), scores its evaluation set against the frames, and writes `per_protein.csv` plus `summary.json` next to the model. Timing on CPU is roughly one minute.

| Argument | Type | Default | Effect |
|---|---|---|---|
| `--split` | `standard` \| `length` \| `sticky` | `standard` | Which fit/evaluation split to use (note: `test` is deliberately not trainable) |
| `--fold` | int | `-1` | For the standard split: cross-validation fold 0–2; `-1` trains on the full training split |
| `--inputs` | comma-separated | released model's inputs | Subset/reordering of the network's input descriptors (`ln N` always kept) |
| `--width` | int | 512 | Hidden layer width |
| `--depth` | int | 2 | Hidden layer count |
| `--epochs` | int | 40 | Training epochs |
| `--seed` | int | 42 | JAX PRNG seed |
| `--frames` | path | `$IDPRG_FRAMES` | MD frame store |
| `--out` | path | required | Directory for model + scoring artifacts |

The training split's evaluation side is determined by the split choice, not by a flag: `standard` evaluates on validation (or fold k when `--fold ≥ 0`), while `length` and `sticky` evaluate on their extrapolation populations — the cluster-dropping rules applied to those splits are defined in `data.split()` and explained in [Length and Stickiness Extrapolation](18-length-and-stickiness-extrapolation) and [Cluster-Based Split Discipline](16-cluster-based-split-discipline).

Sources: [cli.py](/idprg/cli.py#L94-L106), [cli.py](/idprg/cli.py#L180-L190), [data.py](/idprg/data.py#L3-L9), [README.md](/README.md#L84-L84), [README.md](/README.md#L96-L97)

## `idprg fit-closed-form`

This command refits the 21-parameter closed form on a chosen split using the same maximum-likelihood objective as the network. Its options are the ablation levers for the formula itself: `--drop` removes named descriptors everywhere they enter, `--no-interactions` removes the descriptor × ln N terms in ln S_m, `--free-lnA` replaces the physical scaling law for ln A with a purely linear descriptor model, and `--c1` (default 0.25) sets the slope of the contact-energy threshold in ln N. Artifacts land in `--out` (required): `closed_form.json` containing coefficients plus fit diagnostics, `per_protein.csv` with evaluation scores, and `summary.json`. A CPU fit takes about ten minutes.

| Argument | Type | Default | Effect |
|---|---|---|---|
| `--split` / `--fold` | as in `train` | `standard` / `-1` | Fit and evaluation split |
| `--c1` | float | 0.25 | Slope of the CE threshold in ln N |
| `--drop` | zero or more descriptor names | none | Remove these descriptors from the formula |
| `--no-interactions` | flag | off | Drop descriptor × ln N terms in ln S_m |
| `--free-lnA` | flag | off | ln A linear in descriptors instead of the scaling law |
| `--frames` | path | `$IDPRG_FRAMES` | MD frame store |
| `--out` | path | required | Artifact directory |

Sources: [cli.py](/idprg/cli.py#L109-L120), [cli.py](/idprg/cli.py#L192-L201), [README.md](/README.md#L85-L85), [README.md](/README.md#L96-L99)

## `idprg fit-md`

This command regenerates the per-protein maximum-likelihood fits stored in `data/md_fits.csv` — the regression targets for both predictors ([Per-Protein MD Distribution Fits](14-per-protein-md-distribution-fits) explains the fitting procedure). For every protein with MD data it performs a free three-parameter fit (lnA, lnS_m, u) plus conditional fits under the length/sticky scaling laws, derived from each split's training proteins exactly as in network training. Execution is parallel: a `ProcessPoolExecutor` with `--jobs` workers (default 4) maps over tasks in chunks of 8, and the `--frames` value is pushed into the `IDPRG_FRAMES` environment variable before pool creation so workers resolve the frame store independently.

| Argument | Type | Default | Effect |
|---|---|---|---|
| `--sample` | int | all proteins | Fit only this many randomly sampled proteins — a fast reproduction check |
| `--jobs` | int | 4 | Parallel worker processes |
| `--frames` | path | `$IDPRG_FRAMES` | MD frame store |
| `--out` | path | required | Output CSV |

The output CSV contains `id`, the free-fit parameters (`lnA`, `lnSm`, `u`, `nll`), and per-law columns `lnSm_<split>` / `u_<split>` for `standard`, `length`, and `sticky`. On completion the command prints, for every fitted column, the maximum absolute deviation from the shipped `data/md_fits.csv` — a direct reproduction check at line-level precision.

Sources: [cli.py](/idprg/cli.py#L123-L155), [cli.py](/idprg/cli.py#L203-L208), [README.md](/README.md#L86-L86)

## `idprg ablations`

The ablation command executes the full experimental grid documented in [Ablation Study Grid](19-ablation-study-grid): seed-spread references (seeds 42–46), leave-one-descriptor-out runs, architecture variants, and the closed-form ablations — each row retrains or refits one changed configuration and scores its evaluation set. Its defining behavior is **resumption**: on startup it reads the existing output CSV (default `results/ablations.csv`), identifies completed runs by the key tuple `(model, ablation, seed, set)`, and processes only the remainder, reporting `N runs to do, M done`. Results are appended row-by-row as workers complete, and the CSV is re-read before every append, which makes it safe to run several instances concurrently against the same `--out`.

| Argument | Type | Default | Effect |
|---|---|---|---|
| `--only` | `network` \| `closed-form` | both | Restrict the grid to one model family |
| `--jobs` | int | 2 | Parallel worker processes |
| `--frames` | path | `$IDPRG_FRAMES` | MD frame store |
| `--out` | path | `results/ablations.csv` | Grid CSV (the resume state lives here) |

> [!TIP]
> The worker pool explicitly uses the `spawn` multiprocessing context — the comment in `ablations.py` records that a forked worker deadlocks on JAX's internal locks because the parent process has already initialized JAX. If you parallelize your own JAX-based scripts, inherit this pattern; a plain `fork` pool will hang non-deterministically.

The full grid takes roughly 1.5 hours on CPU with the default two parallel jobs; with `--only` you can complete one model family first and resume the other later.

Sources: [ablations.py](/idprg/ablations.py#L31-L89), [cli.py](/idprg/cli.py#L210-L215), [README.md](/README.md#L87-L87), [README.md](/README.md#L96-L99)

## Shared Conventions

**The frame store contract.** Every command except `predict` accepts `--frames`; when omitted, all of them fall back to the `IDPRG_FRAMES` environment variable. The store is memory-mapped, not loaded: it must be a float32 `.npy` array of shape `(4743, 30000)` — Rg trajectories in nm, one row per protein indexed by the protein table's `frame_row` column. A wrong path raises a `FileNotFoundError` instructing you to pass `--frames` or set the variable; a wrong file raises a `ValueError` stating the expected shape and dtype. See [MD Frame Store and Tables](15-md-frame-store-and-tables) for acquisition.

**Error handling and exit codes.** All handlers run inside one try/except in `main()`: a `ValueError` or `FileNotFoundError` aborts with `idprg <command>: error: <message>`; anything else propagates as a normal traceback. There are no custom exit codes — success prints the JSON summary, failure exits non-zero via `sys.exit`.

**Artifact conventions.** Evaluation results always merge into a JSON ledger (`metrics.json` under `[model][set]`), training/fitting results always pair a machine-readable model artifact with `per_protein.csv` and `summary.json`, and every generated file in `results/` feeds `paper/make_numbers.py` — the test suite fails while any generated file is stale, so rerun `python paper/make_numbers.py` after any CLI-generated output changes.

Sources: [cli.py](/idprg/cli.py#L161-L162), [cli.py](/idprg/cli.py#L217-L221), [data.py](/idprg/data.py#L19-L22), [data.py](/idprg/data.py#L62-L71), [README.md](/README.md#L93-L94)

## Typical Reproduction Workflow

The canonical end-to-end sequence, from the README's reproduce section, is: evaluate the released models, retrain both predictors, spot-check the MD fits, then run the grid. The flowchart shows the decision points; the timing table sets expectations on CPU.

```mermaid
flowchart TD
    A["export IDPRG_FRAMES=frames.npy<br/>(or pass --frames everywhere)"] --> B["idprg evaluate --model network --set val"]
    B --> C["idprg evaluate --model closed-form --set val"]
    C --> D["idprg train --split standard --seed 42 --out runs/net<br/>bit-identical to released weights"]
    D --> E["idprg fit-closed-form --split standard --out runs/cf"]
    E --> F["idprg fit-md --sample 100 --out runs/md_check.csv<br/>fast reproduction spot-check"]
    F --> G["idprg fit-md --out runs/md_fits.csv<br/>full refit"]
    G --> H["idprg ablations<br/>resumable — interrupt and restart freely"]
    H --> I["python paper/make_numbers.py<br/>refresh tables; tests verify freshness"]
```

| Operation | Approx. CPU time |
|---|---|
| Network training (`train`) | ~1 minute |
| Closed-form fit (`fit-closed-form`) | ~10 minutes |
| Full ablation grid (`ablations`, 2 jobs) | ~1.5 hours |

Sources: [README.md](/README.md#L82-L91), [README.md](/README.md#L96-L99)

## Troubleshooting

| Symptom | Cause | Fix |
|---|---|---|
| `this step needs the MD frame store: pass --frames PATH or set IDPRG_FRAMES` | Frames neither flagged nor in the environment | Set `IDPRG_FRAMES` once per shell, or add `--frames` to each command |
| `expected a float32 array of shape (4743, 30000), got ...` | Wrong file passed as frame store | Verify the file is the exported frame `.npy`, not a per-protein trajectory |
| `give sequences as arguments or with --fasta` | `predict` invoked with no input | Append sequences or pass `--fasta` |
| `idprg <cmd>: error: <detail>` | Handler raised `ValueError`/`FileNotFoundError` | Read the detail; it names the offending path or value |
| Ablations rerun from zero | The `--out` CSV was deleted or moved | Keep `results/ablations.csv` in place; it *is* the resume state |
| cv-fold scores look wrong | Released model scored on its own training folds | Pass `--path` to a model fitted on the complementary folds |

Sources: [cli.py](/idprg/cli.py#L29-L31), [cli.py](/idprg/cli.py#L217-L221), [data.py](/idprg/data.py#L62-L71), [ablations.py](/idprg/ablations.py#L77-L82), [cli.py](/idprg/cli.py#L174-L175)

## Where to Go Next

Having mapped the command surface, the natural progressions are: for inference details, continue to [Python Prediction API](3-python-prediction-api); to understand what `train` and `fit-closed-form` actually optimize, read [Maximum-Likelihood Frame Training](12-maximum-likelihood-frame-training); to interpret every column the scoring handlers emit, see [Evaluation Metrics Reference](17-evaluation-metrics-reference); and to understand why the frame store has exactly 4,743 rows and how splits were drawn, consult [MD Frame Store and Tables](15-md-frame-store-and-tables) and [Cluster-Based Split Discipline](16-cluster-based-split-discipline).
