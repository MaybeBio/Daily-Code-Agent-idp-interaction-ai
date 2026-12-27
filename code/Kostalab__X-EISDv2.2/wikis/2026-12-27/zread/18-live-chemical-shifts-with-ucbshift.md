

This page explains how X-EISDv2.2 obtains chemical-shift back-calculations *live* — that is, by predicting shifts directly from each conformer's 3D structure at scoring time rather than requiring precomputed `bc_*.cs` files. It covers the delegation architecture to SPyCi-PDB/UCBShift, the pH and chain-alignment controls, the per-atom prediction contract, and how predicted shifts enter the Gaussian log-likelihood scorer. For the scoring theory itself, see [Gaussian Log-Likelihood Scoring](6-gaussian-log-likelihood-scoring); for the CLI plumbing these flags ride on, see [Command-Line Interface and Lazy Loading](23-command-line-interface-and-lazy-loading).

## Design Principle: Lazy Delegation to SPyCi-PDB

X-EISD never ships the UCBShift neural predictor itself. The function `calc_sing_pdb` in `helper.py` attempts to import the calculator from the `spycipdb` package at call time and translates an `ImportError` into an actionable message telling you either to install SPyCi-PDB (which bundles UCBShift/CSpred) or to supply precomputed `bc_*.cs` JSON files. This keeps X-EISD's dependency footprint minimal and makes the chemical-shift backend swappable without touching the scoring core.

Sources: [helper.py](/src/xeisd/components/helper.py#L68-L79)

This lazy-import boundary is the entire integration contract: whatever SPyCi-PDB returns for one PDB is treated as the UCBShift prediction, and X-EISD only consumes it downstream. Everything else in this page — pH, chain modes, per-atom errors — is orchestration around that single call.

Sources: [helper.py](/src/xeisd/components/helper.py#L68-L79), [score_args.py](/src/xeisd/clis/score_args.py#L1-L18)

```mermaid
flowchart LR
    A["PDB conformer pool<br/>(-pdbs)"] --> B["selective_calculator<br/>xeisd.helper"]
    B -- "cs module requested" --> C["calc_sing_pdb<br/>lazy import spycipdb"]
    C --> D["UCBShift/CSpred predictor<br/>pH from --cs-ph"]
    D --> E["DataFrame<br/>RESNUM + 6 *_UCBShift columns"]
    E --> F["align_cs_predictions<br/>first | mean-equivalent"]
    F --> G["Stack(cs, data, sigma)<br/>mu unused"]
    G --> H["cs_optimization_ensemble<br/>ensemble mean per atom"]
    H --> I["cs_profile_score<br/>normal log-likelihood"]
    J["exp_*.cs<br/>NMR-STAR or CSV"] --> F
    K["bc_*.cs JSON<br/>precomputed path"] -.-> F
```

The diagram makes the two data paths explicit: the **live path** (solid arrows) computes predictions per conformer, while the **precomputed path** (dashed) reuses existing `bc_*.cs` JSON. Both converge on the same alignment and scoring logic, so results are interchangeable if the prediction values are identical.

Sources: [helper.py](/src/xeisd/components/helper.py#L348-L534), [helper.py](/src/xeisd/components/helper.py#L323-L345)

## The Live Back-Calculation Loop

When `selective_calculator` detects a chemical-shift module without precomputed data, it builds a per-PDB task via `partial(report_on_crash, calc_sing_pdb, pH=cs_ph)` and runs it through a multiprocessing `imap` pool. Notably, chemical shifts — like SAXS — receive **string paths** rather than `Path` objects, because the SPyCi-PDB calculator cannot accept `Path` instances; every other module receives `Path` objects.

Sources: [helper.py](/src/xeisd/components/helper.py#L348-L534)

UCBShift is memory-hungry per worker. Before launching the pool, X-EISD emits an explicit warning when `--ncores` is 10 or higher, recommending fewer CPUs — a practical guard for HPC nodes where oversubscription causes out-of-memory kills rather than graceful failures.

Sources: [helper.py](/src/xeisd/components/helper.py#L469-L475)

Each worker returns a pandas DataFrame keyed by residue number, with exactly six predicted-shift columns: `H_UCBShift`, `HA_UCBShift`, `C_UCBShift`, `CA_UCBShift`, `CB_UCBShift`, and `N_UCBShift`. X-EISD casts these to native Python types and packs them into a per-conformer dictionary `{atom: [values]}` before alignment.

Sources: [helper.py](/src/xeisd/components/helper.py#L490-L505)

> [!TIP]
> The six-column UCBShift contract is the de facto schema of the whole CS pipeline: the same atom keys (`C`, `CA`, `CB`, `H`, `HA`, `N`) appear in the back-calculator error dictionary, the per-atom sigma lookup at scoring time, and the precomputed JSON format. Anything you add to one place must be mirrored in all three.

## Aligning Predictions to Experimental Rows

Experimental shifts arrive either in NMR-STAR format (parsed by scanning the STAR tags `_Atom_chem_shift.Val`, `Val_err`, and `Atom_ID`) or in CUSTOM CSV form `index,resnum,atomname,value,error`. The parser selects the format automatically by probing whether the first line is a CSV header.

Sources: [parser.py](/src/xeisd/components/parser.py#L81-L107), [parser.py](/src/xeisd/components/parser.py#L44-L60)

Alignment then resolves each experimental `(resnum, atomname)` row against the prediction arrays. `align_cs_predictions` builds a residue-number → positions map from the `format.res` list (or live `RESNUM` column), validates that every requested atom and residue exists, and rejects nonfinite predictions outright — so silent misalignment cannot corrupt a score.

Sources: [helper.py](/src/xeisd/components/helper.py#L275-L321)

| Alignment mode | Behavior | Use when | Failure condition |
|---|---|---|---|
| `first` (default) | Uses the first occurrence of the residue number | Single-chain or first-chain-only experiments | Missing residue/atom |
| `mean-equivalent` | Averages predictions across *all* positions with the same residue number | Experimentally equivalent chains (e.g., homodimers) | Fewer than two matching predictions for any residue |

Sources: [helper.py](/src/xeisd/components/helper.py#L275-L321), [usage.rst](/docs/usage.rst#L60-L100)

The `mean-equivalent` mode is deliberately strict: averaging a single chain's predictions would silently duplicate `first` under a scientific-sounding name, so the code fails loudly if a residue has fewer than two occurrences. The mode also applies to precomputed `bc_*.cs` JSON alignment, keeping both paths consistent.

Sources: [usage.rst](/docs/usage.rst#L60-L100), [helper.py](/src/xeisd/components/helper.py#L323-L345)

## CLI Controls for Live Prediction

Both `xeisd score` and `xeisd optimize` accept the two chemical-shift flags through the shared `libcli` argument builders:

Sources: [score_args.py](/src/xeisd/clis/score_args.py#L88-L91), [libcli.py](/src/xeisd/libs/libcli.py#L399-L423)

| Flag | Type / Default | Effect |
|---|---|---|
| `--cs-ph` | int, default `5` | pH handed to UCBShift at prediction time; ignored when no live CS back-calculation runs |
| `--cs-chain-mode` | `first` \| `mean-equivalent`, default `first` | Residue-number alignment strategy for live and precomputed predictions |

Sources: [libcli.py](/src/xeisd/libs/libcli.py#L399-L423)

A complete homodimer example measured at pH 4 shows both flags working together — the optimizer accepts the identical pair:

```bash
xeisd score \
    -df /path/to/condition_matched_data \
    -pdbs /path/to/homodimer_pdbs \
    --cs-ph 4 \
    --cs-chain-mode mean-equivalent \
    -o score.json
```

Sources: [usage.rst](/docs/usage.rst#L60-L100)

## How Predicted Shifts Are Scored

The ensemble scorer averages the aligned per-conformer predictions across selected subset indices (or applies the exact incremental swap update during optimization), producing one ensemble-average shift per experimental row. The back-calculated uncertainty is looked up **per atom type** from the stack's `sigma` dictionary — a scalar Gaussian would be statistically wrong here because UCBShift's accuracy differs sharply between, e.g., HA (±0.19 ppm) and N (±1.81 ppm).

Sources: [scorers.py](/src/xeisd/components/scorers.py#L423-L468), [components/__init__.py](/src/xeisd/components/__init__.py#L71-L82)

Default per-atom back-calculator errors (ppm, as reported for UCBShift in Lincoff et al. 2020):

| Atom | σ (ppm) |
|---|---|
| H | 0.31 |
| HA | 0.19 |
| N | 1.81 |
| CA | 0.81 |
| CB | 1.00 |
| C | 0.84 |

Sources: [components/__init__.py](/src/xeisd/components/__init__.py#L71-L82)

Scoring then follows the two-term X-EISD Gaussian construction: `calc_opt_params` computes the variance-ratio-weighted correction between prediction and experiment, `calc_score` sums the likelihood of that correction plus the residual against the experimental error, and `cs_profile_score` validates finiteness of all inputs before summing. A covariance error model can replace this pointwise treatment — see [Covariance Error Models and Likelihoods](8-covariance-error-models-and-likelihoods).

Sources: [scorers.py](/src/xeisd/components/scorers.py#L469-L490), [scorers.py](/src/xeisd/components/scorers.py#L22-L60)

One asymmetry worth noting: unlike SAXS — which stashes its q-grid in the `Stack.mu` field — chemical shifts store `None` there, because CS scores are defined purely by row-wise correspondence between experiment and prediction, with no shared axis to carry.

Sources: [helper.py](/src/xeisd/components/helper.py#L520-L527)

> [!TIP]
> The `mean-equivalent` mode requires your PDB chain residue numbering to genuinely overlap: alignment keys on the raw residue number alone, with no chain identifier. If your pool mixes differently numbered chains, `first` will silently score only the first chain copy, while `mean-equivalent` will fail fast — treat that failure as a signal to inspect the pool, not to suppress.

## Operational Notes and Troubleshooting

| Symptom | Cause | Resolution |
|---|---|---|
| `ImportError: Live chemical shifts require UCBShift/CSpred on PYTHONPATH` | `spycipdb` not installed | Install SPyCi-PDB (see [Installation and External Calculators](3-installation-and-external-calculators)) or supply `bc_*.cs` JSON |
| Worker killed / OOM at high `--ncores` | UCBShift's per-worker memory footprint | Reduce core count; X-EISD warns at ≥10 cores |
| `predictions do not contain atom 'X'` | Experimental row uses an atom outside the six UCBShift outputs | Restrict experimental file to H, HA, C, CA, CB, N |
| `requires at least two predictions for residue N` | `mean-equivalent` applied to single-copy residues | Switch to `first` or use an equivalently numbered multi-chain pool |
| Nonfinite prediction error | UCBShift returned NaN for a residue/atom | Inspect the conformer (often unphysical geometry or nonstandard residue) |

Sources: [helper.py](/src/xeisd/components/helper.py#L68-L79), [helper.py](/src/xeisd/components/helper.py#L469-L475), [helper.py](/src/xeisd/components/helper.py#L275-L321)

Regarding file discovery: experimental shifts must be named `exp_*.cs` and precomputed predictions `bc_*.cs` inside the data folder; if both PDBs and a well-formed `bc_*.cs` are present, X-EISD prefers the precomputed file and only falls back to live prediction when parsing fails.

Sources: [score_args.py](/src/xeisd/clis/score_args.py#L1-L18), [usage.rst](/docs/usage.rst#L29-L58)

## Where to Go Next

To understand the log-likelihood mathematics consuming these predictions, read [Gaussian Log-Likelihood Scoring](6-gaussian-log-likelihood-scoring); for the sibling external back-end pattern (CRYSOL/Pepsi-SAXS), see [SAXS Backends: CRYSOL and Pepsi-SAXS](17-saxs-backends-crysol-and-pepsi-saxs); for how all back-calculated data flows into ensemble search, continue with [Conformer Generation Pipeline](15-conformer-generation-pipeline).