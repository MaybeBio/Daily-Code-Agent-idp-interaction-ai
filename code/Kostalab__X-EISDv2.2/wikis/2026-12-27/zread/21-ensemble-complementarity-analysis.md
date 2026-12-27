

This page explains the diagnostic layer of X-EISDv2.2 that answers a single scientific question: **does adding conformers to an ensemble actually improve agreement with experiment, or is one structure enough?** The answer is quantified as *ensemble complementarity* — the score gain of the best ensemble of a given size over the best single conformer, computed under strictly matched data, error models, and scoring settings. The analysis is implemented in `src/xeisd/components/study.py`, exposed through the `xeisd workflow` command, and verified end-to-end by the repository's test suite.

## The Complementarity Metric

Ensemble complementarity is defined in one line of the study loop: the summary row records `ensemble_complementarity=total - baseline`, where `total` is the highest-scoring final ensemble found at ensemble size *N* and `baseline` is the total captured when `size == 1` (the exhaustive single-conformer scan). The documentation defines it identically: "Ensemble complementarity is the winning total minus the matched best single-conformer total." Because both terms are sums of Gaussian log-likelihood component scores produced by the same scorer, the difference is a like-for-like log-score gain — not a normalized or dimensionless fit metric.

Sources: [study.py](src/xeisd/components/study.py#L310-L315), [workflow.rst](docs/workflow.rst#L84-L88), [test_workflow.py](tests/test_workflow.py#L51-L52)

The concept relationships anchor the whole analysis. The baseline and every searched size live under **identical scoring conditions** (same branch data, same `score_args`, same error model), which is what makes their difference meaningful; the metric then feeds three downstream artifacts: the size-trend table, the size-trend plot, and the structural fingerprint of the winning members.

```mermaid
flowchart TB
    subgraph matched["Matched scoring conditions — one branch (identical exp/bc data, score_args, errors)"]
        B["Size-1 exhaustive monad scan<br/>baseline = best single-conformer total"]
        S["Size-N optimizer runs<br/>best epoch total per N"]
    end
    B -->|"total_score(N) − baseline"| C["ensemble_complementarity"]
    S --> C
    C --> T1["ensemble_sizes.csv<br/>per-size trend table"]
    C --> T2["total_score_vs_ensemble_size.png"]
    S --> M["winning_members.csv<br/>PDB order, weights, Cα Rg/dmax"]
    S --> P["winning_profile.csv<br/>weight-averaged SAXS curve"]
```

Sources: [study.py](src/xeisd/components/study.py#L278-L283), [study.py](src/xeisd/components/study.py#L314-L333)

## The Matched-Baseline Protocol

The baseline is not an approximation — it is an exhaustive scan. For `size == 1` the study invokes the native optimizer with `-fc 1 -eps 1 --monads-only`, scoring every conformer in the pool individually with no search; for every larger size it invokes the full optimizer with the branch's epoch and exchange budget plus `search_args`. Before any run, `_search_settings` parses both the monad and the search command lines through the optimizer's argument parser and rejects any `search_args` entry that would change a **scoring control** (only `mode`, `mc_beta`, residual-plot flags, and `reweight*` options may differ). This firewall is what guarantees the monad reference and every searched ensemble are scored on exactly the same footing, as the workflow guide requires ("scores every single conformer exactly under each branch's scoring settings and uses the best as its reference").

Sources: [study.py](src/xeisd/components/study.py#L175-L190), [study.py](src/xeisd/components/study.py#L296-L305), [workflow.rst](docs/workflow.rst#L74-L83)

Two structural validations protect the metric's domain. The size list defaults to `[1, 2, 3, 4, 5, 6, 12, 24]` and must be positive integers that **include 1** — without the monad run there is no reference point. Each searched size must also be strictly smaller than the candidate pool, so an ensemble never degenerates into the whole library. The pool itself is fingerprinted at study start: every PDB is listed with its SHA-256 hash into `pool.csv`, and member indices returned by each optimizer run are range-checked and uniqueness-checked against that pool before entering the summary.

Sources: [study.py](src/xeisd/components/study.py#L199-L201), [study.py](src/xeisd/components/study.py#L240-L247), [study.py](src/xeisd/components/study.py#L244-L245), [study.py](src/xeisd/components/study.py#L308-L309)

> [!TIP]
> There is a deliberate asymmetry in the objective used per size: `_result` switches to `*_rw_score` columns **only when `weighted and size > 1`** (study.py L90-L93). The size-1 baseline therefore always uses plain component `_score` sums — weights are degenerate for a single conformer — while weighted branches rank larger ensembles by reweighted totals. The comparison "weighted ensemble vs. best plain conformer" is by design, not a bug.

## Winner Selection: How `total` Is Chosen

The `_result` function is the single point where an optimizer run is converted into a summary row. It reads `results.csv` and `indices.csv`, verifies that the row count matches the expected number of candidates (pool size for monads, epoch count otherwise), and collects every `*_score` column excluding reweighted variants and `rw_total_score`. The winning candidate is the row maximizing the **sum of component scores**, and its per-observable components, total, epoch identifier, member indices, and weights are returned only after finiteness and weight-validity checks (weights must be finite, nonnegative, and sum to 1). This argmax-of-total convention is exactly what the test suite asserts: the size-2 entry of `ensemble_sizes.csv` must equal the maximum `rw_total_score` row of `es2/results.csv`, and the baseline must equal the maximum summed monad score.

Sources: [study.py](src/xeisd/components/study.py#L80-L105), [test_workflow.py](tests/test_workflow.py#L45-L52)

## The `ensemble_sizes.csv` Contract

Each branch writes one summary row per searched size immediately after that size completes, so the table grows incrementally and is inspectable mid-study. The full schema is:

| Column | Producer | Meaning |
|---|---|---|
| `ensemble_size` | size loop | searched *N* |
| `total_score` | `_result` | best total under the branch objective (argmax of summed component scores) |
| `ensemble_complementarity` | size loop | `total_score − ` size-1 baseline; the headline metric |
| `epoch` | `_result` | `index` column of the winning row (epoch id for searched sizes, conformer id for the monad scan) |
| `ranking` | size loop | `weighted` or `native`, matching the branch's effective ranking policy |
| `<module>_score` per observable | `_result` component dict | winning per-observable component scores (e.g., `saxs_score`, `cs_score`) |
| `calculated_guinier_rg_A` (optional) | Guinier step | Rg of the winning weight-averaged profile, only with `guinier_window_Ainv` |

Sources: [study.py](src/xeisd/components/study.py#L314-L315), [study.py](src/xeisd/components/study.py#L324-L330), [test_workflow.py](tests/test_workflow.py#L49-L50)

## Execution Pipeline and Module Interactions

The full analysis is one orchestrated subprocess chain. `run_study` resolves the config, prepares the pool, then loops over independent branches (one per experimental condition, e.g., Pepsi-SAXS vs. CRYSOL backends), staging inputs, running the monad baseline, sweeping the size list, and aggregating per branch. Every invocation is journaled to `commands.jsonl` with its exact argv, and child output is captured to per-directory `command.log` files, making each `es{N}` directory replayable in isolation.

```mermaid
flowchart TD
    A["xeisd workflow study.json"] --> B["run_study: parse config,<br/>sizes must include 1, unique branch names"]
    B --> C{"generator block?"}
    C -->|"yes"| D["IDPConformerGenerator<br/>build / ldrs"]
    C -->|"no"| E["use supplied pool/"]
    D --> F["enumerate pool *.pdb<br/>write pool.csv + SHA-256"]
    E --> F
    F --> G["per branch: stage exp_* verbatim (hash-checked)<br/>align bc_* predictions by PDB name"]
    G --> H["optional: Guinier fit of exp_*.saxs<br/>→ experimental_guinier.json"]
    H --> I["size 1: -fc 1 -eps 1 --monads-only<br/>baseline = best monad total"]
    I --> J["size N: -fc N -eps E -nex X + search_args"]
    J --> K["_result(): validate + argmax → row with complementarity"]
    K --> L{"more sizes?"}
    L -->|"yes"| J
    L -->|"no"| M["ensemble_sizes.csv · winning_members.csv · trend PNG"]
    M --> N{"re-verify experimental hashes"}
    N -->|"match"| O["COMPLETE marker"]
    N -->|"mismatch"| P["STALE.json + hard error"]
```

Sources: [study.py](src/xeisd/components/study.py#L193-L342), [cli_workflow.py](src/xeisd/clis/cli_workflow.py#L20-L26), [workflow.rst](docs/workflow.rst#L4-L15)

Internally, `study.py` is a small composition of focused helpers, each with a narrow failure contract. Note that the CLI uses a **lazy import** — `run_study` is imported inside `main` — keeping `xeisd --help` fast; the analysis machinery pulls `sha256_file`/`write_json` from the covariance component and `parse_data` from the parser component rather than duplicating them.

```mermaid
flowchart LR
    CLI["clis/cli_workflow.py"] -->|"lazy import"| RS["components/study.py :: run_study"]
    RS --> RUN["_run — argv journal + command.log"]
    RS --> STAGE["_stage_inputs — byte-exact copies, SHA-256, PDB-name alignment"]
    RS --> SS["_search_settings — scoring-option firewall"]
    RS --> RES["_result — winner selection + validation"]
    RS --> CAD["_ca_dimensions — Rg / dmax per member"]
    RS --> GUI["_guinier — windowed ln I vs q² fit"]
    RES -->|"subprocess: xeisd optimize"| ES["es{N} directories"]
    STAGE -->|"sha256_file"| COV["components/covariance.py"]
    GUI -->|"parse_data"| PAR["components/parser.py"]
```

Sources: [cli_workflow.py](src/xeisd/clis/cli_workflow.py#L20-L26), [study.py](src/xeisd/components/study.py#L14-L16), [study.py](src/xeisd/components/study.py#L19-L29)

## Input Staging: The Prerequisite for a Fair Metric

Before any score exists, `_stage_inputs` copies each branch's `exp_*` files byte-for-byte and re-verifies the copy by SHA-256 (any drift mid-copy aborts the study), recording line counts plus the exact first and last lines. Precomputed `bc_*` prediction JSONs are validated to contain an entry for **every pool PDB** and rewritten aligned to the pool order, with both source and aligned hashes recorded into `input_provenance.json`. If SAXS is observed but the branch is `precomputed`, a missing `bc_*.saxs` is a hard error. These guarantees matter because complementarity compares totals across separate subprocess runs — any silent input mutation would corrupt the baseline.

Sources: [study.py](src/xeisd/components/study.py#L32-L77), [study.py](src/xeisd/components/study.py#L261-L266), [workflow.rst](docs/workflow.rst#L38-L44)

> [!TIP]
> For live SAXS branches, monad profiles are computed exactly once: the size-1 task appends `--save-saxs-profiles data/bc_workflow.saxs`, the study loads that JSON alongside the monad results (L312-L313), and every later "winning profile" is synthesized by a single weight-matrix product `weights @ profiles[members]`. No external calculator is re-invoked per ensemble size — the ensemble curve is pure weighted averaging over the stored monad curves.

## Ranking Policies and Their Constraints

The `rank_by` branch key controls which objective defines "winning" for sizes above 1, and it interacts with the optimizer's reweighting modes (see [Simplex Weight Search](13-simplex-weight-search) and [Amplitude Modes and Ensemble Reweighting](9-amplitude-modes-and-ensemble-reweighting)):

| `rank_by` | Objective used for size > 1 | Requirement | When active |
|---|---|---|---|
| `search` (default) | weighted total if the search uses reweight-driven swaps, otherwise the uniform objective | none | automatic from `search_args` |
| `uniform` | plain component `_score` sums | — | explicit |
| `weighted` | `*_rw_score` sums per observable | weighted scores present for **every** active observable | explicit |

Sources: [study.py](src/xeisd/components/study.py#L275-L283), [study.py](src/xeisd/components/study.py#L90-L93), [workflow.rst](docs/workflow.rst#L78-L83)

Because the effective policy is resolved once per branch and reused for every size, a branch's trend curve is internally consistent: each point on `total_score_vs_ensemble_size.png` is the maximum over that size's candidate ensembles under one fixed objective, labeled in the `ranking` column of the CSV.

Sources: [study.py](src/xeisd/components/study.py#L283-L284), [study.py](src/xeisd/components/study.py#L332-L333)

## Output Artifacts per Branch

Every branch directory under the study output contains both the analysis summaries and the raw evidence needed to audit them:

| Artifact | Producer | Contents |
|---|---|---|
| `ensemble_sizes.csv` | size loop | per-size totals, complementarity, per-observable scores (the core table) |
| `winning_members.csv` | geometry loop | one row per member per size: pool position, PDB name, weight, `ca_count`, `pdb_ca_rg_A`, `pdb_ca_dmax_A` |
| `total_score_vs_ensemble_size.png` | `_plot` | total score vs. ensemble size, titled "Highest score among evaluated final ensembles" |
| `es{N}/results.csv`, `es{N}/indices.csv` | optimizer | untouched raw run: per-candidate scores and winning member indices |
| `es{N}/winning_profile.csv` | profile step | `q_Ainv`, `calculated_intensity` for the weight-averaged ensemble curve |
| `es{N}/guinier.json` | Guinier step | fitted Rg, I(0), q window, `max_qRg`, points, weighting method |
| `experimental_guinier.json` | branch setup | the same fit applied to the experimental SAXS curve |
| `input_provenance.json`, `pool.csv` | staging | SHA-256 hashes, alignment records, line-boundary records |
| `commands.jsonl` | `_run` | exact argv of every subprocess, in execution order |
| `COMPLETE` / `STALE.json` | finalization | success marker / hash-mismatch report with `usable_for_production: false` |

Sources: [study.py](src/xeisd/components/study.py#L316-L333), [study.py](src/xeisd/components/study.py#L149-L162), [study.py](src/xeisd/components/study.py#L334-L342), [workflow.rst](docs/workflow.rst#L84-L93)

## Structural Fingerprints of Winning Ensembles

Complementarity alone says the ensemble fits better; the member table explains *how*. For each winning PDB, `_ca_dimensions` parses only the first model (iteration stops at `ENDMDL`), keeps Cα atoms with blank or `A` altloc, and computes two equal-weight geometric descriptors: the Cα radius of gyration about the centroid and the maximum pairwise Cα distance (via `scipy.pdist`). Alongside each member's optimized weight, this lets you judge whether a positive complementarity gain came from combining extended and compact conformers — the actual complementarity question — rather than from a marginal score artifact.

Sources: [study.py](src/xeisd/components/study.py#L108-L127), [study.py](src/xeisd/components/study.py#L316-L318), [study.py](src/xeisd/components/study.py#L331)

When the branch supplies `guinier_window_Ainv`, the analysis adds scattering-based size evidence. The experimental curve is fitted once per branch into `experimental_guinier.json`; each winning ensemble's averaged profile is fitted into `es{N}/guinier.json`, and its `rg_A` is copied into the summary row. The fitter enforces scientific guardrails: at least three distinct q points, strictly positive intensities, a nonnegative-slope rejection, and an explicit `max_qRg` self-check so you can verify the window actually satisfies the Guinier regime. Two interpretation boundaries are documented explicitly: a scattering Dmax and a maximum Cα separation are *different measurements*, and cross-protein comparisons should pair raw scores with defined normalized metrics (see [Limits of Inference and Score Interpretation](24-limits-of-inference-and-score-interpretation)).

Sources: [study.py](src/xeisd/components/study.py#L130-L146), [study.py](src/xeisd/components/study.py#L286-L295), [study.py](src/xeisd/components/study.py#L324-L327), [workflow.rst](docs/workflow.rst#L104-L114)

## Failure Semantics and Provenance Guarantees

Every stage fails loudly rather than producing a misleading metric. Subprocess failures raise `RuntimeError` pointing at the branch's `command.log`; dimension mismatches, nonfinite scores, absent score columns, or invalid weights raise `ValueError` inside `_result`; duplicate experimental files or incomplete prediction coverage abort staging. The most important guarantee runs at study end: **all experimental sources are re-hashed**, and any drift since staging writes `STALE.json` (with `usable_for_production: false`) before raising. Only a fully verified run receives the `COMPLETE` marker — the CI gate in the validation guide asserts exactly this contract, including a positive complementarity value for the synthetic two-conformer ensemble. Deeper provenance mechanics are covered in [Provenance and Reproducibility Guarantees](16-provenance-and-reproducibility-guarantees) and the run is exercised end-to-end in [Testing and Validation Suite](22-testing-and-validation-suite).

Sources: [study.py](src/xeisd/components/study.py#L19-L29), [study.py](src/xeisd/components/study.py#L334-L342), [validation.rst](docs/validation.rst#L17-L25), [test_workflow.py](tests/test_workflow.py#L53-L58)

## Reading a Complementarity Curve

Interpretation guidance in the repository is deliberately conservative. Within a branch, compare raw totals and complementarity only under matched input, error, and amplitude settings; across proteins, report q coverage, observable counts, amplitude policy, and residuals alongside the raw numbers (see [Residual Diagnostics and Plots](20-residual-diagnostics-and-plots)). Each search records its original `results.csv` and `indices.csv`, so a point on the trend plot can always be traced back to a concrete epoch and member set through `commands.jsonl`. For alternate views of the same candidates, the guide suggests running standalone `xeisd score` grids or the covariance workflow rather than re-running the study.

Sources: [workflow.rst](docs/workflow.rst#L88-L103), [workflow.rst](docs/workflow.rst#L95-L103)

## Configuring Your Own Study

The analysis is fully data-driven from the study JSON: `ensemble_sizes`, `search.epochs/exchanges/seed/ncores`, and per-branch `data`, `saxs_backend`, `score_args`, `search_args`, `rank_by`, and `guinier_window_Ainv`. The full example uses a 10,000-conformer LDRS pool with Pepsi-SAXS and CRYSOL branches; the toy example runs a 3-PDB pool with precomputed predictions in seconds via `xeisd workflow examples/toy/study.json --output toy_results`, then invites you to inspect `joint/ensemble_sizes.csv`, `winning_members.csv`, and the trend PNG. Schema details, generator options, and budget tuning are covered in [JSON Study Configuration](14-json-study-configuration) and [Conformer Generation Pipeline](15-conformer-generation-pipeline); the search machinery inside each `es{N}` run is explained in [Exchange Optimizer and Epochs](10-exchange-optimizer-and-epochs) and [Metropolis versus Max Acceptance](11-metropolis-versus-max-acceptance), and the SAXS calculators behind live branches in [SAXS Backends: CRYSOL and Pepsi-SAXS](17-saxs-backends-crysol-and-pepsi-saxs).

Sources: [examples/study.json](examples/study.json#L1-L32), [examples/toy/study.json](examples/toy/study.json#L1-L24), [README.rst](README.rst#L36-L44), [workflow.rst](docs/workflow.rst#L10-L15)

**Suggested next reading**: continue to [Testing and Validation Suite](22-testing-and-validation-suite) for the CI contract around `COMPLETE` and `ensemble_sizes.csv`, then to [Limits of Inference and Score Interpretation](24-limits-of-inference-and-score-interpretation) for how complementarity gains should (and should not) be reported.
