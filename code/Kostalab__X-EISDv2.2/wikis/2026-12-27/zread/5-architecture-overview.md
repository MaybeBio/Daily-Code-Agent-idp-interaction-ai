

X-EISD v2.2 (`xeisd` v2.2.3) is a command-line-driven Python application that scores and optimizes protein conformational ensembles against experimental observables — SAXS curves, chemical shifts, FRET, J-couplings, NOE, PRE, RDC, and hydration (Rh). This page explains how the codebase is organized, why it is organized that way, and how a request travels through the system. It is the map you should consult before diving into scoring theory, optimizer internals, or the workflow orchestrator.

Sources: [setup.py](setup.py#L38-L41), [components/__init__.py](src/xeisd/components/__init__.py#L44-L61)

## Design at a Glance

The repository follows a strict **src-layout** (`packages=find_packages('src')` with `package_dir={'': 'src'}`) and installs a single console script, `xeisd`, which dispatches to five routines: `score`, `optimize`, `subset`, `workflow`, and `cov`. Everything below the interface is a layered pipeline: a thin CLI tier, a science tier holding the statistical machinery, a shared vocabulary/support tier, and a tier of pinned external backends for conformer generation and observable back-calculation.

Sources: [setup.py](setup.py#L52-L58), [setup.py](setup.py#L98-L103), [clis/cli.py](src/xeisd/clis/cli.py#L23-L29)

![X-EISD](https://github.com/Kostalab/X-EISDv2.2/blob/main/docs/xeisd_ascii.png?raw=true)

The layering is deliberate and enforced by import direction: CLI modules depend on `components`, `components` depend on the shared constants in `components/__init__.py` and the `libs`/`core`/`logger` utilities, and the science modules never import from `clis`. External backends (`idpconfgen`, `spycipdb`) sit at the boundary and are only pulled in by the CLI and orchestration tiers.

Sources: [clis/cli.py](src/xeisd/clis/cli.py#L18-L20), [components/scorers.py](src/xeisd/components/scorers.py#L10-L26), [setup.py](setup.py#L84-L87)

```mermaid
flowchart TB
    subgraph IF["Interface Layer — src/xeisd/clis/"]
        ROOT["xeisd console script<br/>(setup.py entry point)"]
        S1["score"]
        S2["optimize"]
        S3["subset"]
        S4["workflow"]
        S5["cov"]
    end
    subgraph SCI["Science Layer — src/xeisd/components/"]
        PAR["parser.py<br/>NMR-STAR / SASBDB / CUSTOM"]
        SCO["scorers.py<br/>log-likelihood math"]
        OPT["optimizer.py<br/>reweighting + search"]
        STU["study.py<br/>JSON study orchestration"]
        COV["covariance*.py<br/>optional covariance models"]
    end
    subgraph SUP["Support Layer"]
        CONST["components/__init__.py<br/>domain vocabulary"]
        LIBS["libs/ (libcli, libparse)"]
        CORE["core/exceptions.py"]
        LOG["logger.py"]
    end
    subgraph EXT["External Backends — pinned installs"]
        IDP["idpconfgen<br/>conformer generation"]
        SPY["SPyCi-PDB<br/>back-calculation"]
    end
    ROOT --> S1
    ROOT --> S2
    ROOT --> S3
    ROOT --> S4
    ROOT --> S5
    S1 --> PAR
    S1 --> SCO
    S2 --> OPT
    S4 --> STU
    S5 --> COV
    PAR --> CONST
    SCO --> CONST
    OPT --> SCO
    S1 -.->|fallback back-calculation| SPY
    S3 -.->|structure IO libs| IDP
    STU -.->|subprocess| IDP
```

| Layer | Location | Responsibility | Representative code |
|---|---|---|---|
| Interface | `src/xeisd/clis/` | Argument parsing, dispatch, output plumbing | `cli.py` (90 lines), `cli_score.py` (2,008 lines) |
| Science | `src/xeisd/components/` | Parsing, likelihood math, optimization, orchestration | `scorers.py` (1,008 lines), `optimizer.py` (1,051 lines) |
| Support | `components/__init__.py`, `libs/`, `core/`, `logger.py` | Domain constants, CLI utilities, exceptions, logging | `libcli.py` (566 lines), `exceptions.py` (91 lines) |
| Backends | PyPI/GitHub pinned installs | Conformer generation, observable back-calculation | `idpconfgen`, `spycipdb` |

Sources: [setup.py](setup.py#L52-L58), [clis/cli.py](src/xeisd/clis/cli.py#L1-L90), [components/scorers.py](src/xeisd/components/scorers.py#L1-L100), [components/optimizer.py](src/xeisd/components/optimizer.py#L1-L80)

## The Interface Layer: One Entry Point, Five Routines

The `xeisd` executable is wired through setuptools' `console_scripts` to `xeisd.clis.cli:maincli`, and `__main__.py` (for `python -m xeisd`) delegates to the same function. This means there is exactly one dispatch path regardless of how the tool is invoked.

Sources: [setup.py](setup.py#L98-L103), [__main__.py](src/xeisd/__main__.py#L6-L11)

The dispatcher defines all five routines as a plain `COMMANDS` dictionary of names to help strings. The interesting part is `_parser()`: when a subcommand name is known, it uses `import_module` to load **only** the module for the selected command (`score_args`/`optimize_args` for the two heavyweight routines, `cli_<name>` for the rest), while unselected commands get placeholder parsers with help text only. A custom `_RootParser` intercepts `parse_args` so the selected command's real parser is installed before any option validation happens.

Sources: [clis/cli.py](src/xeisd/clis/cli.py#L23-L29), [clis/cli.py](src/xeisd/clis/cli.py#L34-L62)

This is **lazy loading as an architectural contract**: `cli_workflow.py` is only 30 lines total because its science import (`from xeisd.components.study import run_study`) sits *inside* `main()`, so running `xeisd score` never pays the import cost of the workflow stack (and vice versa). Each routine's heavy lifting lives either in its own CLI module or is deferred to `components`.

Sources: [clis/cli_workflow.py](src/xeisd/clis/cli_workflow.py#L23-L26), [clis/cli.py](src/xeisd/clis/cli.py#L73-L85)

| Routine | Purpose | Parser module | Science invoked | CLI size |
|---|---|---|---|---|
| `score` | Score ensembles against experimental data | `score_args.py` (deferred) | `components.scorers` + SPyCi-PDB fallback | 2,008 lines |
| `optimize` | Optimize ensemble composition/weights | `optimize_args.py` (deferred) | `components.optimizer` | 1,054 lines |
| `subset` | Extract structures from optimize/grid results | `cli_subset.py` | `idpconfgen.libs.libio` | 225 lines |
| `workflow` | Build conformer pool, run configured study | `cli_workflow.py` | `components.study.run_study` | 30 lines |
| `cov` | Covariance diagnose / score / optimize | `cli_cov.py` | `components.covariance*` | 111 lines |

Sources: [clis/cli.py](src/xeisd/clis/cli.py#L1-L90), [clis/cli_workflow.py](src/xeisd/clis/cli_workflow.py#L1-L30), [clis/cli_score.py](src/xeisd/clis/cli_score.py#L1-L60), [clis/cli_subset.py](src/xeisd/clis/cli_subset.py#L1-L40), [clis/cli_cov.py](src/xeisd/clis/cli_cov.py#L1-L45)

> [!TIP]
> To add a new routine, you touch exactly two places: append an entry to the `COMMANDS` dict in `cli.py` and create a `cli_<name>.py` exposing `ap` + `main()` (using the `libcli.maincli(ap, main)` idiom). The lazy-loading machinery picks it up with zero changes elsewhere — this is the intended extension seam of the interface layer.

## The Science Layer: `components/`

The `components` package is where every scientific computation lives, and its files split cleanly by responsibility. `scorers.py` holds the statistical core: `normal_loglike` computes the Gaussian log-likelihood analytically in log space (avoiding underflow for small calibrated uncertainties), `calc_score` combines the optimized-parameter and residual terms, and `calc_gamma` implements the SAXS Shannon oversampling correction. The full module spans 1,008 lines of per-observable scoring logic.

Sources: [components/scorers.py](src/xeisd/components/scorers.py#L39-L68), [components/scorers.py](src/xeisd/components/scorers.py#L71-L99)

`optimizer.py` is the counterpart that explores ensemble space. It defines four reweighting-strategy constants (`single`, `combinatorial`, `simplex`, `sampled_simplex`), deduplicates trial weight populations via `build_unique_candidate_specs`, and generates valid simplex candidates (positive vectors summing to one) with recursive pruning. The deeper mathematics of these strategies are covered in their own pages; architecturally, it matters that the optimizer consumes scorers and emits CSV result tables.

Sources: [components/optimizer.py](src/xeisd/components/optimizer.py#L19-L37), [components/optimizer.py](src/xeisd/components/optimizer.py#L39-L70)

`parser.py` is the input boundary. Its module docstring documents the accepted experimental formats — NMR-STAR (BMRB), SASBDB `.DAT` curves for SAXS, and a CUSTOM comma format (a pandas-DataFrame-style file whose first line names the columns) for each observable. This parser is the single point where raw experimental files become structured records for the scorers.

Sources: [components/parser.py](src/xeisd/components/parser.py#L1-L8), [components/parser.py](src/xeisd/components/parser.py#L29-L66)

`study.py` is the orchestration engine behind `xeisd workflow`. It runs child processes with journaling (`_run` writes each invocation to a JSON commands file plus a per-directory `command.log`), stages inputs with cryptographic verification (`_stage_inputs` copies `exp_*` files verbatim and checks SHA256 digests, aligns `bc_*` prediction JSONs by PDB name), and validates/summarizes results (`_result` reads `results.csv` and `indices.csv`, checks dimensionality and finiteness, and selects the highest-scoring ensemble). It also computes structural descriptors (`_ca_dimensions`) and Guinier fits (`_guinier`).

Sources: [components/study.py](src/xeisd/components/study.py#L19-L30), [components/study.py](src/xeisd/components/study.py#L33-L77), [components/study.py](src/xeisd/components/study.py#L80-L101)

Finally, the covariance stack — `covariance.py`, `covariance_diagnostics.py`, `covariance_workflow.py` — is an explicitly optional subsystem behind the `cov` command. Its founding principle is stated in the module docstring: experimental observations and back-calculated profiles are never modified; the discrepancy is marginalized once and its posterior serves as a diagnostic, not a second correction. The CLI exposes model choices (`constant`/`diagonal`/`correlation`/`correlated` covariance, `gaussian`/`student-t` likelihood, `fixed`/`ls-aligned`/`gls` amplitude modes) that map directly onto functions like `estimate_perturbation_covariance` and `uncertainty_grid`.

Sources: [components/covariance.py](src/xeisd/components/covariance.py#L1-L4), [components/covariance.py](src/xeisd/components/covariance.py#L17-L60), [clis/cli_cov.py](src/xeisd/clis/cli_cov.py#L23-L45)

| Module | Role | Key entry points | Notes |
|---|---|---|---|
| `parser.py` | Raw data → structured records | `parse_data` | NMR-STAR, SASBDB, CUSTOM |
| `scorers.py` | Per-observable log-likelihoods | `normal_loglike`, `calc_score`, `calc_gamma` | Log-space computation |
| `optimizer.py` | Ensemble weight/subset search | reweight modes, simplex generation | Consumes scorers |
| `study.py` | Multi-run study orchestration | `run_study` | Subprocess + provenance journal |
| `covariance.py` (+diagnostics/workflow) | Optional covariance likelihoods | `estimate_perturbation_covariance`, `sha256_file` | Never modifies input data |
| `saxs_residuals.py`, `saxs_grid_plots.py`, `covariance_diagnostics.py` | Diagnostics & plots | — | Feed pages on residuals/validation |

Sources: [components/parser.py](src/xeisd/components/parser.py#L1-L8), [components/scorers.py](src/xeisd/components/scorers.py#L1-L100), [components/optimizer.py](src/xeisd/components/optimizer.py#L1-L80), [components/study.py](src/xeisd/components/study.py#L1-L100)

## Shared Vocabulary and Support Layer

The package's **domain vocabulary** is centralized in `components/__init__.py`: the eight observable module keys (`saxs`, `cs`, `fret`, `jc`, `noe`, `pre`, `rdc`, `rh`), the run modes (`all`, `single`, `pairs`), optimization types (`max`, `mc`), parse modes (`exp`, `bc`), the standardized experimental column names, and the default back-calculation uncertainties (citing Lincoff et al. 2020) including per-atom chemical-shift errors from UCBShift. Every scoring and parsing module imports its identifiers from here, which is why a new observable type is, architecturally, an additive change to one constants file plus one scorer/parser section.

Sources: [components/__init__.py](src/xeisd/components/__init__.py#L9-L16), [components/__init__.py](src/xeisd/components/__init__.py#L18-L42), [components/__init__.py](src/xeisd/components/__init__.py#L44-L75)

| Module key | Observable | Default back-calculation σ |
|---|---|---|
| `saxs` | Small-angle scattering | 0.006 |
| `cs` | Chemical shifts | per atom: C 0.84, CA 0.81, CB 1.00, H 0.31, HA 0.19, N 1.81 (ppm) |
| `fret` | FRET efficiencies | 0.0074 |
| `jc` | J-couplings | per Karplus term: √0.14 (A), √0.03 (B), √0.08 (C) |
| `noe` | NOE distances | 0.0001 |
| `pre` | Paramagnetic relaxation enhancement | 0.0001 |
| `rdc` | Residual dipolar couplings | 0.88 |
| `rh` | Hydrodynamic radius | 0.812 |

Sources: [components/__init__.py](src/xeisd/components/__init__.py#L44-L76)

The support tier supplies the shared plumbing. `libs/libcli.py` (566 lines) provides `CustomParser`, `parse_doc_params` (which turns module docstrings into CLI help), and argparse actions like `FolderOrTar` and `ParamsToDict`; every CLI module follows the same `ap`/`main`/`libcli.maincli` pattern. `core/exceptions.py` defines the `SPyCiPDBException` base class, which validates format-string/args pairing at construction time so error messages can never silently mismatch. `logger.py` contributes the `T`/`S` formatting helpers (titles and indented sub-lines used throughout CLIs) and `init_files`, which initializes per-run log files (e.g., `.xeisd_subset`).

Sources: [libs/libcli.py](src/xeisd/libs/libcli.py#L25-L70), [clis/cli_subset.py](src/xeisd/clis/cli_subset.py#L29-L32), [core/exceptions.py](src/xeisd/core/exceptions.py#L10-L40), [logger.py](src/xeisd/logger.py#L17-L49)

Even the package root participates in the architecture: `xeisd/__init__.py` provides a custom `Path` subclass (inherited from IDPConformerGenerator) so path-handling extensions never require refactoring call sites, configures the logging handler with terminal detection, and pins `__version__ = '2.2.3'`.

Sources: [__init__.py](src/xeisd/__init__.py#L29-L46), [__init__.py](src/xeisd/__init__.py#L82-L83)

## External Backends and Pinned Dependencies

Two scientific backends are installed as **commit-pinned GitHub tarballs** in `install_requires`: `idpconfgen` (conformer generation for intrinsically disordered proteins) and `spycipdb` (back-calculation of observables from PDB structures). The pinning is a reproducibility decision — the exact code that generated/processed structures is locked to a commit hash. Core scientific dependencies (numpy, scipy, pandas, natsort, matplotlib, numba) are similarly range-pinned.

Sources: [setup.py](setup.py#L74-L87)

The backends surface at specific architectural seams. `idpconfgen`'s libraries are imported directly for structure I/O and multiprocessing (e.g., `libio.extract_from_tar`, `libstructure.Structure`, `libmulticore.pool_function` in the score routine, `libio` utilities in subset). `spycipdb` appears as the **fallback back-calculation path**: the score and optimize routines parse any provided `bc_*` files first, and only if a file is missing or malformed do they back-calculate the observable from the PDB structures using SPyCi-PDB.

Sources: [clis/cli_score.py](src/xeisd/clis/cli_score.py#L4-L6), [clis/cli_subset.py](src/xeisd/clis/cli_subset.py#L19-L23), [clis/cli_optimize.py](src/xeisd/clis/cli_optimize.py#L4-L6)

| Backend | Role | Integration seam | Install |
|---|---|---|---|
| `idpconfgen` | Conformer pool generation; structure parsing/multicore libs | Direct library imports (`libs.libio`, `libstructure`, `libmulticore`); subprocess in `workflow` | Pinned tarball |
| `SPyCi-PDB` | Back-calculation of observables from PDBs | Fallback when `bc_*` input absent/malformed | Pinned tarball |

Sources: [setup.py](setup.py#L84-L87), [clis/cli_score.py](src/xeisd/clis/cli_score.py#L54-L61), [components/study.py](src/xeisd/components/study.py#L2-L17)

## A Scoring Request, End to End

Architecturally, all routines share one data-flow shape. Inputs follow a strict **file-naming convention** documented at the CLI boundary: experimental files start with `exp_` and end with the observable extension (`exp_*.saxs`, `exp_*.cs`, …), while pre-computed back-calculations start with `bc_` (JSON allowed internally). The parser normalizes both into the standardized column schema from the shared vocabulary; scorers convert each observable into log-likelihood contributions; the optimizer searches over ensemble membership and weights; and results land in CSV tables (`results.csv`, `indices.csv`) that `subset` can turn back into selected PDB structures.

Sources: [clis/cli_score.py](src/xeisd/clis/cli_score.py#L8-L24), [components/study.py](src/xeisd/components/study.py#L80-L90)

```mermaid
flowchart LR
    A["exp_*.saxs, exp_*.cs, ..."] --> P["parser.py<br/>normalize to schema"]
    B["bc_*.json<br/>precomputed predictions"] --> P
    B -.->|"missing or malformed"| SPY["SPyCi-PDB<br/>back-calculation"]
    PD["PDB structures"] -.-> SPY
    P --> SC["scorers.py<br/>normal_loglike + calc_score"]
    SC --> OP["optimizer.py<br/>weights / subsets / reweighting"]
    OP --> O["results.csv + indices.csv"]
    O --> SU["xeisd subset"]
    SU --> F["selected conformers + weights"]
```

The `workflow` routine wraps this same pipeline in an outer loop: `run_study` reads a JSON study configuration, builds the conformer pool, and executes scoring runs in freshly created directories with full invocation journaling, so a multi-ensemble study is a reproducible sequence of the same primitives the standalone commands use.

Sources: [clis/cli_workflow.py](src/xeisd/clis/cli_workflow.py#L23-L26), [components/study.py](src/xeisd/components/study.py#L19-L30)

> [!TIP]
> Notice that `study.py` verifies SHA256 digests while staging experimental files and raises if a copied input differs from its source — the architecture treats input immutability as an invariant, not a hope. This is why the `cov` command can promise its outputs "never overwrite existing scientific results": every stage assumes verbatim, hashed inputs and fresh output directories.

Sources: [components/study.py](src/xeisd/components/study.py#L33-L77), [components/covariance.py](src/xeisd/components/covariance.py#L8-L15), [clis/cli_cov.py](src/xeisd/clis/cli_cov.py#L26-L27)

## Provenance by Construction

Provenance is woven into the execution path rather than bolted on. Every `xeisd` invocation writes a `xeisd.version` file recording the running version before dispatching the command; study runs journal each subprocess call (directory + argv) into a commands file alongside per-run `command.log` captures; input staging records source paths, SHA256 hashes, line counts, and first/last exact lines of experimental files; and the covariance module hashes source records on read. Together with the pinned backend commits, these mechanisms make a results directory a self-describing record of exactly what was run, with what inputs, against which code.

Sources: [clis/cli.py](src/xeisd/clis/cli.py#L81-L85), [components/study.py](src/xeisd/components/study.py#L19-L30), [components/study.py](src/xeisd/components/study.py#L45-L53), [components/covariance.py](src/xeisd/components/covariance.py#L8-L15)

## Repository Map

The verified source tree, showing how the four layers map onto directories:

```
src/xeisd/
├── __init__.py          # version, custom Path, logging bootstrap   (83 lines)
├── __main__.py          # python -m xeisd → cli.maincli            (11 lines)
├── clis/                # INTERFACE LAYER
│   ├── cli.py           # dispatcher: 5 commands, lazy loading     (90 lines)
│   ├── cli_score.py     # scoring routine                         (2,008 lines)
│   ├── cli_optimize.py  # optimization routine                    (1,054 lines)
│   ├── cli_subset.py    # structure extraction                    (225 lines)
│   ├── cli_workflow.py  # study orchestration entry               (30 lines)
│   ├── cli_cov.py       # covariance diagnose/score/optimize      (111 lines)
│   ├── score_args.py    # deferred heavy parser (score)
│   └── optimize_args.py # deferred heavy parser (optimize)
├── components/          # SCIENCE LAYER
│   ├── __init__.py      # domain vocabulary, default errors       (240 lines)
│   ├── parser.py        # NMR-STAR / SASBDB / CUSTOM parsing      (368 lines)
│   ├── scorers.py       # log-likelihood math                     (1,008 lines)
│   ├── optimizer.py     # reweighting + ensemble search           (1,051 lines)
│   ├── study.py         # JSON study orchestration                (343 lines)
│   ├── covariance.py    # optional covariance likelihoods         (371 lines)
│   ├── covariance_diagnostics.py
│   ├── covariance_workflow.py
│   ├── saxs_residuals.py / saxs_grid_plots.py / helper.py
├── core/                # SUPPORT: exceptions.py (91 lines)
├── libs/                # SUPPORT: libcli.py (566), libparse.py
└── logger.py            # SUPPORT: T/S formatting, log files      (168 lines)
```

Alongside the package, `tests/` mirrors the science and interface layers module-for-module (from `test_cli.py` to `test_covariance.py`), `examples/toy/` provides a runnable `study.json` sandbox, and `integrations/` hosts the idpconfgen patch and its CLI test for the LDRS-CSSS bridge.

Sources: [components/scorers.py](src/xeisd/components/scorers.py#L1-L8), [libs/libcli.py](src/xeisd/libs/libcli.py#L1-L9), [core/exceptions.py](src/xeisd/core/exceptions.py#L1-L9)

## Where to Read Next

For orientation before the deep dive, start with [Overview](1-overview) and [Quick Start](2-quick-start), then make sure your environment and external calculators are set up via [Installation and External Calculators](3-installation-and-external-calculators) — the backends described above are the ones it configures.

From here, the natural reading order follows the layers of this page. For the science tier's mathematics, read [Gaussian Log-Likelihood Scoring](6-gaussian-log-likelihood-scoring), [SAXS Shannon Oversampling Correction](7-saxs-shannon-oversampling-correction), [Covariance Error Models and Likelihoods](8-covariance-error-models-and-likelihoods), and [Amplitude Modes and Ensemble Reweighting](9-amplitude-modes-and-ensemble-reweighting). For the optimizer's search behavior, continue to [Exchange Optimizer and Epochs](10-exchange-optimizer-and-epochs). For the orchestration tier, see [JSON Study Configuration](14-json-study-configuration) and [Provenance and Reproducibility Guarantees](16-provenance-and-reproducibility-guarantees). For the interface tier's internals and the backends at its seams, consult [Command-Line Interface and Lazy Loading](23-command-line-interface-and-lazy-loading), [SAXS Backends: CRYSOL and Pepsi-SAXS](17-saxs-backends-crysol-and-pepsi-saxs), and [LDRS CSSS Integration](19-ldrs-csss-integration); to see how all of this is verified, finish with [Testing and Validation Suite](22-testing-and-validation-suite).