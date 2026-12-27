

This page is your entry point into **X-EISDv2.2** (`xeisd` v2.2.3), a command-line Python package that scores candidate protein structural ensembles against solution experiments using probabilistic (Bayesian) scoring. Here you will learn what the tool is, the problem it solves, the observables it supports, how its CLI and internal architecture are organized, and the recommended path through the rest of this documentation. Deeper topics — score equations, optimizer internals, backend configuration — are deliberately deferred to their own pages and linked at the end.

Sources: [README.rst](README.rst#L1-L9), [setup.py](setup.py#L39-L41)

## What Is X-EISD?

**X-EISD** stands for *Extended Experimental Inferential Structure Determination*. It scores candidate protein ensembles against solution experiments: for flexible proteins and intrinsically disordered regions (IDPs), a single experimental measurement often reflects the *average over a population of conformations*, not one fixed structure. X-EISD searches a supplied library of candidate conformers (PDB files) for subsets whose **ensemble-averaged back-calculated predictions** agree best with the measurements, explicitly accounting for both experimental uncertainty and back-calculation uncertainty.

Sources: [README.rst](README.rst#L4-L9), [setup.py](setup.py#L39-L41)

In practical terms, you feed the tool three things: a pool of conformer PDBs, experimental data files (with uncertainties), and either precomputed predictions or a supported external calculator. X-EISD then reports which conformers form the best-scoring ensemble, their population weights, and fit diagnostics. The project's own description: *"Score and optimize protein ensembles against experimental observables with X-EISD"*.

Sources: [README.rst](README.rst#L4-L9), [setup.py](setup.py#L39-L41)

## Version Lineage: EISD → X-EISD → X-EISDv2.2

Understanding the fork history helps you interpret the codebase, which credits the upstream implementation and adds substantial new machinery on top of it.

| Version | Year | Contribution |
|---|---|---|
| **EISD** | 2016 | Introduced probabilistic ensemble selection from experimental observables (Brookes & Head-Gordon, JACS). |
| **X-EISD** | 2020 | Extended the method to a broader measurement set including SAXS and smFRET; modular command-line implementation in [THGLab/X-EISDv2](https://github.com/THGLab/X-EISDv2) (Lincoff et al., *Communications Chemistry*). |
| **X-EISDv2.2** | this fork | Adds CRYSOL and Pepsi-SAXS workflows with explicit intensity scaling and optional shape-only fits, shared SAXS/chemical-shift reweighting, residual and covariance diagnostics, exhaustive one- and two-conformer scoring, and configurable comparisons across ensemble sizes. |

Sources: [README.rst](README.rst#L11-L24), [CHANGELOG.rst](CHANGELOG.rst)

Attribution matters here: the v2.2 extensions were developed by Kosta Vlasakakis; the upstream implementation credits Zi Hao Liu (listed as `author` in packaging). The software is governed by a University of California research and educational license. Citations for both founding papers, plus full authorship, live in the repository metadata.

Sources: [README.rst](README.rst#L89-L110), [setup.py](setup.py#L44-L48), [CITATION.cff](CITATION.cff)

## Supported Observables at a Glance

X-EISD's final score is the **sum of the log scores of the selected experimental modules** — each observable type is an independent, additively combined likelihood term. The registry of native modules is defined once in the components package, which makes the supported observable set explicit and verifiable:

| Module key | Observable | Typical live back-calculator |
|---|---|---|
| `saxs` | Small-Angle X-ray Scattering profile | CRYSOL, Pepsi-SAXS |
| `cs` | NMR chemical shifts (per-atom, in ppm) | UCBShift |
| `jc` | J couplings | SPyCi-PDB |
| `noe` | Nuclear Overhauser Effect distances | SPyCi-PDB |
| `pre` | Paramagnetic Relaxation Enhancement | SPyCi-PDB |
| `rdc` | Residual Dipolar Couplings | SPyCi-PDB |
| `rh` | Hydrodynamic radius | SPyCi-PDB |
| `fret` | single-molecule FRET efficiencies | SPyCi-PDB |

Sources: [src/xeisd/components/__init__.py](src/xeisd/components/__init__.py#L44-L61), [README.rst](README.rst#L66-L77)

Each module also carries a **default back-calculation uncertainty** — for example, SAXS uses 0.006, while chemical shifts use per-atom-type values in ppm (e.g., H: 0.31, N: 1.81) — referencing the Lincoff et al. (2020) calibration. You normally do not touch these, but knowing they exist explains why scores are comparable across modules.

> [!TIP]
> Experimental inputs are recognized by filename convention: files starting with `exp_` are treated as measurements and `bc_` as precomputed predictions, per module key (e.g., `exp_saxs.csv` / `bc_saxs.csv`). This convention is what lets the toy example run with no external calculator installed.

Sources: [src/xeisd/components/__init__.py](src/xeisd/components/__init__.py#L63-L74), [README.rst](README.rst#L66-L77)

## The Command Surface: Five Subcommands

Everything in X-EISD happens through a single console entry point, `xeisd`, installed as a console script that dispatches to `xeisd.clis.cli:maincli`. The CLI defines exactly five subcommands:

| Command | Purpose |
|---|---|
| `xeisd score` | Score conformational ensembles against experimental data. |
| `xeisd optimize` | Optimize (search) an ensemble against experimental data. |
| `xeisd subset` | Extract structures from optimize results or score grid tables. |
| `xeisd workflow` | Build a conformer pool and run a fully configured ensemble study from a JSON file. |
| `xeisd cov` | Optional covariance diagnostics, scoring and ensemble optimization. |

Sources: [setup.py](setup.py#L102-L106), [src/xeisd/clis/cli.py](src/xeisd/clis/cli.py#L24-L30)

> [!TIP]
> The CLI uses **lazy loading**: the root parser registers all five command names but imports only the selected command's argument module at parse time (`score`/`optimize` load from `*_args` modules, the rest from `cli_*` modules). This keeps startup fast and dependencies of unused commands from being pulled in — a pattern detailed in [Command-Line Interface and Lazy Loading](23-command-line-interface-and-lazy-loading).

Sources: [src/xeisd/clis/cli.py](src/xeisd/clis/cli.py#L35-L63), [src/xeisd/clis/cli.py](src/xeisd/clis/cli.py#L74-L86)

## How the Codebase Is Organized

Before reading the diagram: the package follows a three-layer layout. The **CLI layer** (`clis/`) parses arguments and invokes routines; the **component layer** (`components/`) holds the scientific engine — parsers, scorers, optimizers, study orchestration, and covariance machinery; and the **support layer** (`libs/`, `core/`, `logger.py`) provides CLI helpers, parsing utilities, exceptions, and logging. External programs (CRYSOL, Pepsi-SAXS, UCBShift, LDRS) live *outside* the package and are invoked as subprocesses or through bundled companion packages.

```mermaid
flowchart TB
    subgraph CLI["CLI layer — clis/"]
        A["xeisd console script<br/>(lazy-loaded subcommand parsers)"]
    end
    subgraph Components["Component layer — components/"]
        B["parser<br/>exp_*/bc_* readers"]
        C["scorers<br/>Gaussian log-likelihoods"]
        D["optimizer<br/>ensemble search / reweighting"]
        E["study<br/>JSON workflow orchestration"]
        F["covariance<br/>covariance error models"]
    end
    subgraph Support["Support layer"]
        G["libs/ — CLI & parsing helpers"]
        H["core/ — exceptions"]
        I["logger.py"]
    end
    subgraph External["External programs (not bundled logic)"]
        X1["CRYSOL / Pepsi-SAXS<br/>(SAXS predictions)"]
        X2["UCBShift<br/>(chemical shifts)"]
        X3["IDPConformerGenerator / LDRS<br/>(conformer pools)"]
    end
    A --> B & D & E & F
    B --> C
    C --> D
    E --> D
    G & H & I -.-> A & B & C
    E -.-> X3
    B -.-> X1 & X2
```

Sources: [src/xeisd/clis/cli.py](src/xeisd/clis/cli.py#L1-L30), [README.rst](README.rst#L46-L64)

The scoring engine's two central functions confirm the probabilistic design: `calc_score` composes a Gaussian penalty on the discrepancy between measurement and prediction with a Gaussian measurement term, and `calc_gamma` implements the SAXS Shannon oversampling correction. The optional covariance scorer (the `cov` command) swaps the scalar uncertainties for the sum of experimental and forward-model covariance matrices. The mathematics belong to the Deep Dive track — start at [Gaussian Log-Likelihood Scoring](6-gaussian-log-likelihood-scoring) when ready.

Sources: [src/xeisd/components/scorers.py](src/xeisd/components/scorers.py#L83-L100), [README.rst](README.rst#L69-L77)

## From Conformers to a Scored Ensemble: The Big Picture

The repository README sketches the end-to-end pipeline, which is the best mental model for a newcomer. A sequence and torsion library (optionally with a folded template) are expanded into a candidate PDB pool by IDPConformerGenerator or LDRS; predictions for each conformer are either supplied as precomputed files or produced by a supported calculator; X-EISD then scores every single conformer and searches larger ensembles; finally it reports scores, winning members, weights, and fit diagnostics.

```mermaid
flowchart LR
    F["FASTA + torsion library<br/>(+ folded template)"] --> G["IDPConformerGenerator<br/>or LDRS"]
    G --> P["Candidate PDBs<br/>(conformer pool)"]
    P --> BC["Back-calculated observables<br/>(precomputed bc_* files<br/>or CRYSOL / Pepsi-SAXS / UCBShift)"]
    E["Measured observables + errors<br/>(exp_* files)"] --> S
    BC --> S["Score single conformers<br/>and search larger ensembles"]
    S --> O["Scores, members,<br/>weights, fit diagnostics"]
```

Sources: [README.rst](README.rst#L46-L64)

The `workflow` command packages this whole pipeline behind one JSON study file. The shipped example configures a generator (`ldrs`), a list of ensemble sizes to test, a search budget (`epochs`, `exchanges`, `seed`, `ncores`), and multiple *branches* — parallel study runs that differ only in SAXS backend (`pepsi` vs `crysol`) or scoring options, enabling apples-to-apples comparisons. Configuration details are covered in [JSON Study Configuration](14-json-study-configuration).

Sources: [examples/study.json](examples/study.json#L1-L32), [README.rst](README.rst#L56-L64)

> [!TIP]
> The `examples/toy` study runs entirely offline: it uses synthetic SAXS and chemical shifts with **precomputed** predictions, so no third-party calculator executables are needed. Inspect `toy_results/joint/ensemble_sizes.csv`, `winning_members.csv`, and `total_score_vs_ensemble_size.png` to see every output type in one place — the fastest way to learn what the tool produces.

Sources: [README.rst](README.rst#L26-L44), [examples/toy/README.rst](examples/toy/README.rst)

## Project Structure and Technology Stack

The repository ships a documentation diagram summarizing the layout; it is reproduced here as the canonical visual map:

![X-EISD project structure diagram](https://github.com/Kostalab/X-EISDv2.2/blob/main/docs/xeisd_ascii.png?raw=true)

Sources: [docs/xeisd_ascii.png](docs/xeisd_ascii.png)

For orientation, the source tree splits into the five CLI modules (`src/xeisd/clis/`), the scientific components (`src/xeisd/components/`), support libraries (`libs/`, `core/`), an `integrations/` folder holding the LDRS-CSSS patch and its tests, and a `tests/` suite with per-feature test modules (CLI, covariance, residuals, reweighting, grid scoring, workflow, and more).

Sources: [setup.py](setup.py#L49-L53), [tests/](tests/)

Installation targets are modest and standard for scientific Python, with two notable extras: `idpconfgen` and `spycipdb` are installed as pinned dependencies from their GitHub repositories, because they provide the conformer generation and live-observables calculators:

| Dependency | Role |
|---|---|
| Python ≥ 3.8 (3.10 recommended for the quick start, with a C++ compiler) | Runtime |
| numpy, scipy, pandas, natsort, matplotlib | Numerics, tabular I/O, plotting |
| numba | JIT acceleration of hot scoring loops |
| idpconfgen | Conformer pool generation (bundled dependency) |
| spycipdb (SPyCi-PDB) | Live back-calculators for several observables |

Sources: [setup.py](setup.py#L83-L94), [README.rst](README.rst#L29-L44)

## Suggested Reading Path

This overview gave you the vocabulary: what X-EISD scores, which observables exist, and how the CLI and layers fit together. The natural next steps, in order:

1. **[Quick Start](2-quick-start)** — run the toy example end-to-end and see real outputs.
2. **[Installation and External Calculators](3-installation-and-external-calculators)** — set up CRYSOL, Pepsi-SAXS, and UCBShift for live predictions.
3. **[Input Data Formats and Units](4-input-data-formats-and-units)** — the `exp_*`/`bc_*` file conventions and unit expectations (SAXS q in Å⁻¹, shifts in ppm).
4. **[Architecture Overview](5-architecture-overview)** — a deeper tour of the module graph introduced above.
5. **[JSON Study Configuration](14-json-study-configuration)** — when you are ready to design your own multi-branch studies.
6. **[Command-Line Interface and Lazy Loading](23-command-line-interface-and-lazy-loading)** — the internals behind the five subcommands.
7. Finally, **[Limits of Inference and Score Interpretation](24-limits-of-inference-and-score-interprestation)** is essential reading before drawing biological conclusions from scores — ensemble gains should always be interpreted relative to the best single conformer under identical data and score settings.
