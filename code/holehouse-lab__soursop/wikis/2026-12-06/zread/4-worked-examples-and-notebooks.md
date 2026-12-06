

This page maps every worked example that ships with SOURSOP — where each one lives, what it teaches, and how to run it. SOURSOP's examples come in three complementary tiers: a code-first walkthrough page in the documentation (`docs/usage/examples.rst`), a set of runnable Jupyter notebooks under `demo_examples/`, and a one-click ensemble characterisation notebook under `ped-resources/`. As a beginner you can start by reading, then graduate to running — every example builds on the same two core objects, [SSTrajectory and SSProtein](3-core-concepts-sstrajectory-and-ssprotein).

Sources: [examples.rst](docs/usage/examples.rst#L1-L13), [README.md](README.md#L61-L84)

## The Example Ecosystem at a Glance

The example assets are deliberately layered so each tier serves a different learning mode. The documentation walkthroughs give you copy-paste code snippets organised by analysis topic; the `demo_examples/` notebooks are complete, end-to-end analyses with data files you can execute; and `ped-resources/` is a single polished notebook designed to be opened in Google Colab with nothing installed. All four surfaces ultimately exercise the same package modules, so skills transfer directly between them. There is also a fourth, external tier: the analyses from the SOURSOP publication live in a separate supporting-data repository, which the examples page links to explicitly.

```mermaid
graph TD
    subgraph SOURSOP["SOURSOP worked-example ecosystem"]
        A["docs/usage/examples.rst<br/>11 code-first walkthroughs<br/>(read & copy-paste)"]
        B["demo_examples/<br/>runnable notebooks + data<br/>(execute end-to-end)"]
        C["ped-resources/<br/>one-click PED characterisation<br/>(Colab, zero install)"]
        D["Supporting-data repository<br/>lalmansingh_2023<br/>(publication analyses)"]
    end
    B --> B1["actr_analysis/<br/>publication figure workflow"]
    B --> B2["ped_examples/<br/>PED client tutorial series 01–07"]
    B --> B3["pnt_saxs_reweighting/<br/>four reweighters head-to-head"]
    B2 -. "concepts applied to live data" .-> C
    A -. "same workflows, runnable form" .-> B
```

The on-disk layout of the example assets looks like this:

```
demo_examples/
├── actr_analysis/            # publication-style Rg analysis (ACTR)
│   ├── figures/actr_rg_distribution.pdf
│   └── rg_analysis_of_actr.ipynb
├── ped_examples/             # 7-step PED client tutorial
│   ├── 01_getting_started.ipynb ... 07_weighted_ensembles_and_downloads.ipynb
│   ├── colab/                # auto-generated Colab mirrors + generator script
│   └── README.md
└── pnt_saxs_reweighting/     # SAXS reweighting case study (PNt / STARLING)
    ├── bmecustom_saxs_reweighting.ipynb
    ├── bme_rg_reweighting.ipynb
    ├── coper_saxs_reweighting.ipynb
    ├── reweighting_method_comparison.ipynb
    ├── pnt.dat, pnt_STARLING.xtc, saxs_frames/   # ensemble + experimental data
    ├── guiner_analysis/  mff_analysis/           # derived Rg reports
    └── README.md
ped-resources/
└── ped_ensemble_characterisation.ipynb
docs/usage/examples.rst        # in-documentation walkthrough page
```

Sources: [examples.rst](docs/usage/examples.rst#L5-L7), [ped_examples/README.md](demo_examples/ped_examples/README.md#L1-L5), [pnt_saxs_reweighting/README.md](demo_examples/pnt_saxs_reweighting/README.md#L1-L8), [ped-resources/README.md](ped-resources/README.md#L1-L4)

## In-Documentation Walkthroughs: `examples.rst`

Before touching any notebook, the single best resource is the examples page bundled in the documentation itself. It walks through common intrinsically-disordered-protein (IDP) analysis workflows in eleven numbered sections, from loading a trajectory through to advanced sampling-quality assessment, and every snippet assumes just two files: a trajectory (e.g. `traj.xtc`) and a topology (e.g. `start.pdb`). Each section shows the real function signatures, return shapes, and unit conventions (Ångströms throughout), so it doubles as a cookbook you can paste into your own scripts.

Sources: [examples.rst](docs/usage/examples.rst#L5-L13)

| § | Topic | Key API surface | What you learn |
|---|-------|-----------------|----------------|
| 1 | Reading a trajectory | `SSTrajectory`, `proteinTrajectoryList` | Loading files; chains become `SSProtein` objects; `TRJ=` keyword accepts pre-loaded mdtraj objects |
| 2 | Global dimensions | `get_radius_of_gyration`, `get_hydrodynamic_radius`, `get_end_to_end_distance`, `get_asphericity`, `get_overlap_concentration` | Per-frame NumPy arrays, per-region `R1`/`R2` subsetting |
| 3 | Polymer scaling | `get_internal_scaling`, `get_scaling_exponent`, `get_local_heterogeneity` | Flory exponent ν with bootstrap CIs, reduced χ² diagnostics |
| 4 | Secondary structure | `get_secondary_structure_DSSP`, `get_secondary_structure_BBSEG`, `get_angles` | Helix/extended/coil fractions, 9-state BBSEG, Ramachandran plots |
| 5 | Distance maps & contacts | `get_distance_map`, `get_contact_map`, `get_RMSD` | Contact modes (`'ca'`, `'closest-heavy'`, …), contact order |
| 6 | Solvent accessibility | `get_all_SASA`, `get_regional_SASA`, `get_site_accessibility` | Strided SASA, coarse-grained force-field requirement |
| 7 | Multi-chain systems | `traj.get_overall_radius_of_gyration`, `get_interchain_contact_map` | System-level analysis on `SSTrajectory`, not `SSProtein` |
| 8 | NMR comparison | `ssnmr`, `sshdx`, `sspre` | Random-coil shifts, ³J couplings, NOE ⟨r⁻⁶⟩ rules, HDX ln(P), PRE profiles |
| 9 | Sampling quality | `sssampling.SamplingQuality` | PENGUIN Hellinger-distance diagnostics for replicates |
| 10 | BME / iBME reweighting | `ssbme.BME`, `iBME`, `scan_theta` | Reconciling simulation with experiment; L-curve θ selection |
| 11 | COPER reweighting | `sscoper.COPER`, `iCOPER`, `scan_chi2_limit` | Hard χ²-constraint alternative; feasibility checks |

Sources: [examples.rst](docs/usage/examples.rst#L14-L40), [examples.rst](docs/usage/examples.rst#L41-L72), [examples.rst](docs/usage/examples.rst#L74-L142), [examples.rst](docs/usage/examples.rst#L143-L204), [examples.rst](docs/usage/examples.rst#L207-L245), [examples.rst](docs/usage/examples.rst#L247-L297), [examples.rst](docs/usage/examples.rst#L300-L332), [examples.rst](docs/usage/examples.rst#L335-L435), [examples.rst](docs/usage/examples.rst#L437-L488), [examples.rst](docs/usage/examples.rst#L491-L562), [examples.rst](docs/usage/examples.rst#L565-L630)

A pattern worth internalising early: every walkthrough returns plain per-frame NumPy arrays, so standard NumPy/SciPy statistics and matplotlib plotting apply directly, and when weights exist (e.g. after reweighting) the same functions accept a `weights=` argument. That one convention — observables in, arrays out — is what makes the jump from a documentation snippet to a full notebook frictionless.

Sources: [examples.rst](docs/usage/examples.rst#L44-L54), [examples.rst](docs/usage/examples.rst#L494-L527)

## The PED Tutorial Series: `demo_examples/ped_examples/`

This seven-notebook series teaches the [Protein Ensemble Database client](19-protein-ensemble-database-client) (`soursop.ped`) by example: how to find ensembles in PED, load them into SOURSOP, and analyse them. The notebooks require an internet connection (they query PED live), and each one is a self-contained lesson — start at `01_getting_started.ipynb`, which demonstrates the fundamental search → inspect → analyse loop using the cell-cycle regulator Sic1 (`PED00001`) as its running example.

Sources: [ped_examples/README.md](demo_examples/ped_examples/README.md#L1-L9)

| Notebook | Focus | Key skills |
|----------|-------|-----------|
| `01_getting_started.ipynb` | The basic loop with Sic1 (`PED00001`) | Search PED, inspect an ensemble, run first analysis |
| `02_searching_ped.ipynb` | Every search mode | Free text, protein name, UniProt accession, metadata |
| `03_one_protein_many_methods.ipynb` | Comparing ensembles of the same protein | Seven alpha-synuclein ensembles generated by different methods |
| `04_chain_dimensions_across_ped.ipynb` | PED as a *dataset* | Batch radius-of-gyration analysis across many ensembles |
| `05_distance_and_contact_maps.ipynb` | Structural maps | Distance maps, difference maps, homomeric contacts |
| `06_local_structure_and_nmr.ipynb` | Local structure + NMR observables | Micelle-bound vs. free alpha-synuclein comparison |
| `07_weighted_ensembles_and_downloads.ipynb` | Weights & file handling | Fetching and using per-frame ensemble weights |

Sources: [ped_examples/README.md](demo_examples/ped_examples/README.md#L7-L16)

Every notebook has a twin in the `colab/` subfolder: an identical notebook with one extra install cell (SOURSOP via `uv`) and no saved output, so you can run it in Google Colab without installing anything locally. This mirror pair is not maintained by hand — a generator script, `make_colab_notebooks.py`, converts the local notebooks into the Colab versions, which is why the project instructs contributors to always edit the local version and re-run the generator.

```mermaid
flowchart LR
    L["Local notebook<br/>ped_examples/NN_*.ipynb<br/>(with saved output)"] -->|make_colab_notebooks.py| G["Colab mirror<br/>ped_examples/colab/NN_*.ipynb<br/>(install cell, no output)"]
    U["You"] -->|"run locally (SOURSOP installed)"| L
    U -->|"zero-install via Colab badge"| G
```

> [!TIP]
> Downloaded PED ensembles are cached in a `ped_cache/` folder and reused across notebooks, so each ensemble is fetched only once. Running all seven notebooks from scratch fills it with roughly 800 MB (44 ensembles) in about 10 minutes — delete the folder at any time to reclaim the space; it is git-ignored and will simply be re-downloaded.

Sources: [ped_examples/README.md](demo_examples/ped_examples/README.md#L3-L17), [colab/README.md](demo_examples/ped_examples/colab/README.md#L5-L19)

## SAXS Reweighting Case Study: `demo_examples/pnt_saxs_reweighting/`

This directory is the most complete worked example in the repository: a real reweighting study of the N-terminal region of PNt, an ensemble generated with STARLING (a sequence-based coarse-grained IDR ensemble generator, 600 conformers), reweighted against an experimental SAXS profile. Its pedagogical value comes from contrast — the same ensemble is reweighted against the same measurement using four different algorithms, so you can see precisely what changes when you fit a full scattering curve versus a single derived radius of gyration. This makes it the ideal companion to the [Bayesian Maximum Entropy](15-bayesian-maximum-entropy-reweighting), [COPER](16-coper-ensemble-reweighting), and [SAXS workflow](17-saxs-reweighting-workflow) deep-dive pages.

Sources: [pnt_saxs_reweighting/README.md](demo_examples/pnt_saxs_reweighting/README.md#L1-L26)

| Notebook | Reweighter | Fits against | Take-away |
|----------|-----------|--------------|-----------|
| `bmecustom_saxs_reweighting.ipynb` | `BMECustom` | Full raw SAXS curve (per-frame profiles) | Plug a custom, scale-marginalised goodness-of-fit into BMECustom |
| `bme_rg_reweighting.ipynb` | `BME` | Single derived Rg (Guinier or MFF) | Reweighting to a scalar observable vs. the raw curve |
| `coper_saxs_reweighting.ipynb` | `COPER` | Full raw SAXS curve (pre-scaled) | Hard-χ² constraint: pick a target fit, get the highest-entropy ensemble, plus a feasibility test |
| `reweighting_method_comparison.ipynb` | BME, iBME, BMECustom, COPER | Full raw SAXS curve | All four reweighters head-to-head at matched effective sample size |

Sources: [pnt_saxs_reweighting/README.md](demo_examples/pnt_saxs_reweighting/README.md#L17-L26)

Two headline results are pre-computed in the README so you know what to expect. First, matching a single Rg target (57.1 Å prior) pulls the mean size onto the target but only partly improves full-curve χ² (4.40 → 2.94–3.05), whereas fitting the raw curve with `BMECustom` reaches χ² = 1.13 and settles at a different, data-supported ⟨Rg⟩ of 52.9 Å — strictly more information produces a strictly better fit. Second, at a matched operating point (φ ≈ 0.6) BME and COPER produce essentially the *same* ensemble (weight correlation ≈ 1.0, both χ² = 1.39); the visible differences between methods trace to **how the SAXS scale is handled** (fixed vs. fitted vs. marginalised), not to the reweighting algorithm itself — an important conceptual lesson when choosing a method.

Sources: [pnt_saxs_reweighting/README.md](demo_examples/pnt_saxs_reweighting/README.md#L28-L53)

The directory also ships every data file needed, so the notebooks are fully reproducible offline once cloned: the experimental profile (`pnt.dat`), the ensemble topology + trajectory (`pnt_STARLING.pdb` / `.xtc`, 600 frames), 600 per-frame computed scattering curves (`saxs_frames/frame_NNNNN.dat`), and two independently derived Rg reports — a Guinier analysis (Rg = 49.85 ± 0.37 Å) and a molecular-form-factor fit (Rg = 51.11 ± 0.13 Å), whose plots are included:

![Guinier analysis of the PNt STARLING ensemble](https://github.com/holehouse-lab/soursop/blob/master/demo_examples/pnt_saxs_reweighting/guiner_analysis/pnt_guinier.png?raw=true)

Sources: [pnt_saxs_reweighting/README.md](demo_examples/pnt_saxs_reweighting/README.md#L55-L68)

> [!TIP]
> Because the computed and experimental curves live on different q-grids with an arbitrary overall intensity scale, the notebooks interpolate onto a common grid and marginalise the scale *inside* the cost function — this exact pattern is what `BMECustom` and `iBME`/`iCOPER` are designed for, and it is the single most transferable trick in this case study for your own SAXS data.

Sources: [pnt_saxs_reweighting/README.md](demo_examples/pnt_saxs_reweighting/README.md#L66-L68), [pnt_saxs_reweighting/README.md](demo_examples/pnt_saxs_reweighting/README.md#L75-L86)

## Publication-Grade Figure Workflow: `actr_analysis/`

This notebook (`rg_analysis_of_actr.ipynb`) shows what a *finished*, publication-oriented SOURSOP analysis looks like, using the disordered region ACTR as its subject. Beyond computing a radius-of-gyration distribution, it demonstrates the presentation-layer craftsmanship that journals expect: Matplotlib is configured so PDF text exports as editable fonts (`pdf.fonttype`/`ps.fonttype` = 42), axes linewidths are standardised, and kernel-density estimates are built with SciPy to render smooth distribution curves rather than raw histograms. The polished output — `figures/actr_rg_distribution.pdf` — is shipped alongside, so you can see exactly what the code produces.

Sources: [rg_analysis_of_actr.ipynb](demo_examples/actr_analysis/rg_analysis_of_actr.ipynb#L1-L60)

If your goal is to reproduce figure-quality plots rather than explore interactively, this is the notebook to dissect. It also shows the `%matplotlib inline` + retina-backend configuration used throughout the lab's notebooks, and its structure (markdown cell summarising intent → setup cell → helper-function cell → analysis) is a sensible template for your own analysis notebooks.

Sources: [rg_analysis_of_actr.ipynb](demo_examples/actr_analysis/rg_analysis_of_actr.ipynb#L3-L36)

## One-Click Ensemble Characterisation: `ped-resources/`

The `ped-resources/` directory contains a single notebook, `ped_ensemble_characterisation.ipynb`, built for immediate use: it runs in Google Colab with nothing installed, and performs a *standard biophysical characterisation* of any PED ensemble you choose — click the badge, set the PED identifier, and run. Where the `ped_examples/` series teaches you the PED client API piece by piece, this notebook packages those skills into a turnkey tool, making it the fastest way to get a useful result from SOURSOP with zero setup.

Sources: [ped-resources/README.md](ped-resources/README.md#L1-L9)

## Suggested Learning Path

Given the catalog structure, a natural beginner progression flows from reading to running to specialising. Start with the conceptual foundation, then use this page's assets as your practice ground, and follow the deep-dive pages that match whichever notebook caught your interest:

```mermaid
flowchart TD
    P1["1. Overview"] --> P2["2. Quick Start"]
    P2 --> P3["3. Core Concepts:<br/>SSTrajectory & SSProtein"]
    P3 --> P4["4. Worked Examples<br/>(this page)"]
    P4 -->|"analysing PED data"| D1["19. Protein Ensemble<br/>Database Client"]
    P4 -->|"reweighting notebooks"| D2["15. BME Reweighting<br/>16. COPER<br/>17. SAXS Workflow"]
    P4 -->|"sampling diagnostics"| D3["20. Sampling<br/>Convergence Assessment"]
    P4 -->|"weights everywhere"| D4["14. Frame<br/>Weights System"]
```

Concretely: read [Overview](1-overview) and [Quick Start](2-quick-start), then internalise the two core objects in [Core Concepts: SSTrajectory and SSProtein](3-core-concepts-sstrajectory-and-ssprotein) before opening any notebook — every example, from a one-line Rg call to `BMECustom`, is built on them. After that, work through `ped_examples/01` and `02` to learn data acquisition, then whichever specialised notebook matches your problem, consulting the matching deep-dive page ([Protein Ensemble Database Client](19-protein-ensemble-database-client), [Bayesian Maximum Entropy Reweighting](15-bayesian-maximum-entropy-reweighting), [COPER Ensemble Reweighting](16-coper-ensemble-reweighting), [SAXS Reweighting Workflow](17-saxs-reweighting-workflow), or [Sampling Convergence Assessment](20-sampling-convergence-assessment)) for the underlying theory. When you are ready to understand *why* the API feels the way it does across all these examples, [Architecture Overview: Layering on MDTraj](5-architecture-overview-layering-on-mdtraj) explains the layer underneath.
